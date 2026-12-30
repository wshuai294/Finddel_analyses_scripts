#!/usr/bin/env python
"""Compare Finddel (and the three competitors) on the SAME isolate pairs with and without a real metagenome as background
reads (experiment iso_pair_metabg_v1: trees cases_ctrl, cases_<background>...). Analysis only, no pipeline code.

Usage: python bench/compare_metabg.py --ctrl ROOT/cases_ctrl --arm ROOT/cases_pig_1 --arm ROOT/cases_humangut_2
           --gate ROOT/screen/pig_1/gate.tsv --gate ROOT/screen/humangut_2/gate.tsv --truth-root <truth_v2> --out ROOT/eval
           [--ref-tree OLDER_TREE] [--pairs FILE] [--jobs N] [--skip-score] [--eval-name NAME]

--arm and --gate are paired by position (the i-th gate belongs to the i-th --arm). A gate table has columns sample, isolate,
chrom, chrom_len, breadth_frac_full95, species_absent (0 / 1); a pair whose HOST isolate has species_absent = 1 on every
chrom row is in the MAIN table, a host with any 0 is in the SIDE table (species present in the background), a host not in
the gate is "unknown". The ctrl tree takes the table of the background it is compared with.

Steps (functions below):
 1. score_tree: every tree is scored by bench/summarize_pairs.py (subprocess, unchanged; <tree>/eval; --skip-score reuses it).
 2. per_case.tsv / paired.tsv / summary_paired.tsv from the scorer's events.tsv and records.tsv.
 3. record_diff.tsv / record_concordance.tsv: ALL records of the Finddel VCF (any FILTER, every SVTYPE), ctrl vs background,
    one-to-one greedy by smallest breakpoint distance (same contig and SVTYPE, POS and END within 50 bp, size ratio >= 0.7;
    a record without a size: type and position only). Classes identical / changed / lost / gained. The VCF is parsed here
    (evaluate.read_vcf drops filtered, small and size-less records, so it cannot be reused for "all records").
    A VCF record is tied to its sim.final.tsv row by contig + the first five read names (the VCF's INFO READS is
    "|".join(reads[:5]) of the table row) + the smallest distance of POS / END to the row's start / end; the read-source counts
    (host_ / rel_ / bg_ / other) come from the row's full `reads` column (source "table"), else from INFO READS (<= 5 names,
    source "vcf5"). The scorer's class of the record is joined from records.tsv (Finddel_anyfilter).
 4. bg_funnel.tsv: where the background reads go (pool, BAM, recruited, supporting reads of final records).
 5. runtime.tsv: stage times and the ratio to ctrl.
 6. sanity_ctrl_vs_ref.tsv (--ref-tree): the same concordance between an older tree with the same cases and ctrl.
 7. summary.md.
A case missing in one tree, or not DONE, is listed (missing.tsv / summary.md), never a crash.
"""
from __future__ import annotations

import argparse
import bisect
import csv
import glob
import os
import re
import subprocess
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TOL = 50
RATIO = 0.7
AF_TOL = 0.05
FINDDEL_ARM = "Finddel_anyfilter"
STAGES = ["map", "signals", "big-events", "extend", "refine", "vcf"]
SOURCES = ("host", "rel", "bg", "other")


# ------------------------------------------------------------------------------------------------ small IO
def read_kv(path: str) -> dict:
    d = {}
    if os.path.exists(path):
        for line in open(path):
            k, _, v = line.rstrip("\n").partition("\t")
            if k:
                d[k] = v
    return d


def norm_case_name(name: str) -> str:
    """af0.5_d30_bg1_s1 -> af0.5_d30_bg*_s1: ctrl (bg0) and background (bg1) cases of one pair share this key."""
    return re.sub(r"_bg\d+", "_bg*", name)


def tree_label(tree: str) -> str:
    b = os.path.basename(tree.rstrip("/"))
    return b[len("cases_"):] if b.startswith("cases_") else b


def discover_cases(tree: str, exact: bool = False, collisions: list | None = None) -> dict:
    """{(pair dir, case key): info} for every case directory <tree>/pair_*/<case>/README.tsv; the key is the case name with its bg flag
    normalised (bg0 / bg1 -> bg*), or the exact name with exact=True. Two cases of one tree with the same key: the first is kept and
    the other is listed in `collisions`."""
    out = {}
    for rp in sorted(glob.glob(os.path.join(tree, "*", "*", "README.tsv"))):
        cd = os.path.dirname(rp)
        name = os.path.basename(cd)
        pair = os.path.basename(os.path.dirname(cd))
        rd = read_kv(rp)
        st = os.path.join(cd, "STATUS")
        status = open(st).read().strip() if os.path.exists(st) else "none"
        key = (pair, name if exact else norm_case_name(name))
        if key in out:
            if collisions is not None:
                collisions.append(dict(pair=pair, tree=tree_label(tree), reason=f"case key {key[1]} twice ({out[key]['name']}, {name}); {name} ignored"))
            continue
        out[key] = dict(
            tree=tree, label=tree_label(tree), path=cd, pair=pair, name=name, case_id=f"{pair}/{name}", status=status,
            done=status.startswith("DONE"), host=rd.get("host", ""), rel=rd.get("rel", ""), species=rd.get("code", ""),
            af=rd.get("af", ""), bg=rd.get("bg", ""), readme=rd)
    return out


def final_vcf_path(cd: str) -> str:
    p = os.path.join(cd, "FINAL_VCF")
    if os.path.exists(p):
        return os.path.join(cd, open(p).read().strip())
    for n in ("sim.finddel.vcf", "sim.findel.vcf"):
        if os.path.exists(os.path.join(cd, n)):
            return os.path.join(cd, n)
    return os.path.join(cd, "sim.finddel.vcf")


# ------------------------------------------------------------------------------------------------ gate
def load_gate(path: str) -> dict:
    """{isolate: 'main' | 'side'}: main = species_absent 1 on every chrom row of the isolate, side otherwise."""
    g = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    return gate_tables(g)


def gate_tables(g: pd.DataFrame) -> dict:
    out = {}
    for iso, sub in g.groupby("isolate"):
        vals = [str(v).strip() for v in sub["species_absent"]]
        out[iso] = "main" if vals and all(v in ("1", "1.0", "True", "true") for v in vals) else "side"
    return out


# ------------------------------------------------------------------------------------------------ step 1
def score_tree(tree: str, truth_root: str, pairs, jobs: int, skip: bool, eval_name: str = "eval") -> str:
    out = os.path.join(tree, eval_name)
    have = os.path.exists(os.path.join(out, "records.tsv")) and os.path.exists(os.path.join(out, "events.tsv"))
    if skip and have:
        return out
    cmd = [sys.executable, os.path.join(HERE, "summarize_pairs.py"), tree, "--out", out, "--truth-root", truth_root, "--jobs", str(jobs)]
    if pairs:
        cmd += ["--pairs", pairs]
    r = subprocess.run(cmd, capture_output=True, text=True)
    sys.stderr.write(r.stdout[-300:])
    if r.returncode != 0:
        raise RuntimeError(f"summarize_pairs failed on {tree}: {r.stderr[-500:]}")
    return out


def load_eval(evdir: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    def rd(n):
        p = os.path.join(evdir, n)
        return pd.read_csv(p, sep="\t", dtype={"id": str, "call_id": str}, keep_default_na=False, na_values=[""]) if os.path.exists(p) else pd.DataFrame()
    return rd("events.tsv"), rd("records.tsv")


# ------------------------------------------------------------------------------------------------ step 2
METRICS = ["n_core", "TP_events", "recall", "n_core_insdel", "TP_events_insdel", "recall_insdel", "n_complete", "TP", "FALSE", "bg", "zone",
           "precision_all", "TP_insdel", "FALSE_insdel", "precision_ins_del", "TP_rep", "FALSE_rep", "precision_rep"]


def _ratio(a, b):
    return a / b if b else float("nan")


def case_metrics(ev: pd.DataFrame, rec: pd.DataFrame) -> dict:
    """The per-(case, arm) numbers from the scorer's events (core rows) and records. Precision as the scorer: TP / (TP + FALSE);
    zone and bg records and the classes below_bar / other_type / incomplete stay out; INS + DEL apart from REP."""
    n = len(ev)
    tp = int((ev["status"] == "TP").sum()) if n else 0
    ei = ev[ev["type"].isin(["INS", "DEL"])] if n else ev
    tpi = int((ei["status"] == "TP").sum()) if len(ei) else 0
    cl = rec["class"] if len(rec) else pd.Series([], dtype=str)
    ty = rec["type"] if len(rec) else pd.Series([], dtype=str)
    insdel = ty.isin(["INS", "DEL"])
    rep = ty == "REP"
    cnt = lambda c, m=None: int(((cl == c) & (m if m is not None else True)).sum())      # noqa: E731
    t_all, f_all = cnt("TP"), cnt("FALSE")
    t_id, f_id = cnt("TP", insdel), cnt("FALSE", insdel)
    t_rp, f_rp = cnt("TP", rep), cnt("FALSE", rep)
    return dict(n_core=n, TP_events=tp, recall=_ratio(tp, n), n_core_insdel=len(ei), TP_events_insdel=tpi, recall_insdel=_ratio(tpi, len(ei)),
                n_complete=t_all + f_all + cnt("zone"), TP=t_all, FALSE=f_all, bg=cnt("bg"), zone=cnt("zone"), precision_all=_ratio(t_all, t_all + f_all),
                TP_insdel=t_id, FALSE_insdel=f_id, precision_ins_del=_ratio(t_id, t_id + f_id), TP_rep=t_rp, FALSE_rep=f_rp,
                precision_rep=_ratio(t_rp, t_rp + f_rp))


def per_case_rows(cases: dict, ev: pd.DataFrame, rec: pd.DataFrame, tree_name: str, table_of) -> list:
    """One row per (case, arm) of one tree. `table_of(host)` -> main / side / unknown / ctrl."""
    rows = []
    for key, c in cases.items():
        if not c["done"]:
            continue
        e = ev[ev["case"] == c["case_id"]] if len(ev) else ev
        r = rec[rec["case"] == c["case_id"]] if len(rec) else rec
        arms = sorted(set(e["arm"]) | set(r["arm"])) if (len(e) or len(r)) else []
        for arm in arms:
            m = case_metrics(e[e["arm"] == arm] if len(e) else e, r[r["arm"] == arm] if len(r) else r)
            rows.append(dict(pair=c["pair"], case=c["name"], key=key[1], species=c["species"], host=c["host"], rel=c["rel"], tree=tree_name,
                             table=table_of(c["host"]), arm=arm, **m))
    return rows


def paired_table(pc: pd.DataFrame, ctrl_name: str, bg_trees: list) -> pd.DataFrame:
    """Per pair x background tree x arm: ctrl value, background value and the difference of each metric (table = the background's)."""
    rows = []
    ctrl = pc[pc["tree"] == ctrl_name].set_index(["pair", "key", "arm"])
    for t in bg_trees:
        bg = pc[pc["tree"] == t]
        for _, r in bg.iterrows():
            idx = (r["pair"], r["key"], r["arm"])
            if idx not in ctrl.index:
                continue
            c = ctrl.loc[idx]
            row = dict(pair=r["pair"], key=r["key"], species=r["species"], host=r["host"], rel=r["rel"], tree=t, table=r["table"], arm=r["arm"])
            for m in METRICS:
                row[f"{m}_ctrl"], row[f"{m}_bg"] = c[m], r[m]
                row[f"{m}_diff"] = r[m] - c[m]
            rows.append(row)
    return pd.DataFrame(rows)


def wilcoxon_p(diffs):
    """Wilcoxon signed-rank p over the per-pair differences, n >= 6 non-NaN; all-zero differences -> 1.0; scipy missing -> NA."""
    d = [float(x) for x in diffs if pd.notna(x)]
    if len(d) < 6:
        return float("nan")
    if all(x == 0 for x in d):
        return 1.0
    try:
        from scipy.stats import wilcoxon
    except Exception:                                                   # noqa: BLE001
        return float("nan")
    try:
        return float(wilcoxon(d).pvalue)
    except ValueError:
        return float("nan")


def summary_paired(pr: pd.DataFrame) -> pd.DataFrame:
    rows = []
    if not len(pr):
        return pd.DataFrame()
    for (tree, table, arm), g in pr.groupby(["tree", "table", "arm"]):
        row = dict(tree=tree, table=table, arm=arm, n_pairs=len(g))
        for side in ("ctrl", "bg"):
            row[f"recall_{side}"] = _ratio(g[f"TP_events_{side}"].sum(), g[f"n_core_{side}"].sum())
            row[f"precision_ins_del_{side}"] = _ratio(g[f"TP_insdel_{side}"].sum(), g[f"TP_insdel_{side}"].sum() + g[f"FALSE_insdel_{side}"].sum())
            row[f"precision_all_{side}"] = _ratio(g[f"TP_{side}"].sum(), g[f"TP_{side}"].sum() + g[f"FALSE_{side}"].sum())
            row[f"TP_events_{side}"], row[f"n_core_{side}"] = int(g[f"TP_events_{side}"].sum()), int(g[f"n_core_{side}"].sum())
            row[f"FALSE_{side}"], row[f"FALSE_insdel_{side}"] = int(g[f"FALSE_{side}"].sum()), int(g[f"FALSE_insdel_{side}"].sum())
        for m in ("recall", "precision_ins_del", "FALSE_insdel", "TP_events"):
            d = g[f"{m}_diff"].dropna()
            row[f"{m}_diff_median"] = d.median() if len(d) else float("nan")
            row[f"{m}_diff_min"] = d.min() if len(d) else float("nan")
            row[f"{m}_diff_max"] = d.max() if len(d) else float("nan")
            row[f"{m}_wilcoxon_p"] = wilcoxon_p(d)
        rows.append(row)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ step 3: VCF
def is_seq(alt: str) -> bool:
    a = alt.split(",")[0].upper()
    return bool(a) and set(a) <= set("ACGTN")


def parse_vcf_all(path: str) -> list:
    """Every record of a VCF (any FILTER, any SVTYPE): id, contig, pos, end, type, size (None when unknown), filter (sorted ';' string),
    alt, af, support, reads5 (INFO READS names)."""
    out = []
    if not os.path.exists(path):
        return out
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 8:
            continue
        info = {}
        for kv in f[7].split(";"):
            if kv:
                k, s, v = kv.partition("=")
                info[k] = v if s else "1"
        vt = info.get("SVTYPE", "").split(":")[0]
        pos = int(f[1])
        end = pos
        if "END" in info and vt != "INS":
            try:
                end = int(info["END"])
            except ValueError:
                end = pos
        size = None
        try:
            size = abs(int(info["SVLEN"].split(",")[0])) if "SVLEN" in info else None
        except ValueError:
            size = None
        if vt in ("REP", "DUP", "INV") and "END" in info:
            size = abs(end - pos)                                       # the interval, as the scorer sizes it
        if size is None and vt == "INS" and is_seq(f[4]):
            size = max(len(f[4].split(",")[0]) - len(f[3]), 0)
        if vt == "BND":
            size = None
        if not size:
            size = None
        try:
            af = float(info["AF"].split(",")[0]) if "AF" in info else None
        except ValueError:
            af = None
        try:
            sup = int(info["SUPPORT"].split(",")[0]) if "SUPPORT" in info else None
        except ValueError:
            sup = None
        flt = ";".join(sorted(x for x in (f[6] or "PASS").split(";") if x not in (".",))) or "PASS"
        out.append(dict(id=f[2], contig=f[0], pos=pos, end=end, type=vt, size=size, filter=flt, alt=f[4], af=af, support=sup,
                        reads5=[x for x in info.get("READS", "").split("|") if x]))
    return out


def size_ok(a, b, ratio=RATIO) -> bool:
    if not a or not b:
        return True                                                     # no size on one side: type and position decide
    return min(a, b) / max(a, b) >= ratio


def match_records(old: list, new: list, tol: int = TOL, ratio: float = RATIO) -> list:
    """One-to-one greedy matching by the smallest breakpoint distance |dpos| + |dend|. Candidates: same contig and type, POS and END
    within tol, sizes within `ratio` (when both exist). Returns [(i_old, j_new)]. Ties break by the input order."""
    by = {}
    for j, r in enumerate(new):
        by.setdefault((r["contig"], r["type"]), []).append((r["pos"], j))
    for v in by.values():
        v.sort()
    cands = []
    for i, o in enumerate(old):
        lst = by.get((o["contig"], o["type"]), [])
        lo = bisect.bisect_left(lst, (o["pos"] - tol, -1))
        for p, j in lst[lo:]:
            if p > o["pos"] + tol:
                break
            n = new[j]
            if abs(n["end"] - o["end"]) <= tol and size_ok(o["size"], n["size"], ratio):
                cands.append((abs(p - o["pos"]) + abs(n["end"] - o["end"]), i, j))
    cands.sort()
    used_o, used_n, out = set(), set(), []
    for _, i, j in cands:
        if i in used_o or j in used_n:
            continue
        used_o.add(i); used_n.add(j); out.append((i, j))
    return sorted(out)


def compare_pair(o: dict, n: dict) -> dict:
    """Class and changes of one matched pair. identical = same POS, END, size, FILTER set and ALT (ALT compared when either is a
    sequence). changed_fields lists those five; minor_changes lists af (|diff| > 0.05) and support, for every matched pair."""
    ch, old_new = [], {}
    for fld in ("pos", "end", "size", "filter"):
        if o[fld] != n[fld]:
            ch.append(fld); old_new[fld] = f"{o[fld]}->{n[fld]}"
    if (is_seq(o["alt"]) or is_seq(n["alt"])) and o["alt"] != n["alt"]:
        ch.append("alt"); old_new["alt"] = f"len{len(o['alt'])}->len{len(n['alt'])}"
    minor = []
    if o["af"] is not None and n["af"] is not None and abs(o["af"] - n["af"]) > AF_TOL:
        minor.append("af"); old_new["af"] = f"{o['af']}->{n['af']}"
    if o["support"] != n["support"]:
        minor.append("support"); old_new["support"] = f"{o['support']}->{n['support']}"
    return dict(cls="changed" if ch else "identical", changed_fields=",".join(ch), minor_changes=",".join(minor),
                changes=";".join(f"{k}:{v}" for k, v in old_new.items()), identical_af_support_same=(not ch and not minor))


def source_of(name: str) -> str:
    for s in ("host", "rel", "bg"):
        if name.startswith(s + "_"):
            return s
    return "other"


def count_sources(names) -> dict:
    c = dict.fromkeys(SOURCES, 0)
    for n in names:
        c[source_of(n)] += 1
    return c


def read_final_table(path: str) -> pd.DataFrame:
    if not os.path.exists(path):
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, usecols=lambda c: c in ("contig", "start", "end", "type", "size", "support", "reads"))


def split_reads(s: str) -> list:
    return [x for x in re.split(r"[;,|]", s or "") if x]


def tie_to_table(recs: list, table: pd.DataFrame) -> dict:
    """{index of the VCF record: table row index}: same contig, the VCF READS (first five names of the row's `reads`) equal to the row's
    first five, then greedy one-to-one by the smallest |POS - start| (or start - 1: DEL / REP print the base before) + |END - end|.
    A record without READS falls back to the position alone (distance <= TOL, same size when both exist)."""
    if not len(table):
        return {}
    rows = []
    for j, r in enumerate(table.itertuples(index=False)):
        try:
            s, e = int(r.start), int(r.end)
        except ValueError:
            continue
        rows.append((j, r.contig, s, e, split_reads(r.reads)[:5]))
    by = {}
    for t in rows:
        by.setdefault(t[1], []).append(t)
    cands = []
    for i, v in enumerate(recs):
        for j, _c, s, e, r5 in by.get(v["contig"], []):
            d = min(abs(v["pos"] - s), abs(v["pos"] - (s - 1))) + abs(v["end"] - e)
            if v["reads5"] and r5:
                if v["reads5"] != r5:
                    continue
                cands.append((0, d, i, j))
            elif d <= 2 * TOL:
                cands.append((1, d, i, j))
    cands.sort()
    used_r, used_t, out = set(), set(), {}
    for _, _d, i, j in cands:
        if i in used_r or j in used_t:
            continue
        used_r.add(i); used_t.add(j); out[i] = j
    return out


def record_sources(recs: list, table: pd.DataFrame) -> list:
    """Per VCF record: (source counts dict, source label 'table' / 'vcf5')."""
    tie = tie_to_table(recs, table)
    out = []
    for i, v in enumerate(recs):
        if i in tie:
            out.append((count_sources(split_reads(table.iloc[tie[i]]["reads"])), "table"))
        else:
            out.append((count_sources(v["reads5"]), "vcf5"))
    return out


def concordance(old: list, new: list, old_src: list | None = None, new_src: list | None = None, old_cls: dict | None = None,
                new_cls: dict | None = None) -> list:
    """Rows of record_diff for one ctrl / background pair of VCFs: matched (identical / changed), lost, gained."""
    rows = []
    pairs = match_records(old, new)
    mo, mn = {i for i, _ in pairs}, {j for _, j in pairs}
    sget = lambda src, k: (src[k] if src else (dict.fromkeys(SOURCES, ""), ""))      # noqa: E731
    cget = lambda cls, v: (cls or {}).get(v["id"], "")                              # noqa: E731

    def side(prefix, v, src, k, cls):
        d = {f"{prefix}_{c}": (v[c] if v is not None else "") for c in ("id", "pos", "end", "type", "size", "filter", "af", "support")}
        if v is not None:
            counts, lab = sget(src, k)
            for s in SOURCES:
                d[f"{prefix}_reads_{s}"] = counts[s]
            d[f"{prefix}_reads_source"] = lab
            d[f"{prefix}_scorer_class"] = cget(cls, v)
        else:
            for s in SOURCES:
                d[f"{prefix}_reads_{s}"] = ""
            d[f"{prefix}_reads_source"] = ""; d[f"{prefix}_scorer_class"] = ""
        return d
    for i, j in pairs:
        rows.append(dict(contig=old[i]["contig"], vtype=old[i]["type"], **compare_pair(old[i], new[j]), **side("ctrl", old[i], old_src, i, old_cls),
                         **side("bg", new[j], new_src, j, new_cls)))
    for i, v in enumerate(old):
        if i not in mo:
            rows.append(dict(cls="lost", contig=v["contig"], vtype=v["type"], changed_fields="", minor_changes="", changes="", identical_af_support_same="",
                             **side("ctrl", v, old_src, i, old_cls), **side("bg", None, None, 0, None)))
    for j, v in enumerate(new):
        if j not in mn:
            rows.append(dict(cls="gained", contig=v["contig"], vtype=v["type"], changed_fields="", minor_changes="", changes="", identical_af_support_same="",
                             **side("ctrl", None, None, 0, None), **side("bg", v, new_src, j, new_cls)))
    for r in rows:
        r["class"] = r.pop("cls")
    return rows


def concordance_counts(rows: list, n_old: int, n_new: int) -> dict:
    cl = [r["class"] for r in rows]
    return dict(n_ctrl=n_old, n_bg=n_new, identical=cl.count("identical"), changed=cl.count("changed"), lost=cl.count("lost"), gained=cl.count("gained"),
                identical_af_support_same=sum(1 for r in rows if r["class"] == "identical" and r["identical_af_support_same"] is True))


def scorer_class_map(rec: pd.DataFrame, case_id: str) -> dict:
    if not len(rec):
        return {}
    r = rec[(rec["case"] == case_id) & (rec["arm"] == FINDDEL_ARM)]
    return dict(zip(r["id"].astype(str), r["class"]))


def pair_concordance(old_case: dict, new_case: dict, rec_old: pd.DataFrame | None, rec_new: pd.DataFrame | None) -> tuple[list, dict]:
    old = parse_vcf_all(final_vcf_path(old_case["path"]))
    new = parse_vcf_all(final_vcf_path(new_case["path"]))
    to = read_final_table(os.path.join(old_case["path"], "sim.final.tsv"))
    tn = read_final_table(os.path.join(new_case["path"], "sim.final.tsv"))
    rows = concordance(old, new, record_sources(old, to), record_sources(new, tn),
                       scorer_class_map(rec_old, old_case["case_id"]) if rec_old is not None else None,
                       scorer_class_map(rec_new, new_case["case_id"]) if rec_new is not None else None)
    return rows, concordance_counts(rows, len(old), len(new))


# ------------------------------------------------------------------------------------------------ step 4: funnel
def bam_bg_stats(bam: str) -> dict:
    """Distinct bg_ read names in the BAM, their primary alignments and aligned query bases."""
    import pysam
    names, prim, bases = set(), 0, 0
    with pysam.AlignmentFile(bam, "rb") as f:
        for a in f.fetch(until_eof=True):
            if a.query_name.startswith("bg_"):
                names.add(a.query_name)
                if not (a.is_secondary or a.is_supplementary or a.is_unmapped):
                    prim += 1; bases += a.query_alignment_length or 0
    return dict(bg_reads_in_bam=len(names), bg_primary_alignments=prim, bg_aligned_bases=bases)


def recruited_bg(path: str) -> dict:
    if not os.path.exists(path):
        return dict(bg_recruited=None, bg_recruited_chosen=None)
    allb, ch = set(), set()
    with open(path) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        has_chosen = "chosen" in (rd.fieldnames or [])
        for r in rd:
            if r["read"].startswith("bg_"):
                allb.add(r["read"])
                if has_chosen and r.get("chosen") == "1":
                    ch.add(r["read"])
    return dict(bg_recruited=len(allb), bg_recruited_chosen=len(ch) if has_chosen else None)


def final_bg(table: pd.DataFrame) -> dict:
    names, any_bg, only_bg = set(), 0, 0
    for s in (table["reads"] if len(table) else []):
        rs = split_reads(s)
        b = [x for x in rs if x.startswith("bg_")]
        names.update(b)
        any_bg += bool(b)
        only_bg += bool(b) and len(b) == len(rs)
    return dict(bg_reads_in_final_support=len(names), final_records_with_bg=any_bg, final_records_only_bg=only_bg, n_final_rows=len(table))


def funnel_row(c: dict) -> dict:
    cd = c["path"]
    rd = c["readme"]
    row = dict(pair=c["pair"], case=c["name"], tree=c["label"], bg_sample=rd.get("bg_sample", ""),
               bg_reads_in_pool=rd.get("bg_reads") if rd.get("bg_reads") not in (None, "") else None, bg_bases_in_pool=rd.get("bg_bases") or None)
    bam = os.path.join(cd, "sim.bam")
    row.update(bam_bg_stats(bam) if os.path.exists(bam) else dict(bg_reads_in_bam=None, bg_primary_alignments=None, bg_aligned_bases=None))
    row.update(recruited_bg(os.path.join(cd, "sim.extended.recruited.tsv")))
    tb = read_final_table(os.path.join(cd, "sim.final.tsv"))
    row.update(final_bg(tb))
    vc = parse_vcf_all(final_vcf_path(cd))
    row["vcf_records"] = len(vc)
    row["vcf_records_with_bg"] = sum(1 for s, _ in record_sources(vc, tb) if s["bg"] > 0)
    return row


# ------------------------------------------------------------------------------------------------ step 5: runtime
def runtime_rows(c: dict) -> list:
    p = os.path.join(c["path"], "stage_times.tsv")
    rows, tot, rss = [], 0.0, 0.0
    if not os.path.exists(p):
        return rows
    seen = set()
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        if len(f) < 4:
            continue
        try:
            w, m = float(f[2]), float(f[3])
        except ValueError:
            continue
        rows.append(dict(pair=c["pair"], case=c["name"], key=norm_case_name(c["name"]), tree=c["label"], stage=f[0], exit_code=f[1], wall_s=w, max_rss_kb=m))
        if f[0] in STAGES:
            tot += w; rss = max(rss, m); seen.add(f[0])
    if seen:
        rows.append(dict(pair=c["pair"], case=c["name"], key=norm_case_name(c["name"]), tree=c["label"], stage="finddel_total", exit_code="", wall_s=tot, max_rss_kb=rss,
                         note=f"sum of {','.join(s for s in STAGES if s in seen)}; RSS = max"))
    return rows


def add_ratio(rt: pd.DataFrame, ctrl_label: str) -> pd.DataFrame:
    """Wall and RSS ratio to the ctrl case of the same pair (same normalised case name) and stage."""
    if not len(rt):
        return rt
    rt = rt.copy()
    base = {(r.pair, r.key, r.stage): (r.wall_s, r.max_rss_kb) for r in rt[rt["tree"] == ctrl_label].itertuples()}

    def ratio(r, k):
        b = base.get((r.pair, r.key, r.stage))
        return (getattr(r, "wall_s" if k == 0 else "max_rss_kb") / b[k]) if b and b[k] else float("nan")
    rt["wall_ratio_to_ctrl"] = [ratio(r, 0) for r in rt.itertuples()]
    rt["rss_ratio_to_ctrl"] = [ratio(r, 1) for r in rt.itertuples()]
    return rt


# ------------------------------------------------------------------------------------------------ driver
def md_table(df: pd.DataFrame, cols=None, nd: int = 3) -> str:
    if not len(df):
        return "(none)\n"
    cols = cols or list(df.columns)
    L = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        L.append("| " + " | ".join((f"{r[c]:.{nd}f}" if isinstance(r[c], float) and pd.notna(r[c]) else ("NA" if pd.isna(r[c]) else str(r[c]))) for c in cols) + " |")
    return "\n".join(L) + "\n"


def build_summary(sp, conc_tot, funnel, rt, sanity, missing, bg_trees) -> str:
    L = ["# Metagenome background vs no background (iso_pair_metabg_v1)\n"]
    cols = ["tree", "arm", "n_pairs", "recall_ctrl", "recall_bg", "recall_diff_median", "recall_wilcoxon_p", "precision_ins_del_ctrl", "precision_ins_del_bg",
            "FALSE_insdel_ctrl", "FALSE_insdel_bg", "FALSE_insdel_diff_median", "FALSE_insdel_wilcoxon_p"]
    keep = ["Finddel_anyfilter", "Finddel_strict", "sniffles2", "cuteSV", "SVIM", "sniffles2_besteffort"]
    for table, title in (("main", "MAIN: the pair's species is absent from the background"), ("side", "SIDE: species present in the background (a resident strain of the same species)"),
                         ("unknown", "UNKNOWN: host not in the gate table")):
        s = sp[sp["table"] == table] if len(sp) else sp
        if table == "unknown" and not len(s):
            continue
        L.append(f"## {title}\n")
        if len(s):
            s = s[s["arm"].isin(keep)].copy()
            s["_o"] = s["arm"].map({a: i for i, a in enumerate(keep)})
            L.append(md_table(s.sort_values(["tree", "_o"]), [c for c in cols if c in s.columns]))
        else:
            L.append("(no pairs)\n")
    L.append("Recall = TP core events / core events (all types); precision = TP / (TP + FALSE) of INS + DEL records (REP apart in per_case.tsv); "
             "differences are background minus control per pair; Wilcoxon p only for n >= 6 pairs.\n")
    L.append("## Record concordance of Finddel (all records, any FILTER)\n")
    L.append(md_table(conc_tot))
    L.append("## Background-read funnel\n")
    if len(funnel):
        fc = ["pair", "case", "tree", "bg_reads_in_pool", "bg_reads_in_bam", "bg_primary_alignments", "bg_recruited", "bg_recruited_chosen", "bg_reads_in_final_support",
              "final_records_with_bg", "final_records_only_bg", "n_final_rows"]
        L.append(md_table(funnel, [c for c in fc if c in funnel.columns]))
    L.append("## Runtime (Finddel stages summed)\n")
    if len(rt):
        t = rt[rt["stage"] == "finddel_total"]
        L.append(md_table(t.groupby("tree").agg(n=("wall_s", "size"), median_wall_s=("wall_s", "median"), median_ratio_to_ctrl=("wall_ratio_to_ctrl", "median"),
                                                  max_ratio_to_ctrl=("wall_ratio_to_ctrl", "max"), max_rss_kb=("max_rss_kb", "max")).reset_index()))
    L.append("## Sanity: ctrl vs the reference tree (same pairs, different code or run)\n")
    L.append(sanity if sanity else "(no --ref-tree)\n")
    L.append("## Cases not compared\n")
    if len(missing):
        g = missing.groupby(["tree", "reason"]).agg(n=("pair", "size"), first_pair=("pair", "first")).reset_index()
        L.append(md_table(g) + "\nOne row per case in missing.tsv.\n")
    else:
        L.append("(none)\n")
    return "\n".join(L)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ctrl", required=True)
    ap.add_argument("--arm", action="append", required=True, default=[])
    ap.add_argument("--gate", action="append", default=[])
    ap.add_argument("--truth-root", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ref-tree", default=None)
    ap.add_argument("--pairs", default=None)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--skip-score", action="store_true")
    ap.add_argument("--exact-case-names", action="store_true", help="pair cases of two trees by the exact case name (default: bg0 / bg1 are one case)")
    ap.add_argument("--eval-name", default="eval", help="scorer output folder inside each tree (default eval; e.g. eval_clean_truth_v2 for old trees)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    w = lambda df, n: df.to_csv(os.path.join(a.out, n), sep="\t", index=False)                  # noqa: E731
    ctrl_label = tree_label(a.ctrl)
    labels = [tree_label(t) for t in a.arm]
    gates = {}
    for lab, gp in zip(labels, a.gate):
        gates[lab] = load_gate(gp) if os.path.exists(gp) else {}
    ev_of, rec_of = {}, {}
    for t in [a.ctrl] + a.arm:
        evd = score_tree(t, a.truth_root, a.pairs, a.jobs, a.skip_score, a.eval_name)
        ev_of[t], rec_of[t] = load_eval(evd)
    pc_missing = []
    cases = {t: discover_cases(t, a.exact_case_names, pc_missing) for t in [a.ctrl] + a.arm}
    pairs_filter = None
    if a.pairs:
        pp = pd.read_csv(a.pairs, sep="\t", dtype=str, keep_default_na=False)
        pairs_filter = set(zip(pp["host"], pp["rel"]))
        for t in cases:
            cases[t] = {k: c for k, c in cases[t].items() if (c["host"], c["rel"]) in pairs_filter}
    # per_case: the ctrl tree is labelled with the table of EACH background it is compared with (one row set per background, tree = ctrl)
    pc_rows, missing = [], list(pc_missing)
    for t, lab in zip(a.arm, labels):
        g = gates.get(lab, {})
        table_of = lambda h, g=g: g.get(h, "unknown")                                            # noqa: E731
        pc_rows += per_case_rows(cases[t], ev_of[t], rec_of[t], lab, table_of)
        for r in per_case_rows(cases[a.ctrl], ev_of[a.ctrl], rec_of[a.ctrl], ctrl_label, table_of):
            r["table"] = "ctrl"
            r["vs"] = lab
            pc_rows.append(r)
    pc = pd.DataFrame(pc_rows)
    ctrl_pc = pc[pc["tree"] == ctrl_label].drop_duplicates(subset=["pair", "key", "arm"]) if len(pc) else pc
    bgpc = pc[pc["tree"].isin(labels)] if len(pc) else pc
    pc_out = pd.concat([ctrl_pc.drop(columns=["vs"], errors="ignore"), bgpc], ignore_index=True) if len(pc) else pc
    w(pc_out, "per_case.tsv")
    pr = paired_table(pd.concat([ctrl_pc, bgpc]) if len(pc) else pc, ctrl_label, labels) if len(pc) else pd.DataFrame()
    w(pr, "paired.tsv")
    sp = summary_paired(pr)
    w(sp, "summary_paired.tsv")
    # concordance + funnel + runtime per background case
    diff_rows, conc_rows, fun_rows, rt_rows = [], [], [], []
    for t, lab in zip(a.arm, labels):
        g = gates.get(lab, {})
        for key, nc in cases[t].items():
            cc = cases[a.ctrl].get(key)
            if cc is None:
                missing.append(dict(pair=key[0], tree=lab, reason=f"no ctrl case {key[1]}")); continue
            if not (nc["done"] and cc["done"]):
                missing.append(dict(pair=key[0], tree=lab, reason=f"not DONE (ctrl {cc['status'][:20]}, bg {nc['status'][:20]})")); continue
            table = g.get(nc["host"], "unknown")
            try:
                rows, cnt = pair_concordance(cc, nc, rec_of[a.ctrl], rec_of[t])
            except Exception as e:                                                               # noqa: BLE001
                missing.append(dict(pair=key[0], tree=lab, reason=f"concordance failed: {e}")); continue
            for r in rows:
                diff_rows.append(dict(pair=key[0], case=key[1], tree=lab, table=table, **r))
            conc_rows.append(dict(pair=key[0], case=nc["name"], tree=lab, table=table, **cnt))
            try:
                fun_rows.append(dict(table=table, **funnel_row(nc)))
            except Exception as e:                                                               # noqa: BLE001
                missing.append(dict(pair=key[0], tree=lab, reason=f"funnel failed: {e}"))
            rt_rows += runtime_rows(nc)
        for key in cases[a.ctrl]:
            if key not in cases[t]:
                missing.append(dict(pair=key[0], tree=lab, reason="no background case"))
    for key, cc in cases[a.ctrl].items():
        if cc["done"]:
            rt_rows += runtime_rows(cc)
    rd = pd.DataFrame(diff_rows)
    w(rd, "record_diff.tsv")
    cr = pd.DataFrame(conc_rows)
    cnt_cols = ["n_ctrl", "n_bg", "identical", "changed", "lost", "gained", "identical_af_support_same"]
    tot = cr.groupby(["tree", "table"])[cnt_cols].sum().reset_index().assign(n_pairs=cr.groupby(["tree", "table"]).size().values) if len(cr) else pd.DataFrame()
    w(pd.concat([cr, tot.assign(pair="TOTAL")], ignore_index=True) if len(cr) else cr, "record_concordance.tsv")
    fn = pd.DataFrame(fun_rows)
    w(fn, "bg_funnel.tsv")
    rt = add_ratio(pd.DataFrame(rt_rows), ctrl_label)
    w(rt, "runtime.tsv")
    sanity = ""
    if a.ref_tree:
        ref_cases = discover_cases(a.ref_tree, True)
        srows, scounts = [], []
        for key, cc in cases[a.ctrl].items():
            rc = ref_cases.get((key[0], cc["name"]))
            if rc is None or not (rc["done"] and cc["done"]):
                missing.append(dict(pair=key[0], tree="ref", reason="no / not DONE ref case")); continue
            rows, cnt = pair_concordance(rc, cc, None, rec_of[a.ctrl])
            srows += [dict(pair=key[0], case=key[1], **r) for r in rows]
            scounts.append(dict(pair=key[0], **cnt))
        w(pd.DataFrame(srows), "sanity_ctrl_vs_ref.tsv")
        sc = pd.DataFrame(scounts)
        if len(sc):
            sanity = (f"{len(sc)} pairs, records ref {int(sc.n_ctrl.sum())} -> ctrl {int(sc.n_bg.sum())}: identical {int(sc.identical.sum())}, "
                      f"changed {int(sc.changed.sum())}, lost {int(sc.lost.sum())}, gained {int(sc.gained.sum())}.\n")
    ms = pd.DataFrame(missing, columns=["pair", "tree", "reason"])
    w(ms, "missing.tsv")
    with open(os.path.join(a.out, "summary.md"), "w") as fh:
        fh.write(build_summary(sp, tot, fn, rt, sanity, ms, labels))
    print(f"done: {len(pr)} paired rows, {len(rd)} record_diff rows, {len(ms)} missing; tables in {a.out}")


if __name__ == "__main__":
    main()
