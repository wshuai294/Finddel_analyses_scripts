#!/usr/bin/env python
"""Score the isolate-pair benchmark (iso_pair_v1): recall on core events, precision of complete records, AF
calibration, insert sequence accuracy, runtime.

Usage: python bench/summarize_pairs.py <outroot> [--out DIR] [--tp-tol 50] [--zone-pad 1000] [--pairs FILE] [--truth-root DIR] [--jobs N]

--pairs FILE (TSV, header with columns host and rel): score only the cases of those host / rel pairs; every other case is
listed in cases.tsv with reason not_in_pairs.

--truth-root DIR: read truth.tsv, zones.tsv and truth_events.fa of a case from DIR/<host>__<rel>/ (host / rel from the
manifest row, else the case README.tsv) instead of the case directory (e.g. pair_truth.py's truth_v2 with break REPs); a
case whose folder or truth.tsv is missing there is skipped with reason no_truth_in_root. Default: the case directory.

<outroot> holds manifest.tsv (bench/build_pair_case.py; column case_dir) and the case directories
(bench/run_pair_case.sh). A case is scored when <case>/STATUS starts with DONE and <case> has no TRUTH_PLACEHOLDER
(and truth.tsv exists); every other case is listed in cases.tsv with the reason and skipped. With 0 scorable cases the
script says so and still writes every table with its header.

A self case (host == rel, af 0, empty truth) is not scored for recall / precision: it goes to self_runs.tsv (one row per
case and arm: complete / >= 10 kb / other-type / incomplete counts and, for the Finddel arms, the complete records as
contig:pos:type:size), because every complete record of a host-vs-own-assembly run is false (purity gate).

Matching is bench/evaluate.py's, unchanged (read_vcf, _normalize, match_case; TP = same type, size ratio >= 0.7,
both breakpoints within --tp-tol of the truth's; partial / imprecise = the event is seen). The matcher gets ALL truth
rows (core and tolerated) so a call at a tolerated event is a TP-class call, not a false one; recall is counted on
CORE rows only (a tolerated event is never FN).

Arms: Finddel_strict = evaluate.py's default record set (PASS + LOWER_BOUND + WEAK_CLOSURE; LOWER_BOUND is a partial,
never a TP), Finddel_anyfilter = every record whatever its FILTER flags (LOW_IDENTITY, REFINE_INCONSISTENT, ...),
sniffles2, sniffles2_besteffort, cuteSV, SVIM (VCF paths as in evaluate.DEFAULT_CALLERS = run_strain_case.sh; PASS only).

Record classes (precision; INS / DEL / REP records with a size and no LOWER_BOUND flag = "complete"):
  TP     the matcher called it TP against a core or tolerated truth event
  zone   not TP, and POS or END lies within --zone-pad (1 kb) of a zones.tsv interval
  bg     not TP / zone, and every supporting read is a background read (read_class bg_only): background reads come from
         OTHER isolates whose differences to the host assembly are not in the truth (host vs relative only), so such a
         record is a real event of a background genome, not a false call; outside precision (n_bg). Mixed bg + rel / host
         reads and unknown read sources stay FALSE. A read missing from sources.tsv whose name starts with `bg_` has
         role bg (the metagenome-background arms, bench/build_metabg_case.py, do not list their background reads)
  FALSE  everything else (its eval_status says duplicate / imprecise / mistyped / FP / partial: read each one)
  other_type  DUP / INV / BND (never in precision), incomplete  LOWER_BOUND or size-less INS / DEL / REP.
Supporting reads: INFO READS (Finddel, <= 5 names '|'-joined), RNAMES (sniffles2, cuteSV), READS (SVIM), mapped to
role through sources.tsv (host / rel / bg): host_only / rel_only / bg_only / mixed / unknown.
A TP whose readers are all host_only is flagged wrong_detail (the allele carried by the relative is not the host's).
AF: INFO AF (Finddel, sniffles2; sniffles2 without it: DV / (DR + DV) of FORMAT), against the case's a (README af).
Insert accuracy: the inserted bases of a TP INS (ALT[len(REF):]) or REP (ALT[1:]) aligned with minimap2 -cx asm20 to
the matching event's sequence in truth_events.fa: identity = matches / alignment columns, summed over the primary
alignments; covered = fraction of the truth sequence covered by the alignments (union); symbolic ALTs have no sequence.
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import tempfile

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _naming as naming  # noqa: E402
import evaluate as ev  # noqa: E402

ARMS = ["Finddel_strict", "Finddel_anyfilter", "sniffles2", "sniffles2_besteffort", "cuteSV", "SVIM"]
ARM_PATH = {"sniffles2": ev.DEFAULT_CALLERS["sniffles2"], "sniffles2_besteffort": ev.DEFAULT_CALLERS["sniffles2_besteffort"],
            "cuteSV": ev.DEFAULT_CALLERS["cuteSV"], "SVIM": ev.DEFAULT_CALLERS["SVIM"]}
KB_BINS = [(500, 2000, "0.5-2kb"), (2000, 10000, "2-10kb"), (10000, 50000, "10-50kb"), (50000, float("inf"), ">=50kb")]
COMPLETE = ("INS", "DEL", "REP")

RECALL_COLS = ["arm", "stratum_kind", "stratum", "n_core", "TP", "seen", "FN", "recall", "recall_seen"]
PREC_COLS = ["arm", "stratum_kind", "stratum", "n_complete", "TP", "zone", "FALSE", "precision", "precision_zone_as_false",
             "n_dup", "n_imprecise", "n_mistyped", "n_fp", "n_other_type", "n_incomplete", "n_wrong_detail", "n_bg"]
AF_COLS = ["arm", "a", "size_bin", "n", "median_abs_err", "median_bias", "median_af"]
INS_COLS = ["case", "arm", "call_id", "event_id", "type", "truth_len", "alt_len", "identity", "covered_truth", "covered_query"]
REC_COLS = ["case", "arm", "id", "contig", "pos", "end", "type", "size", "filter", "af", "a", "eval_status", "class", "truth_event",
            "truth_core", "read_class", "n_reads_named", "wrong_detail", "species", "bin", "depth", "bg"]
EVENT_COLS = ["case", "arm", "event_id", "contig", "type", "start", "end", "size", "size_bin", "core", "status", "call_id",
              "species", "bin", "a", "depth", "bg"]
RT_COLS = ["case", "species", "bin", "a", "depth", "bg", "stage", "exit_code", "wall_s", "max_rss_kb"]


def final_vcf(cd):
    """The case's Finddel VCF (relative name): FINAL_VCF when the harness wrote it, else sim.finddel.vcf / sim.findel.vcf."""
    p = os.path.join(cd, "FINAL_VCF")
    return open(p).read().strip() if os.path.exists(p) else os.path.basename(naming.find_vcf(os.path.join(cd, "sim")))


def kb_bin(n: float) -> str:
    for lo, hi, lab in KB_BINS:
        if lo <= n < hi:
            return lab
    return "<0.5kb"


# ----------------------------------------------------------------------------------------------- readers
def read_kv(path: str) -> dict:
    d = {}
    if os.path.exists(path):
        for line in open(path):
            k, _, v = line.rstrip("\n").partition("\t")
            if k:
                d[k] = v
    return d


def parse_vcf_info(path: str) -> dict:
    """{record id: dict(af, reads, alt, filter)}: the fields evaluate.read_vcf does not return. First record of an id wins."""
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 8:
            continue
        info = {}
        for kv in f[7].split(";"):
            k, s, v = kv.partition("=")
            if k:
                info[k] = v if s else "1"
        af = None
        try:
            af = float(info["AF"].split(",")[0]) if "AF" in info else None
        except ValueError:
            af = None
        if af is None and len(f) >= 10:          # sniffles2: FORMAT GT:GQ:DR:DV
            fm, sm = f[8].split(":"), f[9].split(":")
            if "DR" in fm and "DV" in fm and len(sm) == len(fm):
                try:
                    dr, dv = float(sm[fm.index("DR")]), float(sm[fm.index("DV")])
                    af = dv / (dr + dv) if dr + dv > 0 else None
                except ValueError:
                    af = None
        names = [x for x in re.split(r"[|,]", info.get("READS") or info.get("RNAMES") or "") if x]
        out.setdefault(f[2], dict(af=af, reads=names, alt=f[4], ref=f[3]))
    return out


def vcf_flags(path: str) -> set:
    fl = set()
    if os.path.exists(path):
        for line in open(path):
            if not line.startswith("#"):
                fl.update(line.split("\t")[6].split(";") if line.count("\t") >= 7 else [])
    return fl - {"PASS", "."}


def read_roles(path: str) -> dict:
    roles = {}
    if os.path.exists(path):
        for line in open(path):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0] != "read":
                roles[f[0]] = f[1]
    return roles


def read_class(names: list, roles: dict) -> str:
    if not names:
        return "unknown"
    rs = {roles.get(n, "bg" if n.startswith("bg_") else "unknown") for n in names}
    if "unknown" in rs:
        return "unknown"
    if rs == {"host"}:
        return "host_only"
    if rs == {"rel"}:
        return "rel_only"
    if rs == {"bg"}:
        return "bg_only"
    return "mixed"


def read_fasta(path: str) -> dict:
    d, name = {}, None
    if not os.path.exists(path):
        return d
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]; d[name] = []
        elif name:
            d[name].append(line)
    return {k: "".join(v).upper() for k, v in d.items()}


def in_zone(zones: pd.DataFrame, contig: str, positions, pad: int) -> bool:
    z = zones[zones.contig == contig]
    for p in positions:
        if ((z.start - pad <= p) & (p <= z.end + pad)).any():
            return True
    return False


# --------------------------------------------------------------------------------------- insert accuracy
def align_insert(query: str, target: str, tmpdir: str) -> tuple[float, float, float]:
    """(identity, covered fraction of target, covered fraction of query) of query vs target by minimap2 -cx asm20."""
    q, t = os.path.join(tmpdir, "q.fa"), os.path.join(tmpdir, "t.fa")
    open(q, "w").write(f">q\n{query}\n"); open(t, "w").write(f">t\n{target}\n")
    r = subprocess.run(["minimap2", "-cx", "asm20", "--secondary=no", t, q], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"minimap2 failed: {r.stderr[:300]}")
    match = cols = 0
    tiv, qiv = [], []
    for line in r.stdout.splitlines():
        f = line.split("\t")
        match += int(f[9]); cols += int(f[10])
        qiv.append((int(f[2]), int(f[3]))); tiv.append((int(f[7]), int(f[8])))

    def cov(iv):
        iv.sort(); tot, end = 0, -1
        for s, e in iv:
            s = max(s, end)
            if e > s:
                tot += e - s; end = e
        return tot
    return (match / cols if cols else 0.0, cov(tiv) / len(target) if target else 0.0, cov(qiv) / len(query) if query else 0.0)


def insert_bases(vtype: str, ref: str, alt: str) -> str:
    alt = alt.split(",")[0].upper()
    if alt.startswith("<") or not set(alt) <= set("ACGTN"):
        return ""
    return alt[len(ref):] if vtype == "INS" else alt[1:] if vtype == "REP" else ""


# ------------------------------------------------------------------------------------------- scoring
def truth_dir(row: dict, rd: dict, a: argparse.Namespace, cd: str) -> str:
    """The folder holding truth.tsv / zones.tsv / truth_events.fa: the case directory, or <--truth-root>/<host>__<rel>."""
    root = getattr(a, "truth_root", None)
    if not root:
        return cd
    return os.path.join(root, f"{row.get('host') or rd.get('host', '')}__{row.get('rel') or rd.get('rel', '')}")


def score_case(row: dict, a: argparse.Namespace) -> dict:
    cd = row["case_dir"]
    rd = read_kv(os.path.join(cd, "README.tsv"))
    case = os.path.basename(cd.rstrip("/"))
    case_id = f"{os.path.basename(os.path.dirname(cd.rstrip('/')))}/{case}"
    af_case = float(rd.get("af", row.get("af", "nan")))
    meta = dict(case=case_id, species=rd.get("code", row.get("species", "")), bin=rd.get("bin", row.get("bin", "")), a=af_case,
                depth=float(rd.get("depth", row.get("depth", "nan"))), bg=int(float(rd.get("bg", row.get("bg", 0)))))
    td = truth_dir(row, rd, a, cd)
    truth = ev.read_truth(os.path.join(td, "truth.tsv"))
    truth["af"] = af_case
    truth["core"] = [str(x).lower() in ("true", "1") for x in (truth["core"] if "core" in truth.columns else [True] * len(truth))]
    zones = pd.read_csv(os.path.join(td, "zones.tsv"), sep="\t") if os.path.exists(os.path.join(td, "zones.tsv")) else pd.DataFrame(columns=["contig", "start", "end", "kind"])
    events = read_fasta(os.path.join(td, "truth_events.fa"))
    roles = read_roles(os.path.join(cd, "sources.tsv"))
    fv = final_vcf(cd)
    paths = {"Finddel_strict": fv, "Finddel_anyfilter": fv, **ARM_PATH}
    ref = None
    try:
        import pysam
        ref = pysam.FastaFile(os.path.join(cd, "ref.fa")) if os.path.exists(os.path.join(cd, "ref.fa")) else None
    except Exception:                                                      # noqa: BLE001
        ref = None
    out = dict(events=[], records=[], inserts=[], missing=[])
    tmpdir = tempfile.mkdtemp(prefix="pairs_")
    for arm in ARMS:
        vp = os.path.join(cd, paths[arm])
        if not os.path.exists(vp):
            out["missing"].append(arm); continue
        caller = "Finddel" if arm.startswith("Finddel") else arm
        ev.KEEP_EXTRA.clear()
        if arm == "Finddel_anyfilter":
            ev.KEEP_EXTRA.update(vcf_flags(vp))
        calls = ev.read_vcf(vp, caller, 50)
        ev.KEEP_EXTRA.clear()
        if ref is not None and len(calls):               # left-align per contig as evaluate.main does (one ref string per call)
            parts = []
            for c, g in calls.groupby("contig", sort=False):
                try:
                    parts.append(ev._normalize(g.copy(), ref.fetch(c).upper(), ("pos", "end")))
                except KeyError:
                    parts.append(g)
            calls = pd.concat(parts).loc[calls.index]
        rows, st = ev.match_case(truth, calls, caller, a.tp_tol)
        info = parse_vcf_info(vp)
        tp_of = {}
        for k, r in enumerate(rows):
            t = truth.iloc[k]
            if r["status"] == "TP":
                tp_of.setdefault(r["call_id"], t)
            if bool(t["core"]):
                out["events"].append(dict(meta, arm=arm, event_id=t.get("event_id", ""), contig=r["contig"], type=r["type"], start=r["start"],
                                          end=r["end"], size=r["size"], size_bin=kb_bin(r["size"]), core=True, status=r["status"], call_id=r["call_id"]))
        calls = calls.reset_index(drop=True)
        for i, c in calls.iterrows():
            inf = info.get(c["id"], {})
            names = inf.get("reads", [])
            rc = read_class(names, roles)
            vt = c["type"]
            t = tp_of.get(c["id"]) if st[i] == "TP" else None
            complete = vt in COMPLETE and bool(c["has_size"]) and "LOWER_BOUND" not in str(c["filter"])
            if vt not in COMPLETE:
                cls = "other_type"
            elif not complete:
                cls = "incomplete"
            elif st[i] == "TP":
                cls = "TP"
            elif int(c["size"]) < 500:
                cls = "below_bar"      # the truth holds InDels >= 500 bp: a smaller record can be neither TP nor FALSE
            elif in_zone(zones, c["contig"], [int(c["pos"])] + ([int(c["end"])] if vt != "INS" else []), a.zone_pad):
                cls = "zone"
            elif rc == "bg_only":
                cls = "bg"
            else:
                cls = "FALSE"
            wd = bool(cls == "TP" and rc == "host_only")
            out["records"].append(dict(meta, arm=arm, id=c["id"], contig=c["contig"], pos=int(c["pos"]), end=int(c["end"]), type=vt, size=int(c["size"]),
                                       filter=c["filter"], af=inf.get("af"), eval_status=st[i], **{"class": cls},
                                       truth_event=(t.get("event_id", "") if t is not None else ""),
                                       truth_core=(bool(t["core"]) if t is not None else ""), read_class=rc, n_reads_named=len(names), wrong_detail=wd))
            if cls == "TP" and vt in ("INS", "REP") and t is not None:
                seq = events.get(str(t.get("event_id", "")), "")
                q = insert_bases(vt, inf.get("ref", ""), inf.get("alt", ""))
                if seq and q:
                    idn, ct, cq = align_insert(q, seq, tmpdir)
                    out["inserts"].append(dict(case=meta["case"], arm=arm, call_id=c["id"], event_id=t.get("event_id", ""), type=vt, truth_len=len(seq),
                                               alt_len=len(q), identity=round(idn, 4), covered_truth=round(ct, 4), covered_query=round(cq, 4)))
    out["runtime"] = []
    st_path = os.path.join(cd, "stage_times.tsv")
    if os.path.exists(st_path):
        for line in open(st_path):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4:
                out["runtime"].append(dict(meta, stage=f[0], exit_code=f[1], wall_s=float(f[2]), max_rss_kb=float(f[3])))
    return out


def is_self_case(row: dict, rd: dict) -> bool:
    """A self case: host == rel (manifest columns, else README host / rel); no truth, purity-gate run."""
    h, r = row.get("host") or rd.get("host", ""), row.get("rel") or rd.get("rel", "")
    return bool(h) and h == r


def score_self(row: dict, a: argparse.Namespace) -> list:
    """One self_runs row per arm: every complete record (INS / DEL / REP with a size, no LOWER_BOUND) is a false call."""
    cd = row["case_dir"]
    rd = read_kv(os.path.join(cd, "README.tsv"))
    case = os.path.basename(cd.rstrip("/"))
    fv = final_vcf(cd)
    paths = {"Finddel_strict": fv, "Finddel_anyfilter": fv, **ARM_PATH}
    rows = []
    for arm in ARMS:
        vp = os.path.join(cd, paths[arm])
        if not os.path.exists(vp):
            continue
        ev.KEEP_EXTRA.clear()
        if arm == "Finddel_anyfilter":
            ev.KEEP_EXTRA.update(vcf_flags(vp))
        calls = ev.read_vcf(vp, "Finddel" if arm.startswith("Finddel") else arm, 50)
        ev.KEEP_EXTRA.clear()
        comp, other, inc = [], 0, 0
        for _, c in calls.iterrows():
            if c["type"] not in COMPLETE:
                other += 1
            elif not bool(c["has_size"]) or "LOWER_BOUND" in str(c["filter"]):
                inc += 1
            else:
                comp.append(f"{c['contig']}:{int(c['pos'])}:{c['type']}:{int(c['size'])}")
        sizes = [int(x.rsplit(":", 1)[1]) for x in comp]
        rows.append(dict(case=f"{os.path.basename(os.path.dirname(cd.rstrip('/')))}/{case}", arm=arm, isolate=rd.get("host", row.get("host", "")),
                         species=rd.get("code", row.get("species", "")), chrom_depth=rd.get("host_chrom_depth", ""),
                         n_complete=len(comp), n_complete_ge10k=sum(x >= 10000 for x in sizes), n_other_type=other, n_incomplete=inc,
                         complete_records=";".join(comp) if arm in ("Finddel_strict", "Finddel_anyfilter") else ""))
    return rows


SELF_COLS = ["case", "arm", "isolate", "species", "chrom_depth", "n_complete", "n_complete_ge10k", "n_other_type", "n_incomplete", "complete_records"]


def self_md(selfs: pd.DataFrame) -> str:
    if not len(selfs):
        return ""
    L = ["\n### Self runs (host reads vs the host's own assembly; every complete record is a false call)\n",
         "| species | arm | isolates | isolates with 0 complete | total complete records | of which >= 10 kb |\n|---|---|---|---|---|---|"]
    for (sp_, arm), g in selfs.groupby(["species", "arm"]):
        L.append(f"| {sp_} | {arm} | {g.isolate.nunique()} | {int((g.n_complete == 0).sum())} | {int(g.n_complete.sum())} | {int(g.n_complete_ge10k.sum())} |")
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------------------------------------- tables
def strata(df: pd.DataFrame, extra_size: str):
    """Yield (kind, label, sub-frame): overall plus one per stratifier and a x size."""
    yield "overall", "all", df
    if "size" in df.columns and len(df):
        big = pd.Series(["ge10kb" if s >= 10000 else "lt10kb" for s in df["size"]], index=df.index)
        for kind, cols in (("a_x_big", ["a"]), ("a_depth_x_big", ["a", "depth"]),
                           ("a_depth_ani_species_x_big", ["a", "depth", "bin", "species"])):
            if all(c in df.columns for c in cols):
                for key, g in df.groupby(cols + [big.rename("big")]):
                    yield kind, "|".join(f"{c}={k}" for c, k in zip(cols + ["big"], key)), g
    for kind, col in (("size", "size_bin"), ("a", "a"), ("depth", "depth"), ("bg", "bg"), ("ani_bin", "bin"), ("species", "species")):
        if col in df.columns:
            for v, g in df.groupby(col):
                yield kind, str(v), g
    if "a" in df.columns and "size_bin" in df.columns:
        for (av, sv), g in df.groupby(["a", "size_bin"]):
            yield "a_x_size", f"a={av}|{sv}", g


def recall_table(events: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for arm, g0 in events.groupby("arm"):
        for kind, lab, g in strata(g0, "size_bin"):
            n = len(g); tp = int((g.status == "TP").sum()); seen = int(g.status.isin(["TP", "partial", "imprecise"]).sum())
            rows.append(dict(arm=arm, stratum_kind=kind, stratum=lab, n_core=n, TP=tp, seen=seen, FN=int((g.status == "FN").sum()),
                             recall=round(tp / n, 4) if n else None, recall_seen=round(seen / n, 4) if n else None))
    return pd.DataFrame(rows, columns=RECALL_COLS)


def precision_table(rec: pd.DataFrame) -> pd.DataFrame:
    rows = []
    if len(rec):
        # the truth holds InDels >= 500 bp only (the long-InDel bar), so a record below it can never be TP and is not a
        # FALSE either: it is below the bar and leaves the precision table (counted in records.tsv; 2026-11-05 pilot:
        # 18 of 35 complete records were 56-279 bp, every one of them real small variation outside the truth)
        rec = rec[rec["class"] != "below_bar"].assign(size_bin=[kb_bin(s) for s in rec.loc[rec["class"] != "below_bar", "size"]])
    for arm, g0 in rec.groupby("arm") if len(rec) else []:
        for kind, lab, g in strata(g0, "size_bin"):
            cl = g["class"]; tp, zn, fa = int((cl == "TP").sum()), int((cl == "zone").sum()), int((cl == "FALSE").sum())
            nbg = int((cl == "bg").sum())
            f = g[cl == "FALSE"]
            rows.append(dict(arm=arm, stratum_kind=kind, stratum=lab, n_complete=tp + zn + fa, TP=tp, zone=zn, FALSE=fa,
                             precision=round(tp / (tp + fa), 4) if tp + fa else None,
                             precision_zone_as_false=round(tp / (tp + zn + fa), 4) if tp + zn + fa else None,
                             n_dup=int((f.eval_status == "duplicate").sum()), n_imprecise=int((f.eval_status == "imprecise").sum()),
                             n_mistyped=int((f.eval_status == "mistyped").sum()), n_fp=int((f.eval_status == "FP").sum()),
                             n_other_type=int((cl == "other_type").sum()), n_incomplete=int((cl == "incomplete").sum()),
                             n_wrong_detail=int(g.wrong_detail.sum()), n_bg=nbg))
    return pd.DataFrame(rows, columns=PREC_COLS)


def af_table(rec: pd.DataFrame) -> pd.DataFrame:
    rows = []
    if len(rec):
        t = rec[(rec["class"] == "TP") & rec["af"].notna()].copy()
        t["af"] = t["af"].astype(float)
        t["err"] = t["af"] - t["a"]
        t["size_bin"] = [kb_bin(s) for s in t["size"]]
        for arm, g0 in t.groupby("arm"):
            for (av, sv), g in list(g0.groupby(["a", "size_bin"])):
                rows.append(dict(arm=arm, a=av, size_bin=sv, n=len(g), median_abs_err=round(g.err.abs().median(), 4), median_bias=round(g.err.median(), 4), median_af=round(g.af.median(), 4)))
            for av, g in g0.groupby("a"):
                rows.append(dict(arm=arm, a=av, size_bin="all", n=len(g), median_abs_err=round(g.err.abs().median(), 4), median_bias=round(g.err.median(), 4), median_af=round(g.af.median(), 4)))
    return pd.DataFrame(rows, columns=AF_COLS)


def headline(events: pd.DataFrame) -> str:
    """Markdown tables: recall >= 500 bp and >= 10 kb at a 0.1 / 0.3, D 30."""
    out = []
    ev30 = events[(events.depth == 30) & events.a.isin([0.1, 0.3])] if len(events) else events
    for title, mask in (("Core recall (TP) >= 500 bp (all core events)", lambda g: g), (f"Core recall (TP) >= 10 kb", lambda g: g[g["size"] >= 10000])):
        out.append(f"### {title}, D 30, by a\n")
        out.append("| arm | a=0.1 | a=0.3 |\n|---|---|---|")
        for arm in ARMS:
            cells = []
            for av in (0.1, 0.3):
                g = mask(ev30[(ev30.arm == arm) & (ev30.a == av)]) if len(ev30) else ev30
                cells.append(f"{(g.status == 'TP').sum()}/{len(g)} = {(g.status == 'TP').mean():.3f}" if len(g) else "n/a")
            out.append(f"| {arm} | {cells[0]} | {cells[1]} |")
        out.append("")
    return "\n".join(out)


def summary_md(cases: pd.DataFrame, events, rec, prec, af, ins, rt, selfs=None) -> str:
    selfs = selfs if selfs is not None else pd.DataFrame(columns=SELF_COLS)
    n_ok = int((cases["scored"] == 1).sum()) if len(cases) else 0
    L = [f"# Isolate-pair benchmark summary\n", f"{n_ok} scorable cases of {len(cases)} manifest rows.\n"]
    if n_ok == 0:
        L.append("0 scorable cases (no case is DONE with a real truth): all tables are empty.\n")
        return "\n".join(L) + self_md(selfs)
    L.append(headline(events))
    p = prec[(prec.stratum_kind == "a") if len(prec) else []]
    L.append("### Precision of complete records (INS / DEL / REP), by a\n")
    L.append("| arm | a | n | TP | zone | FALSE | precision | precision (zone as false) |\n|---|---|---|---|---|---|---|---|")
    for _, r in p.iterrows():
        L.append(f"| {r.arm} | {r.stratum} | {r.n_complete} | {r.TP} | {r.zone} | {r.FALSE} | {r.precision} | {r.precision_zone_as_false} |")
    L.append("\n### AF error of TP records, by a (all sizes)\n")
    L.append("| arm | a | n | median abs err | median bias |\n|---|---|---|---|---|")
    for _, r in af[af.size_bin == "all"].iterrows():
        L.append(f"| {r.arm} | {r.a} | {r.n} | {r.median_abs_err} | {r.median_bias} |")
    if len(ins):
        L.append(f"\n### Insert accuracy\n\n{len(ins)} TP INS / REP: median identity {ins.identity.median():.4f}, median covered (truth) {ins.covered_truth.median():.4f}.")
    return "\n".join(L) + "\n" + self_md(selfs)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outroot"); ap.add_argument("--out", default=None)
    ap.add_argument("--tp-tol", type=int, default=ev.TP_TOL); ap.add_argument("--zone-pad", type=int, default=1000)
    ap.add_argument("--pairs", default=None)
    ap.add_argument("--truth-root", default=None, help="read truth / zones / truth_events.fa from DIR/<host>__<rel>/")
    ap.add_argument("--jobs", type=int, default=1, help="cases scored at once (processes); the tables do not depend on it")
    a = ap.parse_args()
    out = a.out or os.path.join(a.outroot, "eval")
    os.makedirs(out, exist_ok=True)
    mpath = os.path.join(a.outroot, "manifest.tsv")
    man = pd.read_csv(mpath, sep="\t", dtype=str, keep_default_na=False) if os.path.exists(mpath) else pd.DataFrame(columns=["case_dir"])
    keep = None
    if a.pairs:
        pp = pd.read_csv(a.pairs, sep="\t", dtype=str, keep_default_na=False)
        keep = set(zip(pp["host"], pp["rel"]))
    cases, ev_rows, rec_rows, ins_rows, rt_rows, self_rows, todo = [], [], [], [], [], [], []
    for _, row in man.iterrows():
        cd = row["case_dir"]
        if keep is not None and (row.get("host", ""), row.get("rel", "")) not in keep:
            cases.append(dict(case_dir=cd, scored=0, reason="not_in_pairs", arms_missing="")); continue
        stp = os.path.join(cd, "STATUS")
        status = open(stp).read().strip() if os.path.exists(stp) else "none"
        why = ("" if status.startswith("DONE") else f"status {status[:40]}")
        if is_self_case(row.to_dict(), read_kv(os.path.join(cd, "README.tsv"))):
            if why:
                cases.append(dict(case_dir=cd, scored=0, reason=why, arms_missing="")); continue
            self_rows += score_self(row.to_dict(), a)
            cases.append(dict(case_dir=cd, scored=0, reason="self_run", arms_missing="")); continue
        if os.path.exists(os.path.join(cd, "TRUTH_PLACEHOLDER")):
            why = "TRUTH_PLACEHOLDER"
        elif a.truth_root and not why and not os.path.exists(os.path.join(truth_dir(row.to_dict(), read_kv(os.path.join(cd, "README.tsv")), a, cd), "truth.tsv")):
            why = "no_truth_in_root"
        elif not a.truth_root and not why and not os.path.exists(os.path.join(cd, "truth.tsv")):
            why = "no truth.tsv"
        if why:
            cases.append(dict(case_dir=cd, scored=0, reason=why, arms_missing="")); continue
        todo.append((len(cases), row.to_dict()))
        cases.append(dict(case_dir=cd, scored=1, reason="", arms_missing=""))
    # the cases are independent: scored `--jobs` at once, gathered in the manifest's order (the tables are the same)
    if a.jobs > 1 and len(todo) > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(a.jobs) as ex:
            results = list(ex.map(score_case, [r for _, r in todo], [a] * len(todo)))
    else:
        results = [score_case(r, a) for _, r in todo]
    for (k, _), res in zip(todo, results):
        ev_rows += res["events"]; rec_rows += res["records"]; ins_rows += res["inserts"]; rt_rows += res["runtime"]
        cases[k]["arms_missing"] = ",".join(res["missing"])
    cases = pd.DataFrame(cases, columns=["case_dir", "scored", "reason", "arms_missing"])
    events = pd.DataFrame(ev_rows, columns=EVENT_COLS); rec = pd.DataFrame(rec_rows, columns=REC_COLS)
    selfs = pd.DataFrame(self_rows, columns=SELF_COLS)
    ins = pd.DataFrame(ins_rows, columns=INS_COLS); rt = pd.DataFrame(rt_rows, columns=RT_COLS)
    recall, prec, af = recall_table(events), precision_table(rec), af_table(rec)
    false = rec[rec["class"] == "FALSE"].copy()
    w = lambda df, n: df.to_csv(os.path.join(out, n), sep="\t", index=False)      # noqa: E731
    w(recall, "recall.tsv"); w(prec, "precision.tsv"); w(af, "af_calibration.tsv"); w(ins, "insert_accuracy.tsv")
    w(false, "false_records.tsv"); w(rt, "runtime.tsv"); w(rec, "records.tsv"); w(events, "events.tsv"); w(cases, "cases.tsv"); w(selfs, "self_runs.tsv")
    with open(os.path.join(out, "summary.md"), "w") as fh:
        fh.write(summary_md(cases, events, rec, prec, af, ins, rt, selfs))
    n_ok = int(cases["scored"].sum()) if len(cases) else 0
    print(f"{n_ok} scorable cases of {len(cases)}; tables in {out}")


if __name__ == "__main__":
    main()
