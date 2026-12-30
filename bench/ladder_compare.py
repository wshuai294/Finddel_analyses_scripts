#!/usr/bin/env python3
"""Compare two regression-ladder arms (bench/run_ladder.sh tags A and B), set by set and record by record.

Usage: python bench/ladder_compare.py <tagA> <tagB> [--sets "s1 s2 ..."] [--root LADDER_ROOT] [--out DIR]
       [--strip KEY ...]

Writes into <root>/compare_<A>_vs_<B>/ (or --out):
  scores.tsv               per set and metric: A, B, delta. Metrics: the evaluator's Finddel rows (bench/evaluate.py
                           <run>_metrics.tsv: overall and per type), record / PASS / LOWER_BOUND / CIRCULAR counts of
                           the final VCFs, case status counts (cases.DONE / FAILED / INCOMPLETE), the set's own scorer
                           (fp: eval_fp false positives; sacchari3: curated sequences verbatim; repeat_arena: arm-A
                           verdicts; strain: the summed counts and record classes of strain_summary.tsv; real_panel: gold
                           records kept) and `scoring`: ok, or MISSING <file> when the set has a DONE case but not the
                           scorer output that proves it was scored (SCORER_OUTPUT; the strain scorer crashed in 5 of 6
                           arms and its blank delta was never noticed, 2026-10-14). delta = B - A for two numbers, 0 /
                           changed for two equal / different texts, MISSING_A / MISSING_B when one arm has no value:
                           a missing score is reported, never a blank
  record_diff_counts.tsv   per case: status, records A / B, identical, changed, only_A, only_B, substantive, info_only.
                           The cases are the arm's EXPECTED cases (cases.tsv) plus every case dir with a STATUS: a case
                           that never ran (absent) or has no terminal STATUS (RUNNING: killed) is a row with that status
                           and counts as INCOMPLETE, so it can no longer vanish from the comparison (array 4257's two
                           unfinished elements did, 2026-10-14)
  record_diff.tsv          one row per record that differs (class substantive / info_only / only_A / only_B; changed:
                           the fields that differ; info_only = every differing field is in INFO_ONLY)
  graph.tsv                per case: refined rows, graph_note solver=heuristic rows, graph_unsupported rows (A, B)
  graph_unsupported_was_pass.tsv  B rows with refine_status graph_unsupported where A printed a PASS record within
                           10 bp (of the row's start - 1, start or end, same contig) that B does not print identically
  walltimes.tsv            per case and stage (stage_times.tsv): wall s and max RSS KB of A and B, ratio
  walltimes_by_set.tsv     summed per set and stage
  summary_diffs/<set>.diff unified diff of the set's scorer text outputs (summary_*.txt, sacchari3_summary.txt ...)

Record diff: both VCFs are read without their header; the ID column is dropped (IDs renumber when a record is added
or removed), INFO keys that are information only are stripped (TANDEM_REPEAT, TANDEM, TR_CLASS, HAP, HAP_MEMBERS,
STRANDS, JUNCTION_N995, JUNCTION_ID, STRAIN_MISMATCH, CIRC_WRAPPED, CIRC_ASM, every GRAPH_* and HC_* key, plus
--strip), and record IDs quoted inside INFO values (finddel_<TYPE>_<n>[_a<k>]) are replaced by a placeholder. Records
are bucketed by (CHROM, POS, SVTYPE, END); inside a bucket identical normalized records cancel as multisets, so two
alleles at one position never collide; leftovers are paired as `changed` (same ALT first, then the closest ALT
length), the rest are only_A / only_B.
"""
from __future__ import annotations

import argparse
import collections
import csv
import difflib
import hashlib
import os
import re
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402


csv.field_size_limit(sys.maxsize)
STRIP = {"TANDEM_REPEAT", "TANDEM", "TR_CLASS", "HAP", "HAP_MEMBERS", "STRANDS", "JUNCTION_N995", "JUNCTION_ID",
         "STRAIN_MISMATCH", "CIRC_WRAPPED", "CIRC_ASM"}
STRIP_PREFIX = ("GRAPH_", "HC_")
# a `changed` pair whose differing fields are ALL in this set is `info_only` (status text, read lists, evidence
# counters): read in bulk, never one by one; everything else (POS / REF / ALT / FILTER / SVLEN / SUPPORT / AF / END /
# SVTYPE / HOMLEN / CLOSURE ...) is `substantive` and is read record by record (0c, 2026-10-09: P1b's 3,207
# "differences" were 3,207 STATUS texts)
INFO_ONLY = {"STATUS", "READS", "REFINE_READ", "REFINE_STATUS", "OVERLAP", "CROSSED", "DANGLE", "STRANDS", "DEPTH_RATIO",
             "EXPECTED_DEPTH_RATIO", "ORIG_POS", "ORIG_END", "SPANNING", "SPANNING_END", "ID_MEDIAN", "ID_MIN", "ID_MAX",
             "BASELINE_ID", "PARTIAL_R", "PARTIAL_L", "PARTIAL_R_READ", "PARTIAL_L_READ", "ALLELES", "SITE_ALLELES",
             "JUNCTION_N995", "JUNCTION_ID", "STRAIN_MISMATCH", "HAP", "HAP_MEMBERS", "CIRC_STATUS", "CIRC_READS",
             "CIRC_OTHER", "CIRC_LINEAR", "CIRC_EXAMPLES", "CIRC_WRAPPED", "CIRC_ASM", "SOURCE_REF_READS", "TRA_PHASED",
             "CLOSURE_READS"}   # M147's count: the FILTER it drives is its own field
INFO_ONLY_PREFIX = ("GRAPH_", "HC_", "CIRC_", "PARTIAL_")


def diff_class(fields: str) -> str:
    """`info_only` when every differing field is information, else `substantive`."""
    for f in fields.split(","):
        if not f:
            continue
        if f in INFO_ONLY or f.startswith(INFO_ONLY_PREFIX):
            continue
        return "substantive"
    return "info_only"
ID_RE = naming.ID_RE   # a record id inside INFO, written before or after the rename (the id column itself is not compared)
# the ONE file per set that proves the set's scorer ran to its end (bench/run_ladder.sh score_set writes it last; its
# score_status reads this table through scorer_output()); a set with a DONE case and no such file was not scored
SCORER_OUTPUT = {"stress_cpr": "stress_cpr_metrics.tsv", "stress_near": "stress_cpr_metrics.tsv",
                 "stress_circle": "stress_cpr_metrics.tsv", "stress_prophage": "stress_cpr_metrics.tsv",
                 "stress_hostblock": "stress_cpr_metrics.tsv", "single": "single_metrics.tsv", "mins": "mins_metrics.tsv",
                 "fp": "fp_summary.tsv", "sacchari3": "sacchari3_summary.txt", "grid_v4": "grid_v4_metrics.tsv",
                 "isfam": "is_family_metrics.tsv", "repeat_seed": "repeat_seed_metrics.tsv",
                 "repeat_arena": "arena_by_arch.tsv", "strain": "eval/strict_metrics.tsv",
                 "real_panel": "real_panel_gold_guard.tsv", "ont_quick": "ont_quick_metrics.tsv"}
TERMINAL = ("DONE", "FAILED")


def scorer_output(s):
    """The scorer output file of set s relative to <arm>/<s>/ ("" for an unknown set)."""
    return SCORER_OUTPUT.get(s, "")
ALL_SETS = ["stress_cpr", "stress_near", "stress_circle", "stress_prophage", "stress_hostblock", "single", "mins", "fp",
            "sacchari3", "grid_v4", "isfam", "repeat_seed", "repeat_arena", "strain", "real_panel"]
NAMED_SETS = ["ont_quick"]   # compared only when named in --sets (bench/quick_check.sh --ont): never part of the default
EVAL_RUN = {"stress_cpr": "stress_cpr", "stress_near": "stress_cpr", "stress_circle": "stress_cpr",
            "stress_prophage": "stress_cpr", "stress_hostblock": "stress_cpr", "grid_v4": "grid_v4",
            "isfam": "is_family", "repeat_seed": "repeat_seed", "single": "single", "mins": "mins",
            "strain": "strain", "ont_quick": "ont_quick"}   # strain: run_ladder.sh links <set>/strain_metrics.tsv to summarize_strain's eval/strict run
# strain_summary.tsv (bench/summarize_strain.py, one row per case): these counts and every rc_<class> count (records
# per class: TP, strain_explained, reference_difference, strain_unexplained, ...) are summed over the set's cases
STRAIN_SUM = ("n_truth", "TP", "partial", "FN", "truth_filtered", "n_unliftable", "n_records", "n_giant")
EVAL_COLS = ["n_truth", "TP", "partial", "FN", "FP", "imprecise", "mistyped", "duplicate", "precision_strict", "recall", "f1"]


def read_text(p, default=""):
    try:
        return open(p).read().strip()
    except OSError:
        return default


def expected_cases(root, tag, s):
    """{case: case dir} of the arm's set s: every case cases.tsv lists for the set (whether or not its dir exists) plus
    every case dir holding a STATUS (arms older than cases.tsv). A listed case without a terminal STATUS is a case the
    arm did not finish, not a case outside the comparison."""
    d = os.path.join(root, tag, s)
    out = {}
    cases_tsv = os.path.join(root, tag, "cases.tsv")
    if os.path.exists(cases_tsv):
        for line in open(cases_tsv):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0] == s:
                out[f[1]] = os.path.join(d, f[1])
    if os.path.isdir(d):
        for c in sorted(os.listdir(d)):
            if os.path.isdir(os.path.join(d, c)) and os.path.exists(os.path.join(d, c, "STATUS")):
                out.setdefault(c, os.path.join(d, c))
    return dict(sorted(out.items()))


def case_status(cd):
    """The first word of the case's STATUS: DONE, FAILED, RUNNING (written at start, left behind by a killed case) or
    absent (no STATUS file: the case never started)."""
    st = read_text(os.path.join(cd, "STATUS"), "absent") if cd else "absent"
    return (st.split() or ["absent"])[0]


def status_class(word):
    """DONE / FAILED / INCOMPLETE: a STATUS begins with DONE or FAILED[:<stages>] when the case ended; anything else
    (RUNNING, absent) is a case the arm did not finish."""
    for t in TERMINAL:
        if word.startswith(t):
            return t
    return "INCOMPLETE"


def final_path(cd, which):
    name = read_text(os.path.join(cd, which))
    return os.path.join(cd, name) if name else None


# ------------------------------------------------------------------ VCF records
def info_items(info):
    out = []
    for kv in info.split(";"):
        if not kv or kv == ".":
            continue
        k, eq, v = kv.partition("=")
        if k in STRIP or k.startswith(STRIP_PREFIX):
            continue
        out.append((k, ID_RE.sub("<ID>", v) if eq else None))
    return out


def load_vcf(path):
    """[(bucket key, normalized string, fields dict)]"""
    recs = []
    if not path or not os.path.exists(path):
        return None
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        items = info_items(f[7]) if len(f) > 7 else []
        d = dict(items)
        key = (f[0], f[1], d.get("SVTYPE", "."), d.get("END", f[1]))
        info = ";".join(k if v is None else f"{k}={v}" for k, v in items)
        norm = "\t".join([f[0], f[1], f[3], f[4], f[5], f[6], info] + f[8:])
        recs.append((key, norm, dict(id=f[2], ref=f[3], alt=f[4], qual=f[5], filter=f[6], info=d, extra=f[8:])))
    return recs


def short(r):
    alt = r["alt"]
    a = alt if len(alt) <= 30 else f"{alt[:12]}..len{len(alt)}:md5={hashlib.md5(alt.encode()).hexdigest()[:8]}"
    i = r["info"]
    return f"{r['id']} {a} {r['filter']} SVLEN={i.get('SVLEN', '')} SUPPORT={i.get('SUPPORT', '')} STATUS={i.get('STATUS', '')[:60]}"


def fields_changed(a, b):
    ch = [k.upper() for k in ("ref", "alt", "qual", "filter") if a[k] != b[k]]
    keys = sorted(set(a["info"]) | set(b["info"]))
    ch += [k for k in keys if a["info"].get(k, "<absent>") != b["info"].get(k, "<absent>")]
    if a["extra"] != b["extra"]:
        ch.append("SAMPLE")
    return ",".join(ch)


def diff_records(ra, rb):
    """(identical, changed [(a, b)], only_a [a], only_b [b])"""
    ba, bb = collections.defaultdict(list), collections.defaultdict(list)
    for k, n, d in ra:
        ba[k].append((n, d))
    for k, n, d in rb:
        bb[k].append((n, d))
    ident, changed, only_a, only_b = 0, [], [], []
    for k in sorted(set(ba) | set(bb), key=lambda x: (x[0], int(x[1]) if x[1].isdigit() else 0, x[2], x[3])):
        la, lb = list(ba.get(k, [])), list(bb.get(k, []))
        cnt = collections.Counter(n for n, _ in lb)
        rest_a = []
        for n, d in la:
            if cnt[n] > 0:
                cnt[n] -= 1; ident += 1
            else:
                rest_a.append((n, d))
        cnt_a = collections.Counter(n for n, _ in la)
        rest_b = []
        for n, d in lb:
            if cnt_a[n] > 0:
                cnt_a[n] -= 1
            else:
                rest_b.append((n, d))
        # pair leftovers: same ALT first, then closest ALT length
        while rest_a and rest_b:
            best = min(((i, j) for i in range(len(rest_a)) for j in range(len(rest_b))),
                       key=lambda ij: (rest_a[ij[0]][1]["alt"] != rest_b[ij[1]][1]["alt"],
                                       abs(len(rest_a[ij[0]][1]["alt"]) - len(rest_b[ij[1]][1]["alt"]))))
            a = rest_a.pop(best[0]); b = rest_b.pop(best[1])
            changed.append((k, a[1], b[1]))
        only_a += [(k, d) for _, d in rest_a]
        only_b += [(k, d) for _, d in rest_b]
    return ident, changed, only_a, only_b


# ------------------------------------------------------------------ refined tables
def read_table(path):
    if not path or not os.path.exists(path):
        return None
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def vcf_counts(recs):
    c = collections.Counter()
    for _, _, d in recs or []:
        c["records"] += 1
        c["PASS"] += d["filter"] == "PASS"
        c["LOWER_BOUND"] += "LOWER_BOUND" in d["filter"]
        c["CIRCULAR"] += "CIRCULAR" in d["info"]
    return c


# ------------------------------------------------------------------ per-set scores
def set_scores(root, tag, s):
    sd = os.path.join(root, tag, s)
    out = collections.OrderedDict()
    run = EVAL_RUN.get(s)
    if run:
        p = os.path.join(sd, f"{run}_metrics.tsv")
        if os.path.exists(p):
            for r in csv.DictReader(open(p), delimiter="\t"):
                # a table written before the rename names the caller by the old name: every key in memory is the new one
                if naming.normalize_tool(r["caller"]) != naming.TOOL or r["stratum_kind"] not in ("overall", "type"):
                    continue
                lab = "overall" if r["stratum_kind"] == "overall" else f"type_{r['stratum']}"
                for c in EVAL_COLS:
                    if c in r:
                        out[f"eval.{lab}.{c}"] = r[c]
    if s == "fp":
        p = os.path.join(sd, "fp_summary.tsv")
        if os.path.exists(p):
            agg = collections.Counter()
            for r in csv.DictReader(open(p), delimiter="\t"):
                caller = naming.normalize_tool(r["caller"])
                agg[f"fp.{caller}.false_positives"] += int(r["false_positives"])
                agg[f"fp.{caller}.calls"] += int(r["calls"])
                agg[f"fp.{caller}.matching_truth"] += int(r["matching_truth"])
            out.update(sorted(agg.items()))
    if s == "sacchari3":
        for line in read_text(os.path.join(sd, "sacchari3_summary.txt")).splitlines():
            m = re.match(r"Sacchari-3 identity ([\d.]+): (\d+)/(\d+) curated .*?, (\d+)/(\d+) sites; VCF (\d+) records", line)
            if m:
                out[f"sacchari3.id{m.group(1)}.verbatim"] = f"{m.group(2)}/{m.group(3)}"
                out[f"sacchari3.id{m.group(1)}.sites"] = f"{m.group(4)}/{m.group(5)}"
                out[f"sacchari3.id{m.group(1)}.records"] = m.group(6)
    if s == "repeat_arena":
        p = os.path.join(sd, "arena_by_arch.tsv")
        if os.path.exists(p):
            agg = collections.Counter()
            for r in csv.DictReader(open(p), delimiter="\t"):
                if r["arm"] != "A":
                    continue
                for v in ("CLOSED_CORRECT", "CLOSED_COLLAPSED", "CLOSED_EXPANDED", "CLOSED_WRONG", "ALLELE_MISSED",
                          "LOWER_BOUND", "NOTHING"):
                    agg[f"arena.A.{v}"] += int(r.get(v) or 0)
            out.update(sorted(agg.items()))
    if s == "strain":
        p = os.path.join(sd, "strain_summary.tsv")
        if os.path.exists(p):
            agg = collections.Counter()
            for r in csv.DictReader(open(p), delimiter="\t"):
                for k, v in r.items():
                    if (k in STRAIN_SUM or k.startswith("rc_")) and num(v) is not None:
                        agg[f"strain.{k}"] += int(num(v))
            out.update(sorted(agg.items()))
    if s == "real_panel":
        p = os.path.join(sd, "real_panel_gold_guard.tsv")
        if os.path.exists(p):
            rows = list(csv.DictReader(open(p), delimiter="\t"))
            out["gold_guard.kept"] = f"{sum(int(r['found']) for r in rows)}/{len(rows)}"
    # final VCF counts and case status, every set
    agg = collections.Counter()
    for c, cd in expected_cases(root, tag, s).items():
        agg[f"cases.{status_class(case_status(cd))}"] += 1
        for k, v in vcf_counts(load_vcf(final_path(cd, "FINAL_VCF"))).items():
            agg[f"vcf.{k}"] += v
    out.update(sorted(agg.items()))
    # was the set scored? a DONE case without the scorer's output file is a scorer that died or never ran
    want = scorer_output(s)
    if want and agg.get("cases.DONE", 0) > 0:
        out["scoring"] = "ok" if os.path.exists(os.path.join(sd, want)) else f"MISSING {want}"
    return out


def score_delta(va, vb):
    """The delta column of scores.tsv: B - A for two numbers; MISSING_A / MISSING_B when an arm has no value or reports
    its scoring MISSING; 0 / changed for two texts."""
    miss = []
    if va == "" or str(va).startswith("MISSING"):
        miss.append("MISSING_A")
    if vb == "" or str(vb).startswith("MISSING"):
        miss.append("MISSING_B")
    if miss:
        return ",".join(miss)
    na, nb = num(va), num(vb)
    if na is not None and nb is not None:
        return f"{nb - na:+g}" if nb != na else "0"
    return "0" if va == vb else "changed"


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tag_a"); ap.add_argument("tag_b")
    ap.add_argument("--sets", default=" ".join(ALL_SETS))
    ap.add_argument("--root", default=os.environ.get("LADDER_ROOT", "/groups/banfield/projects/multienv/findel/ladder"))
    ap.add_argument("--out")
    ap.add_argument("--strip", action="append", default=[], help="another information-only INFO key to strip")
    a = ap.parse_args()
    STRIP.update(a.strip)
    A, B = a.tag_a, a.tag_b
    for t in (A, B):
        if not os.path.isdir(os.path.join(a.root, t)):
            sys.exit(f"no ladder run {os.path.join(a.root, t)}")
    out = a.out or os.path.join(a.root, f"compare_{A}_vs_{B}")
    os.makedirs(os.path.join(out, "summary_diffs"), exist_ok=True)
    sets = a.sets.split()

    sc = open(os.path.join(out, "scores.tsv"), "w")
    sc.write("set\tmetric\tA\tB\tdelta\n")
    dc = open(os.path.join(out, "record_diff_counts.tsv"), "w")
    dc.write("set\tcase\tstatus_A\tstatus_B\trecords_A\trecords_B\tidentical\tchanged\tonly_A\tonly_B\tsubstantive\tinfo_only\n")
    dr = open(os.path.join(out, "record_diff.tsv"), "w")
    dr.write("set\tcase\tclass\tchrom\tpos\tsvtype\tend\tfields_changed\trecord_A\trecord_B\n")
    gr = open(os.path.join(out, "graph.tsv"), "w")
    gr.write("set\tcase\trows_A\theuristic_A\tunsupported_A\trows_B\theuristic_B\tunsupported_B\n")
    gu = open(os.path.join(out, "graph_unsupported_was_pass.tsv"), "w")
    gu.write("set\tcase\tB_contig\tB_start\tB_end\tB_type\tB_support\tB_graph_note\tA_record\n")
    wt = open(os.path.join(out, "walltimes.tsv"), "w")
    wt.write("set\tcase\tstage\twall_A\twall_B\tratio\trss_kb_A\trss_kb_B\n")
    wset = collections.defaultdict(lambda: [0.0, 0.0])
    tot = collections.Counter()
    print(f"ladder compare {A} vs {B} -> {out}")
    for s in sets:
        ca, cb = expected_cases(a.root, A, s), expected_cases(a.root, B, s)
        if not ca and not cb:
            continue
        # scores
        sa, sb = set_scores(a.root, A, s), set_scores(a.root, B, s)
        for m in list(sa) + [m for m in sb if m not in sa]:
            va, vb = sa.get(m, ""), sb.get(m, "")
            d = score_delta(va, vb)
            if "MISSING" in d:
                tot["missing_scores"] += 1
            sc.write(f"{s}\t{m}\t{va}\t{vb}\t{d}\n")
        # summary text diffs
        da, db = os.path.join(a.root, A, s), os.path.join(a.root, B, s)
        txt = sorted({f for d in (da, db) if os.path.isdir(d) for f in os.listdir(d)
                      if f.endswith(".txt") and (f.startswith("summary") or f.startswith("sacchari3") or f == "real_panel_summary.txt")})
        with open(os.path.join(out, "summary_diffs", f"{s}.diff"), "w") as fh:
            for f in txt:
                la = read_text(os.path.join(da, f)).splitlines(); lb = read_text(os.path.join(db, f)).splitlines()
                fh.writelines(l + "\n" for l in difflib.unified_diff(la, lb, f"{A}/{s}/{f}", f"{B}/{s}/{f}", lineterm=""))
        set_tot = collections.Counter()
        for c in sorted(set(ca) | set(cb)):
            pa, pb = ca.get(c), cb.get(c)
            st_a, st_b = case_status(pa), case_status(pb)
            set_tot["incomplete_A"] += status_class(st_a) == "INCOMPLETE"
            set_tot["incomplete_B"] += status_class(st_b) == "INCOMPLETE"
            ra = load_vcf(final_path(pa, "FINAL_VCF")) if pa else None
            rb = load_vcf(final_path(pb, "FINAL_VCF")) if pb else None
            if ra is not None and rb is not None:
                ident, changed, only_a, only_b = diff_records(ra, rb)
                n_sub = 0
                for k, x, y in changed:
                    fc = fields_changed(x, y)
                    cls = diff_class(fc)
                    n_sub += cls == "substantive"
                    dr.write(f"{s}\t{c}\t{cls}\t{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t{fc}\t{short(x)}\t{short(y)}\n")
                for k, x in only_a:
                    dr.write(f"{s}\t{c}\tonly_A\t{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t\t{short(x)}\t\n")
                for k, y in only_b:
                    dr.write(f"{s}\t{c}\tonly_B\t{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t\t\t{short(y)}\n")
                n = (len(ra), len(rb), ident, len(changed), len(only_a), len(only_b), n_sub, len(changed) - n_sub)
            else:
                n = (len(ra) if ra is not None else "", len(rb) if rb is not None else "", "", "", "", "", "", "")
            dc.write(f"{s}\t{c}\t{st_a}\t{st_b}\t" + "\t".join(map(str, n)) + "\n")
            if n[2] != "":
                for key, v in zip(("identical", "changed", "only_A", "only_B", "substantive", "info_only"), n[2:]):
                    set_tot[key] += v
            # graph columns of the refined tables
            ta = read_table(final_path(pa, "FINAL_TABLE")) if pa else None
            tb = read_table(final_path(pb, "FINAL_TABLE")) if pb else None

            def gstat(t):
                if t is None:
                    return ("", "", "")
                return (len(t), sum("solver=heuristic" in (r.get("graph_note") or "") for r in t),
                        sum((r.get("refine_status") or "") == "graph_unsupported" for r in t))
            gr.write(f"{s}\t{c}\t" + "\t".join(map(str, gstat(ta) + gstat(tb))) + "\n")
            if tb is not None and ra is not None:
                # an A PASS record still printed identically by B is another row's record, not this row's
                in_b = collections.Counter(n for _, n, _ in rb) if rb is not None else collections.Counter()
                passed = collections.defaultdict(list)
                for k, n, d in ra:
                    if d["filter"] == "PASS" and in_b[n] == 0:
                        passed[k[0]].append((int(k[1]), d))
                for r in tb:
                    if (r.get("refine_status") or "") != "graph_unsupported":
                        continue
                    try:
                        st, en = int(float(r["start"])), int(float(r["end"]))
                    except (KeyError, ValueError):
                        continue
                    hit = [d for p, d in passed.get(r.get("contig", ""), []) if min(abs(p - (st - 1)), abs(p - st), abs(p - en)) <= 10]
                    if hit:
                        gu.write(f"{s}\t{c}\t{r.get('contig')}\t{st}\t{en}\t{r.get('type')}\t{r.get('support')}\t"
                                 f"{(r.get('graph_note') or '')[:120]}\t{short(hit[0])}\n")
                        set_tot["graph_unsupported_was_pass"] += 1
            # walltimes
            def times(p):
                t = {}
                if p and os.path.exists(os.path.join(p, "stage_times.tsv")):
                    for line in open(os.path.join(p, "stage_times.tsv")):
                        f = line.rstrip("\n").split("\t")
                        if len(f) >= 4:
                            t[f[0]] = (num(f[2]) or 0.0, f[3])
                return t
            wa, wb = times(pa), times(pb)
            for stg in list(wa) + [x for x in wb if x not in wa]:
                xa, xb = wa.get(stg, (None, "")), wb.get(stg, (None, ""))
                ratio = f"{xb[0] / xa[0]:.2f}" if xa[0] and xb[0] is not None else ""
                wt.write(f"{s}\t{c}\t{stg}\t{'' if xa[0] is None else xa[0]}\t{'' if xb[0] is None else xb[0]}\t{ratio}\t{xa[1]}\t{xb[1]}\n")
                wset[(s, stg)][0] += xa[0] or 0.0; wset[(s, stg)][1] += xb[0] or 0.0
        print(f"  {s:17s} identical {set_tot['identical']:5d}  changed {set_tot['changed']:4d} (substantive {set_tot['substantive']:4d}, "
              f"info_only {set_tot['info_only']:4d})  only_A {set_tot['only_A']:4d}  only_B {set_tot['only_B']:4d}  "
              f"graph_unsupported_was_pass {set_tot['graph_unsupported_was_pass']}"
              + (f"  INCOMPLETE cases A {set_tot['incomplete_A']} B {set_tot['incomplete_B']}" if set_tot["incomplete_A"] or set_tot["incomplete_B"] else "")
              + (f"  scoring: A {sa.get('scoring', '-')} B {sb.get('scoring', '-')}" if "MISSING" in sa.get("scoring", "") + sb.get("scoring", "") else ""))
        tot.update(set_tot)
    with open(os.path.join(out, "walltimes_by_set.tsv"), "w") as fh:
        fh.write("set\tstage\twall_A\twall_B\tratio\n")
        for (s, stg), (x, y) in wset.items():
            fh.write(f"{s}\t{stg}\t{x:.1f}\t{y:.1f}\t{(y / x if x else 0):.2f}\n")
    for f in (sc, dc, dr, gr, gu, wt):
        f.close()
    print(f"total: identical {tot['identical']}, changed {tot['changed']} (substantive {tot['substantive']}, info_only "
          f"{tot['info_only']}), only_A {tot['only_A']}, only_B {tot['only_B']}, graph_unsupported_was_pass {tot['graph_unsupported_was_pass']}")
    diffs = tot["changed"] + tot["only_A"] + tot["only_B"]
    to_read = tot["substantive"] + tot["only_A"] + tot["only_B"]
    # the verdict line names what would make "no differences" vacuous: cases an arm did not finish and scores an arm
    # does not have; a clean line needs all three to be zero
    incomplete = tot["incomplete_A"] + tot["incomplete_B"]
    caveat = ("" if not incomplete else f"; {tot['incomplete_A']} case(s) of {A} and {tot['incomplete_B']} of {B} INCOMPLETE "
              "(no terminal STATUS: killed or never run; see record_diff_counts.tsv)") + \
             ("" if not tot["missing_scores"] else f"; {tot['missing_scores']} score(s) MISSING in one arm (scores.tsv delta MISSING_A / MISSING_B)")
    print(("NO record differences" if diffs == 0 else
           f"{diffs} record differences, {to_read} to read (substantive + only_A + only_B): "
           f"awk -F'\\t' '$3 != \"info_only\"' {out}/record_diff.tsv") + caveat)


if __name__ == "__main__":
    main()
