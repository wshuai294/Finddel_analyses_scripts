#!/usr/bin/env python
"""Score the strain-diversity grid (strain_v1; bench/run_strain_grid.sh wrote <outroot>/manifest.tsv).

Per case (STATUS DONE; the --af 0 arms are references, not scored; every record / truth / summary row carries the
case's arm: af and mode = mapping mode comp | nc, manifest columns 14 / 15 since 2026-10-12, 0.3 / comp when absent):
1. bench/evaluate.py over every case, strict and with --keep-filter LOW_IDENTITY (F3: truth.tsv is the lifted
   truth_f3.tsv, i.e. the liftable events; the unliftable / absent events of truth_lift.tsv are counted beside recall,
   never as Finddel's FN). Every caller with output is scored; Finddel is classed record by record.
2. Every printed record of EVERY caller (evaluate.DEFAULT_CALLERS with output in the case: Finddel, sniffles2 x2, cuteSV,
   SVIM; since 2026-10-12) is classed by the prefixes of its reads (bench/build_strain_case.py): host_ (host reads and
   the spike-in's donor material = host material), rel<k>_, bg<k>_ -> host_only / rel_only / rel_mixed (rel with host
   or bg) / bg_only / bg_mixed (bg with host) / unknown (no reads). A Finddel record is joined to its final-table row
   (the row whose `reads` list begins with the record's READS names, <= 5 in the VCF); a competitor's reads are the
   names its read-name option writes (sniffles --output-rnames and cuteSV --report_readid: INFO RNAMES; svim
   --read_names: INFO READS; bench/run_strain_case.sh), the whole list. strain_records.tsv carries `caller`; the
   Finddel rows are what they were before the competitors joined.
3. Background: a record of the same SVTYPE within 50 bp of a record of the host's --af 0 arm of the same species and
   seed (the host draw is seeded) is `background`, the host's own, never FP. F3 records are first lifted back onto
   host_win through the mixture's lift.paf (no lift = not testable, background False). Per (species, seed) the
   summary column bg_arm says whether the reading was exercised: missing (no finished --af 0 arm: background empty,
   a WARNING is printed), empty (the arm printed 0 records: False is vacuous, a WARNING too) or the arm's record count.
4. rel_only records are strain_explained when the relative whose reads carry them carries the record's HAPLOTYPE at the
   record's locus (bench/strain_hap.py, since 2026-10-12: the rebuilt haplotype and the reference window against the
   relative's assembly segment located through the relative's alignment to the record contig, edlib; the budget is the
   relative's measured flank divergence plus Finddel's ALT error budget, and the event must be what separates the two
   readings), else strain_unexplained; both split PASS vs LOW_IDENTITY (any other FILTER = other). Columns explained_by
   (haplotype | proximity), explained_rel (the relatives carrying it), hap_ed / ref_ed / flank_ed, hap_note. A record
   without a haplotype (a competitor's symbolic ALT or BND) falls back to the old proximity rule: within 500 bp (POS or
   END, host_win coordinates) of a host-vs-relative assembly difference; that proximity verdict is kept for every record
   as explained_prox, and rel_diff_dist / rel_diff_kind name the nearest difference endpoint as before. The differences
   (rel_diff2_<k>.tsv, cached in the mixture; relative_diffs) are build_strain_case.py's rel_diff_<k>.tsv (paftools call
   indels of asm5 + host blocks no alignment covers) completed by the ends of every >= 10 kb primary alignment (an end
   where neither sequence ends is a breakpoint; `strand_switch` at an inversion), asm10 indels and ends as a second pass.
5. F3 reference origin: the F3 co-assembly contigs are mapped (asm10 --cs, coasm/origin10_<role>.paf, cached) against
   the host isolate's assembly and each relative's; at a record's POS / END the best single-alignment identity over
   +-2 kb is taken per genome (window bases an alignment does not cover count as mismatches). ref_follows_relative =
   a relative beats the host there (or the host has none). A host_only F3 record at such a locus within 500 bp of a
   host-vs-co-assembly difference (host_win vs the F3 contigs, the same completion as 4: coasm/host_coasm_diff.tsv)
   is reference_difference: the host described correctly against a reference that is a relative there, not FP.
6. Precision, three readings (the per-caller summary columns of the competitors: <caller>_recall,
   <caller>_precision_strict as before, plus <caller>_precision_strain995 (strict run, every record) and
   <caller>_precision_strain995_pass (FILTER PASS records only); Finddel_precision_strain995_pass for Finddel): precision_strict = evaluate's (TP / every record but partial); precision_nobg = the
   background records left out; precision_host = background and strain_explained records left out (the records that
   describe the community correctly but not the host population); precision_noref / precision_hostref leave the
   reference_difference records out of the strict / host reading. Every reading is computed on both evaluate runs:
   precision_<reading> on the strict run (a LOW_IDENTITY record is no call there, so it stays in the denominator and
   is never TP) and precision_<reading>_lowid on the --keep-filter LOW_IDENTITY run (precision_lowid for the strict
   reading); truth_filtered = truth events TP only in the lowid run, n_pass_unscored = PASS records evaluate did not
   keep (a REP whose replaced interval is below 50 bp). Each record gets one rclass (record_class: TP, TP_filtered,
   partial, background, same_strain (step 7), strain_explained, reference_difference, strain_unexplained, duplicate,
   nonTP_<read class>), counted per case as rc_<class>. Recall per donor_in_mixture stratum (True = the insert also
   exists in a genome of the mixture; False = novel; none = DEL).
7. The metric shuai fixed on 2026-10-11: recall counts the host's spiked truth events only (as above); precision treats a
   co-occurring relative with ANI >= SAME_STRAIN_ANI (99.5 %, the bin boundary B2 / B3 = the 0.995 analysis identity)
   as the SAME strain. Per record the relatives its reads come from are named (`rel<k>_` prefixes mapped through the
   mixture's sources.tsv): rel_bins (e.g. "B2" or "B2;B4") and rel_ani_min (the smallest ANI among them).
   same_strain = cls == rel_only AND strain_explained AND rel_ani_min >= 99.5: a real host-vs-relative difference
   whose reads all come from relatives at >= 99.5 % ANI is a correct call. A rel_only record whose reads mix a >= 99.5
   and a < 99.5 relative is NOT same_strain (rel_ani_min decides); records of relatives below 99.5 (B3 / B4 / B5) stay
   false. precision_strain995 = TP' / D, D = every record of the run that is not partial / circle_junction, minus the
   background and the reference_difference records; TP' = status TP plus the same_strain records of D (they are in
   the numerator and the denominator). Computed on both runs (precision_strain995 strict, precision_strain995_lowid).
   record_class names such a record `same_strain` (before strain_explained, which then means a real difference of a
   relative with ANI < 99.5).

A record is `giant` when its size (|SVLEN| or END - POS) or the longest sequence it carries (PARTIAL_L / PARTIAL_R
tail, the ALT's inserted bases; column tail_max_kb) reaches 50 kb; n_giant counts them per case.

Readings, which run: every precision_* column without a suffix is the strict evaluate run (a LOW_IDENTITY record is in
the denominator and never TP); _lowid is the --keep-filter LOW_IDENTITY run. Neither is a PASS-only reading.

Outputs in <outroot>: strain_records.tsv (one row per Finddel record), strain_truth.tsv (one row per truth event x case
x caller, strict and lowid status; F3 unliftable events with status `unliftable`), strain_summary.tsv (one row per
case, Finddel columns + recall / precision_strict of every other caller), eval/ (evaluate.py's own tables); prints
three tables by (species, bin, r, form, bg), seeds averaged: recall and precision with the strict and lowid readings
side by side, the record classes, the strata and cost.

8. The combined-isolate recall (shuai 2026-11-03: for the combined isolates ask whether the InDels between them are
   FOUND, not whether a record is strain-level right; bench/isolate_truth.py): the host's real differences to the
   relatives of the mixture, from the assemblies (rel_diff2_<k>: INS / DEL of kind indel_asm5 / indel_asm10, size >=
   500 bp, collapsed across the two presets and across relatives; <mixture>/isolate_truth.tsv, cached), are a SECOND
   truth, scored by evaluate.py in its own run (eval_isolate/, strict and lowid, so a record may match a spiked event
   and an isolate event). F1 is the official reading (host_win is the reference); F3 scores the rows lift.paf lifts
   onto the co-assembly (isolate_truth_f3.tsv; unliftable / absent rows counted as iso_n_unliftable, never FN); F2
   has no isolate truth (the relative's assembly is in --ref, its reads map there, the difference is no InDel).
   Per case: iso_n_truth, iso_TP_any / iso_imprecise_any / iso_partial_any and iso_recall_any (the lowid run = any
   FILTER), iso_recall_seen_any ((TP + imprecise + partial) / n), iso_recall_pass (the strict run), iso_<caller>_recall
   for every competitor (lowid run; their FILTER is PASS or `.` anyway). strain_isolate_truth.tsv is the source data
   (one row per isolate event x caller x run with the event's relatives, rel_bins, rel_ani_min, size_bin, status,
   call_id, call_filter); isolate_recall.tsv / .md pool it by species x rel_bins x form x size_bin x caller. The
   strain class of a record (same_strain, strain_explained, the 0.995 cutoff) plays no part in this reading.

Outputs added on 2026-11-03: strain_isolate_truth.tsv, isolate_recall.tsv, isolate_recall.md, eval_isolate/.

usage: summarize_strain.py <outroot>
"""
from __future__ import annotations

import glob
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402

BENCH = Path(__file__).resolve().parent
sys.path.insert(0, str(BENCH))
import audit_records as ar  # noqa: E402
import build_strain_case as bsc  # noqa: E402
import evaluate as evaluate_mod  # noqa: E402
import strain_hap as shp  # noqa: E402
import isolate_truth as it  # noqa: E402

BG_TOL = 50
EXPLAIN_TOL = 500
GIANT = 50_000
NON_PRECISION = ("partial", "circle_junction")
SAME_STRAIN_ANI = 99.5   # a relative at >= this ANI to the host is the same strain (shuai 2026-10-11; = the 0.995
                         # analysis identity and the B2 / B3 bin boundary of select_strain_sets.py)


# ------------------------------------------------------------------------------------------------ pure functions
def parse_vcf(path: str) -> list[dict]:
    out = []
    if not os.path.exists(path):
        return out
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = dict(x.split("=", 1) if "=" in x else (x, "") for x in f[7].split(";"))
        pos = int(f[1])
        end = int(info["END"]) if info.get("END", "").lstrip("-").isdigit() else pos
        svlen = info.get("SVLEN", "")
        partial = max([int(v) for k in ("PARTIAL_L", "PARTIAL_R") for v in info.get(k, "").split(",") if v.isdigit()] or [0])
        alt = f[4].split(",")[0].strip(".[]")
        alt_len = max(len(alt) - len(f[3]), 0) if alt and set(alt.upper()) <= set("ACGTN") else 0
        out.append(dict(contig=f[0], pos=pos, end=end, id=f[2], type=info.get("SVTYPE", "").split(":")[0], svlen=svlen, filter=f[6] or "PASS",
                        support=info.get("SUPPORT", info.get("RE", "")), id_median=info.get("ID_MEDIAN", ""), partial=partial, alt_len=alt_len,
                        reads5=read_names(info)))
    return out


def read_names(info: dict) -> list[str]:
    """The supporting read names an INFO field carries: Finddel READS (up to 5 names, '|'-joined; the final table holds the
    rest), sniffles2 / cuteSV RNAMES and SVIM READS (every name, ','-joined). A read name never holds '|' or ','."""
    v = info.get("READS") or info.get("RNAMES") or ""
    return [x for x in re.split(r"[|,]", v) if x]


def record_size(rec: dict) -> int:
    return abs(int(rec["svlen"])) if str(rec["svlen"]).lstrip("-").isdigit() else (rec["end"] - rec["pos"])


def giant_extent(rec: dict) -> tuple[bool, float]:
    """(giant, tail_max_kb). tail_max_kb = the longest sequence the record carries beyond its size: a PARTIAL_L /
    PARTIAL_R tail (a LOWER_BOUND insertion's walks, a one-sided BND's) or the ALT's inserted bases. giant = the size
    (|SVLEN| or END - POS) OR that sequence reaches GIANT (50 kb): a LOWER_BOUND insertion of SVLEN 3,888 whose R walk
    ran 197,650 bp into a relative's chromosome is a giant record (SD_strain_v1_reading_giant.md: 6 such INS and 62
    one-sided BNDs with 57-200 kb tails were missed by the size alone)."""
    tail = max(int(rec.get("partial", 0) or 0), int(rec.get("alt_len", 0) or 0))
    return bool(max(record_size(rec), tail) >= GIANT), round(tail / 1000, 3)


def record_reads(rec: dict, table: pd.DataFrame) -> list[str]:
    """The record's full read list: the final-table row whose reads begin with the record's READS (<= 5 names)."""
    first = rec["reads5"]
    if not first or table is None or "reads" not in table.columns:
        return first
    for rd in table["reads"]:
        names = str(rd).replace(";", ",").split(",")
        if names[:len(first)] == first:
            return names
    return first


def classify_reads(names: list[str]) -> str:
    roles = {"rel" if r.startswith("rel") else "bg" if r.startswith("bg") else r for r in (bsc.role_of(n) for n in names if n)}
    if not roles or "unknown" in roles:
        return "unknown"
    if roles == {"host"}:
        return "host_only"
    if roles == {"rel"}:
        return "rel_only"
    if "rel" in roles:
        return "rel_mixed"
    if roles == {"bg"}:
        return "bg_only"
    if "bg" in roles:
        return "bg_mixed"
    return "unknown"


def relative_sources(mixd: str) -> dict:
    """{'rel<k>': (bin, ani)} from the mixture's sources.tsv (one row per read: read, role, isolate, bin, ani; a relative's
    reads carry the prefix rel<k>_, bench/build_strain_case.py). Every read of one prefix must name one bin and ANI."""
    path = os.path.join(mixd, "sources.tsv")
    if not os.path.exists(path):
        return {}
    src = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    src = src[src.role == "rel"]
    out = {}
    for pre, g in src.groupby(src.read.map(bsc.role_of)):
        pairs = set(zip(g["bin"], g["ani"]))
        if len(pairs) != 1:
            raise ValueError(f"{path}: {pre} names {len(pairs)} (bin, ani) pairs")
        b, a = pairs.pop()
        out[pre] = (b, float(a))
    return out


def relative_origin(names: list[str], rel_src: dict) -> tuple[str, float]:
    """(rel_bins, rel_ani_min) of a record's reads: the bins of the relatives its rel<k>_ reads come from, ';'-joined in
    bin order, and the smallest of their ANIs ('' / nan without relative reads). A prefix missing from sources.tsv is
    an error: the record could not be attributed."""
    pres = sorted({p for p in (bsc.role_of(n) for n in names if n) if p.startswith("rel")})
    if not pres:
        return "", float("nan")
    missing = [p for p in pres if p not in rel_src]
    if missing:
        raise ValueError(f"relative prefixes {missing} not in sources.tsv")
    return ";".join(sorted({rel_src[p][0] for p in pres})), min(rel_src[p][1] for p in pres)


def same_strain(cls: str, explained, ani_min, bar: float = SAME_STRAIN_ANI) -> bool:
    """A rel_only record that is a real host-vs-relative difference (strain_explained) and whose relative reads all come
    from relatives at >= bar ANI (rel_ani_min, so one < bar relative makes it False)."""
    return bool(cls == "rel_only" and (explained is True or str(explained) == "True")
                and ani_min == ani_min and float(ani_min) >= bar)


def to_host(contig: str, pos: int, lift_recs) -> int | None:
    """A 1-based position on a case reference contig -> host_win (identity on host_win; F3 contigs through lift.paf)."""
    if contig == "host_win":
        return pos
    for r in lift_recs or []:
        if r.tname == contig and r.tp == "P":
            q = r.q_of(pos - 1)
            if q is not None:
                return q + 1
    return None


def is_background(svtype: str, host_pos, af0_records: list[tuple[str, int]], tol: int = BG_TOL) -> bool:
    if host_pos is None:
        return False
    return any(t == svtype and abs(p - host_pos) <= tol for t, p in af0_records)


def nearest_diff(host_pos, host_end, diffs: pd.DataFrame) -> tuple[float, str]:
    """(distance, kind) of the difference endpoint nearest to the record's POS or END (the same coordinates as the
    diffs); (nan, '') when there is nothing to compare."""
    if host_pos is None or diffs is None or diffs.empty:
        return float("nan"), ""
    best, kind = float("inf"), ""
    kinds = diffs["kind"] if "kind" in diffs.columns else diffs["type"]
    for p in {host_pos, host_end if host_end is not None else host_pos}:
        d = pd.concat([(diffs["start"] - p).abs(), (diffs["end"] - p).abs()], axis=1).min(axis=1)
        i = int(d.values.argmin())
        if float(d.iloc[i]) < best:
            best, kind = float(d.iloc[i]), str(kinds.iloc[i])
    return best, kind


def strain_explained(host_pos, host_end, diffs: pd.DataFrame, tol: int = EXPLAIN_TOL) -> bool:
    d, _ = nearest_diff(host_pos, host_end, diffs)
    return bool(d <= tol)


def _is_true(col: pd.Series) -> pd.Series:
    return col.map(lambda v: v is True or v == 1 or str(v) == "True")


def precision_readings(rdf: pd.DataFrame) -> dict:
    """Every precision reading on both evaluate runs. strict = evaluate's default record set (a LOW_IDENTITY record is
    no call there: it stays in the denominator as not_scored and can never be TP); lowid = the --keep-filter
    LOW_IDENTITY run, where a found truth event flagged LOW_IDENTITY is TP. Readings: strict (every record), nobg
    (background left out), host (also strain_explained rel_only), noref (reference_difference left out), hostref
    (host and reference_difference left out), strain995 (shuai's metric of 2026-10-11, precision_strain995). Names:
    precision_<reading> and precision_<reading>_lowid, except the strict reading's lowid twin, precision_lowid.
    n_pass_unscored = PASS records evaluate did not keep at all."""
    bg = _is_true(rdf.background) if "background" in rdf else pd.Series(False, index=rdf.index)
    ex = (rdf.cls == "rel_only") & _is_true(rdf.strain_explained)
    rf = _is_true(rdf.reference_difference) if "reference_difference" in rdf else pd.Series(False, index=rdf.index)
    every = pd.Series(True, index=rdf.index)
    sets = dict(strict=every, nobg=~bg, host=~bg & ~ex, noref=~rf, hostref=~bg & ~ex & ~rf)
    out = {}
    for name, m in sets.items():
        out[f"precision_{name}"] = precision(rdf.status_strict[m])
        out["precision_lowid" if name == "strict" else f"precision_{name}_lowid"] = precision(rdf.status_lowid[m])
    out["precision_strain995"] = precision_strain995(rdf, "status_strict")
    out["precision_strain995_lowid"] = precision_strain995(rdf, "status_lowid")
    out["n_pass_unscored"] = int(((rdf.filter_class == "PASS") & (rdf.status_strict == "not_scored")).sum())
    return out


def precision_strain995(rdf: pd.DataFrame, status_col: str = "status_strict") -> float:
    """TP' / D (docstring step 7): D = the records of the run that are not partial / circle_junction, minus background
    and reference_difference; TP' = status TP plus the same_strain records of D. A same_strain record whose status is
    partial stays out of D like any partial record. rdf without a same_strain column has no same_strain record."""
    bg = _is_true(rdf.background) if "background" in rdf else pd.Series(False, index=rdf.index)
    rf = _is_true(rdf.reference_difference) if "reference_difference" in rdf else pd.Series(False, index=rdf.index)
    ss = _is_true(rdf.same_strain) if "same_strain" in rdf else pd.Series(False, index=rdf.index)
    st = rdf[status_col].where(~(ss & ~rdf[status_col].isin(NON_PRECISION)), "TP")
    return precision(st[~bg & ~rf])


def caller_precision_columns(rdf: pd.DataFrame, caller: str) -> dict:
    """<caller>_precision_strain995 (strict run, every record) and <caller>_precision_strain995_pass (FILTER PASS records
    only) of one caller's records; nan when the caller printed nothing."""
    out = {f"{caller}_precision_strain995": float("nan"), f"{caller}_precision_strain995_pass": float("nan")}
    if not len(rdf):
        return out
    out[f"{caller}_precision_strain995"] = precision_strain995(rdf, "status_strict")
    out[f"{caller}_precision_strain995_pass"] = precision_strain995(rdf[rdf.filter_class == "PASS"], "status_strict")
    return out


RCLASSES = ["TP", "TP_filtered", "partial", "background", "same_strain", "strain_explained", "reference_difference",
            "strain_unexplained", "duplicate"]


def record_class(r) -> str:
    """One class per record, first that applies: TP (strict) / TP_filtered (TP only in the lowid run: a truth event
    found and flagged) / partial / background / same_strain (a rel_only real difference of relatives at >= 99.5 % ANI,
    a correct call by the metric of 2026-10-11) / strain_explained (a real difference of a relative below 99.5 % ANI,
    or of a mix of both) / reference_difference / strain_unexplained (rel_only without a matching relative difference)
    / duplicate / nonTP_<read class> (everything else: the records that are false or unexplained against the host's
    own truth)."""
    st, sl = r["status_strict"], r["status_lowid"]
    if st == "TP":
        return "TP"
    if sl == "TP":
        return "TP_filtered"
    if st in NON_PRECISION or (st == "not_scored" and sl in NON_PRECISION):
        return "partial"
    if str(r.get("background")) == "True":
        return "background"
    if r["cls"] == "rel_only":
        if str(r.get("same_strain")) == "True":
            return "same_strain"
        return "strain_explained" if str(r.get("strain_explained")) == "True" else "strain_unexplained"
    if str(r.get("reference_difference")) == "True":
        return "reference_difference"
    if "duplicate" in (st, sl):
        return "duplicate"
    return f"nonTP_{r['cls']}"


def truth_filtered(fs: pd.DataFrame, fl: pd.DataFrame) -> int:
    """Truth events Finddel reports as TP only in the lowid run (found, carrying LOW_IDENTITY or another kept flag)."""
    k = ["contig", "start", "type"]
    m = fs[k + ["status"]].merge(fl[k + ["status"]], on=k, suffixes=("_s", "_l"))
    return int(((m.status_l == "TP") & (m.status_s != "TP")).sum())


# ------------------------------------------------------------------------------------------------ assembly differences
ALN_MIN = 10_000         # an alignment end counts as a breakpoint only for alignments this long (a repeat copy's short
                         # alignment elsewhere is no synteny break: sau 120024's 5.8 kb copy, SD_..._unexplained.md L5)
END_SLACK = 1_000        # an alignment end within this of either sequence's end is that sequence's end, not a breakpoint
DIFF_COLS = ["contig", "start", "end", "type", "size", "kind"]


def aln_breakpoints(recs, min_aln: int = ALN_MIN, slack: int = END_SLACK, tag: str = "") -> list[tuple]:
    """Breakpoints between two assemblies that paftools call cannot see: the ends of every primary alignment >= min_aln
    (target coordinates, 1-based; an alignment end is the place the query stops following the target) unless the
    query or the target ends there (a contig end, the window end). kind `strand_switch` when the query-neighbouring
    primary alignment (>= min_aln, same target) lies on the other strand (an inversion junction: both edges of an
    inverted repeat are such ends), else `aln_end`. A difference that asm5 turns into an alignment boundary - an IS copy
    the relative lacks whose bases other copies' alignments cover, a 28 bp gap, an rRNA operon rearrangement, an
    inversion - left no row in rel_diff (SD_strain_v1_reading_unexplained.md, mechanism CM)."""
    prim = [r for r in recs if r.tp == "P" and max(r.te - r.ts, r.qe - r.qs) >= min_aln]
    byq = {}
    for r in prim:
        byq.setdefault(r.qname, []).append(r)
    out = []
    for rs in byq.values():
        rs.sort(key=lambda r: (r.qs, r.qe))
        for i, r in enumerate(rs):
            # target start (ts + 1) is the query's low end on '+', its high end on '-'; target end (te) the reverse
            for tpos, tdist, qlow in ((r.ts + 1, r.ts, r.strand == "+"), (r.te, r.tlen - r.te, r.strand == "-")):
                qdist = r.qs if qlow else r.qlen - r.qe
                if tdist <= slack or qdist <= slack:
                    continue
                nb = (rs[i - 1] if i > 0 else None) if qlow else (rs[i + 1] if i + 1 < len(rs) else None)
                kind = "strand_switch" if nb is not None and nb.tname == r.tname and nb.strand != r.strand else "aln_end"
                out.append((r.tname, tpos, tpos, "BREAKPOINT", 0, kind + tag))
    return out


def internal_gaps(recs, min_len: int = 50, tag: str = "") -> list[tuple]:
    """Target blocks >= min_len between the first and the last alignment of a target contig that no alignment covers
    (the leading / trailing parts are sequence outside the query, not a difference)."""
    out = []
    for t in sorted({r.tname for r in recs}):
        iv = sorted((r.ts, r.te) for r in recs if r.tname == t)
        cur = iv[0][1]
        for s_, e_ in iv[1:]:
            if s_ - cur >= min_len:
                out.append((t, cur + 1, s_, "unaligned_boundary", s_ - cur, "unaligned_boundary" + tag))
            cur = max(cur, e_)
    return out


def paftools_indels(paf: str, tag: str) -> list[tuple]:
    call = subprocess.run(f"sort -k6,6 -k8,8n {paf} | paftools.js call -l 50 -L 50 -", shell=True, check=True,
                          capture_output=True, text=True, executable="/bin/bash").stdout
    return [r + ("indel" + tag,) for r in bsc.parse_paftools_call(call.splitlines()) if r[4] >= 50]


def asm_diff_rows(target: str, query: str, out_prefix: str, threads: int = 4, presets=("asm5", "asm10")) -> list[tuple]:
    """Every difference of `query` against `target` in target coordinates: paftools call indels, alignment ends and
    strand switches, internal unaligned blocks, for each preset (asm10 is the second pass for the regions above asm5's
    divergence: sau 1263990's 59 bp INS is in the asm10 primary only). PAFs cached as <out_prefix>.<preset>.paf."""
    rows = []
    for ps in presets:
        paf = f"{out_prefix}.{ps}.paf"
        if not os.path.exists(paf):
            subprocess.run(f"minimap2 -cx {ps} --cs -t {threads} {target} {query} 2>/dev/null > {paf}.tmp && mv {paf}.tmp {paf}",
                           shell=True, check=True, executable="/bin/bash")
        recs = bsc.read_paf(paf)
        rows += paftools_indels(paf, "_" + ps) + aln_breakpoints(recs, tag="_" + ps) + internal_gaps([r for r in recs if r.tp == "P"], tag="_" + ps)
    return rows


def relative_diffs(mixd: str, k: int, assembly: str, threads: int = 4) -> pd.DataFrame:
    """rel_diff2_<k>.tsv (cached in the mixture): build_strain_case.py's rel_diff_<k>.tsv (paftools call on asm5 + the
    host_win blocks no alignment covers) completed by asm_diff_rows (alignment ends / strand switches of asm5 and
    asm10, asm10 indels). Re-derived at scoring time so the mixture build is untouched."""
    out = os.path.join(mixd, f"rel_diff2_{k}.tsv")
    if os.path.exists(out):
        return pd.read_csv(out, sep="\t")
    base = pd.read_csv(os.path.join(mixd, f"rel_diff_{k}.tsv"), sep="\t")
    base["kind"] = ["unaligned_boundary" if t == "unaligned_boundary" else "indel_asm5" for t in base["type"]]
    rows = [tuple(x) for x in base[DIFF_COLS].itertuples(index=False)]
    prefix = os.path.join(mixd, f"rel_diff2_{k}")
    old_paf = os.path.join(mixd, f"rel_diff_{k}.paf")              # the build's asm5 alignment (same command): reused
    if os.path.exists(old_paf) and not os.path.exists(prefix + ".asm5.paf"):
        os.symlink(os.path.basename(old_paf), prefix + ".asm5.paf")
    rows += [x for x in asm_diff_rows(os.path.join(mixd, "host_win.fa"), assembly, prefix, threads)
             if x[5] != "indel_asm5"]                               # rel_diff_<k>.tsv holds the asm5 indels already
    df = pd.DataFrame(rows, columns=DIFF_COLS).sort_values(["contig", "start"])
    df.to_csv(out + ".tmp", sep="\t", index=False)
    os.replace(out + ".tmp", out)
    return df


def background_state(keys, af0_recs: dict) -> tuple[dict, list[str]]:
    """Per (species, seed) of the scored cases: 'missing' (no finished --af 0 arm: background untested, the column
    stays empty), 'empty' (the arm ran and printed 0 records: background False is vacuous) or the arm's record count;
    and the warnings to print. A missing species used to leave `background` empty with no word said (kpn), and an empty
    arm wrote False everywhere (sau) - both read like a clean host."""
    state, warn = {}, []
    for k in sorted(set(keys)):
        recs = af0_recs.get(k)
        state[k] = "missing" if recs is None else "empty" if not recs else str(len(recs))
    for sp in sorted({k[0] for k in state}):
        ks = [k for k in state if k[0] == sp]
        if all(state[k] == "missing" for k in ks):
            warn.append(f"WARNING {sp}: no scored --af 0 arm, background untested (column background empty)")
            continue
        for k in sorted(ks):
            if state[k] == "missing":
                warn.append(f"WARNING {sp} seed {k[1]}: no --af 0 arm, background untested for this seed")
            elif state[k] == "empty":
                warn.append(f"WARNING {sp} seed {k[1]}: the --af 0 arm has 0 records, background False is vacuous")
    return state, warn


def dim_label(v) -> str:
    """donor_in_mixture as True / False / none (DEL rows and empty values; old 0 / 1 tables read too)."""
    v = str(v).strip()
    return "True" if v in ("True", "1", "1.0") else "False" if v in ("False", "0", "0.0") else "none"


def filter_class(flt: str) -> str:
    return "PASS" if flt == "PASS" else "LOW_IDENTITY" if "LOW_IDENTITY" in flt.split(";") else "other"


def precision(statuses) -> float:
    s = [x for x in statuses if x not in NON_PRECISION]
    return round(sum(x == "TP" for x in s) / len(s), 4) if s else float("nan")


def recall(statuses) -> float:
    s = list(statuses)
    return round(sum(x == "TP" for x in s) / len(s), 4) if s else float("nan")


# ------------------------------------------------------------------------------------------------ F3 reference origin
ORIGIN_WIN = 2_000       # +- bases around a record in which the co-assembly is compared with each source genome
CS_OP = re.compile(r"(:\d+|\*[a-z][a-z]|[+-][a-z]+)")


def read_cs_paf(path: str) -> list[tuple]:
    """(PafRec, cs string) of every primary alignment of a minimap2 --cs PAF."""
    out = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        r = bsc.PafRec(f)
        if r.tp != "P":
            continue
        cs = next((t[5:] for t in f[12:] if t.startswith("cs:Z:")), "")
        out.append((r, cs))
    return out


def window_identity(rec, cs: str, x: int, w: int = ORIGIN_WIN) -> float | None:
    """Identity of ONE alignment over the query window [x - w, x + w] (x 1-based, query coordinates): matched bases /
    (window bases + deleted bases inside it). Window bases the alignment does not cover count as not matching, so an
    alignment that stops at x (a breakpoint against this genome) scores about one half. None when it misses x."""
    if not (rec.qs < x <= rec.qe):
        return None
    lo, hi = max(0, x - 1 - w), min(rec.qlen, x + w)        # 0-based half-open query window
    match = dels = 0
    fwd = rec.strand == "+"
    q = rec.qs if fwd else rec.qe
    for op in CS_OP.findall(cs):
        if op[0] == ":":
            n = int(op[1:])
        elif op[0] == "*":
            n = 1
        elif op[0] == "+":
            n = len(op) - 1
        else:
            if lo <= q < hi or (not fwd and lo < q <= hi):
                dels += len(op) - 1
            continue
        a, b = (q, q + n) if fwd else (q - n, q)
        if op[0] == ":":
            match += max(0, min(b, hi) - max(a, lo))
        q = b if fwd else a
    return match / max(1, (hi - lo) + dels)


def origin_pafs(mixd: str, outroot: str, threads: int = 4) -> dict:
    """{role: [(PafRec, cs)]}: the F3 co-assembly contigs (contigs_f3.txt) mapped with minimap2 asm10 --cs against the
    host isolate's assembly and each relative's, one PAF per genome (cached as coasm/origin10_<role>.paf). One genome
    per run, so every genome's best placement of a co-assembly region is primary (coasm/origin.paf maps against all
    sources at once with --secondary=no and keeps one genome per region)."""
    co = os.path.join(mixd, "coasm")
    rd = pd.read_csv(os.path.join(mixd, "README.tsv"), sep="\t", dtype=str).set_index("key")["value"]
    man = bsc.load_manifest(rd["species"], outroot)
    roles = {"host": rd["host_isolate"]}
    roles.update({k[:-len("_isolate")]: v for k, v in rd.items() if re.match(r"^rel\d+_isolate$", k)})
    q = os.path.join(co, "f3_contigs.fa")
    if not os.path.exists(q):
        ctgs = [c.strip() for c in open(os.path.join(mixd, "contigs_f3.txt")) if c.strip()]
        subprocess.run(f"samtools faidx {co}/coasm.fa {' '.join(ctgs)} > {q}.tmp && mv {q}.tmp {q} && samtools faidx {q}",
                       shell=True, check=True, executable="/bin/bash")
    out = {}
    for role, iso in roles.items():
        paf = os.path.join(co, f"origin10_{role}.paf")
        if not os.path.exists(paf):
            asm = man.loc[man.isolate == iso, "assembly"].iloc[0]
            subprocess.run(f"minimap2 -cx asm10 --cs -t {threads} {asm} {q} 2>/dev/null > {paf}.tmp && mv {paf}.tmp {paf}",
                           shell=True, check=True, executable="/bin/bash")
        out[role] = read_cs_paf(paf)
    return out


def origin_at(pafs: dict, contig: str, x: int) -> dict:
    """{role: best single-alignment window identity at co-assembly contig:x, or None (no alignment covers x)}."""
    res = {}
    for role, recs in pafs.items():
        ids = [window_identity(r, cs, x) for r, cs in recs if r.qname == contig]
        ids = [i for i in ids if i is not None]
        res[role] = max(ids) if ids else None
    return res


def follows_relative(ids: dict) -> bool:
    """The reference follows a relative at this locus: some relative's alignment there has a higher window identity
    than the host's, or the host has none and a relative has one."""
    rel = [v for k, v in ids.items() if k.startswith("rel") and v is not None]
    if not rel:
        return False
    host = ids.get("host")
    return host is None or max(rel) > host


def coasm_diffs(mixd: str, threads: int = 4) -> pd.DataFrame:
    """host_win against the F3 co-assembly contigs, in co-assembly coordinates (cached as coasm/host_coasm_diff.tsv):
    asm_diff_rows with the contigs as target, the same completion as relative_diffs (paftools indels, alignment ends,
    strand switches, internal unaligned blocks; asm5 and asm10)."""
    co = os.path.join(mixd, "coasm")
    out = os.path.join(co, "host_coasm_diff.tsv")
    if os.path.exists(out):
        return pd.read_csv(out, sep="\t")
    rows = asm_diff_rows(os.path.join(co, "f3_contigs.fa"), os.path.join(mixd, "host_win.fa"), os.path.join(co, "host_coasm"), threads)
    df = pd.DataFrame(rows, columns=DIFF_COLS).sort_values(["contig", "start"])
    df.to_csv(out + ".tmp", sep="\t", index=False)
    os.replace(out + ".tmp", out)
    return df


def reference_difference(contig: str, pos: int, end: int, pafs: dict, diffs: pd.DataFrame, tol: int = EXPLAIN_TOL) -> dict:
    """An F3 host_only record describes the host against a reference that is a relative there (the co-assembly took a
    relative's haplotype: SD_strain_v1_reading_hostonly.md, R1, 64 records): ref_follows_relative at POS or END, and
    within tol of a host-vs-co-assembly difference -> reference_difference. Returns the columns."""
    ids = [origin_at(pafs, contig, p) for p in sorted({pos, end})]
    fr = any(follows_relative(i) for i in ids)
    d = diffs[diffs.contig == contig] if diffs is not None and len(diffs) else diffs
    dist, kind = nearest_diff(pos, end, d) if d is not None and len(d) else (float("nan"), "")
    host_id = [i.get("host") for i in ids if i.get("host") is not None]
    rel_id = [v for i in ids for k, v in i.items() if k.startswith("rel") and v is not None]
    return dict(ref_id_host=round(max(host_id), 4) if host_id else np.nan, ref_id_rel=round(max(rel_id), 4) if rel_id else np.nan,
                ref_follows_relative=fr, refdiff_dist=dist, refdiff_kind=kind,
                reference_difference=bool(fr and dist <= tol))


REF_COLS = ["ref_id_host", "ref_id_rel", "ref_follows_relative", "refdiff_dist", "refdiff_kind", "reference_difference"]


def mixture_diffs(mixd: str, outroot: str, threads: int = 4) -> pd.DataFrame:
    """Every relative's completed difference table (relative_diffs) of one mixture, host_win coordinates; the
    relative's assembly from README.tsv rel<k>_isolate and the species manifest's `assembly` column."""
    paths = sorted(glob.glob(os.path.join(mixd, "rel_diff_[0-9]*.tsv")))
    if not paths:
        return pd.DataFrame(columns=DIFF_COLS)
    rd = pd.read_csv(os.path.join(mixd, "README.tsv"), sep="\t", dtype=str).set_index("key")["value"]
    man = bsc.load_manifest(rd["species"], outroot)
    out = []
    for p in paths:
        k = int(os.path.basename(p)[len("rel_diff_"):-len(".tsv")])
        asm = man.loc[man.isolate == rd[f"rel{k}_isolate"], "assembly"].iloc[0]
        out.append(relative_diffs(mixd, k, asm, threads))
    return pd.concat(out, ignore_index=True)


# ------------------------------------------------------------------------------------------------ driver
def run_evaluate(man: pd.DataFrame, out: str) -> None:
    ev = os.path.join(out, "eval")
    os.makedirs(ev, exist_ok=True)
    m = man[["case_dir", "group", "seed"]].rename(columns={"group": "set"}).copy()
    m["af"] = man["af"].values if "af" in man.columns else 0.3     # manifest column 14 since 2026-10-12 (the AF 0.1 cases)
    m["depth"] = 20
    # left-alignment uses the case reference's FIRST contig: host_win for F1 / F2; F3 contigs are not left-aligned
    m["ref"] = [os.path.join(d, "ref.fa") if f != "F3" else "" for d, f in zip(man.case_dir, man.form)]
    m[["case_dir", "set", "af", "depth", "seed", "ref"]].to_csv(os.path.join(ev, "manifest.tsv"), sep="\t", index=False)
    for run, extra in (("strict", []), ("lowid", ["--keep-filter", "LOW_IDENTITY"])):
        # --case-contigs: a competitor's calls on the relatives' contigs of an F2 / F3 reference are not records of the case
        subprocess.run([sys.executable, str(BENCH / "evaluate.py"), "--manifest", os.path.join(ev, "manifest.tsv"), "--run", run,
                        "--out-dir", ev, "--case-contigs"] + extra, check=True, stdout=open(os.path.join(ev, f"{run}.log"), "w"), stderr=subprocess.STDOUT)


def run_evaluate_isolate(man: pd.DataFrame, out: str, threads: int = 4):
    """The combined-isolate truth (step 8) built per mixture and scored by evaluate.py over the F1 / F3 cases, strict
    and lowid, into <out>/eval_isolate/; -> (strict matches, lowid matches, strict calls, lowid calls) or None."""
    sel = man[man.form.isin(it.ISO_FILES)].copy()
    if sel.empty:
        return None
    for mixd in sorted(set(sel.mixture_dir)):
        it.build_isolate_truth(mixd, out, threads)
    ev = os.path.join(out, "eval_isolate")
    os.makedirs(ev, exist_ok=True)
    m = sel[["case_dir", "group", "seed"]].rename(columns={"group": "set"}).copy()
    m["af"] = sel["af"].values if "af" in sel.columns else 0.3
    m["depth"] = 20
    m["ref"] = [os.path.join(d, "ref.fa") if f != "F3" else "" for d, f in zip(sel.case_dir, sel.form)]
    m["truth_file"] = [os.path.join(md, it.ISO_FILES[f]) for md, f in zip(sel.mixture_dir, sel.form)]
    m[["case_dir", "set", "af", "depth", "seed", "ref", "truth_file"]].to_csv(os.path.join(ev, "manifest.tsv"), sep="\t", index=False)
    for run, extra in (("strict", []), ("lowid", ["--keep-filter", "LOW_IDENTITY"])):
        subprocess.run([sys.executable, str(BENCH / "evaluate.py"), "--manifest", os.path.join(ev, "manifest.tsv"), "--run", run,
                        "--out-dir", ev, "--case-contigs"] + extra, check=True, stdout=open(os.path.join(ev, f"{run}.log"), "w"), stderr=subprocess.STDOUT)
    return tuple(naming.normalize_frame(pd.read_csv(os.path.join(ev, f"{run}_{kind}.tsv"), sep="\t")) for kind in ("matches", "calls") for run in ("strict", "lowid"))


def isolate_case_rows(c, mixd: str, iso, keys: dict) -> tuple[list[dict], dict]:
    """One case's rows of strain_isolate_truth.tsv (every isolate event x caller x run, plus the F3 unliftable /
    absent events as caller `all`) and its iso_* summary columns (step 8)."""
    mis, mil, cis, cil = iso
    rows, cols = [], {}
    tf = os.path.join(mixd, it.ISO_FILES[c.form])
    meta = {}
    if os.path.exists(tf):
        for _, t in pd.read_csv(tf, sep="\t", keep_default_na=False).iterrows():
            meta[(str(t.contig), int(t.start), str(t.type))] = t
    n_unl = 0
    lp = os.path.join(mixd, "isolate_truth_lift.tsv")
    if c.form == "F3" and os.path.exists(lp):
        tl = pd.read_csv(lp, sep="\t", keep_default_na=False)
        for _, t in tl[tl.lift_class != "liftable"].iterrows():
            n_unl += 1
            for run in ("strict", "lowid"):
                rows.append(dict(keys, event_id=t.event_id, relatives=t.relatives, rel_bins=t.rel_bins, rel_ani_min=t.rel_ani_min,
                                 type=t["type"], size=int(t["size"]), size_bin=it.size_bin(int(t["size"])), start=t.start,
                                 lift_class=t.lift_class, caller="all", run=run, status=t.lift_class, call_id="", call_filter=""))
    for mt, ct, run in ((mis, cis, "strict"), (mil, cil, "lowid")):
        cm = mt[mt.case == c.case]
        flt = ct[ct.case == c.case].set_index(["caller", "id"])["filter"].to_dict() if len(ct) else {}
        for _, t in cm.iterrows():
            m = meta.get((str(t.contig), int(t.start), str(t.type)))
            rows.append(dict(keys, event_id=m.event_id if m is not None else "", relatives=m.relatives if m is not None else "",
                             rel_bins=m.rel_bins if m is not None else "", rel_ani_min=m.rel_ani_min if m is not None else np.nan,
                             type=t["type"], size=int(t["size"]), size_bin=t.size_bin, start=t.start,
                             lift_class="liftable" if c.form == "F3" else "", caller=t.caller, run=run, status=t.status,
                             call_id=t.call_id if isinstance(t.call_id, str) else "",
                             call_filter=flt.get((t.caller, t.call_id), "") if isinstance(t.call_id, str) else ""))
    fa = mil[(mil.case == c.case) & (mil.caller == "Finddel")]
    fp = mis[(mis.case == c.case) & (mis.caller == "Finddel")]
    seen = fa.status.isin(("TP", "imprecise", "partial"))
    cols = dict(iso_n_truth=len(fa), iso_n_unliftable=n_unl, iso_TP_any=int((fa.status == "TP").sum()),
                iso_imprecise_any=int((fa.status == "imprecise").sum()), iso_partial_any=int((fa.status == "partial").sum()),
                iso_recall_any=recall(fa.status), iso_recall_seen_any=(float(seen.sum()) / len(fa) if len(fa) else np.nan),
                iso_recall_pass=recall(fp.status))
    for caller in sorted(set(mil.caller) - {"Finddel"}):
        cols[f"iso_{caller}_recall"] = recall(mil[(mil.case == c.case) & (mil.caller == caller)].status)
    return rows, cols


def isolate_recall_md(P: pd.DataFrame) -> str:
    cols = list(P.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in P.iterrows():
        lines.append("| " + " | ".join("" if (isinstance(v, float) and np.isnan(v)) else str(v) for v in r.values) + " |")
    return "\n".join(lines) + "\n"


def stage(cd: str, name: str):
    p = os.path.join(cd, "stage_times.tsv")
    if not os.path.exists(p):
        return np.nan, np.nan
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        if f[0] == name and len(f) >= 4:
            try:
                return float(f[2]), float(f[3])
            except ValueError:
                return np.nan, np.nan
    return np.nan, np.nan


def main():
    out = sys.argv[1]
    man = pd.read_csv(os.path.join(out, "manifest.tsv"), sep="\t")
    man["status"] = [open(os.path.join(d, "STATUS")).read().split()[0].split(":")[0] if os.path.exists(os.path.join(d, "STATUS")) else "pending"
                     for d in man.case_dir]
    done = man[(man.status == "DONE")]
    af0 = done[done.case.str.endswith("_af0")]
    scored = done[~done.case.str.endswith("_af0")].copy()
    print(f"{len(man)} cases, {len(done)} DONE ({len(af0)} --af 0 arms), {len(man) - len(done)} not done", file=sys.stderr)
    if scored.empty:
        print("nothing to score"); return
    run_evaluate(scored, out)
    iso = run_evaluate_isolate(scored, out)          # step 8: the combined-isolate truth, its own evaluate run
    ev = os.path.join(out, "eval")
    ms = naming.normalize_frame(pd.read_csv(os.path.join(ev, "strict_matches.tsv"), sep="\t"))
    ml = naming.normalize_frame(pd.read_csv(os.path.join(ev, "lowid_matches.tsv"), sep="\t"))
    cs = naming.normalize_frame(pd.read_csv(os.path.join(ev, "strict_calls.tsv"), sep="\t"))
    cl = naming.normalize_frame(pd.read_csv(os.path.join(ev, "lowid_calls.tsv"), sep="\t"))

    af0_recs = {}            # (species, seed) -> Finddel's records of the --af 0 arm; (species, seed, caller) -> any caller's
    for _, c in af0.iterrows():
        for caller, rel in evaluate_mod.DEFAULT_CALLERS.items():
                vp = os.path.join(c.case_dir, rel)
                if not os.path.exists(vp):
                    continue
                recs = [(r["type"], r["pos"]) for r in parse_vcf(vp)]
                af0_recs[(c.species, int(c.seed), caller)] = recs
                if caller == "Finddel":
                    af0_recs[(c.species, int(c.seed))] = recs

    diff_cache, origin_cache, src_cache, rel_cache = {}, {}, {}, {}
    bg_state, bg_warn = background_state([(c.species, int(c.seed)) for _, c in scored.iterrows()], af0_recs)
    for w in bg_warn:
        print(w, file=sys.stderr)
    rec_rows, truth_rows, sum_rows, iso_rows = [], [], [], []
    for _, c in scored.iterrows():
        cd, mixd = c.case_dir, c.mixture_dir
        table = None
        ft = os.path.join(cd, open(os.path.join(cd, "FINAL_TABLE")).read().strip()) if os.path.exists(os.path.join(cd, "FINAL_TABLE")) else ""
        if ft and os.path.exists(ft):
                table = pd.read_csv(ft, sep="\t", dtype=str, keep_default_na=False)
        lift = bsc.read_paf(os.path.join(mixd, "lift.paf")) if c.form == "F3" and os.path.exists(os.path.join(mixd, "lift.paf")) else []
        if mixd not in diff_cache:
                diff_cache[mixd] = mixture_diffs(mixd, out)
        diffs = diff_cache[mixd]
        if mixd not in src_cache:
                src_cache[mixd] = relative_sources(mixd)
        rel_src = src_cache[mixd]
        if c.form == "F3" and mixd not in origin_cache:
                ok = all(os.path.exists(os.path.join(mixd, f)) for f in ("coasm/coasm.fa", "contigs_f3.txt", "README.tsv"))
                origin_cache[mixd] = (origin_pafs(mixd, out), coasm_diffs(mixd)) if ok else None
        origin = origin_cache.get(mixd) if c.form == "F3" else None
        # the arm of the case: allele fraction and mapping mode (manifest columns 14 / 15 since 2026-10-12; 0.3 / comp before)
        arm_af = float(c["af"]) if "af" in c.index and pd.notna(c["af"]) else 0.3
        arm_mode = str(c["mode"]) if "mode" in c.index and pd.notna(c["mode"]) else "comp"
        # the haplotype test's inputs: the relatives' assemblies aligned to this form's reference, the case reference,
        # finddel extend's PARTIAL tails (Finddel's LOWER_BOUND records)
        if (mixd, c.form) not in rel_cache:
            rel_cache[(mixd, c.form)] = shp.relative_loci(mixd, c.form, out, rel_src.keys())
        rels = rel_cache[(mixd, c.form)]
        import pysam
        case_fa = pysam.FastaFile(os.path.join(cd, "ref.fa"))
        contig_seq = {}
        tails = ar.partial_tails(os.path.join(cd, "sim.extended_ins.fa"))
        recs = []
        for caller, rel in evaluate_mod.DEFAULT_CALLERS.items():
            vpath = os.path.join(cd, rel)
            if not os.path.exists(vpath):
                continue
            bgr = af0_recs.get((c.species, int(c.seed), caller))
            st_s = cs[(cs.caller == caller) & (cs.case == c.case)].set_index("id")["status"].to_dict()
            st_l = cl[(cl.caller == caller) & (cl.case == c.case)].set_index("id")["status"].to_dict()
            by_id = {x["id"]: x for x in ar.load_vcf(vpath)}
            for r in parse_vcf(vpath):
                names = record_reads(r, table) if caller == "Finddel" else r["reads5"]
                hp, he = to_host(r["contig"], r["pos"], lift), to_host(r["contig"], r["end"], lift)
                cls = classify_reads(names)
                ddist, dkind = nearest_diff(hp, he, diffs)
                size = record_size(r)
                giant, tail_kb = giant_extent(r)
                rel_bins, rel_ani_min = relative_origin(names, rel_src)
                explained_prox = bool(ddist <= EXPLAIN_TOL) if cls == "rel_only" else np.nan
                explained, hx = explained_prox, dict(explained_by="", explained_rel="", hap_ed="", ref_ed="", flank_ed="", hap_note="")
                if cls == "rel_only":
                    pres = {bsc.role_of(n) for n in names if bsc.role_of(n).startswith("rel")}
                    sub = {k: v for k, v in rels.items() if k in pres}
                    if r["contig"] not in contig_seq and r["contig"] in case_fa.references:
                        contig_seq[r["contig"]] = case_fa.fetch(r["contig"]).upper()
                    res = (shp.explained_by_haplotype(by_id[r["id"]], contig_seq[r["contig"]], tails if caller == "Finddel" else {}, sub)
                           if sub and r["id"] in by_id and r["contig"] in contig_seq else dict(n_haps=0, note="no_relative_alignment"))
                    if res["n_haps"] > 0:
                        explained = bool(res["explained"])
                        hx = dict(explained_by="haplotype", explained_rel=res["explained_rel"], hap_ed=res["hap_ed"], ref_ed=res["ref_ed"],
                                  flank_ed=res["flank_ed"], hap_note=res["note"])
                    else:
                        hx = dict(explained_by="proximity", explained_rel="", hap_ed="", ref_ed="", flank_ed="", hap_note=res["note"])
                row = dict(case=c.case, species=c.species, bin=c.label, r=c.r, form=c.form, bg=c.bg, seed=c.seed, af=arm_af, mode=arm_mode,
                           id=r["id"], contig=r["contig"], pos=r["pos"], end=r["end"], type=r["type"], size=size,
                           filter=r["filter"], filter_class=filter_class(r["filter"]), support=r["support"], id_median=r["id_median"],
                           n_reads=len(names), cls=cls, host_pos=hp,
                           background=(is_background(r["type"], hp, bgr) if bgr is not None else np.nan),
                           rel_diff_dist=ddist, rel_diff_kind=dkind,
                           strain_explained=explained, rel_bins=rel_bins, rel_ani_min=rel_ani_min,
                           same_strain=same_strain(cls, explained, rel_ani_min),
                           giant=giant, tail_max_kb=tail_kb, status_strict=st_s.get(r["id"], "not_scored"), status_lowid=st_l.get(r["id"], "not_scored"))
                ref = (reference_difference(r["contig"], r["pos"], r["end"], origin[0], origin[1])
                       if origin is not None and cls == "host_only" else dict.fromkeys(REF_COLS, np.nan))
                row.update(ref)
                row["_caller"] = caller
                row["_hx"] = dict(hx, explained_prox=explained_prox)
                recs.append(row)
        rdf_all = pd.DataFrame(recs)
        if len(rdf_all):
            rdf_all["rclass"] = [record_class(x) for _, x in rdf_all.iterrows()]
            rdf_all["caller"] = rdf_all.pop("_caller")             # the last columns: the pre-2026-10-12 columns read as before
            hxs = rdf_all.pop("_hx")
            for k in ("explained_by", "explained_rel", "hap_ed", "ref_ed", "flank_ed", "hap_note", "explained_prox"):
                rdf_all[k] = [h[k] for h in hxs]
        rec_rows += rdf_all.to_dict("records")
        rdf = rdf_all[rdf_all.caller == "Finddel"].copy() if len(rdf_all) else rdf_all

        # truth rows: every caller, strict + lowid; donor_in_mixture from the case truth
        tr = pd.read_csv(os.path.join(cd, "truth.tsv"), sep="\t", keep_default_na=False)
        dim = {(str(t.contig), int(t.start), str(t.type)): dim_label(t.get("donor_in_mixture", "")) for _, t in tr.iterrows()}
        for mt, run in ((ms, "strict"), (ml, "lowid")):
            for _, t in mt[mt.case == c.case].iterrows():
                truth_rows.append(dict(case=c.case, species=c.species, bin=c.label, r=c.r, form=c.form, bg=c.bg, seed=c.seed, af=arm_af, mode=arm_mode,
                                       caller=t.caller, run=run, type=t.type, size=t["size"], start=t.start,
                                       donor_in_mixture=dim.get((str(t.contig), int(t.start), str(t.type)), "none"),
                                       status=t.status, call_id=t.call_id))
        n_unl = 0
        if c.form == "F3" and os.path.exists(os.path.join(mixd, "truth_lift.tsv")):
            tl = pd.read_csv(os.path.join(mixd, "truth_lift.tsv"), sep="\t", keep_default_na=False)
            for _, t in tl[tl.lift_class != "liftable"].iterrows():
                n_unl += 1
                for run in ("strict", "lowid"):
                    truth_rows.append(dict(case=c.case, species=c.species, bin=c.label, r=c.r, form=c.form, bg=c.bg, seed=c.seed, af=arm_af, mode=arm_mode,
                                           caller="all", run=run, type=t["type"], size=t["size"], start=t.start,
                                           donor_in_mixture=dim_label(t.get("donor_in_mixture", "")),
                                           status=t.lift_class, call_id=""))

        # the combined-isolate truth of this case (step 8)
        iso_cols = {}
        if iso is not None and c.form in it.ISO_FILES:
            ir, iso_cols = isolate_case_rows(c, mixd, iso, dict(case=c.case, species=c.species, bin=c.label, r=c.r, form=c.form, bg=c.bg,
                                                                 seed=c.seed, af=arm_af, mode=arm_mode))
            iso_rows += ir

        # summary row
        fs = ms[(ms.case == c.case) & (ms.caller == "Finddel")]
        fl = ml[(ml.case == c.case) & (ml.caller == "Finddel")]
        row = dict(case=c.case, group=c.group, species=c.species, bin=c.label, r=c.r, form=c.form, bg=c.bg, seed=c.seed, af=arm_af, mode=arm_mode,
                   n_truth=len(fs), n_unliftable=n_unl, TP=int((fs.status == "TP").sum()), partial=int((fs.status == "partial").sum()),
                   FN=int((fs.status == "FN").sum()), recall_strict=recall(fs.status), recall_lowid=recall(fl.status),
                   n_records=len(rdf), bg_arm=bg_state.get((c.species, int(c.seed)), "missing"))
        dimap = dim
        for k in ("True", "False", "none"):
            sel = [dimap.get((str(x.contig), int(x.start), str(x.type)), "none") == k for _, x in fs.iterrows()]
            sel_l = [dimap.get((str(x.contig), int(x.start), str(x.type)), "none") == k for _, x in fl.iterrows()]
            row[f"recall_strict_dim_{k}"] = recall(fs.status[sel]) if any(sel) else np.nan
            row[f"recall_lowid_dim_{k}"] = recall(fl.status[sel_l]) if any(sel_l) else np.nan
        row["truth_filtered"] = truth_filtered(fs, fl)
        if len(rdf):
            row.update(precision_readings(rdf))
            row["n_reference_difference"] = int(_is_true(rdf.reference_difference).sum())
            row["n_same_strain"] = int(_is_true(rdf.same_strain).sum())
            for k in RCLASSES + sorted({x for x in rdf.rclass if x.startswith("nonTP_")}):
                row[f"rc_{k}"] = int((rdf.rclass == k).sum())
            for k in ("host_only", "rel_only", "rel_mixed", "bg_only", "bg_mixed", "unknown"):
                row[f"n_{k}"] = int((rdf.cls == k).sum())
            ro = rdf[rdf.cls == "rel_only"]
            for ex, lab in ((True, "explained"), (False, "unexplained")):
                for fc in ("PASS", "LOW_IDENTITY", "other"):
                    row[f"rel_only_{lab}_{fc}"] = int(((ro.strain_explained == ex) & (ro.filter_class == fc)).sum())
            idm = pd.to_numeric(ro.id_median, errors="coerce").dropna()
            row["rel_only_id_median"] = round(float(idm.median()), 5) if len(idm) else np.nan
            row["rel_only_id_p25"] = round(float(idm.quantile(0.25)), 5) if len(idm) else np.nan
            row["n_background"] = int((rdf.background == True).sum())                # noqa: E712
            row["n_giant"] = int(rdf.giant.sum())
        for stg in ("big-events", "extend", "refine"):
            w, kb = stage(cd, stg)
            row[f"{stg}_wall_s"], row[f"{stg}_rss_kb"] = w, kb
        if len(rdf):
            row.update({k: v for k, v in caller_precision_columns(rdf, "Finddel").items() if k.endswith("_pass")})
        for caller in sorted(set(ms.caller) - {"Finddel"}):
            row[f"{caller}_recall"] = recall(ms[(ms.case == c.case) & (ms.caller == caller)].status)
            row[f"{caller}_precision_strict"] = precision(cs[(cs.case == c.case) & (cs.caller == caller)].status)
            row.update(caller_precision_columns(rdf_all[rdf_all.caller == caller] if len(rdf_all) else rdf_all, caller))
        row.update(iso_cols)
        sum_rows.append(row)

    R, T, S = pd.DataFrame(rec_rows), pd.DataFrame(truth_rows), pd.DataFrame(sum_rows)
    R.to_csv(os.path.join(out, "strain_records.tsv"), sep="\t", index=False)
    T.to_csv(os.path.join(out, "strain_truth.tsv"), sep="\t", index=False)
    S.to_csv(os.path.join(out, "strain_summary.tsv"), sep="\t", index=False)
    I = pd.DataFrame(iso_rows)
    if len(I):
        I.to_csv(os.path.join(out, "strain_isolate_truth.tsv"), sep="\t", index=False)
        pk = ["species", "rel_bins", "form", "size_bin", "caller"]
        P = it.pooled_table(I, "lowid").merge(it.pooled_table(I, "strict")[pk + ["TP", "recall"]].rename(columns={"TP": "TP_pass", "recall": "recall_pass"}),
                                              on=pk, how="left")
        P.to_csv(os.path.join(out, "isolate_recall.tsv"), sep="\t", index=False)
        with open(os.path.join(out, "isolate_recall.md"), "w") as fh:
            fh.write("# Combined-isolate recall (any FILTER; TP_pass / recall_pass = the strict run)\n\n" + isolate_recall_md(P))
    S = S.fillna({c: 0 for c in S.columns if c.startswith("rc_")})
    key = ["species", "bin", "r", "form", "bg", "af", "mode"]
    pd.set_option("display.width", 250)
    tabs = [("recall and precision, strict | lowid (seeds averaged)",
             ["recall_strict", "recall_lowid", "truth_filtered", "precision_strict", "precision_lowid", "precision_host",
              "precision_strain995", "precision_host_lowid", "precision_strain995_lowid", "precision_hostref", "precision_hostref_lowid", "n_unliftable", "n_pass_unscored"]),
            ("record classes per case (seeds averaged)",
             ["n_records"] + [c for c in S.columns if c.startswith("rc_")] + ["n_giant"]),
            ("strata and cost", ["recall_strict_dim_True", "recall_strict_dim_False", "rel_only_explained_PASS",
                                 "rel_only_unexplained_PASS", "rel_only_explained_LOW_IDENTITY", "n_bg_only", "extend_wall_s"]),
            ("combined-isolate recall: any FILTER | PASS; competitors (seeds averaged)",
             ["iso_n_truth", "iso_n_unliftable", "iso_recall_any", "iso_recall_seen_any", "iso_recall_pass"]
             + [c for c in S.columns if c.startswith("iso_") and c.endswith("_recall") and c != "iso_recall"])]
    for title, cols in tabs:
        cols = [c for c in cols if c in S.columns]
        print(f"\n== {title}")
        print(S.groupby(key)[cols].mean().round(3).to_string())
    for w in bg_warn:
        print(w)
    print(f"\n-> {out}/strain_records.tsv ({len(R)}), strain_truth.tsv ({len(T)}), strain_summary.tsv ({len(S)})"
          + (f", strain_isolate_truth.tsv ({len(I)}), isolate_recall.tsv / .md" if len(I) else ""))
    if len(I):
        print("\n== combined-isolate recall, pooled (lowid = any FILTER)")
        print(pd.read_csv(os.path.join(out, "isolate_recall.tsv"), sep="\t").to_string(index=False))


if __name__ == "__main__":
    main()
