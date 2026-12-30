"""Score every caller's VCF against the simulated truth: precision, recall, F1, stratified (bench-eval skill).

Usage:
  python bench/evaluate.py --manifest manifest.tsv --run grid_v1 --out-dir DIR [--repeats repeats.tsv]
         [--caller name=relative/path.vcf ...] [--min-size 50]

manifest.tsv (tab, header): case_dir  set  af  depth  seed  [events]; each case_dir holds truth.tsv (bench/simulate.py,
1-based: INS start = end = base before the insertion; DEL / REP / INV start = first affected base, end = last) and the
caller VCFs (default map below, relative to case_dir).

Matching (per truth event, per caller; all coordinates 1-based, VCF POS of a DEL / REP / INV is the base BEFORE the
event = truth.start - 1, an INS POS is truth.start):
  tol           = max(500, 0.1 x truth size)
  candidate     = same contig, |POS - truth_pos| <= tol, and for DEL / REP / INV also |END - truth_end| <= tol;
                  a one-sided call (BND, or any record without a size) is a single breakpoint and matches whichever
                  of the truth event's two breakpoints it lies at
  DUP truth     = (simulate_is_family.py --dup-events) [start, end] duplicated in tandem; a DUP call of that interval or
                  an INS of its size at start - 1 or at end describes the same haplotype (hl S S hr) and is its type
  TP            = candidate of the SAME type whose size ratio min/max >= 0.7 (REP: deleted AND inserted sizes) AND
                  whose breakpoints lie within --tp-tol (50 bp) of the truth's (both breakpoints of a two-sided call)
  partial       = candidate at the right place (within --tp-tol) without a usable size: BND (one-sided breakpoint), a
                  Finddel record with FILTER LOWER_BOUND, a symbolic call without SVLEN; and, for REP truth, a
                  competitor DEL or INS at the site (no competitor reports replacements). Detected but unresolved:
                  never TP, never FP.
  imprecise     = a call that would be TP or partial but has a breakpoint more than --tp-tol from the truth's (still
                  within tol): the event is seen, the breakpoint is wrong (shuai 2026-09-23: a breakpoint farther
                  than 50 bp from the truth is not a correct call); counts against precision like mistyped
  mistyped      = candidate of another type, or right type with size ratio < 0.7, or a leftover call next to a
                  truth event the caller did NOT report as TP
  duplicate     = leftover call next to a truth event the caller already reported as TP: a second record of the
                  same event (BND or LOWER_BOUND remainder beside a complete INS, one deletion from CIGAR reads and
                  again from split reads)
  FP            = a call with no truth breakpoint of any type within max(500, 0.1 x call size) of its POS or END
  circle_junction = (simulate_is_family.py circle set, truth column `circle` > 0 or type CIRC) a call that describes the
                  junction of a circulating element present in the reference, [start, end] with an att core of `att`
                  bp: a one-sided call oriented R within [end - tp_tol, end + att + tp_tol] (the circle's reads run
                  off the element's end through the core into its start) or oriented L within [start - att - tp_tol,
                  start + tp_tol], or a DUP of [start, end]. A real adjacency of a molecule that is not the
                  chromosome: taken out before matching, never TP, never counted against precision.
Each call is used once (the closest truth event wins).  Precision_strict = TP / (TP + imprecise + mistyped +
duplicate + FP) is the headline (every record the user sees counts); precision_lenient = TP / (TP + FP) and
precision_dedup = TP / (TP + imprecise + mistyped + FP) are also written.  Recall = TP / n_truth; F1 uses precision_strict.

Records kept: FILTER PASS for every caller, plus LOWER_BOUND (an unresolved size is still a detection, scored
partial) and WEAK_CLOSURE (a complete insert whose two extended tails overlap by less than 1 kb: the sequence is
there and is scored like any other call; shuai 2026-09-18) for Finddel; size >= min_size (50 bp) except BND (size
unknown; a REP by the larger of its replaced interval and its insert, and a REP whose replaced interval is below
min_size while its insert is not is matched to an INS truth event by its insert's size).  SVIM is not filtered on QUAL
(its true calls score as low as 7 at 20x).

Outputs in --out-dir:  <run>_matches.tsv (one row per truth event x caller: source data for recall),
<run>_calls.tsv (one row per call: status, repeat kind at the call: source data for precision),
<run>_metrics.tsv (caller x stratum: n_truth, TP, partial, FN, FP, imprecise, mistyped, duplicate, precision_strict,
precision_lenient, precision_dedup, recall, recall_detected, f1).  Strata: overall, type, size_bin (truth size; FPs binned by call size), af, depth, set.
"""
from __future__ import annotations

import argparse
import math
import os
import sys

import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402


DEFAULT_CALLERS = {
    "Finddel": "sim.finddel.vcf",
    "sniffles2": "tools/sniffles/sniffles_default.vcf",
    "sniffles2_besteffort": "tools/sniffles/sniffles_besteffort.vcf",
    "cuteSV": "tools/cutesv/cutesv.vcf",
    "SVIM": "tools/svim/variants.vcf",
}
SIZE_BINS = [(50, 500, "50-500"), (500, 2000, "500-2k"), (2000, 10000, "2k-10k"), (10000, 50000, "10k-50k"), (50000, float("inf"), ">50k")]
TWO_SIDED = ("DEL", "REP", "INV")


def caller_path(case_dir: str, rel: str) -> str:
    """<case_dir>/<rel>; a Finddel VCF (rel ends in a VCF suffix) is looked up under either spelling: a case written
    before the rename holds sim.findel.vcf, a new one sim.finddel.vcf (naming.resolve_vcf)."""
    return naming.resolve_vcf(os.path.join(case_dir, rel))


def size_bin(n: float) -> str:
    for lo, hi, lab in SIZE_BINS:
        if lo <= n < hi:
            return lab
    return "<50" if n < 50 else ">50k"


def norm_type(vt: str) -> str:
    vt = vt.split(":")[0]           # DUP:TANDEM / DUP:INT -> DUP
    return vt


def read_vcf(path: str, caller: str, min_size: int = 50) -> pd.DataFrame:
    """One row per record: contig, pos, end, type, size, has_size, filter, support, id, ins_size (REP)."""
    rows = []
    caller = naming.normalize_tool(caller)
    if not os.path.exists(path):
        return pd.DataFrame(columns=["contig", "pos", "end", "type", "size", "ins_size", "has_size", "filter", "support", "id", "side", "ins_seq", "ins_equiv"])
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 8:
            continue
        info = {}
        for kv in f[7].split(";"):
            if not kv:
                continue
            k, _, v = kv.partition("=")
            info[k] = v if _ else "1"
        vt = norm_type(info.get("SVTYPE", ""))
        if not vt:
            continue
        pos = int(f[1])
        filt = f[6] if f[6] else "PASS"
        flags = set(filt.split(";"))
        keep = flags <= ({"PASS", "LOWER_BOUND", "WEAK_CLOSURE"} | KEEP_EXTRA) if caller == naming.TOOL else flags <= {"PASS", "."}
        if not keep:
            continue
        has_size = True
        size = 0
        if vt == "BND":
            size = int((info.get("PARTIAL_R") or info.get("PARTIAL_L") or "0").split(",")[0] or 0)
            has_size = False
        else:
            try:
                size = abs(int(str(info.get("SVLEN", "0")).split(",")[0]))
            except ValueError:
                size = 0
            if vt == "REP" and "END" in info:
                # the replaced interval, independent of the SVLEN convention (SVLEN follows the REF/ALT
                # difference for sequenced replacements since M67; the scorer's size stays the interval)
                size = abs(int(info["END"]) - pos)
            if size == 0 and "END" in info and vt in TWO_SIDED + ("DUP",):
                size = abs(int(info["END"]) - pos)
            if size == 0 and vt == "INS" and not f[4].startswith("<"):
                size = max(len(f[4].split(",")[0]) - len(f[3]), 0)
            if size == 0:
                has_size = False
        if "LOWER_BOUND" in flags or "LOWER_BOUND" in info:
            has_size = False
        ins_size = None
        if vt == "REP":
            try:
                ins_size = int(info.get("INSLEN", "0"))
            except ValueError:
                ins_size = None
        end = int(info["END"]) if "END" in info and vt in TWO_SIDED + ("DUP",) else pos
        sup = info.get("SUPPORT", info.get("RE", info.get("SUPPORT_READS", "")))
        try:
            sup = int(str(sup).split(",")[0])
        except ValueError:
            sup = None
        # a REP is kept by the larger of its two sides: the replaced interval (END - POS, the DEL side the matching
        # uses) and the insert (INSLEN, or the REF / ALT length difference). Sized by END - POS alone, a REP whose
        # replaced interval is a few bases but whose insert is long was dropped below min_size and its truth event
        # counted FN (strain_v1 kpn 1225161: truth INS 8 kb written PASS REP 1225161-1225162, INSLEN 8,003).
        alt_diff = 0
        if vt == "REP" and not f[4].startswith("<") and set(f[4].split(",")[0].upper()) <= set("ACGTN"):
            alt_diff = abs(len(f[4].split(",")[0]) - len(f[3]))
        keep_size = max(size, ins_size or 0, alt_diff) if vt == "REP" else size
        if has_size and keep_size < min_size and vt != "BND":
            continue
        # such a REP (replaced interval below the size floor, insert above it) is at this resolution an insertion of
        # its insert: _classify matches it to an INS truth event by the insert's size
        ins_equiv = bool(vt == "REP" and has_size and size < min_size and keep_size >= min_size)
        # the inserted bases of a sequence-resolved insertion (REF = the anchor base, ALT = anchor + insert), for the
        # left-alignment of insertions (_normalize); a symbolic or partial ALT has none
        alt0 = f[4].split(",")[0]
        ins_seq = (alt0[len(f[3]):].upper() if vt == "INS" and has_size and len(f[3]) == 1 and alt0[:1].upper() == f[3][:1].upper()
                   and not alt0.startswith("<") and set(alt0.upper()) <= set("ACGTN") else "")
        rows.append(dict(contig=f[0], pos=pos, end=end, type=vt, size=size, ins_size=ins_size, has_size=has_size,
                         filter=filt, support=sup, id=f[2], side=_side(info, f[4]), ins_seq=ins_seq, ins_equiv=ins_equiv))
    return pd.DataFrame(rows, columns=["contig", "pos", "end", "type", "size", "ins_size", "has_size", "filter", "support", "id", "side", "ins_seq", "ins_equiv"])


def _side(info: dict, alt: str) -> str:
    """R = the reads leave the reference after POS, L = they enter it at POS; '' when the record does not say. Finddel
    writes ONE_SIDED; a VCF breakend says it by where the bracket stands (t[p[ / t]p] = R, ]p]t / [p[t = L) or where
    the dot of a single breakend stands (t. = R, .t = L)."""
    if info.get("ONE_SIDED") in ("R", "L"):
        return info["ONE_SIDED"]
    alt = alt.split(",")[0]
    if not alt or alt.startswith("<"):
        return ""
    if alt[0] in "[]" or alt.startswith("."):
        return "L"
    if "[" in alt or "]" in alt or alt.endswith("."):
        return "R"
    return ""


def read_truth(path: str) -> pd.DataFrame:
    t = pd.read_csv(path, sep="\t")
    t["type"] = t["type"].astype(str)
    # an insertion keeps its inserted sequence for the left-alignment (_normalize); other rows drop it
    t["ins_seq"] = [str(q).upper() if ty == "INS" and isinstance(q, str) else "" for q, ty in zip(t["seq"], t["type"])] if "seq" in t.columns else ""
    t = t.drop(columns=["seq"], errors="ignore")
    # VCF-style breakpoints: POS = base before a DEL / REP / INV, = the INS base itself
    t["bp_pos"] = [int(s) if ty == "INS" else int(s) - 1 for s, ty in zip(t.start, t["type"])]
    t["bp_end"] = [int(s) if ty == "INS" else int(e) for s, e, ty in zip(t.start, t.end, t["type"])]
    t["ev_size"] = [max(int(sz), int(i) if pd.notna(i) else 0) for sz, i in zip(t["size"], t.get("ins_size", [0] * len(t)))]
    return t


def split_singletons(truth: pd.DataFrame):
    """(truth without the singleton rows, [(contig, bp_pos)] of the singleton rows). A singleton row
    (simulate_is_family.py --singletons, column `singleton` = 1) is an insertion carried by ONE read: no event to
    recall, but a site where a record with >= 2 reads is manufactured support (2678_C 485993)."""
    if "singleton" not in truth.columns:
        return truth, []
    sing = truth[truth["singleton"] == 1]
    return truth[truth["singleton"] != 1].copy(), [(str(c), int(p)) for c, p in zip(sing.contig, sing.bp_pos)]


def split_circles(truth: pd.DataFrame):
    """(truth without the CIRC rows, [(contig, start, end, att)] of every circulating element present in the
    reference: a DEL whose `circle` > 0 and a CIRC row (simulate_is_family.py --circle-only: circulating, never
    excised, no event to recall)."""
    if "circle" not in truth.columns:
        return truth, []
    att = truth["att"] if "att" in truth.columns else pd.Series(0, index=truth.index)
    sel = (truth["type"] == "CIRC") | ((truth["type"] == "DEL") & (truth["circle"].astype(float) > 0))
    sites = [(str(c), int(s_), int(e_), int(a_)) for c, s_, e_, a_ in zip(truth.contig[sel], truth.start[sel], truth.end[sel], att[sel])]
    return truth[truth["type"] != "CIRC"].copy(), sites


def at_circle_junction(c, sites, tol: int = 50) -> bool:
    """A call that describes the end -> start junction of a circulating element of the reference (see the docstring:
    circle_junction)."""
    for contig, s_, e_, att in sites:
        if c["contig"] != contig:
            continue
        pos = int(c["pos"])
        if c["type"] == "BND" or not c["has_size"]:
            if c.get("side") == "R" and e_ - tol <= pos <= e_ + att + tol:
                return True
            if c.get("side") == "L" and s_ - att - tol <= pos <= s_ + tol:
                return True
        if c["type"] == "DUP" and abs(pos - (s_ - 1)) <= att + tol and abs(int(c["end"]) - e_) <= att + tol:
            return True
    return False


def _ratio(a, b) -> float:
    if not a or not b:
        return 0.0
    return min(a, b) / max(a, b)


def _classify(call, t, caller: str) -> str:
    """TP / partial / mistyped for a call that lies at the truth event's breakpoints."""
    tt, ct = t["type"], call["type"]
    if ct == "BND" or not call["has_size"]:
        return "partial"
    if tt == "REP":
        if ct == "REP":
            ok = _ratio(call["size"], int(t["size"])) >= 0.7 and _ratio(call["ins_size"] or 0, int(t["ins_size"])) >= 0.7
            return "TP" if ok else "mistyped"
        if naming.normalize_tool(caller) != naming.TOOL and ct in ("DEL", "INS"):
            return "partial"            # no competitor reports replacements: half of the event is a detection
        return "mistyped"
    if tt == "INS" and ct == "REP" and bool(call.get("ins_equiv", False)):
        # a REP whose replaced interval is below the size floor and whose insert is above it (read_vcf): the insertion
        # of its insert, sized by the insert
        return "TP" if _ratio(call["ins_size"] or 0, int(t["ev_size"])) >= 0.7 else "mistyped"
    if tt == "DUP" and ct == "INS":
        # a tandem duplication and the insertion of its segment at either end are one haplotype (hl S S hr)
        return "TP" if _ratio(call["size"], int(t["ev_size"])) >= 0.7 else "mistyped"
    if ct != tt:
        return "mistyped"
    return "TP" if _ratio(call["size"], int(t["ev_size"])) >= 0.7 else "mistyped"


TP_TOL = 50      # a TP / partial call's breakpoints lie within this many bases of the truth's (shuai 2026-09-23)
KEEP_EXTRA = set()     # extra Finddel FILTER flags kept by --keep-filter (e.g. LOW_IDENTITY: the susan / run2 reporting convention)


def match_case(truth: pd.DataFrame, calls: pd.DataFrame, caller: str, tp_tol: int = TP_TOL):
    """-> (per-truth rows, per-call status list)."""
    caller = naming.normalize_tool(caller)
    status = ["unassigned"] * len(calls)
    rows = []
    calls = calls.reset_index(drop=True)
    rank = {"TP": 0, "partial": 1, "imprecise": 2, "mistyped": 3}
    # Three passes, TP first: a truth event may only take a call as `partial` or `mistyped` once no truth event can
    # take it as TP. Truth by truth, the first of two truth events at ONE site (a DEL allele and a REP allele of
    # the same segment, two INS alleles at one position) took the other allele's exact record as `mistyped` and
    # left that allele FN, and which allele came first decided the score (2026-09-23, the overlap grid).
    # Within a pass the assignment is global by distance (2026-09-23, the cells stress test: deletions of different
    # cells overlap, so two truth events can lie within each other's tolerance): every (truth, call) pair of the
    # pass's verdict is collected and the closest pairs are taken first while both sides are free. Truth by truth,
    # an event whose own record was missing took its overlapping neighbour's exact record as TP and left the
    # neighbour FN.
    matched = {}     # truth index -> (rank, distance, call index, verdict)
    for level in (0, 1, 2, 3):
        cands = []       # (distance, truth index, call index, verdict)
        for ti, t in truth.iterrows():
            if ti in matched:
                continue
            tol = max(500, 0.1 * float(t["ev_size"]))
            for i, c in calls.iterrows():
                if status[i] != "unassigned" or c["contig"] != t["contig"]:
                    continue
                # a one-sided call is ONE breakpoint and describes the event from whichever side its reads saw: a BND
                # at the right breakpoint of a replacement detects it exactly as a BND at the left one does, and was
                # scored `mistyped` for sitting END - POS away from bp_pos (grid v3 main_af0.2_d10_s1 findel_BND_3 at
                # 355187, the right breakpoint of REP 350187-355186, whose 3,002 bp tail IS its inserted sequence)
                one_sided = c["type"] == "BND" or not c["has_size"]
                d1 = abs(int(c["pos"]) - int(t["bp_pos"]))
                raw = t.get("pos_raw")
                if raw is not None and not pd.isna(raw):
                    d1 = min(d1, abs(int(c["pos"]) - int(raw)))     # the truth insertion as written (left_align_insertion)
                if one_sided:
                    d1 = min(d1, abs(int(c["pos"]) - int(t["bp_end"])), abs(int(c["end"]) - int(t["bp_end"])))
                if d1 > tol:
                    continue
                d2 = 0
                if t["type"] in TWO_SIDED + ("DUP",) and c["type"] in TWO_SIDED + ("DUP",):
                    d2 = abs(int(c["end"]) - int(t["bp_end"]))
                    if d2 > tol:
                        continue
                elif t["type"] == "DUP" and c["type"] == "INS":
                    d1 = min(d1, abs(int(c["pos"]) - int(t["bp_end"])))    # the segment inserted after its end
                    if d1 > tol:
                        continue
                elif t["type"] in TWO_SIDED and c["type"] == "INS" and t["type"] != "REP":
                    continue                # an INS near a deletion breakpoint is another event, not this one
                v = _classify(c, t, caller)
                if v in ("TP", "partial") and max(d1, d2) > tp_tol:
                    v = "imprecise"         # the event is seen, a breakpoint is wrong by more than tp_tol
                if rank[v] != level:
                    continue
                cands.append((d1, ti, i, v))
        for d1, ti, i, v in sorted(cands, key=lambda x: (x[0], x[1], x[2])):
            if ti in matched or status[i] != "unassigned":
                continue
            matched[ti] = (level, d1, i, v); status[i] = v
    circ = "circle" in truth.columns
    for ti, t in truth.iterrows():
        best = matched.get(ti)
        if best is None:
            rows.append(dict(caller=caller, contig=t["contig"], type=t["type"], start=int(t.start), end=int(t.end), size=int(t["ev_size"]),
                             size_bin=size_bin(int(t["ev_size"])), truth_af=float(t["af"]), status="FN", call_id="", call_type="",
                             call_size="", distance="", size_ratio="", **({"circle": t["circle"]} if circ else {})))
        else:
            _, d1, i, v = best
            c = calls.loc[i]
            rows.append(dict(caller=caller, contig=t["contig"], type=t["type"], start=int(t.start), end=int(t.end), size=int(t["ev_size"]),
                             size_bin=size_bin(int(t["ev_size"])), truth_af=float(t["af"]), status=v, call_id=c["id"], call_type=c["type"],
                             call_size=int(c["size"]), distance=d1, size_ratio=round(_ratio(int(c["size"]), int(t["ev_size"])), 3) if c["has_size"] else "",
                             **({"circle": t["circle"]} if circ else {})))
    # leftover calls: near a truth breakpoint the caller already reported as TP -> duplicate (a second record of the
    # same event: a BND or LOWER_BOUND remainder next to a complete INS, the same deletion from CIGAR and from split
    # reads); near a truth event that is not TP -> mistyped (wrong type or size); near nothing -> FP.  All three
    # count against precision_strict: the user sees every record.
    tp_truth = {(r["contig"], r["start"]) for r in rows if r["status"] == "TP"}
    for i, c in calls.iterrows():
        if status[i] != "unassigned":
            continue
        near = truth[(truth.contig == c["contig"])]
        close, dup = False, False
        for _, t in near.iterrows():
            # the tolerance is the TRUTH event's, as in the matching above: scaled with the CALL's size, an 85 kb
            # false deletion swallowed every truth breakpoint within 8.5 kb and was scored `mistyped` instead of FP
            # (round 12, the IS-family case)
            tol = max(500, 0.1 * float(t["ev_size"]))
            for p in (int(c["pos"]), int(c["end"])):
                if abs(p - int(t["bp_pos"])) <= tol or abs(p - int(t["bp_end"])) <= tol:
                    close = True
                    if (t["contig"], int(t.start)) in tp_truth:
                        dup = True
        status[i] = ("duplicate" if dup else "mistyped") if close else "FP"
    return rows, status


def restrict_to_contigs(calls: pd.DataFrame, contigs_txt: str) -> pd.DataFrame:
    """The calls whose contig is listed in contigs_txt (one name per line; --case-contigs). A missing or empty list is
    an error: the option says the case names its contigs, and silently scoring everything would hide that it did not."""
    if not os.path.exists(contigs_txt):
        raise SystemExit(f"--case-contigs: {contigs_txt} missing")
    keep = {c.strip() for c in open(contigs_txt) if c.strip()}
    if not keep:
        raise SystemExit(f"--case-contigs: {contigs_txt} is empty")
    if not len(calls):
        return calls
    return calls[calls["contig"].astype(str).isin(keep)].reset_index(drop=True)


def repeat_kind(rep: pd.DataFrame | None, contig: str, pos: int, end: int, tol: int = 500) -> str:
    if rep is None or not len(rep):
        return "unknown"
    r = rep[(rep.contig == contig) & (rep.start - tol <= max(pos, end)) & (rep.end + tol >= min(pos, end))]
    if not len(r):
        return "outside repeats"
    return str(r.iloc[0]["kind"])


def in_repeat(rep: pd.DataFrame | None, contig: str, start: int, end: int) -> str:
    """Does either breakpoint of a truth event lie inside an injected repeat feature?

    A breakpoint inside a repeat long enough to swallow a whole read cannot be placed on a copy by any caller: the
    honest answer there is a one-sided breakpoint, and a caller that reports the event anyway got the copy from the
    aligner's arbitrary choice. Reported as a stratum so the two regimes are not averaged into one number
    (shuai, 2026-09-18; grid seed 2's residual misses all sit in ONE 25 kb 2-copy feature)."""
    if rep is None or not len(rep):
        return "unknown"
    r = rep[rep.contig == contig]
    for bp in (start, end):
        if len(r[(r.start <= bp) & (r.end >= bp)]):
            return "yes"
    return "no"


def same_family(rep: pd.DataFrame | None, contig: str, pos: int, end: int, tol: int = 10) -> str:
    """Do BOTH breakpoints of a call lie inside repeat features of ONE family? That is the copy-to-copy artefact:
    a junction read of another genome's IS aligned to one copy, its tail landed on another, and the interval
    between the copies was reported as a deletion (susan2 3366_C, 85 kb, 2026-09-21)."""
    if rep is None or not len(rep) or "family" not in rep.columns:
        return "unknown"
    r = rep[rep.contig == contig]
    fams = []
    for bp in (pos, end):
        # a DEL's POS is the base BEFORE the interval and its END the last base of it, so a breakpoint that sits
        # exactly at a copy's edge is one base outside the feature: tolerate `tol` bases
        hit = r[(r.start - tol <= bp) & (r.end + tol >= bp)]
        if not len(hit):
            return "no"
        fams.append(set(hit["family"]))
    return "yes" if fams[0] & fams[1] and pos != end else "no"


def metrics_table(matches: pd.DataFrame, calls: pd.DataFrame, run: str) -> pd.DataFrame:
    out = []
    strata = [("overall", None), ("type", "type"), ("size_bin", "size_bin"), ("af", "af"), ("depth", "depth"), ("set", "set"), ("in_repeat", "in_repeat"),
              ("seed", "seed")]
    for caller in sorted(matches.caller.unique()):
        m = matches[matches.caller == caller]
        c = calls[calls.caller == caller]
        for kind, col in strata:
            if col is not None and (col not in m.columns or col not in c.columns):
                continue        # a table written before this stratum existed
            groups = [("all", m, c)] if col is None else [(str(v), m[m[col].astype(str) == str(v)], c[c[col].astype(str) == str(v)])
                                                            for v in sorted(m[col].astype(str).unique(), key=lambda x: (len(x), x))]
            for name, mm, cc in groups:
                tp = int((mm.status == "TP").sum()); partial = int((mm.status == "partial").sum()); n = len(mm)
                fp = int((cc.status == "FP").sum()); mis = int((cc.status == "mistyped").sum()); dup = int((cc.status == "duplicate").sum())
                imp = int((cc.status == "imprecise").sum())
                cj = int((cc.status == "circle_junction").sum())
                ps = tp / (tp + imp + mis + dup + fp) if tp + imp + mis + dup + fp else float("nan")
                pl = tp / (tp + fp) if tp + fp else float("nan")
                pd_ = tp / (tp + imp + mis + fp) if tp + imp + mis + fp else float("nan")     # duplicates of a TP not counted
                rc = tp / n if n else float("nan")
                f1 = 2 * ps * rc / (ps + rc) if (ps + rc) and not math.isnan(ps) and not math.isnan(rc) else float("nan")
                out.append(dict(run=run, caller=caller, stratum_kind=kind, stratum=name, n_truth=n, TP=tp, partial=partial, FN=n - tp - partial,
                                FP=fp, imprecise=imp, mistyped=mis, duplicate=dup, circle_junction=cj, precision_strict=round(ps, 4) if not math.isnan(ps) else "",
                                precision_lenient=round(pl, 4) if not math.isnan(pl) else "",
                                precision_dedup=round(pd_, 4) if not math.isnan(pd_) else "", recall=round(rc, 4) if not math.isnan(rc) else "",
                                recall_detected=round((tp + partial) / n, 4) if n else "", f1=round(f1, 4) if not math.isnan(f1) else ""))
    return pd.DataFrame(out)


def left_align(ref: str, start: int, end: int, limit: int = 50000) -> tuple[int, int]:
    """VCF left-alignment of a deleted interval [start, end] (1-based closed) on `ref`.

    Inside a tandem array WHICH copies are missing is not decided by any read: a 300 bp deletion in a 60 bp x 60
    array has 55 equivalent placements, and the simulator's cut point is one of them while a caller reports
    another (grid v3 seed 1: truth 743248, Finddel 740961, both describing the same donor sequence). Scoring those
    as false positives measures a coordinate convention, not detection, so both sides are shifted as far left as
    the reference allows before they are compared - what bcftools norm does to a VCF."""
    n = 0
    while start > 1 and n < limit and ref[start - 2] == ref[end - 1]:
        start -= 1; end -= 1; n += 1
    return start, end


def left_align_insertion(ref: str, pos: int, seq: str, limit: int = 50000) -> int:
    """VCF left-alignment of an insertion of `seq` after base `pos` (1-based) on `ref`: while the base before the
    insertion equals the insert's last base, the insertion slides one base left (the insert rotates). An insertion
    flanked by a direct repeat - an att core or a target-site duplication O of an integrated element, the carrier
    reading hl O body O hr - is "body O after O" and "O body before O" at once, up to |O| bp apart (the prophage
    set's 100 bp cores); a caller anchoring at the R junction and the truth at the L junction describe one
    haplotype, so both are shifted as far left as the reference allows, what bcftools norm does."""
    n, L = 0, len(seq)
    # one base at a time with the insert rotating: at step n the insert's last base is seq[-1 - n mod L]
    while L and pos >= 1 and n < limit and ref[pos - 1].upper() == seq[L - 1 - (n % L)]:
        pos -= 1; n += 1
    return pos


def _normalize(df: pd.DataFrame, ref: str, cols: tuple[str, str], types=("DEL", "REP")) -> pd.DataFrame:
    if not ref or not len(df):
        return df
    a, b = cols
    for i in df.index:
        if str(df.at[i, "type"]) == "INS" and "ins_seq" in df.columns and isinstance(df.at[i, "ins_seq"], str) and df.at[i, "ins_seq"]:
            p = int(df.at[i, a])
            if 1 <= p <= len(ref):
                q = left_align_insertion(ref, p, df.at[i, "ins_seq"])
                if q != p:
                    # the position as written is kept beside the left-aligned one: a caller that writes a symbolic
                    # <INS> cannot be left-aligned and is matched against it (match_case)
                    if "pos_raw" not in df.columns:
                        df["pos_raw"] = pd.NA
                    df.at[i, "pos_raw"] = p
                df.at[i, a], df.at[i, b] = q, q
            continue
        if str(df.at[i, "type"]) not in types:
            continue
        s, e = int(df.at[i, a]), int(df.at[i, b])
        if e <= s or e > len(ref):
            continue
        ns, ne = left_align(ref, s + 1, e)      # the stored value is the base BEFORE the deleted interval
        df.at[i, a], df.at[i, b] = ns - 1, ne
    return df


def _load_ref(path: str) -> str:
    seq = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if seq: break
                continue
            seq.append(line.strip())
    return "".join(seq).upper()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True); ap.add_argument("--run", required=True); ap.add_argument("--out-dir", required=True)
    ap.add_argument("--repeats", help="repeats.tsv of bench/add_repeats.py (repeat kind at each call)")
    ap.add_argument("--caller", action="append", default=[], help="name=relative_vcf_path (default: Finddel, sniffles2, sniffles2_besteffort, cuteSV, SVIM)")
    ap.add_argument("--min-size", type=int, default=50)
    ap.add_argument("--keep-filter", action="append", default=[], help="also keep Finddel records carrying this FILTER flag (repeatable; e.g. LOW_IDENTITY)")
    ap.add_argument("--truth-file", default="truth.tsv", help="the truth table's name inside each case_dir (a manifest column `truth_file` overrides it per case)")
    ap.add_argument("--tp-tol", type=int, default=TP_TOL, help="a TP / partial call's breakpoints must lie within this many bases of the truth's (default 50)")
    ap.add_argument("--case-contigs", action="store_true",
                    help="score only the records whose CHROM is listed in <case_dir>/contigs.txt (every caller; the strain set's F2 / F3 "
                         "references hold the relatives' whole genomes, where a competitor's calls would be FP by construction; Finddel "
                         "analyses those contigs alone already)")
    a = ap.parse_args()
    callers = dict(DEFAULT_CALLERS)
    for spec in a.caller:
        n, p = spec.split("=", 1); callers[naming.normalize_tool(n)] = p
    KEEP_EXTRA.update(a.keep_filter)
    man = pd.read_csv(a.manifest, sep="\t")
    rep = pd.read_csv(a.repeats, sep="\t") if a.repeats else None
    rep_cache = {}; ref_cache = {}
    # A caller that produced NO output anywhere was not part of this run (e.g. a run made before it was added) and
    # is dropped; a caller that produced output for SOME cases and not others is a tool failure and is scored as
    # all-FN for the cases it failed, as before - the two must not be confused.
    present = {n for n, rel in callers.items()
               if any(os.path.exists(caller_path(d, rel)) for d in man["case_dir"])}
    for n in sorted(set(callers) - present):
        print(f"{n}: no output in any case, not scored", file=sys.stderr)
    callers = {n: rel for n, rel in callers.items() if n in present}
    all_matches, all_calls = [], []
    for _, case in man.iterrows():
        d = case["case_dir"]
        # the truth file: the manifest's per-case `truth_file` column, else --truth-file (default truth.tsv); a
        # second truth of the same cases (the strain set's isolate_truth.tsv, 2026-11-03) is scored as its own run
        tname = case.get("truth_file", "")
        tname = tname if isinstance(tname, str) and tname else a.truth_file
        tpath = os.path.join(d, tname)
        if not os.path.exists(tpath):
            print(f"skip {d}: no {tname}", file=sys.stderr); continue
        truth = read_truth(tpath)
        # singleton truth rows (simulate_is_family.py --singletons: an insertion carried by ONE read) are no event to
        # recall; they mark sites where a record with >= 2 reads is manufactured support (2678_C 485993). They leave
        # the truth table and every call within tp_tol of one is flagged `at_singleton` in the calls table.
        truth, sing_pos = split_singletons(truth)
        # circulating elements (the circle set): CIRC rows are no event; calls at a circle's junction are taken out
        truth, circ_sites = split_circles(truth)
        # left-align deletions on both sides before matching (see left_align): one reference per case, cached
        refseq = ""
        rp = case.get("ref", "")
        if isinstance(rp, str) and rp and os.path.exists(rp):
            if rp not in ref_cache:
                ref_cache[rp] = _load_ref(rp)
            refseq = ref_cache[rp]
        truth = _normalize(truth, refseq, ("bp_pos", "bp_end"))
        # per-case repeat annotation: with one repeat layout per seed (bench/run_sim_grid.sh) a single global
        # repeats.tsv would be wrong for two thirds of the grid; --repeats stays the fallback.
        crep = rep
        if isinstance(case.get("repeats", ""), str) and case.get("repeats", ""):
            if case["repeats"] not in rep_cache:
                rep_cache[case["repeats"]] = pd.read_csv(case["repeats"], sep="\t") if os.path.exists(case["repeats"]) else rep
            crep = rep_cache[case["repeats"]]
        meta = dict(case=os.path.basename(d.rstrip("/")), set=case.get("set", ""), af=case.get("af", ""), depth=case.get("depth", ""), seed=case.get("seed", ""))
        for caller, rel in callers.items():
            vpath = caller_path(d, rel)
            if not os.path.exists(vpath):
                print(f"missing {vpath}: {caller} failed on this case, scored as no calls", file=sys.stderr)
            calls = _normalize(read_vcf(vpath, caller, a.min_size), refseq, ("pos", "end"))
            if a.case_contigs:
                calls = restrict_to_contigs(calls, os.path.join(d, "contigs.txt"))
            cj = [at_circle_junction(c, circ_sites, a.tp_tol) for _, c in calls.iterrows()] if circ_sites else [False] * len(calls)
            keep = [i for i, x in enumerate(cj) if not x]
            rows, st_kept = match_case(truth, calls.iloc[keep], caller, a.tp_tol)
            status = ["circle_junction"] * len(calls)
            for i, st in zip(keep, st_kept):
                status[i] = st
            for r in rows:
                r["in_repeat"] = in_repeat(crep, r["contig"], int(r["start"]), int(r["end"]))
                r.update(meta); all_matches.append(r)
            for (i, c), st in zip(calls.iterrows(), status):
                all_calls.append(dict(caller=caller, contig=c["contig"], pos=int(c["pos"]), end=int(c["end"]), type=c["type"], size=int(c["size"]),
                                      has_size=bool(c["has_size"]), filter=c["filter"], support=c["support"], id=c["id"], status=st,
                                      size_bin=size_bin(int(c["size"])) if c["has_size"] or c["size"] else "unknown",
                                      repeat_kind=repeat_kind(crep, c["contig"], int(c["pos"]), int(c["end"])),
                                      in_repeat=in_repeat(crep, c["contig"], int(c["pos"]), int(c["end"])),
                                      same_family=same_family(crep, c["contig"], int(c["pos"]), int(c["end"])),
                                      at_singleton=int(any(cc == c["contig"] and (abs(int(c["pos"]) - p) <= a.tp_tol or abs(int(c["end"]) - p) <= a.tp_tol) for cc, p in sing_pos)),
                                      **meta))
    matches = pd.DataFrame(all_matches); calls = pd.DataFrame(all_calls)
    # a run in which no caller kept a single record (every Finddel record LOW_IDENTITY in the strict run) is a scored
    # run with empty tables, not a crash: the columns the tables are read by are kept (2026-11-03)
    if matches.empty:
        matches = pd.DataFrame(columns=["caller", "contig", "type", "start", "end", "size", "size_bin", "truth_af", "status", "call_id",
                                        "call_type", "call_size", "distance", "size_ratio", "in_repeat", "case", "set", "af", "depth", "seed"])
    if calls.empty:
        calls = pd.DataFrame(columns=["caller", "contig", "pos", "end", "type", "size", "has_size", "filter", "support", "id", "status", "size_bin",
                                      "repeat_kind", "in_repeat", "same_family", "at_singleton", "case", "set", "af", "depth", "seed"])
    os.makedirs(a.out_dir, exist_ok=True)
    matches.to_csv(os.path.join(a.out_dir, f"{a.run}_matches.tsv"), sep="\t", index=False)
    calls.to_csv(os.path.join(a.out_dir, f"{a.run}_calls.tsv"), sep="\t", index=False)
    met = metrics_table(matches, calls, a.run)
    met.to_csv(os.path.join(a.out_dir, f"{a.run}_metrics.tsv"), sep="\t", index=False)
    cols = ["caller", "stratum_kind", "stratum", "n_truth", "TP", "partial", "FP", "imprecise", "mistyped", "duplicate"]
    cols += ["circle_junction"] if (calls.get("status", pd.Series(dtype=str)) == "circle_junction").any() else []
    show = met[met.stratum_kind.isin(["overall", "type"])][cols + ["precision_strict", "recall", "f1"]]
    print(show.to_string(index=False))
    fp = calls[calls.status == "FP"] if len(calls) else calls
    if len(fp):
        print("\nfalse positives by size and by whether both breakpoints sit in copies of one repeat family (same_family):")
        print(fp.groupby(["caller", "size_bin", "same_family"]).agg(n=("id", "size"), bp=("size", "sum")).to_string())
    print(f"\nwrote {a.out_dir}/{a.run}_{{matches,calls,metrics}}.tsv  ({len(man)} cases, {len(matches)} truth x caller rows, {len(calls)} calls)")


if __name__ == "__main__":
    main()
