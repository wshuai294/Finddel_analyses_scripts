#!/usr/bin/env python3
"""The stress test (bench/run_stress_cpr.sh) read by class: bench/evaluate.py's match table (one row per truth event x
caller) joined with the truth's `family` column (IS_<len> for an IS polymorphism, none for an ordinary indel), then
recall per caller x class x type, per the event's own AF (`truth_af`), per family, per size of the ordinary events,
and beside every recall table the precision of the same group (shuai 2026-09-23: a recall figure needs its precision
figure), the record census (TP / partial / duplicate / mistyped / FP per caller), every non-TP Finddel truth event with
its record, and every non-TP Finddel record with the group it is charged to.

Precision of a group follows the evaluator's convention (metrics_table: TP from the truth side, false records from
the call side): precision = TP truth events of the group / (that TP + the false records charged to the group). A
false record is charged to a group by `attribute_records`: a duplicate, mistyped or partial record lies at a truth
event by the evaluator's own test and is charged to the nearest truth event's class, type and size; an FP record lies
at no truth event and is charged by the repeat annotation (a breakpoint within 10 bp of an injected IS copy: class IS,
else ordinary) and by its own type when it is a DEL or an INS; an FP of another type (BND, INV, DUP) has no DEL / INS
claim and is charged to no type ("untyped"): it counts in the overall precision and in the census only.

Writes <outroot>/stress_cpr_by_class.tsv (the match table plus family and class) and
<outroot>/stress_cpr_calls_by_class.tsv (the call table plus the charged group) beside the evaluator's tables.
Usage: summarize_stress_cpr.py <outroot> [run=stress_cpr]. bench/plot_stress_cpr.py imports the loaders and
`attribute_records` so the figure and the tables charge every record the same way."""
import collections
import csv
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate import SIZE_BINS   # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402

CALLERS = ["Finddel", "sniffles2", "sniffles2_besteffort", "cuteSV", "SVIM"]
REPEAT_TOL = 10          # bench/evaluate.py same_family: a DEL's POS is the base before the interval


def load_truth(outroot):
    """{case basename: [truth event dicts with cls]}; the truth.tsv of every case directory."""
    truth = {}
    for case in sorted(os.listdir(outroot)):
        p = os.path.join(outroot, case, "truth.tsv")
        if os.path.exists(p):
            evs = []
            for r in csv.DictReader(open(p), delimiter="\t"):
                if r.get("singleton", "0") == "1":
                    continue                    # a one-read insertion is no event to recall (bench/evaluate.py)
                if r["type"] == "CIRC":
                    continue                    # a circulating element never excised: no event (bench/evaluate.py)
                evs.append(dict(type=r["type"], start=int(r["start"]), end=int(r["end"]), size=int(r["size"]), family=r["family"],
                                af=float(r["af"]), cls="ordinary" if r["family"] == "none" else "IS"))
            truth[case] = evs
    return truth


def load_repeats(outroot):
    """{case basename: [(start, end)] of the injected repeat features of the host}."""
    reps = {}
    for case in sorted(os.listdir(outroot)):
        p = os.path.join(outroot, case, "repeats.tsv")
        if os.path.exists(p):
            reps[case] = [(int(r["start"]), int(r["end"])) for r in csv.DictReader(open(p), delimiter="\t")]
    return reps


def load_events(outroot, run):
    """The evaluator's match table with the truth's family and class."""
    truth = load_truth(outroot)
    fam = {(case, e["type"], str(e["start"]), str(e["end"])): e["family"] for case, evs in truth.items() for e in evs}
    rows = naming.normalize_rows(list(csv.DictReader(open(f"{outroot}/{run}_matches.tsv"), delimiter="\t")))
    for r in rows:
        r["family"] = fam.get((r["case"], r["type"], r["start"], r["end"]), "?")
        r["cls"] = "ordinary" if r["family"] == "none" else "IS"
    return rows


def _nearest_truth(call, evs):
    """The nearest truth event whose breakpoint the record touches by the evaluator's tolerance (max(500, 10 % of the
    truth size)), or None: the test bench/evaluate.py uses to call a leftover record duplicate / mistyped."""
    best = None
    for e in evs:
        tol = max(500, 0.1 * e["size"])
        d = min(abs(p - b) for p in (int(call["pos"]), int(call["end"])) for b in (e["start"], e["end"]))
        if d <= tol and (best is None or d < best[0]):
            best = (d, e)
    return best[1] if best else None


def attribute_records(calls, events, truth, reps):
    """Charge every record to a group (group_class, group_type, group_size, charged_by), in place.

    TP / partial / mistyped records are charged to the truth event the evaluator assigned them (call_id in the match
    table), duplicates to the nearest truth event they touch, FP records by the repeat annotation and their own type
    (see the module docstring)."""
    assigned = {(r["case"], r["caller"], r["call_id"]): r for r in events if r["call_id"]}
    for c in calls:
        key = (c["case"], c["caller"], c["id"])
        e = assigned.get(key)
        if e is not None:
            c["group_class"], c["group_type"], c["group_size"], c["charged_by"] = e["cls"], e["type"], int(e["size"]), "matched_truth"
            continue
        t = _nearest_truth(c, truth.get(c["case"], []))
        if t is not None:
            c["group_class"], c["group_type"], c["group_size"], c["charged_by"] = t["cls"], t["type"], t["size"], "nearest_truth"
            continue
        near_copy = any(s - REPEAT_TOL <= p <= e_ + REPEAT_TOL for p in (int(c["pos"]), int(c["end"])) for s, e_ in reps.get(c["case"], []))
        c["group_class"] = "IS" if near_copy else "ordinary"
        c["group_type"] = c["type"] if c["type"] in ("DEL", "INS") else "untyped"
        c["group_size"] = int(c["size"]) if c["group_type"] != "untyped" else ""
        c["charged_by"] = "repeat_annotation"
    return calls


def precision_of(events, calls, caller, ev_key, call_key, group):
    """The evaluator's precision_strict for one group: TP truth events of the group over TP + false records charged
    to the group. Returns (precision or nan, TP, false)."""
    tp = sum(r["caller"] == caller and r["status"] == "TP" and ev_key(r) == group for r in events)
    false = sum(r["caller"] == caller and r["status"] in ("FP", "imprecise", "mistyped", "duplicate") and call_key(r) == group for r in calls)
    return (tp / (tp + false) if tp + false else float("nan")), tp, false


def main():
    outroot = sys.argv[1]
    run = sys.argv[2] if len(sys.argv) > 2 else "stress_cpr"
    truth, reps = load_truth(outroot), load_repeats(outroot)
    rows = load_events(outroot, run)
    calls = naming.normalize_rows(list(csv.DictReader(open(f"{outroot}/{run}_calls.tsv"), delimiter="\t")))
    attribute_records(calls, rows, truth, reps)
    callers = [c for c in CALLERS if any(r["caller"] == c for r in rows)]

    def tab(ev_key, title, call_key=None):
        """Recall of every group (TP / n) and, when `call_key` charges records to the same groups, its precision
        (TP / TP + false records) beside it."""
        print(f"\n{title} (recall = TP / n" + ("; precision = TP / (TP + false records charged to the group))" if call_key else ")"))
        groups = sorted({ev_key(r) for r in rows})
        print("group\t" + "\t".join(callers))
        for g in groups:
            cells = []
            for c in callers:
                sub = [r for r in rows if r["caller"] == c and ev_key(r) == g]
                tp = sum(r["status"] == "TP" for r in sub)
                cell = f"{tp}/{len(sub)} ({tp / len(sub):.3f})" if sub else "-"
                if call_key:
                    p, tp2, false = precision_of(rows, calls, c, ev_key, call_key, g)
                    cell += f"  prec {tp2}/{tp2 + false} ({p:.3f})" if not math.isnan(p) else "  prec -"
                cells.append(cell)
            print(f"{g}\t" + "\t".join(cells))

    tab(lambda r: r["cls"], "recall and precision by class (IS polymorphism vs ordinary indel)", lambda c: c["group_class"])
    tab(lambda r: f"{r['cls']} {r['type']}", "recall and precision by class x type", lambda c: f"{c['group_class']} {c['group_type']}")
    tab(lambda r: f"AF {float(r['truth_af']):.2f}", "recall by the event's own AF (truth_af = carrier cells / cells; a false record has no truth AF, so no precision)")
    tab(lambda r: f"AF {float(r['truth_af']):.2f} {r['cls']} {r['type']}", "recall by AF x class x type")
    tab(lambda r: f"IS {r['family']} {r['type']}" if r["cls"] == "IS" else "ordinary", "IS recall by family x type")
    tab(lambda r: f"ordinary {r['type']} {int(r['size']):>6}" if r["cls"] == "ordinary" else "IS", "ordinary events by type x size (no precision: every false record of this test lies at an IS copy or an IS event)")
    # the evaluator's size_bin stratum has no bin for records without a size (no truth event lacks one), so the BND
    # records at no event vanish from it: recall by truth size bin and precision by RECORD size bin, with that bin
    bins = [lab for _, _, lab in SIZE_BINS if any(r["size_bin"] == lab for r in rows)] + ["no size"]
    print("\nevery event by truth size bin (recall) and every record by its own size bin (precision; 'no size' = BND records, no TP can be there)")
    print("bin\t" + "\t".join(callers))
    for b in bins:
        cells = []
        for c in callers:
            sub = [r for r in rows if r["caller"] == c and r["size_bin"] == b]; tp = sum(r["status"] == "TP" for r in sub)
            false = sum(r["caller"] == c and r["status"] in ("FP", "imprecise", "mistyped", "duplicate") and (r["size_bin"] if r["size_bin"] in bins else "no size") == b for r in calls)
            rc = f"{tp}/{len(sub)} ({tp / len(sub):.3f})" if sub else "-"
            cells.append(rc + (f"  prec {tp}/{tp + false} ({tp / (tp + false):.3f})" if tp + false else "  prec -"))
        print(f"{b}\t" + "\t".join(cells))
    print("\nrecall and precision per case (precision over every record of the case, the evaluator's seed stratum):")
    print("case\t" + "\t".join(callers))
    for case in sorted(truth):
        cells = []
        for c in callers:
            sub = [r for r in rows if r["caller"] == c and r["case"] == case]
            tp = sum(r["status"] == "TP" for r in sub)
            false = sum(r["caller"] == c and r["case"] == case and r["status"] in ("FP", "imprecise", "mistyped", "duplicate") for r in calls)
            prec = f"{tp / (tp + false):.3f}" if tp + false else "-"
            cells.append(f"{tp}/{len(sub)} ({tp / len(sub):.3f})  prec {tp}/{tp + false} ({prec})" if sub else "-")
        print(f"{case}\t" + "\t".join(cells))

    print("\nrecord census per caller (status of every call):")
    for c in callers:
        cnt = collections.Counter(r["status"] for r in calls if r["caller"] == c)
        print(f"  {c}: " + ", ".join(f"{k} {v}" for k, v in sorted(cnt.items())))
    print("\nfalse records charged to no type (FP records of type BND / INV / DUP at no truth event; in the overall precision only):")
    for c in callers:
        cnt = collections.Counter(f"{r['group_class']} {r['type']}" for r in calls if r["caller"] == c and r["group_type"] == "untyped")
        print(f"  {c}: " + (", ".join(f"{k} {v}" for k, v in sorted(cnt.items())) or "none"))

    print("\nFinddel truth events that are not TP:")
    print("case\tclass\tfamily\ttype\tstart\tend\tsize\tstatus\tcall_id\tcall_type\tcall_size\tdistance")
    for r in rows:
        if r["caller"] == "Finddel" and r["status"] != "TP":
            print("\t".join([os.path.basename(r["case"]), r["cls"], r["family"], r["type"], r["start"], r["end"], r["size"], r["status"],
                             r["call_id"], r["call_type"], r["call_size"], r["distance"]]))
    print("\nFinddel records that are not TP (false / duplicate / mistyped) with the group they are charged to:")
    print("  case\tid\ttype\tpos\tend\tsize\tstatus\tin_repeat\tsame_family\tgroup_class\tgroup_type\tgroup_size\tcharged_by")
    for r in calls:
        if r["caller"] == "Finddel" and r["status"] not in ("TP", "partial"):
            print("  " + "\t".join(str(x) for x in [os.path.basename(r["case"]), r["id"], r["type"], r["pos"], r["end"], r["size"], r["status"],
                                                   r.get("in_repeat", ""), r.get("same_family", ""), r["group_class"], r["group_type"], r["group_size"], r["charged_by"]]))

    with open(f"{outroot}/{run}_by_class.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    with open(f"{outroot}/{run}_calls_by_class.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(calls[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(calls)
    print(f"\nwritten {outroot}/{run}_by_class.tsv and {outroot}/{run}_calls_by_class.tsv")


if __name__ == "__main__":
    main()
