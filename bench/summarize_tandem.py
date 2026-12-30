#!/usr/bin/env python3
"""The tandem unit-size sweep (bench/run_tandem_grid.sh) read by UNIT SIZE: bench/evaluate.py's match table
joined with the truth's unit / event_class columns, then recall per caller x unit x event class x regime
(set = span + divergence), each recall beside the precision of the same group (shuai 2026-09-23: a recall
figure needs its precision figure), the strict-vs-in-array reading, a placement-offset census, and every
non-TP Finddel event and record.

Two readings of the same numbers, both reported, neither replacing the other:
  strict      the evaluator's own convention (TP within 50 bp after left-alignment; inside a 20 kb array a
              call placed 5 kb off is an FN plus a false record).
  in_array    a non-TP truth event counts as found when the same caller has a right-type record of the right
              size (ratio >= 0.7) anywhere inside the event's own array (+- 500 bp); the difference
              (placement_loss) is detection that survived with the placement lost to the array.
A false record is charged to the array that contains it (its unit and class), else to `outside`; the paired
precision of a group is TP / (TP + false records charged to it), the evaluator's convention.

Writes <outroot>/<run>_by_unit.tsv (match table + unit / class / rescue columns) and
<outroot>/<run>_calls_by_unit.tsv (call table + the charged group).
Usage: summarize_tandem.py <outroot> [run=mac_tandem]."""
import collections
import csv
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402

CALLERS = ["Finddel", "sniffles2", "sniffles2_besteffort", "cuteSV", "SVIM"]
FALSE = ("imprecise", "mistyped", "duplicate", "FP")
ARR_TOL = 500


def load_truth_extras(outroot):
    """{(case, type, start, end): truth row with unit / event_class / array bounds}."""
    extras = {}
    for case in sorted(os.listdir(outroot)):
        p = os.path.join(outroot, case, "truth.tsv")
        if os.path.exists(p):
            for r in csv.DictReader(open(p), delimiter="\t"):
                extras[(case, r["type"], r["start"], r["end"])] = r
    return extras


def load_arrays(outroot):
    """{case: [(start, end, unit, class)]} from each case's repeats.tsv (note = the event class)."""
    arrays = collections.defaultdict(list)
    for case in sorted(os.listdir(outroot)):
        p = os.path.join(outroot, case, "repeats.tsv")
        if os.path.exists(p):
            for r in csv.DictReader(open(p), delimiter="\t"):
                arrays[case].append((int(r["start"]), int(r["end"]), int(r["unit"]), r["note"]))
    return arrays


def in_array(arrays, case, pos, end):
    for s, e, u, cls in arrays.get(case, []):
        if s - ARR_TOL <= max(pos, end) and min(pos, end) <= e + ARR_TOL:
            return u, cls
    return 0, "outside"


def load(outroot, run):
    extras = load_truth_extras(outroot)
    arrays = load_arrays(outroot)
    events = naming.normalize_rows(list(csv.DictReader(open(f"{outroot}/{run}_matches.tsv"), delimiter="\t")))
    for r in events:
        t = extras.get((r["case"], r["type"], r["start"], r["end"]))
        if t is None:
            raise SystemExit(f"no truth row for match {r['case']} {r['type']} {r['start']}-{r['end']}")
        r["unit"] = int(t["unit"]); r["event_class"] = t["event_class"]
        r["array_start"] = t["array_start"]; r["array_end"] = t["array_end"]
    calls = naming.normalize_rows(list(csv.DictReader(open(f"{outroot}/{run}_calls.tsv"), delimiter="\t")))
    for c in calls:
        u, cls = in_array(arrays, c["case"], int(c["pos"]), int(c["end"]))
        c["unit"], c["charged_class"] = u, cls
    return events, calls


def rescue(events, calls):
    """The in_array reading: a non-TP array event is `rescued` by a right-type, right-size record of the same
    caller inside its own array; the rescuing record's distance to the truth breakpoint is kept."""
    by_cc = collections.defaultdict(list)
    for c in calls:
        by_cc[(c["case"], c["caller"])].append(c)
    ok_type = {"DEL": ("DEL",), "INS": ("INS",), "DUP": ("DUP", "INS")}
    for r in events:
        r["rescued"], r["rescue_distance"] = 0, ""
        if r["status"] == "TP" or r["event_class"] not in ("contraction", "expansion", "novel_ins"):
            continue
        s, e = int(r["array_start"]), int(r["array_end"])
        tsz = int(r["size"])
        best = None
        for c in by_cc[(r["case"], r["caller"])]:
            if c["type"] not in ok_type[r["type"]] or c["has_size"] != "True":
                continue
            if not (s - ARR_TOL <= max(int(c["pos"]), int(c["end"])) and min(int(c["pos"]), int(c["end"])) <= e + ARR_TOL):
                continue
            csz = int(c["size"])
            if min(csz, tsz) / max(csz, tsz) < 0.7:
                continue
            bp = int(r["start"]) - (0 if r["type"] == "INS" else 1)
            d = min(abs(int(c["pos"]) - bp), abs(int(c["end"]) - bp))
            if best is None or d < best:
                best = d
        if best is not None:
            r["rescued"], r["rescue_distance"] = 1, best
    return events


def tab(title, events, calls, keys):
    """Recall (strict and in_array) per group beside the precision of the same group."""
    print(f"\n== {title}")
    grp = collections.defaultdict(lambda: [0, 0, 0])            # group -> [n, TP, rescued]
    for r in events:
        g = tuple(r[k] for k in keys)
        grp[g][0] += 1; grp[g][1] += r["status"] == "TP"; grp[g][2] += int(r["rescued"])
    false = collections.defaultdict(int)                        # group -> false records charged to it
    for c in calls:
        if c["status"] not in FALSE:
            continue
        g = tuple(c.get(k, "") for k in keys)
        false[g] += 1
    hdr = [k for k in keys] + ["n", "TP", "recall", "false", "precision", "rescued", "recall_in_array", "placement_loss"]
    print("\t".join(hdr))
    for g in sorted(grp):
        n, tp, rs = grp[g]
        f = false.get(g, 0)
        prec = tp / (tp + f) if tp + f else float("nan")
        print("\t".join(str(x) for x in list(g) + [n, tp, f"{tp / n:.3f}", f, f"{prec:.3f}",
                                                   rs, f"{(tp + rs) / n:.3f}", f"{rs / n:.3f}"]))


def main():
    outroot = sys.argv[1]
    run = sys.argv[2] if len(sys.argv) > 2 else "mac_tandem"
    events, calls = load(outroot, run)
    events = rescue(events, calls)
    for c in calls:                     # the charged group of a false record, for the paired precision by class
        c["event_class"] = c["charged_class"]

    tab("recall x unit x caller (array events only), per regime", [r for r in events if r["event_class"] in ("contraction", "expansion", "novel_ins")],
        [c for c in calls if c["charged_class"] != "outside"], ["set", "caller", "unit"])
    tab("recall x event class x caller, per regime", events, calls, ["set", "caller", "event_class"])
    tab("array events vs controls, per caller", events, calls, ["caller", "event_class"])
    tab("by AF (array events)", [r for r in events if r["event_class"] in ("contraction", "expansion", "novel_ins")],
        [c for c in calls if c["charged_class"] != "outside"], ["af", "caller"])

    print("\n== placement offsets of seen events (TP / imprecise / rescued), per caller x unit")
    off = collections.defaultdict(list)
    for r in events:
        if r["event_class"] not in ("contraction", "expansion", "novel_ins"):
            continue
        if r["status"] in ("TP", "imprecise") and r["distance"] != "":
            off[(r["caller"], int(r["unit"]))].append(int(float(r["distance"])))
        elif r["rescued"]:
            off[(r["caller"], int(r["unit"]))].append(int(r["rescue_distance"]))
    print("caller\tunit\tn\tmedian_offset\tmax_offset\twhole_units")
    for (caller, u), ds in sorted(off.items()):
        ds = sorted(ds)
        whole = sum(1 for d in ds if u and d and d % u == 0)
        print(f"{caller}\t{u}\t{len(ds)}\t{ds[len(ds) // 2]}\t{ds[-1]}\t{whole}")

    print("\n== every non-TP Finddel truth event")
    print("case\ttype\tstart\tsize\tunit\tclass\tstatus\trescued\tcall_type\tcall_size\tdistance")
    for r in events:
        if r["caller"] == "Finddel" and r["status"] != "TP":
            print("\t".join(str(r[k]) for k in ("case", "type", "start", "size", "unit", "event_class",
                                                "status", "rescued", "call_type", "call_size", "distance")))
    print("\n== every false Finddel record (charged group)")
    print("case\tid\ttype\tpos\tend\tsize\tstatus\tunit\tcharged_class\tfilter")
    for c in calls:
        if c["caller"] == "Finddel" and c["status"] in FALSE:
            print("\t".join(str(c[k]) for k in ("case", "id", "type", "pos", "end", "size", "status",
                                                "unit", "charged_class", "filter")))

    with open(f"{outroot}/{run}_by_unit.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(events[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(events)
    with open(f"{outroot}/{run}_calls_by_unit.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(calls[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(calls)
    print(f"\nwrote {outroot}/{run}_by_unit.tsv and {outroot}/{run}_calls_by_unit.tsv")


if __name__ == "__main__":
    main()
