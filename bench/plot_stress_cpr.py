#!/usr/bin/env python3
"""Figure of the CPR stress test (bench/run_stress_cpr.sh). Every recall panel has its precision panel (shuai
2026-09-23: "有 recall 的图，就要给出对应的 precision 的图"):
  row 1 (a-d)  recall against the event's own AF (carrier cells / cells) for IS deletions, IS insertions, ordinary
               deletions, ordinary insertions;
  row 2 (e-h)  precision of the same four groups per case (a false record has no truth AF, so the precision of a group
               is shown per case): TP truth events of the group over TP + the false records charged to the group by
               bench/summarize_stress_cpr.py's `attribute_records` (duplicate / mistyped records to the truth event
               they lie at, FP records by the repeat annotation and their own DEL / INS type; an FP BND / INV / DUP is
               charged to no type and appears in panels k and l only);
  row 3 (i, j)  recall by truth size bin (every event, the evaluator's bins) and precision by RECORD size bin (every
               record: TP truth events of the bin over TP + the false records whose own size falls in the bin, with
               a last bin for records without a size, BNDs, where every false record counts and no TP can be; the
               evaluator's size_bin stratum drops that bin because no truth event has no size, so it is computed
               here). A false record charged to no type (an FP BND / INV / DUP at no truth event) is therefore
               counted in panel j alone, by its own size or in the sizeless bin. Precision by size of the ORDINARY
               events alone was 1.0 for every caller (every false record of this test lies at an IS copy or an IS
               event) and said nothing, and the per-case precision over every record and the false-record census
               that were panels k and l repeat what panels e-h and j show: shuai 2026-09-23 / 2026-09-24. The
               per-case precision over every record is still printed.
Reads the evaluator's tables of the run (<eval-dir>/<run>_matches.tsv, _calls.tsv, _metrics.tsv) and the truth.tsv /
repeats.tsv of every case, writes the figure and its source data (every truth event x caller, every record with the
group it is charged to, the metrics table, and one row per plotted point) into --out-dir.
Usage: plot_stress_cpr.py --eval-dir <outroot> --run stress_cpr --out-dir /groups/banfield/projects/multienv/findel/bench/figures/stress_cpr   (env sv_bench)"""
import argparse
import csv
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402
import numpy as np   # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate import SIZE_BINS   # noqa: E402
from summarize_stress_cpr import CALLERS, attribute_records, load_events, load_repeats, load_truth   # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import normalize_tool

COLORS = {"Finddel": "#D55E00", "sniffles2": "#0072B2", "sniffles2_besteffort": "#E69F00", "cuteSV": "#009E73", "SVIM": "#CC79A7"}
LABELS = {"Finddel": "Finddel", "sniffles2": "sniffles2", "sniffles2_besteffort": "sniffles2 best-effort", "cuteSV": "cuteSV", "SVIM": "SVIM"}
ORDER = ["Finddel", "sniffles2_besteffort", "SVIM", "cuteSV", "sniffles2"]
MM = 1 / 25.4
FALSE = ("FP", "imprecise", "mistyped", "duplicate")
NO_SIZE = "no size"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eval-dir", required=True); ap.add_argument("--run", default="stress_cpr"); ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    truth, reps = load_truth(a.eval_dir), load_repeats(a.eval_dir)
    events = load_events(a.eval_dir, a.run)
    for r in events:
        r["caller"] = normalize_tool(r["caller"])   # a table written before the rename names the caller by the old name
    for r in events:
        r["event_class"] = r["cls"]
    calls = list(csv.DictReader(open(f"{a.eval_dir}/{a.run}_calls.tsv"), delimiter="\t"))
    for r in calls:
        r["caller"] = normalize_tool(r["caller"])
    attribute_records(calls, events, truth, reps)
    metrics = list(csv.DictReader(open(f"{a.eval_dir}/{a.run}_metrics.tsv"), delimiter="\t"))
    for r in metrics:
        r["caller"] = normalize_tool(r["caller"])
    callers = [c for c in ORDER if c in CALLERS and any(r["caller"] == c for r in events)]
    afs = sorted({round(float(r["truth_af"]), 2) for r in events})     # the event's own AF (carrier cells / cells)
    seeds = sorted({int(r["seed"]) for r in events})
    points = []          # source data of every plotted point

    def recall(c, af=None, cls=None, typ=None, seed=None):
        sub = [r for r in events if r["caller"] == c and (af is None or round(float(r["truth_af"]), 2) == af) and (cls is None or r["event_class"] == cls)
               and (typ is None or r["type"] == typ) and (seed is None or int(r["seed"]) == seed)]
        tp = sum(r["status"] == "TP" for r in sub)
        return (tp / len(sub)) if sub else float("nan"), tp, len(sub)

    def precision(c, cls=None, typ=None, seed=None):
        """TP truth events of the group over TP + false records charged to the group (the evaluator's convention:
        TP from the truth side, false records from the call side)."""
        tp = recall(c, None, cls, typ, seed)[1]
        false = sum(r["caller"] == c and r["status"] in FALSE and (cls is None or r["group_class"] == cls) and (typ is None or r["group_type"] == typ)
                    and (seed is None or int(r["seed"]) == seed) for r in calls)
        return (tp / (tp + false)) if tp + false else float("nan"), tp, false

    def precision_all(c, seed):
        """The evaluator's precision_strict of one case (seed stratum): every record counts, a partial record (a
        one-sided or lower-bound record at a true event) is not false, duplicates / mistyped / FP are."""
        for m in metrics:
            if m["caller"] == c and m["stratum_kind"] == "seed" and int(float(m["stratum"])) == seed:
                return float(m["precision_strict"]), int(m["TP"]), int(m["FP"]) + int(m.get("imprecise", 0) or 0) + int(m["mistyped"]) + int(m["duplicate"])
        return float("nan"), 0, 0

    def line(ax, c, xs, vals, label=None):
        # marker size decreasing in plotting order: callers that coincide (several at precision 1.0) stay visible
        ax.plot(xs, vals, "-o", color=COLORS[c], ms=5 - 0.8 * callers.index(c), lw=1.0, label=label or LABELS[c])

    fig = plt.figure(figsize=(183 * MM, 150 * MM))
    gs = fig.add_gridspec(3, 4)
    axes = np.array([[fig.add_subplot(gs[r, c]) for c in range(4)] for r in range(2)])
    ax_i, ax_j = fig.add_subplot(gs[2, 0:2]), fig.add_subplot(gs[2, 2:4])      # the size panels span two columns each
    plt.rcParams.update({"font.size": 7})
    groups = [("IS", "DEL", "IS DEL"), ("IS", "INS", "IS INS"), ("ordinary", "DEL", "ordinary DEL"), ("ordinary", "INS", "ordinary INS")]
    for k, (cls, typ, title) in enumerate(groups):
        ax = axes[0, k]
        for c in callers:
            vals = []
            for af in afs:
                v, tp, n = recall(c, af, cls, typ); vals.append(v)
                points.append(dict(panel="abcd"[k], quantity="recall", group=f"{cls} {typ}", caller=c, x=f"AF {af}", numerator=tp, denominator=n, value=v))
            line(ax, c, afs, vals)
        ns = [recall(callers[0], af, cls, typ)[2] for af in afs]
        ax.set_title(f"{title}: recall (n = {'/'.join(map(str, ns))})", fontsize=6.5); ax.set_xlabel("allele fraction of the event", fontsize=7); ax.set_ylabel("recall", fontsize=7)
        ax.set_ylim(0, 1.02); ax.set_xticks(afs); ax.tick_params(labelsize=6)
        ax = axes[1, k]
        for c in callers:
            vals = []
            for sd in seeds:
                v, tp, false = precision(c, cls, typ, seed=sd); vals.append(v)
                points.append(dict(panel="efgh"[k], quantity="precision", group=f"{cls} {typ}", caller=c, x=f"seed {sd}", numerator=tp, denominator=tp + false, value=v))
            line(ax, c, seeds, vals)
        ax.set_title(f"{title}: precision per case", fontsize=6.5); ax.set_xlabel("case (seed)", fontsize=7); ax.set_ylabel("precision", fontsize=7)
        ax.set_ylim(0, 1.02); ax.set_xticks(seeds); ax.tick_params(labelsize=6)
    bins = [lab for _, _, lab in SIZE_BINS if any(r["size_bin"] == lab for r in events)] + [NO_SIZE]
    for r in calls:
        r["size_bin_plot"] = r["size_bin"] if r["size_bin"] in bins else NO_SIZE     # the evaluator's "unknown" = no size
    ax = ax_i
    for c in callers:
        vals = []
        for b in bins[:-1]:
            sub = [r for r in events if r["caller"] == c and r["size_bin"] == b]; tp = sum(r["status"] == "TP" for r in sub)
            v = tp / len(sub) if sub else float("nan"); vals.append(v)
            points.append(dict(panel="i", quantity="recall", group="every event", caller=c, x=f"size {b}", numerator=tp, denominator=len(sub), value=v))
        line(ax, c, range(len(bins) - 1), vals)
    ns = [sum(r["caller"] == callers[0] and r["size_bin"] == b for r in events) for b in bins[:-1]]
    ax.set_xticks(range(len(bins) - 1)); ax.set_xticklabels(bins[:-1], fontsize=6, rotation=30)
    ax.set_title(f"all events: recall by event size\n(n = {'/'.join(map(str, ns))})", fontsize=6.5); ax.set_xlabel("event size (bp)", fontsize=7); ax.set_ylabel("recall", fontsize=7)
    ax.set_ylim(0, 1.02); ax.tick_params(labelsize=6)
    ax = ax_j
    for c in callers:
        vals = []
        for b in bins:
            tp = sum(r["caller"] == c and r["status"] == "TP" and r["size_bin"] == b for r in events)
            false = sum(r["caller"] == c and r["status"] in FALSE and r["size_bin_plot"] == b for r in calls)
            v = tp / (tp + false) if tp + false else float("nan"); vals.append(v)
            points.append(dict(panel="j", quantity="precision", group="every record", caller=c, x=f"size {b}", numerator=tp, denominator=tp + false, value=v))
        line(ax, c, range(len(bins) - 1), vals[:-1])
        ax.plot([len(bins) - 1], vals[-1:], "o", color=COLORS[c], ms=5 - 0.8 * callers.index(c))      # the sizeless bin stands alone
    ax.set_xticks(range(len(bins))); ax.set_xticklabels(bins, fontsize=6, rotation=30)
    ax.set_title("all records: precision by record size\n(no size = BND, no TP possible)", fontsize=6.5); ax.set_xlabel("record size (bp)", fontsize=7); ax.set_ylabel("precision", fontsize=7)
    ax.set_ylim(0, 1.02); ax.tick_params(labelsize=6)
    for k, ax in enumerate(list(axes.flat) + [ax_i, ax_j]):
        ax.text(-0.3 if k < 8 else -0.14, 1.12, "abcdefghij"[k], transform=ax.transAxes, fontsize=9, fontweight="bold")
    axes[1, 3].legend(fontsize=5.5, frameon=False, loc="lower left")
    fig.suptitle(f"CPR stress test: 3190_C (1.02 Mb, Patescibacteriota), 50 IS + 20 ordinary indels per case over 10 cells at 100x, {len(seeds)} cases", fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out_dir, f"stress_cpr.{ext}"), dpi=300)
    # source data: every truth event x caller (recall panels), every record with the group it is charged to (precision
    # panels), the evaluator's metrics table, and every plotted point with its numerator and denominator
    outs = {"stress_cpr_source_data_events.csv": events, "stress_cpr_source_data_calls.csv": calls, "stress_cpr_metrics.csv": metrics,
            "stress_cpr_source_data_points.csv": points}
    for name, rows in outs.items():
        with open(os.path.join(a.out_dir, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print("figure:", os.path.join(a.out_dir, "stress_cpr.pdf"), "+ .png")
    print("source data:", ", ".join(os.path.join(a.out_dir, n) for n in outs))
    print("\nrecall by the event's AF (" + ", ".join(f"AF {af}" for af in afs) + "), precision per case over every record (" + ", ".join(f"seed {sd}" for sd in seeds) + "):")
    for c in callers:
        print(f"  {LABELS[c]:22s} recall " + " ".join(f"{recall(c, af)[0]:.3f}" for af in afs) + "   precision " + " ".join(f"{precision_all(c, sd)[0]:.3f}" for sd in seeds))
    print("\nrecall / precision by class x type (all AF, all cases):")
    for cls, typ, title in groups:
        print(f"  {title:22s} " + "  ".join(f"{LABELS[c]} {recall(c, None, cls, typ)[0]:.3f} / {precision(c, cls, typ)[0]:.3f}".replace("nan", "-") for c in callers))
    print("\nevery event / record by size bin (recall by truth size / precision by record size):")
    for b in bins:
        print(f"  {b:>8} " + "  ".join(f"{LABELS[c]} " + " / ".join(f"{q['value']:.3f}" if not math.isnan(q["value"]) else "-" for q in points if q["caller"] == c and q["x"] == f"size {b}" and q["panel"] in "ij") for c in callers))
    print("\nfalse records charged to no type (FP BND / INV / DUP at no truth event; counted in panel j only):")
    for c in callers:
        print(f"  {LABELS[c]:22s} {sum(r['caller'] == c and r['status'] in FALSE and r['group_type'] == 'untyped' for r in calls)}")


if __name__ == "__main__":
    main()
