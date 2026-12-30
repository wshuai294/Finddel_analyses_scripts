"""The tandem unit-size sweep figure (bench/run_tandem_grid.sh outputs).

Usage (env sv_bench): python bench/plot_tandem.py --eval-dir results/mac_tandem_v1 --run mac_tandem --out-dir /groups/banfield/projects/multienv/findel/bench/figures/tandem_unit
Writes <out-dir>/<run>.pdf + .png (300 dpi), the raw source data (<run>_source_data_events.csv = one row per
truth event x caller with unit / event class / rescue, <run>_source_data_calls.csv = one row per call with the
array it is charged to) and the aggregated panel values (<run>_panels.csv).

Layout (recall and precision never share a panel, shuai 2026-09-18); columns = the four regimes
(span 3 kb / 20 kb x divergence 0 / 0.02), x = unit size (log), array events only:
  row 1  strict recall vs unit, one line per caller
  row 2  the paired strict precision vs unit (TP / (TP + false records charged to that unit's arrays))
  row 3  Finddel strict vs in-array recall (the gap is detection whose placement was lost to the array)
The per-class and control numbers are in <run>_panels.csv and summarize_tandem's tables.
Unit / class attribution comes from bench/summarize_tandem.py's loaders, so figure and tables charge every
record the same way (the plot_stress_cpr.py convention).
"""
from __future__ import annotations

import argparse
import collections
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from summarize_tandem import FALSE, load, rescue  # noqa: E402

CALLERS = ["Finddel", "sniffles2", "sniffles2_besteffort", "cuteSV", "SVIM"]
COLOR = {"Finddel": "#D55E00", "sniffles2": "#0072B2", "sniffles2_besteffort": "#E69F00",
         "cuteSV": "#009E73", "SVIM": "#CC79A7"}
MARK = {"Finddel": "o", "sniffles2": "s", "sniffles2_besteffort": "P", "cuteSV": "D", "SVIM": "^"}
ARRAY_CLASSES = ("contraction", "expansion", "novel_ins")
MM = 1 / 25.4

plt.rcParams.update({"font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5, "legend.fontsize": 6.5,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False})


def regime_label(s: str) -> str:
    span, div = s.replace("tandem_sp", "").split("_d")
    return f"array {int(span) // 1000} kb, divergence {float(div):g}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eval-dir", required=True); ap.add_argument("--run", default="mac_tandem")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    events, calls = load(a.eval_dir, a.run)
    events = rescue(events, calls)
    arr = [r for r in events if r["event_class"] in ARRAY_CLASSES]
    regimes = sorted({r["set"] for r in arr})
    units = sorted({int(r["unit"]) for r in arr})

    grp = collections.defaultdict(lambda: [0, 0, 0])          # (set, caller, unit) -> [n, TP, rescued]
    for r in arr:
        g = (r["set"], r["caller"], int(r["unit"]))
        grp[g][0] += 1; grp[g][1] += r["status"] == "TP"; grp[g][2] += int(r["rescued"])
    false = collections.defaultdict(int)
    for c in calls:
        if c["status"] in FALSE and c["charged_class"] != "outside":
            false[(c["set"], c["caller"], int(c["unit"]))] += 1

    panels = []
    fig, axes = plt.subplots(3, len(regimes), figsize=(183 * MM, 130 * MM), sharex=True, sharey=True)
    for j, reg in enumerate(regimes):
        for caller in CALLERS:
            rec, prec, ina = [], [], []
            for u in units:
                n, tp, rs = grp.get((reg, caller, u), [0, 0, 0])
                f = false.get((reg, caller, u), 0)
                rec.append(tp / n if n else float("nan"))
                prec.append(tp / (tp + f) if tp + f else float("nan"))
                ina.append((tp + rs) / n if n else float("nan"))
                panels.append(dict(set=reg, caller=caller, unit=u, n=n, TP=tp, false=f, rescued=rs,
                                   recall=rec[-1], precision=prec[-1], recall_in_array=ina[-1]))
            kw = dict(color=COLOR[caller], marker=MARK[caller], ms=3, lw=1)
            axes[0, j].plot(units, rec, label=caller, **kw)
            axes[1, j].plot(units, prec, **kw)
            if caller == "Finddel":
                axes[2, j].plot(units, rec, label="strict", **kw)
                axes[2, j].plot(units, ina, ls="--", label="in array", **kw)
        axes[0, j].set_title(regime_label(reg))
        axes[2, j].set_xlabel("unit size (bp)")
        for i in range(3):
            axes[i, j].set_xscale("log"); axes[i, j].set_ylim(-0.05, 1.05)
    axes[0, 0].set_ylabel("recall (strict)"); axes[1, 0].set_ylabel("precision (paired)")
    axes[2, 0].set_ylabel("Finddel recall")
    axes[0, 0].legend(frameon=False, ncol=1, loc="upper left")
    axes[2, 0].legend(frameon=False, loc="upper left")
    fig.tight_layout()
    os.makedirs(a.out_dir, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out_dir, f"{a.run}.{ext}"), dpi=300)

    with open(os.path.join(a.out_dir, f"{a.run}_source_data_events.csv"), "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(events[0].keys())); w.writeheader(); w.writerows(events)
    with open(os.path.join(a.out_dir, f"{a.run}_source_data_calls.csv"), "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(calls[0].keys())); w.writeheader(); w.writerows(calls)
    with open(os.path.join(a.out_dir, f"{a.run}_panels.csv"), "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(panels[0].keys())); w.writeheader(); w.writerows(panels)
    print(f"figure {os.path.join(a.out_dir, a.run)}.pdf / .png")
    print(f"source data: {a.run}_source_data_events.csv, {a.run}_source_data_calls.csv, {a.run}_panels.csv")
    for reg in regimes:
        f_ = [p for p in panels if p["set"] == reg and p["caller"] == "Finddel"]
        print(f"  {reg}: Finddel strict recall by unit " +
              " ".join(f"{p['unit']}:{p['recall']:.2f}" for p in f_))


if __name__ == "__main__":
    main()
