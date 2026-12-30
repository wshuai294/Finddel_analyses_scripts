"""One combined figure for the simulation grid (bench/evaluate.py outputs). Reads ONLY the evaluate tables.

Usage (env sv_bench, which has matplotlib; finddel does not): python bench/plot_grid.py --eval-dir /groups/.../sim/grid_v1 --run grid_v1 --out-dir /groups/banfield/projects/multienv/findel/bench/figures/grid_v1
Writes <out-dir>/<run>.pdf + .png (300 dpi), the raw source data (<run>_source_data_events.csv = one row per truth
event x caller, <run>_source_data_calls.csv = one row per call) and the aggregated panel values (<run>_panels.csv).

Layout (shuai, 2026-09-18: recall and precision must not share a panel):
  row 1, recall only     a  INS by size   b  DEL by size   c  by allele fraction   d  by depth
  row 2, precision only  a2 INS by size   b2 DEL by size   c2 by allele fraction   d2 by depth
  row 3  e precision vs recall over the main grid (strict: every record counts)
         f recall of the 50 and 100 kb events, caller x (type, size, AF)
shuai (2026-09-23): the non-TP census and the reported-vs-true insertion size panels were removed, the hollow
(duplicates not counted) markers of e dropped and the long-event heatmap shrunk to half a row; the figure was too
dense. Those numbers are still in <run>_panels.csv (e_overall, f_bad_calls, g_ins_size).
Five lines per line panel, one per caller. Colours: Okabe-Ito, fixed per caller. No species names, no em dashes.
"""
from __future__ import annotations

import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import normalize_frame

# sniffles2 --mosaic is not plotted since 2026-09-19 (shuai): it is the same caller as sniffles2_besteffort with
# its output window closed to 0.05 <= AF <= 0.218 and SVLEN <= 50 kb, so it measures that window, not the caller
# (bench/run_sim_case.sh keeps the explanation). A run that still has its rows simply leaves them out.
CALLERS = ["Finddel", "sniffles2", "sniffles2_besteffort", "cuteSV", "SVIM"]
COLOR = {"Finddel": "#D55E00", "sniffles2": "#0072B2", "sniffles2_mosaic": "#56B4E9", "sniffles2_besteffort": "#E69F00",
         "cuteSV": "#009E73", "SVIM": "#CC79A7"}
MARK = {"Finddel": "o", "sniffles2": "s", "sniffles2_mosaic": "v", "sniffles2_besteffort": "P", "cuteSV": "D", "SVIM": "^"}
SIZE_ORDER = ["50-500", "500-2k", "2k-10k", "10k-50k", ">50k"]
# x / y tick labels, so neighbouring panels do not collide
SHORT = {"sniffles2_mosaic": "sniffles2\nmosaic", "sniffles2_besteffort": "sniffles2\nbest-effort"}
MM = 1 / 25.4

plt.rcParams.update({"font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5, "legend.fontsize": 6.5,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False})


def prf(m: pd.DataFrame, c: pd.DataFrame):
    """recall from the truth table, precision from the calls table.

    precision_strict counts every record the user sees; precision_dedup does not count a second record of an event
    the caller already reported correctly (evaluate.py status `duplicate`)."""
    n = len(m); tp = int((m.status == "TP").sum())
    ctp = int((c.status == "TP").sum())
    dup = int((c.status == "duplicate").sum())
    bad = int(c.status.isin(["FP", "mistyped", "duplicate"]).sum())
    rec = tp / n if n else np.nan
    prec = ctp / (ctp + bad) if ctp + bad else np.nan
    prec_d = ctp / (ctp + bad - dup) if ctp + bad - dup else np.nan
    return rec, prec, prec_d, n, tp, ctp, bad, dup


def series(m, c, col, values, caller):
    """One point per x value, plus the spread over the SEEDS: since 2026-09-19 a seed is an independent genome
    layout AND an independent read draw (bench/simulate.py), so the per-seed values are the independent sample
    points behind each mean and are written to the source data with it."""
    rows = []
    for v in values:
        mm = m[(m.caller == caller) & (m[col].astype(str) == str(v))]
        cc = c[(c.caller == caller) & (c[col].astype(str) == str(v))]
        rec, prec, prec_d, n, tp, ctp, bad, dup = prf(mm, cc)
        per_seed = {}
        for s in sorted(set(mm.seed) | set(cc.seed)):
            r_s, p_s, *_ = prf(mm[mm.seed == s], cc[cc.seed == s])
            per_seed[int(s)] = (r_s, p_s)
        row = dict(caller=caller, x=v, recall=rec, precision=prec, precision_dedup=prec_d,
                   n_truth=n, TP=tp, calls_TP=ctp, calls_bad=bad, calls_duplicate=dup, n_seeds=len(per_seed))
        for metric, i in (("recall", 0), ("precision", 1)):
            vals = [x[i] for x in per_seed.values() if not np.isnan(x[i])]
            row[f"{metric}_seed_min"] = min(vals) if vals else np.nan
            row[f"{metric}_seed_max"] = max(vals) if vals else np.nan
            row[f"{metric}_seed_sd"] = float(np.std(vals, ddof=1)) if len(vals) > 1 else np.nan
        for s, (r_s, p_s) in per_seed.items():
            row[f"recall_s{s}"], row[f"precision_s{s}"] = r_s, p_s
        rows.append(row)
    return pd.DataFrame(rows)


def draw(ax, m, c, col, values, metric, xlabel, title, panels, panel, xticklabels=None, rotate=0):
    """One metric (recall or precision), one line per caller."""
    xs = np.arange(len(values))
    for k in CALLERS:
        s = series(m, c, col, values, k)
        s["panel"] = panel; panels.append(s)
        # the error bar is one standard deviation over the seeds, each an independent genome and read draw
        sd = s[f"{metric}_seed_sd"].to_numpy(dtype=float)
        if np.isfinite(sd).any():
            ax.errorbar(xs, s[metric], yerr=np.nan_to_num(sd), fmt="none", ecolor=COLOR[k], elinewidth=0.7,
                        capsize=1.5, capthick=0.7, alpha=0.65, zorder=1)
        ax.plot(xs, s[metric], "-", color=COLOR[k], marker=MARK[k], ms=3.4, lw=1.2, label=k, zorder=2)
    ax.set_xticks(xs)
    ax.set_xticklabels(xticklabels or [str(v) for v in values], rotation=rotate,
                       ha="right" if rotate else "center", fontsize=6.5 if rotate else None)
    ax.set_ylim(-0.03, 1.05); ax.set_xlabel(xlabel); ax.set_title(title, loc="left")
    ax.grid(axis="y", lw=0.3, alpha=0.5)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eval-dir", required=True); ap.add_argument("--run", default="grid_v1"); ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    m = normalize_frame(pd.read_csv(os.path.join(a.eval_dir, f"{a.run}_matches.tsv"), sep="\t", low_memory=False))
    c = normalize_frame(pd.read_csv(os.path.join(a.eval_dir, f"{a.run}_calls.tsv"), sep="\t", low_memory=False))
    for df in (m, c):
        df["af"] = df["af"].astype(float); df["depth"] = df["depth"].astype(int)
    global CALLERS
    CALLERS = [k for k in CALLERS if k in set(m.caller)]   # a run made before a caller was added has no rows for it
    main_m, main_c = m[m.set == "main"], c[c.set == "main"]
    panels = []
    os.makedirs(a.out_dir, exist_ok=True)

    fig = plt.figure(figsize=(183 * MM, 150 * MM))
    gs = fig.add_gridspec(3, 4, hspace=0.75, wspace=0.35, height_ratios=[1, 1, 1])
    afs = [1.0, 0.5, 0.3, 0.2, 0.1]
    depths = [10, 20, 30, 50]
    # rows 1 and 2: the same four strata, recall above, precision below
    cuts = [
        ("INS by size", "event size (bp)\n30x, AF 1.0", "size_bin", SIZE_ORDER[:4],
         lambda d: d[(d.depth == 30) & (d.af == 1.0) & (d["type"] == "INS")], None, 25),
        ("DEL by size", "event size (bp)\n30x, AF 1.0", "size_bin", SIZE_ORDER[:4],
         lambda d: d[(d.depth == 30) & (d.af == 1.0) & (d["type"] == "DEL")], None, 25),
        ("by AF", "allele fraction\nall events, 30x", "af", afs, lambda d: d[d.depth == 30], None, 0),
        ("by depth", "depth (x)\nall events, AF 0.5", "depth", depths, lambda d: d[d.af == 0.5], [str(v) for v in depths], 0),
    ]
    for j, (title, xlabel, col, values, sel, xt, rot) in enumerate(cuts):
        for row, metric, tag in ((0, "recall", ""), (1, "precision", "2")):
            ax = fig.add_subplot(gs[row, j])
            letter = "abcd"[j] + tag
            draw(ax, sel(main_m), sel(main_c), col, values, metric, xlabel,
                 f"{letter}  {metric} {title}", panels, f"{letter}_{col}", xticklabels=xt, rotate=rot)
            if j == 0:
                ax.set_ylabel(metric)
            else:
                ax.set_yticklabels([])
    # e: precision vs recall over the main grid, strict and with duplicates removed
    ax = fig.add_subplot(gs[2, 0:2])
    for k in CALLERS:
        rec, prec, prec_d, n, tp, ctp, bad, dup = prf(main_m[main_m.caller == k], main_c[main_c.caller == k])
        f1 = 2 * prec * rec / (prec + rec) if prec + rec else np.nan
        panels.append(pd.DataFrame([dict(panel="e_overall", caller=k, x="all", recall=rec, precision=prec,
                                         precision_dedup=prec_d, n_truth=n, TP=tp, calls_TP=ctp, calls_bad=bad,
                                         calls_duplicate=dup, f1=f1)]))
        ax.scatter([rec], [prec], color=COLOR[k], marker=MARK[k], s=38, zorder=4,
                   label=f"{SHORT.get(k, k).replace(chr(10), ' ')} (F1 {f1:.2f})" if not np.isnan(f1) else k)
        for ty in ("INS", "DEL", "REP", "INV"):
            r2, p2, *_ = prf(main_m[(main_m.caller == k) & (main_m["type"] == ty)], main_c[(main_c.caller == k) & (main_c["type"] == ty)])
            panels.append(pd.DataFrame([dict(panel="e_type", caller=k, x=ty, recall=r2, precision=p2)]))
    ax.set_xlim(-0.03, 1.05); ax.set_ylim(-0.03, 1.05); ax.set_xlabel("recall"); ax.set_ylabel("precision")
    ax.set_title(f"e  main grid, {main_m.case.nunique()} cases", loc="left")
    # the legend goes BELOW the axes: every caller sits at precision >= 0.75, so an in-axes legend of six entries
    # ran over the markers whatever corner it was given (shuai, 2026-09-19)
    ax.grid(lw=0.3, alpha=0.5)
    ax.legend(loc="lower left", ncol=1, frameon=False, handletextpad=0.3, borderaxespad=0.3, fontsize=6.5)
    # the non-TP census and the insertion-size exactness are no longer drawn (shuai, 2026-09-23) but stay in panels.csv
    for k in CALLERS:
        for st in ("duplicate", "mistyped", "FP"):
            v = int(((main_c.caller == k) & (main_c.status == st)).sum())
            panels.append(pd.DataFrame([dict(panel="f_bad_calls", caller=k, x=st, calls_bad=v)]))
    ins = main_m[(main_m["type"] == "INS") & main_m.status.isin(["TP", "mistyped"]) & main_m.call_size.notna()]
    for k in CALLERS:
        sk = ins[ins.caller == k]
        if len(sk):
            exact = float((abs(sk.call_size.astype(float) - sk["size"]) <= 0.01 * sk["size"]).mean())
            panels.append(pd.DataFrame([dict(panel="g_ins_size", caller=k, x="exact_within_1pct", recall=exact, n_truth=len(sk))]))
    # f: long events, half a row, the value in every cell (no colour bar)
    ax = fig.add_subplot(gs[2, 2:4])
    long_m = m[m.set == "long"]
    cols = [(ty, sz, af) for af in (1.0, 0.3) for ty in ("INS", "DEL") for sz in (50000, 100000)]
    mat = np.full((len(CALLERS), len(cols)), np.nan)
    for i, k in enumerate(CALLERS):
        for j, (ty, sz, af) in enumerate(cols):
            s = long_m[(long_m.caller == k) & (long_m["type"] == ty) & (long_m["size"] == sz) & (long_m.af == af)]
            if len(s):
                mat[i, j] = (s.status == "TP").mean()
                panels.append(pd.DataFrame([dict(panel="h_long", caller=k, x=f"{ty}_{sz}_af{af}", recall=mat[i, j],
                                                 n_truth=len(s), TP=int((s.status == 'TP').sum()))]))
    im = ax.imshow(mat, cmap="viridis", vmin=0, vmax=1, aspect="auto")
    ax.set_yticks(range(len(CALLERS))); ax.set_yticklabels([SHORT.get(k, k) for k in CALLERS], fontsize=6)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels([f"{ty}\n{sz // 1000} kb" for ty, sz, af in cols], fontsize=6)
    ax.tick_params(length=0)
    for af, j0 in ((1.0, 0), (0.3, 4)):        # the two AF groups, named above the columns
        ax.text(j0 + 1.5, -0.65, f"AF {af}", ha="center", va="bottom", fontsize=6.5)
    ax.axvline(3.5, color="white", lw=1.5)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if not np.isnan(mat[i, j]):
                ax.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=6, color="white" if mat[i, j] < 0.6 else "black")
    ax.set_title(f"f  recall, 50 and 100 kb events, 30x ({long_m.seed.nunique()} seeds)", loc="left", pad=14)
    [sp.set_visible(False) for sp in ax.spines.values()]
    handles = [plt.Line2D([], [], color=COLOR[k], marker=MARK[k], ms=3.8, lw=1.2,
                          label=SHORT.get(k, k).replace("\n", " ")) for k in CALLERS]
    fig.legend(handles=handles, loc="upper center", ncol=len(CALLERS), frameon=False, bbox_to_anchor=(0.5, 1.0),
               columnspacing=1.6)
    fig.subplots_adjust(top=0.92, bottom=0.075, left=0.08, right=0.985)
    pdf = os.path.join(a.out_dir, f"{a.run}.pdf"); png = os.path.join(a.out_dir, f"{a.run}.png")
    fig.savefig(pdf); fig.savefig(png, dpi=300)
    m.to_csv(os.path.join(a.out_dir, f"{a.run}_source_data_events.csv"), index=False)
    c.to_csv(os.path.join(a.out_dir, f"{a.run}_source_data_calls.csv"), index=False)
    pan = pd.concat(panels, ignore_index=True); pan.to_csv(os.path.join(a.out_dir, f"{a.run}_panels.csv"), index=False)
    print(f"figure: {pdf}\nfigure: {png}\nsource data: {a.out_dir}/{a.run}_source_data_events.csv, {a.run}_source_data_calls.csv, {a.run}_panels.csv")
    d = pan[pan.panel == "e_overall"][["caller", "recall", "precision", "precision_dedup", "f1", "n_truth", "calls_bad", "calls_duplicate"]]
    print("main grid overall:\n" + d.to_string(index=False))


if __name__ == "__main__":
    main()
