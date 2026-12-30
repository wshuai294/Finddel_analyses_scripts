#!/home/shuaiw/miniconda3/envs/sv_bench/bin/python
"""Figure 2, supplement 7: is panel c robust? Without the depth regression (a, b; shuai 2026-11-17: "people may not believe
the depth regression model") and against the fit on all genomes (c, d; shuai 2026-11-18: "maybe a high indel density cpr
are detected multiple times"; merged into one figure at his word). Figure 2c itself is fitted on one genome per strain
cluster since 2026-11-18 (shuai: "replace it"), so a and b use those genomes and d compares them with all genomes.

Reads indel_landscape_source_data.csv of Figure 2 (one row per survey genome: depth, InDels, length, host group, the
group of panel c = phylum_model, is_representative). Nothing is modelled here.
  a  every genome: InDels per Mb against read depth, coloured by host group (genomes without an InDel on the bottom
     line); lines = the pooled density (InDels / Mb summed over the genomes) of a host group in each depth stratum with
     >= MIN_BIN genomes
  b  only the genomes in one depth window (default 20x to 50x), no correction: per group of panel c with >= MIN_WIN
     genomes in the window, every genome (points), the median (bar) and the pooled density (diamond); ordered by the median
  c  genomes and genome clusters (the ANI cutoff of bench/indel_landscape_derep.py) per group of panel c
  d  the model of panel c on one genome per cluster (left, = Figure 2c) and on all genomes (right), each ordered by its own estimate,
     95 % bootstrap intervals (c, d: tables of bench/indel_landscape_derep.py cluster / compare, to be run first)
Writes Fig2_supp7_robustness.pdf / .png and fig2_supp7_*.csv into --fig-dir, copies into --paper-copy.
usage: python bench/plot_fig2_supp_robustness.py [--fig-dir DIR] [--window 20 50]
"""
import argparse
import os
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from release_stats import GROUP_COLORS  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()
ap.add_argument("--fig-dir", default=f"{F}/bench/figures/indel_landscape_2026-11-16")
ap.add_argument("--paper-copy", default=f"{HERE}/figures/paper_final/fig2_indel_landscape")
ap.add_argument("--window", type=float, nargs=2, default=[20, 50])
a = ap.parse_args()
D, (LO, HI) = a.fig_dir, a.window
MIN_BIN, MIN_WIN, FLOOR = 5, 5, 0.03          # FLOOR: where a genome without an InDel is drawn on the log axis
EDGES = [5, 10, 20, 50, 100, 1000]
GROUPS = ["CPR", "DPANN", "bacteria (other)", "archaea (other)"]
LABEL = {"CPR": "CPR", "DPANN": "DPANN", "bacteria (other)": "other bacteria", "archaea (other)": "other archaea"}
INK, GRID = "#222222", "#DDDDDD"
plt.rcParams.update({"font.size": 6.5, "axes.titlesize": 7, "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6,
                     "legend.fontsize": 6, "pdf.fonttype": 42, "axes.linewidth": 0.5, "axes.spines.top": False, "axes.spines.right": False})

g_all = pd.read_csv(f"{D}/indel_landscape_source_data.csv", low_memory=False, dtype={"sample": str})
g = g_all[g_all.is_representative == 1].copy()          # a, b: the genomes of the models of Figure 2 (one per strain cluster)
g["mb"] = g.genome_length / 1e6
g["stratum"] = pd.cut(g.depth_used, EDGES, right=False, labels=[f"{EDGES[i]:g}-{EDGES[i + 1]:g}x" if i < len(EDGES) - 2 else f">= {EDGES[i]:g}x"
                                                                 for i in range(len(EDGES) - 1)]).astype(str)
rows = []
for (k, st), x in g.groupby(["host_group", "stratum"]):
    rows.append(dict(host_group=k, stratum=st, genomes=len(x), median_depth=round(x.depth_used.median(), 1), indels=int(x.n_indel.sum()),
                     mb=round(x.mb.sum(), 2), pooled_per_mb=round(x.n_indel.sum() / x.mb.sum(), 3),
                     pct_genomes_with_indel=round(100 * (x.n_indel > 0).mean(), 1)))
strata = pd.DataFrame(rows)
strata.to_csv(f"{D}/fig2_supp7_depth_strata.csv", index=False)
w = g[(g.depth_used >= LO) & (g.depth_used < HI) & (g.phylum_model != "other")]
rows = []
for k, x in w.groupby("phylum_model"):
    if len(x) >= MIN_WIN:
        rows.append(dict(group=k, host_group=x.host_group.mode().iloc[0], genomes=len(x), samples=x["sample"].nunique(), median_depth=round(x.depth_used.median(), 1),
                         indels=int(x.n_indel.sum()), mb=round(x.mb.sum(), 2), pooled_per_mb=round(x.n_indel.sum() / x.mb.sum(), 3),
                         median_per_mb=round(x.indel_per_mb.median(), 3), pct_genomes_with_indel=round(100 * (x.n_indel > 0).mean(), 1)))
win = pd.DataFrame(rows).sort_values(["median_per_mb", "pooled_per_mb"], ascending=False).reset_index(drop=True)
win.to_csv(f"{D}/fig2_supp7_depth_window_groups.csv", index=False)
w[w.phylum_model.isin(win.group)][["genome_id", "sample", "habitat", "host_group", "phylum_model", "depth_used", "genome_length", "n_indel",
                                   "indel_per_mb"]].to_csv(f"{D}/fig2_supp7_depth_window_genomes.csv", index=False)
print(f"window {LO:g}x to {HI:g}x: {len(w)} genomes, {len(win)} groups with >= {MIN_WIN}")
print(win[["group", "genomes", "samples", "median_depth", "indels", "pooled_per_mb", "median_per_mb"]].to_string(index=False))
print(strata.pivot(index="stratum", columns="host_group", values="pooled_per_mb").reindex([s for s in dict.fromkeys(g.sort_values("depth_used").stratum)]).to_string())

fig = plt.figure(figsize=(183 / 25.4, 168 / 25.4))
# ------------------------------------------------------------------------------------------------- a
ax = fig.add_axes([0.065, 0.59, 0.4, 0.34])
ax.text(-0.14, 1.1, "a", transform=ax.transAxes, fontsize=9, fontweight="bold", color=INK)
rng = np.random.default_rng(0)
for k in ["bacteria (other)", "archaea (other)", "DPANN", "CPR"]:
    x = g[g.host_group == k]
    y = np.where(x.n_indel > 0, x.indel_per_mb, FLOOR * np.exp(rng.uniform(-0.12, 0.12, len(x))))
    ax.scatter(x.depth_used, y, s=5, color=GROUP_COLORS[k], alpha=0.5, lw=0, zorder=2)
for k in GROUPS:
    s = strata[(strata.host_group == k) & (strata.genomes >= MIN_BIN)].sort_values("median_depth")
    ax.plot(s.median_depth, s.pooled_per_mb.clip(lower=FLOOR), "-o", color=GROUP_COLORS[k], lw=1.3, ms=3.6, mec="white", mew=0.5, zorder=4,
            label=f"{LABEL[k]} ({int((g.host_group == k).sum())})")
for e in EDGES[1:-1]:
    ax.axvline(e, color=GRID, lw=0.4, zorder=0)
ax.axvspan(LO, HI, color="#F2F2F2", zorder=0, lw=0)
ax.text(np.sqrt(LO * HI), 95, "window of b", ha="center", va="top", fontsize=5.6, color="#666666")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(5, 400); ax.set_ylim(FLOOR * 0.7, 120)
ax.set_xticks([5, 10, 20, 50, 100, 300]); ax.set_xticklabels(["5", "10", "20", "50", "100", "300"]); ax.minorticks_off()
ax.set_yticks([FLOOR, 0.1, 1, 10, 100]); ax.set_yticklabels(["0", "0.1", "1", "10", "100"])
ax.set_xlabel("read depth of the genome (x)\n(point = a genome, line = pooled density of the host group per depth stratum)")
ax.set_ylabel("InDels per Mb, as observed")
ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=4, handlelength=1.4, handletextpad=0.3, columnspacing=0.9, borderaxespad=0.2)
# ------------------------------------------------------------------------------------------------- b
ax = fig.add_axes([0.66, 0.59, 0.32, 0.34])
ax.text(-0.62, 1.1, "b", transform=ax.transAxes, fontsize=9, fontweight="bold", color=INK)
yy = np.arange(len(win))
for yi, r in zip(yy, win.itertuples()):
    x = w[w.phylum_model == r.group]
    c = GROUP_COLORS[r.host_group]
    v = np.where(x.n_indel > 0, x.indel_per_mb, FLOOR)
    ax.scatter(v, yi + rng.uniform(-0.28, 0.28, len(x)), s=4, color=c, alpha=0.5, lw=0, zorder=2)
    ax.plot([max(r.median_per_mb, FLOOR)] * 2, [yi - 0.4, yi + 0.4], color=INK, lw=1.3, zorder=3)
    ax.plot(max(r.pooled_per_mb, FLOOR), yi, "D", ms=3.2, mfc="white", mec=INK, mew=0.7, zorder=4)
ax.set_xscale("log"); ax.set_xlim(FLOOR * 0.7, 120)
ax.set_xticks([FLOOR, 0.1, 1, 10, 100]); ax.set_xticklabels(["0", "0.1", "1", "10", "100"]); ax.minorticks_off()
ax.set_yticks(yy); ax.set_yticklabels([f"{r.group} ({r.genomes})" for r in win.itertuples()])
for lab, r in zip(ax.get_yticklabels(), win.itertuples()):
    if r.host_group == "CPR":
        lab.set_color(GROUP_COLORS["CPR"]); lab.set_fontweight("bold")
ax.set_ylim(len(win) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
ax.set_xlabel(f"InDels per Mb, genomes at {LO:g}x to {HI:g}x only\n(point = a genome, bar = median, diamond = pooled)")
# ------------------------------------------------------------------------------------------------- c, d: one genome per species
est = pd.read_csv(f"{D}/fig2_supp7_derep_estimates.csv")
cl = pd.read_csv(f"{D}/genome_clusters.csv")
assert set(cl.genome_id) == set(g_all.genome_id) and set(cl.genome_id[cl.is_representative == 1]) == set(g.genome_id), \
    "the cluster table is not the one of the source data: run bench/indel_landscape_derep.py cluster, then bench/indel_landscape_data.py --clusters"
A, R = [est[est.set == t].set_index("group") for t in ("all genomes", "one genome per cluster")]
ANI, AF = float(est.min_ani.iloc[0]), float(est.min_aligned_fraction.iloc[0])
UNIT = "species" if ANI <= 96 else "strain"
order = list(R.sort_values("est_per_mb", ascending=False).index)
yy = np.arange(len(order))
ax = fig.add_axes([0.14, 0.08, 0.12, 0.37])
ax.text(-1.08, 1.11, "c", transform=ax.transAxes, fontsize=9, fontweight="bold", color=INK)
for yi, k in zip(yy, order):
    c = GROUP_COLORS[A.loc[k].host_group]
    ax.barh(yi - 0.19, A.loc[k].genomes, height=0.36, color=c, alpha=0.35, edgecolor="none")
    ax.barh(yi + 0.19, R.loc[k].genomes, height=0.36, color=c, edgecolor="none")
    ax.text(A.loc[k].genomes + 5, yi, f"{A.loc[k].genomes} / {R.loc[k].genomes}", va="center", ha="left", fontsize=5.4, color=INK)
ax.set_yticks(yy); ax.set_yticklabels(order)
for lab, k in zip(ax.get_yticklabels(), order):
    if A.loc[k].host_group == "CPR":
        lab.set_color(GROUP_COLORS["CPR"]); lab.set_fontweight("bold")
ax.set_ylim(len(order) - 0.4, -0.6); ax.tick_params(axis="y", length=0); ax.set_xlim(0, A.genomes.max() * 1.55)
ax.set_xlabel(f"genomes (pale) /\nclusters at ANI >= {ANI:g} % (full)")
# d: the two fits side by side, each ordered by its own estimate (shuai 2026-11-18: "each sorted themselves")
for q, x0, letter, title in ((R, 0.41, "d", f"one genome per {UNIT} cluster\n({cl.cluster.nunique():,}; Figure 2c)"),
                             (A, 0.775, "", f"all genomes\n({len(cl):,})")):
    q = q.sort_values("est_per_mb", ascending=False)
    ax = fig.add_axes([x0, 0.08, 0.2, 0.37])
    if letter:
        ax.text(-0.66, 1.11, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", color=INK)
    for yi, r in enumerate(q.itertuples()):
        c = GROUP_COLORS[r.host_group]
        ax.plot([max(r.ci_lo, 0.1), r.ci_hi], [yi] * 2, color=c, lw=1.2, solid_capstyle="round", zorder=2)
        ax.plot(r.est_per_mb, yi, "o", ms=3.8, mfc=c, mec=c, mew=0.8, zorder=3)
    ax.set_xscale("log"); ax.set_xlim(0.1, 60); ax.set_xticks([0.1, 1, 10]); ax.set_xticklabels(["0.1", "1", "10"])
    ax.set_yticks(np.arange(len(q))); ax.set_yticklabels(q.index); ax.set_ylim(len(q) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
    for lab, r in zip(ax.get_yticklabels(), q.itertuples()):
        if r.host_group == "CPR":
            lab.set_color(GROUP_COLORS["CPR"]); lab.set_fontweight("bold")
    ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
    ax.set_title(title, loc="left", pad=3)
    ax.set_xlabel("InDels per Mb at 30x depth\n(model of Figure 2c, 95 % interval)")
print(f"c, d: ANI >= {ANI:g} %, aligned fraction >= {AF:g} %: {len(cl)} genomes, {cl.cluster.nunique()} clusters; Spearman rho of the group estimates, one per cluster against all genomes: "
      f"{A.est_per_mb.corr(R.est_per_mb.reindex(A.index), method='spearman'):.3f}")
for ext in ("pdf", "png"):
    fig.savefig(f"{D}/Fig2_supp7_robustness.{ext}", dpi=300)
if a.paper_copy and os.path.isdir(a.paper_copy):
    for ext in ("pdf", "png"):
        shutil.copy(f"{D}/Fig2_supp7_robustness.{ext}", a.paper_copy)
    for t in ("depth_strata", "depth_window_groups", "depth_window_genomes"):
        shutil.copy(f"{D}/fig2_supp7_{t}.csv", f"{a.paper_copy}/source_data/")
print("figure:", f"{D}/Fig2_supp7_robustness.png")
