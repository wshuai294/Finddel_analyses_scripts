#!/home/shuaiw/miniconda3/envs/sv_bench/bin/python
"""Toy for Figure 2c (shuai 2026-11-17: "how will it look if I separate different CPR classes in panel c ... others are
phylum, and CPR are classes"). Rows = the phyla of panel c without Patescibacteriota (model_estimates.tsv, model D+P) plus
the CPR classes (fig2_supp5_cpr_classes_estimates.csv, the same model with the phylum's level split into classes; the
pooled small classes are left out). Figure 2 is not touched.
usage: python bench/plot_fig2c_cpr_classes_toy.py [fig dir]
"""
import os
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from release_stats import GROUP_COLORS  # noqa: E402

D = sys.argv[1] if len(sys.argv) > 1 else "/groups/banfield/projects/multienv/findel/bench/figures/indel_landscape_2026-11-16"
OUT, REPO = f"{D}/toy", os.path.dirname(os.path.abspath(__file__)) + "/figures/fig2c_cpr_classes_toy"
INK, GRID = "#222222", "#DDDDDD"
plt.rcParams.update({"font.size": 6.5, "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
                     "pdf.fonttype": 42, "axes.linewidth": 0.5, "axes.spines.top": False, "axes.spines.right": False})
e = pd.read_csv(f"{D}/model_estimates.tsv", sep="\t")
e = e[(e.model == "D+P") & (e.factor == "phylum") & (e.response == "InDels with a mobility gene") & ~e.level.isin(["other", "Patescibacteriota"])]
rows = [dict(label=f"{r.level} ({r.genomes})", est=r.est_per_mb, lo=r.ci_lo, hi=r.ci_hi, group=r.host_group, cpr_class=0) for r in e.itertuples()]
c = pd.read_csv(f"{D}/fig2_supp5_cpr_classes_estimates.csv")
rows += [dict(label=f"{r.group} ({r.genomes})", est=r.est_per_mb, lo=r.ci_lo, hi=r.ci_hi, group="CPR", cpr_class=1)
         for r in c[c.group != "other CPR classes"].itertuples()]
t = pd.DataFrame(rows).sort_values("est", ascending=False).reset_index(drop=True)
os.makedirs(OUT, exist_ok=True)
t.to_csv(f"{OUT}/fig2c_cpr_classes_toy.csv", index=False)
fig, ax = plt.subplots(figsize=(80 / 25.4, 88 / 25.4))
fig.subplots_adjust(left=0.42, right=0.97, top=0.9, bottom=0.11)
y = np.arange(len(t))
for yi, r in zip(y, t.itertuples()):
    col = GROUP_COLORS[r.group]
    ax.plot([max(r.lo, 0.1), r.hi], [yi, yi], color=col, lw=1.4, solid_capstyle="round", zorder=2)
    ax.plot(r.est, yi, "o", ms=4.2, color=col, mec="white", mew=0.6, zorder=3)
ax.set_xscale("log"); ax.set_xlim(0.1, 40); ax.set_xticks([0.1, 1, 10]); ax.set_xticklabels(["0.1", "1", "10"])
ax.set_yticks(y); ax.set_yticklabels(t.label)
for lab, r in zip(ax.get_yticklabels(), t.itertuples()):
    if r.cpr_class:
        lab.set_color(GROUP_COLORS["CPR"]); lab.set_fontweight("bold")
ax.set_ylim(len(t) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
ax.set_xlabel("InDels per Mb at 30x depth")
LAB = {"CPR": "CPR (classes)", "DPANN": "DPANN", "bacteria (other)": "other bacteria", "archaea (other)": "other archaea"}
fig.legend(handles=[plt.Line2D([], [], marker="o", ls="", ms=4.2, color=GROUP_COLORS[k], mec="white", mew=0.6, label=LAB[k]) for k in LAB],
           frameon=False, loc="upper left", bbox_to_anchor=(0.05, 1.0), ncol=2, handletextpad=0.0, columnspacing=0.8, labelspacing=0.2)
for ext in ("pdf", "png"):
    fig.savefig(f"{OUT}/fig2c_cpr_classes_toy.{ext}", dpi=300)
os.makedirs(REPO, exist_ok=True)
for f in ("fig2c_cpr_classes_toy.pdf", "fig2c_cpr_classes_toy.png", "fig2c_cpr_classes_toy.csv"):
    shutil.copy(f"{OUT}/{f}", REPO)
print("figure:", f"{REPO}/fig2c_cpr_classes_toy.png")
