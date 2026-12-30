#!/usr/bin/env python
"""Figure 2, supplementary: every InDel with a mobility gene (the transposase-only ones included) per phylum / CPR class.

shuai 2026-11-20: "give a separate figure show the number of all indels with mobility genes, rank and corresponding
proportion". The main figure's panels c and d count only the InDels / elements with a recombinase since 2026-11-19;
this figure is the same groups for the response "InDels with a mobility gene" (recombinase or transposase inside).

  a  number of InDels with a mobility gene in the group (all survey genomes of the group; bar end: the number and the genomes)
  b  InDels with a mobility gene per Mb at 30x depth: the model D+P of bench/indel_landscape_data.py (one genome per
     strain cluster, 95 % bootstrap interval). The rows of all three panels are sorted by this value: the rank
  c  the InDels of panel a by the mobility gene inside (%), i.e. the proportion behind each number of a

Groups = the levels of the model (a phylum, or a CPR class, with >= 5 genomes in the model; "other" not drawn).
Reads <fig-dir>/model_estimates.tsv, indel_landscape_source_data.csv, panel_b_events.csv (all written by
bench/indel_landscape_data.py); nothing is modelled here.
Writes <fig-dir>/Fig2_supp9_mobility_gene_rank.{pdf,png}, fig2_supp9_mobility_gene_rank.csv (one row per group) and
fig2_supp9_mobility_gene_rank_genomes.csv (one row per survey genome of a drawn group); --paper-copy copies them into
the paper folder (figures beside the others, tables into source_data/).
Usage (env sv_bench):
  /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_fig2_supp_mobility_rank.py \
      --fig-dir /groups/banfield/projects/multienv/findel/bench/figures/indel_landscape_2026-11-16 \
      --paper-copy bench/figures/paper_final/fig2_indel_landscape
"""
import argparse, os, shutil, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from release_stats import GROUP_COLORS  # noqa: E402  (the palette of the host groups, as in the main figure)

ap = argparse.ArgumentParser()
ap.add_argument("--fig-dir", default="/groups/banfield/projects/multienv/findel/bench/figures/indel_landscape_2026-11-16")
ap.add_argument("--paper-copy", default="")
a = ap.parse_args()
D, NAME = a.fig_dir, "Fig2_supp9_mobility_gene_rank"
plt.rcParams.update({"font.size": 6.5, "axes.titlesize": 7, "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6,
                     "legend.fontsize": 6, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "axes.spines.top": False, "axes.spines.right": False})
MM, INK, GRID, REF = 1 / 25.4, "#222222", "#DDDDDD", 30
RESPONSE = "InDels with a mobility gene"
# names, order and colours of the mobility gene inside an InDel: those of bench/plot_indel_landscape.py
MOB = ["LSR", "tyrosine_recombinase", "small_serine_recombinase", "DDE_IS_transposase"]
MOB_COL = {"LSR": "#0072B2", "tyrosine_recombinase": "#E69F00", "small_serine_recombinase": "#56B4E9", "DDE_IS_transposase": "#8C8C8C"}
MOB_LABEL = {"LSR": "large serine recombinase", "tyrosine_recombinase": "tyrosine recombinase",
             "small_serine_recombinase": "small serine recombinase", "DDE_IS_transposase": "transposase only"}
GROUPS = ["CPR", "DPANN", "bacteria (other)", "archaea (other)"]
GROUP_LABEL = {"CPR": "CPR (classes)", "DPANN": "DPANN", "bacteria (other)": "other bacteria", "archaea (other)": "other archaea"}

g = pd.read_csv(f"{D}/indel_landscape_source_data.csv", dtype={"sample": str}, low_memory=False)
g = g[g.set == "survey"]
ev = pd.read_csv(f"{D}/panel_b_events.csv", dtype={"sample": str}, low_memory=False)
ev = ev[(ev.set == "survey") & (ev.counted == 1)]
assert set(ev.mobility_gene) <= set(MOB)
est = pd.read_csv(f"{D}/model_estimates.tsv", sep="\t")
e = est[(est.response == RESPONSE) & (est.model == "D+P") & (est.factor == "phylum") & (est.level != "other")]
e = e.sort_values("est_per_mb", ascending=False).reset_index(drop=True)

# the events of every survey genome by mobility gene; their sum is the genome's n_indel of the model
pg = ev.groupby(["genome_id", "mobility_gene"]).size().unstack(fill_value=0).reindex(columns=MOB, fill_value=0)
pg = g[["genome_id", "sample", "habitat", "host_group", "phylum", "cpr_class", "phylum_model", "genome_length", "depth_used",
        "n_indel", "is_representative"]].merge(pg, left_on="genome_id", right_index=True, how="left").fillna({c: 0 for c in MOB})
pg[MOB] = pg[MOB].astype(int)
assert (pg[MOB].sum(1) == pg.n_indel).all(), "panel_b_events.csv does not add up to n_indel of the source data"
grp = pg.groupby("phylum_model")
t = e[["level", "host_group", "genomes", "genomes_all", "events", "est_per_mb", "ci_lo", "ci_hi", "ci_unit"]].rename(
    columns={"level": "group", "genomes": "genomes_in_model", "genomes_all": "genomes_survey", "events": "indels_model_genomes"})
t.insert(0, "rank", np.arange(1, len(t) + 1))
t["indels_survey_genomes"] = t.group.map(grp.n_indel.sum()).astype(int)
assert (t.genomes_survey == t.group.map(grp.size())).all()
for c in MOB:
    t[f"n_{c}"] = t.group.map(grp[c].sum()).astype(int)
for c in MOB:
    t[f"pct_{c}"] = (100 * t[f"n_{c}"] / t.indels_survey_genomes.where(t.indels_survey_genomes > 0)).round(2)
t["pct_with_recombinase"] = (100 - t.pct_DDE_IS_transposase).round(2)
t.to_csv(f"{D}/fig2_supp9_mobility_gene_rank.csv", index=False)
pg[pg.phylum_model.isin(t.group)].rename(columns={c: f"n_{c}" for c in MOB}).to_csv(
    f"{D}/fig2_supp9_mobility_gene_rank_genomes.csv", index=False)

n, y = len(t), np.arange(len(t))
H = 27 + 3.3 * n                                   # mm: 3.3 per row, 14 above the rows (legends, panel letters), 13 below
fig = plt.figure(figsize=(183 * MM, H * MM))
top, bot, leg = 1 - 14 / H, 13 / H, 1 - 14 / H + 5.5 / H
col = [GROUP_COLORS[h] for h in t.host_group]


def panel(ax, letter, dx):
    ax.text(dx, 1.02, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="right", color=INK)


def rows(ax, labels=False):
    ax.set_ylim(n - 0.4, -0.6); ax.set_yticks(y); ax.tick_params(axis="y", length=0)
    ax.set_yticklabels([f"{r.rank}  {r.group}" for r in t.itertuples()] if labels else [])
    if labels:
        for lab, r in zip(ax.get_yticklabels(), t.itertuples()):
            if r.host_group == "CPR":                    # the CPR rows are classes, the others phyla
                lab.set_color(GROUP_COLORS["CPR"]); lab.set_fontweight("bold")
    else:
        ax.spines["left"].set_visible(False)
    ax.set_axisbelow(True)


# a: the number of InDels with a mobility gene
ax = fig.add_axes([0.150, bot, 0.215, top - bot]); panel(ax, "a", -0.62)
ax.barh(y, t.indels_survey_genomes, height=0.72, color=col, edgecolor="white", linewidth=0.3)
xmax = t.indels_survey_genomes.max()
for yi, r in zip(y, t.itertuples()):
    ax.text(r.indels_survey_genomes + 0.015 * xmax, yi, f"{r.indels_survey_genomes:,} ({r.genomes_survey})", va="center", ha="left",
            fontsize=5.5, color=INK)
ax.set_xlim(0, xmax * 1.42); ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3, integer=True))
ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{int(v):,}"))
ax.grid(axis="x", color=GRID, lw=0.4); rows(ax, labels=True)
ax.set_xlabel("InDels with a mobility gene\n(genomes of the group)")

# b: per Mb at the reference depth, the value that ranks the rows
ax = fig.add_axes([0.400, bot, 0.215, top - bot]); panel(ax, "b", -0.02)
for yi, r in zip(y, t.itertuples()):
    ax.plot([r.ci_lo, r.ci_hi], [yi, yi], color=GROUP_COLORS[r.host_group], lw=1.4, solid_capstyle="round", zorder=2)
    ax.plot(r.est_per_mb, yi, "o", ms=4.2, color=GROUP_COLORS[r.host_group], mec="white", mew=0.6, zorder=3)
ax.set_xlim(0, float(np.ceil(t.ci_hi.max() * 1.03))); ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4, integer=True))
ax.grid(axis="x", color=GRID, lw=0.4); rows(ax)
ax.set_xlabel(f"InDels with a mobility gene\nper Mb at {REF}x depth (95 % interval)")

# c: the InDels of a by the mobility gene inside
ax = fig.add_axes([0.650, bot, 0.215, top - bot]); panel(ax, "c", -0.02)
left = np.zeros(n)
for c in MOB:
    w = t[f"pct_{c}"].fillna(0).values
    ax.barh(y, w, left=left, height=0.72, color=MOB_COL[c], edgecolor="white", linewidth=0.3, label=MOB_LABEL[c])
    left += w
for yi, r in zip(y, t.itertuples()):
    ax.text(101.5, yi, f"{r.pct_with_recombinase:.0f} %", va="center", ha="left", fontsize=5.5, color=INK)
ax.text(101.5, -0.66, "with a\nrecombinase", va="bottom", ha="left", fontsize=5.5, color=INK, linespacing=0.95)
ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100]); rows(ax)
ax.set_xlabel("InDels by mobility gene inside (%)")
ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.650, leg), bbox_transform=fig.transFigure, ncol=2, handlelength=0.9, handletextpad=0.4,
          columnspacing=0.8, labelspacing=0.2, borderaxespad=0.0, fontsize=5.6)
fig.legend(handles=[plt.Line2D([], [], marker="o", ls="", ms=4.2, color=GROUP_COLORS[k], mec="white", mew=0.6, label=GROUP_LABEL[k])
                    for k in GROUPS], frameon=False, loc="lower left", bbox_to_anchor=(0.150, leg), ncol=4,
           handletextpad=0.0, columnspacing=0.6, borderaxespad=0.0)

for ext in ("pdf", "png"):
    fig.savefig(f"{D}/{NAME}.{ext}", dpi=300, bbox_inches="tight")
plt.close(fig)
if a.paper_copy:
    os.makedirs(f"{a.paper_copy}/source_data", exist_ok=True)
    for ext in ("pdf", "png"):
        shutil.copy(f"{D}/{NAME}.{ext}", a.paper_copy)
    for f in ("fig2_supp9_mobility_gene_rank.csv", "fig2_supp9_mobility_gene_rank_genomes.csv"):
        shutil.copy(f"{D}/{f}", f"{a.paper_copy}/source_data")
print("figure:", f"{D}/{NAME}.pdf", f"{D}/{NAME}.png")
print(t[["rank", "group", "genomes_in_model", "genomes_survey", "indels_survey_genomes", "est_per_mb", "ci_lo", "ci_hi",
         "pct_with_recombinase"]].to_string(index=False))
