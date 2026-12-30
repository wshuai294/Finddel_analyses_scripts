#!/home/shuaiw/miniconda3/envs/methy/bin/python
"""Figure 2, supplement 5: the classes of Patescibacteriota (CPR), InDel density and element types (shuai 2026-11-17:
"patescibacteriota has many subgroups ... divide it further, and show the indel density between different groups and the
related proportion of elements, in a separate supp figure").

Reads the tables of Figure 2 (bench/indel_landscape_data.py: indel_landscape_source_data.csv, panel_b_events.csv,
model_fit.tsv, model_estimates.tsv); no genome is computed again.
  class    GTDB r232 class of the genome. The release table mixes two GTDB releases for the soil genomes (Paceibacteria,
           ABY1 are older names): a genome of cpr_genome_tree/2026-11-11 takes the r232 class of that classification.
           Classes with < MIN_GENOMES genomes are pooled as "other CPR classes" (modelled, not drawn in a).
  a        InDels per Mb at 30x: the model of Figure 2c (negative binomial, the depth term Figure 2 chose, one genome
           per strain cluster = the model set of Figure 2) with the phylum factor's Patescibacteriota level replaced by the classes; 95 % interval from the
           cluster bootstrap of Figure 2 (samples within a habitat). Dashed line = the phylum's estimate in Figure 2c.
  b        non-redundant elements of the class by the mobility gene inside (one record per sequence cluster WITHIN the
           class, PASS first, then the longest: the rule of Figure 2d)
  c        habitats of the class's genomes in the model (class and habitat are confounded: read a beside c)
Writes Fig2_supp5_cpr_classes.pdf / .png and fig2_supp5_cpr_classes_{genomes,estimates,elements,habitats}.csv into
--fig-dir, copies into --paper-copy (tables to source_data/).
usage (env methy: statsmodels + matplotlib): python bench/plot_fig2_supp_cpr_classes.py [--fig-dir DIR] [--boot 1000]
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
from indel_landscape_data import FORMS, NB, REF_DEPTH, boot_indices, level_designs, level_estimates  # noqa: E402
from release_stats import GROUP_COLORS, HAB_COLORS  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()
ap.add_argument("--fig-dir", default=f"{F}/bench/figures/indel_landscape_2026-11-16")
ap.add_argument("--release", default=f"{F}/release/complete_indels_2026-11-16")
ap.add_argument("--r232", default=f"{F}/cpr_genome_tree/2026-11-11/gtdbtk_classify/gtdbtk.bac120.summary.tsv")
ap.add_argument("--paper-copy", default=f"{HERE}/figures/paper_final/fig2_indel_landscape")
ap.add_argument("--boot", type=int, default=1000)
a = ap.parse_args()
D = a.fig_dir
MIN_GENOMES, PHY, OTHER = 10, "Patescibacteriota", "other CPR classes"
MOB = ["LSR", "tyrosine_recombinase", "small_serine_recombinase", "DDE_IS_transposase"]
MOB_COL = {"LSR": "#0072B2", "tyrosine_recombinase": "#E69F00", "small_serine_recombinase": "#56B4E9", "DDE_IS_transposase": "#8C8C8C"}
MOB_LABEL = {"LSR": "large serine recombinase", "tyrosine_recombinase": "tyrosine recombinase",
             "small_serine_recombinase": "small serine recombinase", "DDE_IS_transposase": "transposase only"}
INK, GRID = "#222222", "#DDDDDD"
plt.rcParams.update({"font.size": 6.5, "axes.titlesize": 7, "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6,
                     "legend.fontsize": 6, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "axes.spines.top": False, "axes.spines.right": False})

# ------------------------------------------------------------------------------------------------ classes
s = pd.read_csv(f"{D}/indel_landscape_source_data.csv", low_memory=False, dtype={"sample": str})
tax = pd.read_csv(f"{a.release}/stats/per_genome.tsv", sep="\t", dtype=str).set_index("genome_id").tax_class
r = pd.read_csv(a.r232, sep="\t", dtype=str)
r232 = r.set_index("user_genome").classification.str.extract(r"c__([^;]*)")[0]
cpr = s.host_group == "CPR"            # Figure 2 itself models the CPR genomes by class since 2026-11-17
s["class_release"] = s.genome_id.map(tax)
s["cpr_class"] = np.where(cpr, s.genome_id.map(r232).fillna(s.class_release), "")
ren = s[cpr & (s.cpr_class != s.class_release)].groupby(["class_release", "cpr_class"]).size()
print("classes renamed to GTDB r232:", {f"{k[0]} -> {k[1]}": int(v) for k, v in ren.items()})
assert not s.cpr_class.isin(["Paceibacteria", "ABY1"]).any() and (s.cpr_class[cpr] != "").all()
# the model set of Figure 2: one genome per strain cluster (bench/indel_landscape_data.py --clusters, shuai 2026-11-18)
rep = s.is_representative.eq(1) if "is_representative" in s else pd.Series(True, index=s.index)
n = s[cpr & rep].cpr_class.value_counts()
s["cpr_group"] = np.where(cpr, np.where(s.cpr_class.map(n).fillna(0) >= MIN_GENOMES, s.cpr_class, OTHER), "")
print("CPR genomes of the model set per class:", n.to_dict(), "| all genomes:", s[cpr].cpr_class.value_counts().to_dict())

# ------------------------------------------------------------------------------------------------ a: the model
fit = pd.read_csv(f"{D}/model_fit.tsv", sep="\t")
df_ = fit[(fit.table == "depth_form") & (fit.model == "D+H+P")]
term = FORMS[df_.sort_values("aic").term.iloc[0]]               # the depth form Figure 2 chose
s["mb"] = s.genome_length / 1e6
s["lmb"], s["ld"] = np.log(s.mb), np.log(s.depth_used)
# the phylum as one level (the form of Figure 2c before 2026-11-17): the reference line and the reduced model of the test
s["ph0"], s["ph1"] = s.phylum_model.where(~cpr, PHY), np.where(cpr, s.cpr_group, s.phylum_model)
sm = s[rep].reset_index(drop=True)
sm["ph"] = sm.ph0
m0 = NB(f"{term} + C(ph)", sm)
ref = pd.Series(dict(est_per_mb=round(level_estimates(m0, level_designs(m0, sm, "ph"))[PHY], 3)))
sm["ph"] = sm.ph1
m = NB(f"{term} + C(ph)", sm)
des = level_designs(m, sm, "ph")
pt = level_estimates(m, des)
rng, boot = np.random.default_rng(1), []
for _ in range(a.boot):
    boot.append(level_estimates(m, des, m.refit(boot_indices(sm, rng))))
b = pd.DataFrame(boot)
rows = []
for g in sorted(set(s.cpr_group) - {""}):
    x = sm[sm.cpr_group == g]
    rows.append(dict(group=g, genomes=len(x), genomes_all=int((s.cpr_group == g).sum()), samples=x["sample"].nunique(), habitats=x.habitat.nunique(), genomes_with_indel=int((x.n_indel > 0).sum()),
                     indels=int(x.n_indel.sum()), median_depth=round(x.depth_used.median(), 1), est_per_mb=round(pt[g], 3),
                     ci_lo=round(np.nanpercentile(b[g], 2.5), 3), ci_hi=round(np.nanpercentile(b[g], 97.5), 3),
                     classes=";".join(sorted(x.cpr_class.unique())) if g == OTHER else g))
est = pd.DataFrame(rows).sort_values("est_per_mb", ascending=False).reset_index(drop=True)
lr = 2 * (m.llf - m0.llf)
from scipy.stats import chi2  # noqa: E402
k = sm.ph1.nunique() - sm.ph0.nunique()
p_lr = chi2.sf(lr, k)
est["phylum_est_fig2c"], est["lr_chi2_classes_within_phylum"], est["lr_df"], est["lr_p"] = ref.est_per_mb, round(lr, 2), k, p_lr
est.to_csv(f"{D}/fig2_supp5_cpr_classes_estimates.csv", index=False)
print(est[["group", "genomes", "samples", "indels", "est_per_mb", "ci_lo", "ci_hi"]].to_string(index=False))
print(f"classes within the phylum: likelihood ratio chi2 = {lr:.1f}, df = {k}, P = {p_lr:.2g}")
s[cpr][["genome_id", "sample", "habitat", "cpr_class", "class_release", "cpr_group", "genome_length", "depth_used", "n_indel", "indel_per_mb",
        "adj_per_mb"] + [c for c in ("cluster", "is_representative") if c in s]].to_csv(f"{D}/fig2_supp5_cpr_classes_genomes.csv", index=False)

# ------------------------------------------------------------------------------------------------ b: elements
ev = pd.read_csv(f"{D}/panel_b_events.csv", low_memory=False)
ev = ev[(ev.counted == 1) & ev.mobility_gene.isin(MOB)] if "counted" in ev else ev[ev.mobility_gene.isin(MOB)]
ev = ev.merge(s.loc[cpr, ["genome_id", "cpr_class", "cpr_group"]], on="genome_id")
el = ev.assign(p=ev["filter"].ne("PASS")).sort_values(["cpr_group", "element", "p", "element_bp"], ascending=[True, True, True, False]) \
       .drop_duplicates(["cpr_group", "element"]).drop(columns="p")
el.to_csv(f"{D}/fig2_supp5_cpr_classes_elements.csv", index=False)
shared = el.groupby("element").cpr_group.nunique()
print("elements:", len(el), "| sequence clusters in two groups:", int((shared > 1).sum()))
hab = s[cpr & rep].groupby(["cpr_group", "habitat"]).size().rename("genomes").reset_index()
hab.to_csv(f"{D}/fig2_supp5_cpr_classes_habitats.csv", index=False)

# ------------------------------------------------------------------------------------------------ figure
order = [g for g in est.group if g != OTHER] + [OTHER]
e = est.set_index("group").reindex(order)
yy = np.arange(len(order))
fig = plt.figure(figsize=(183 / 25.4, 62 / 25.4))
B, T = 0.2, 0.8


def panel(ax, letter, dx):
    ax.text(dx, 1.16, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left", color=INK)


ax = fig.add_axes([0.155, B, 0.19, T - B])
panel(ax, "a", -0.8)
for yi, g in zip(yy, order):
    q = e.loc[g]
    c = GROUP_COLORS["CPR"] if g != OTHER else "#B0B0B0"
    ax.plot([q.ci_lo, q.ci_hi], [yi, yi], color=c, lw=1.4, solid_capstyle="round", zorder=2)
    ax.plot(q.est_per_mb, yi, "o", ms=4.2, color=c, mec="white", mew=0.6, zorder=3)
ax.axvline(ref.est_per_mb, color=INK, lw=0.6, ls=(0, (3, 2)), zorder=1)
ax.text(ref.est_per_mb, -0.75, f"phylum, {ref.est_per_mb:.1f}", ha="center", va="bottom", fontsize=5.5, color=INK)
ax.set_xlim(0, 42); ax.set_xticks([0, 10, 20, 30, 40])          # linear (shuai 2026-11-17), unlike the log axis of Figure 2c
ax.set_yticks(yy); ax.set_yticklabels([f"{g} ({int(e.loc[g].genomes)})" for g in order])
ax.set_ylim(len(order) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
ax.set_xlabel(f"InDels per Mb at {REF_DEPTH:g}x depth")

ax = fig.add_axes([0.375, B, 0.23, T - B])
panel(ax, "b", -0.04)
mp = el.groupby(["cpr_group", "mobility_gene"]).size().unstack(fill_value=0).reindex(index=order, columns=MOB, fill_value=0)
nn, left = mp.sum(1).values, np.zeros(len(order))
for c in MOB:
    w = 100 * mp[c].values / np.maximum(nn, 1)
    ax.barh(yy, w, left=left, height=0.72, color=MOB_COL[c], edgecolor="white", linewidth=0.3, label=MOB_LABEL[c])
    left += w
for yi, v in zip(yy, nn):
    ax.text(101.5, yi, f"{v:,}", va="center", ha="left", fontsize=5.5, color=INK)
ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100]); ax.set_ylim(len(order) - 0.4, -0.6)
ax.set_yticks(yy); ax.set_yticklabels([]); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
ax.set_xlabel("elements by mobility gene inside (%)")
ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, handlelength=0.9, handletextpad=0.4, columnspacing=1.0,
          labelspacing=0.2, borderaxespad=0.0, fontsize=5.6)

ax = fig.add_axes([0.655, B, 0.17, T - B])
panel(ax, "c", -0.04)
hp = hab.pivot(index="cpr_group", columns="habitat", values="genomes").fillna(0).reindex(order)
hp = hp[hp.sum().sort_values(ascending=False).index]
left = np.zeros(len(order))
for h in hp.columns:
    ax.barh(yy, hp[h].values, left=left, height=0.72, color=HAB_COLORS[h], edgecolor="white", linewidth=0.3, label=h)
    left += hp[h].values
ax.set_ylim(len(order) - 0.4, -0.6); ax.set_yticks(yy); ax.set_yticklabels([]); ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlabel("genomes by habitat")
ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5), handlelength=0.9, handletextpad=0.4, labelspacing=0.25, fontsize=5.6)

for ext in ("pdf", "png"):
    fig.savefig(f"{D}/Fig2_supp5_cpr_classes.{ext}", dpi=300)
if a.paper_copy and os.path.isdir(a.paper_copy):
    for ext in ("pdf", "png"):
        shutil.copy(f"{D}/Fig2_supp5_cpr_classes.{ext}", a.paper_copy)
    for t in ("genomes", "estimates", "elements", "habitats"):
        shutil.copy(f"{D}/fig2_supp5_cpr_classes_{t}.csv", f"{a.paper_copy}/source_data/")
print("figure:", f"{D}/Fig2_supp5_cpr_classes.png")
