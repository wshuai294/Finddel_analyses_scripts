"""Figure: the InDels of the phage genomes (types, environments at equal depth, genome size, lengths, mechanisms,
gene functions) and its supplement (depth sensitivity, genus-like groups). Reads only the source data CSVs that
bench/phage_indel_landscape_data.py wrote beside the figure:
  phage_indel_landscape_source_data.csv            one row per record (1,484)
  phage_indel_landscape_genomes_source_data.csv    one row per genome (1,082)
  phage_indel_landscape_function_source_data.csv   one row per gene set x PHROG category
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_phage_indel_landscape.py
           [--fig-dir DIR] [--repo-copy bench/figures/phage_indel_landscape]
"""
import argparse, os, shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--fig-dir", default="/groups/banfield/projects/multienv/findel/bench/figures/phage_indel_landscape")
ap.add_argument("--repo-copy", default="")
a = ap.parse_args()
D = a.fig_dir
plt.rcParams.update({"font.size": 6.5, "axes.titlesize": 7, "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6,
                     "legend.fontsize": 6, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "axes.spines.top": False, "axes.spines.right": False})
MM = 1 / 25.4
# Okabe-Ito, fixed per entity (validated with the dataviz validator: all checks pass, green / pink never adjacent)
TYPE_COL = {"INS": "#0072B2", "DEL": "#D55E00", "REP": "#009E73", "INV": "#E69F00", "DUP": "#CC79A7", "BND": "#999999"}
HAB_COL = {"ocean": "#0072B2", "cow bioreactor": "#D55E00", "cow rumen": "#009E73", "soil": "#E69F00"}
SET_COL = {"removed": "#D55E00", "brought in": "#0072B2", "cut": "#999999"}
INK, MUTED, GRID = "#222222", "#666666", "#DDDDDD"
SIZE_LABELS = ["< 50 kb", "50-100 kb", "100-200 kb", ">= 200 kb"]
DEPTH_LABELS = ["5-10x", "10-20x", "20-50x", "50-100x", ">=100x"]
DEPTH_SHORT = ["5-10", "10-20", "20-50", "50-100", "100+"]
MECH_SHORT = {"gene block replaced (REP)": "gene block replaced", "gene block, same site in a relative": "gene block, also in a relative",
              "homing endonuclease element": "homing endonuclease", "gene block with virion genes": "virion gene block",
              "integrase block (allele)": "integrase block", "integrase element (candidate)": "integrase element",
              "tandem copy of the flank": "tandem copy of flank"}
SIZE_SHORT = ["< 50", "50-100", "100-200", ">= 200"]
CATS = ["head and packaging", "connector", "tail", "lysis", "DNA, RNA and nucleotide metabolism",
        "integration and excision", "transcription regulation", "moron, auxiliary metabolic gene and host takeover",
        "other", "unknown function", "no PHROG hit"]
CAT_SHORT = {"DNA, RNA and nucleotide metabolism": "DNA, RNA, nucleotide metabolism",
             "moron, auxiliary metabolic gene and host takeover": "moron, AMG, host takeover"}

r = pd.read_csv(f"{D}/phage_indel_landscape_source_data.csv")
g = pd.read_csv(f"{D}/phage_indel_landscape_genomes_source_data.csv")
f = pd.read_csv(f"{D}/phage_indel_landscape_function_source_data.csv")
s = g[g.in_stats]


def panel(ax, letter):
    ax.text(-0.02, 1.06, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="right", color=INK)


def pooled(d):
    return d.n_event.sum() / (d.genome_length.sum() / 1e6) if len(d) else np.nan


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(f"{D}/{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    if a.repo_copy:
        os.makedirs(a.repo_copy, exist_ok=True)
        for ext in ("pdf", "png"):
            shutil.copy(f"{D}/{name}.{ext}", a.repo_copy)
    print("figure:", f"{D}/{name}.pdf", f"{D}/{name}.png")


# =========================================================================================== main figure
fig = plt.figure(figsize=(183 * MM, 150 * MM))
gs = fig.add_gridspec(1, 3, wspace=0.62, left=0.07, right=0.985, top=0.95, bottom=0.60)
gs2 = fig.add_gridspec(1, 3, wspace=1.05, left=0.07, right=0.985, top=0.44, bottom=0.10, width_ratios=[1.15, 1, 1])

# a record types: complete vs open / breakend
ax = fig.add_subplot(gs[0, 0]); panel(ax, "a")
types = ["REP", "BND", "INS", "DEL", "INV", "DUP"]
comp = [int(((r.type == t) & r.complete).sum()) for t in types]
rest = [int(((r.type == t) & ~r.complete).sum()) for t in types]
y = np.arange(len(types))[::-1]
ax.barh(y, comp, height=0.62, color=[TYPE_COL[t] for t in types], edgecolor="white", linewidth=0.6)
ax.barh(y, rest, left=comp, height=0.62, color=[TYPE_COL[t] for t in types], alpha=0.35, edgecolor="white", linewidth=0.6, hatch="////")
for yi, c, o in zip(y, comp, rest):
    ax.text(c + o + 8, yi, f"{c + o}" + (f" ({o} open)" if o and c else ""), va="center", ha="left", color=INK)
ax.set_yticks(y); ax.set_yticklabels(types)
ax.set_xlabel("records"); ax.set_xlim(0, max(np.add(comp, rest)) * 1.38)
ax.set_title(f"{len(r):,} records in {int((g.n_records_all > 0).sum())} of {len(g):,} phage genomes", loc="left", color=INK)
ax.text(0.98, 0.03, "solid = complete\nhatched = open (LOWER_BOUND)\nor breakend", transform=ax.transAxes, ha="right", va="bottom", color=MUTED, fontsize=5.5)

# b environments at equal depth
ax = fig.add_subplot(gs[0, 1]); panel(ax, "b")
x = np.arange(len(DEPTH_LABELS))
for hab, col in HAB_COL.items():
    d = s[s.habitat == hab]
    yv = [pooled(d[d.depth_bin == b]) if (d.depth_bin == b).sum() >= 5 else np.nan for b in DEPTH_LABELS]
    ax.plot(x, yv, "-o", color=col, lw=1.2, ms=3.5, mec="white", mew=0.5, label=f"{hab} ({len(d)})")
    last = max(i for i, v in enumerate(yv) if not np.isnan(v))
ax.set_xticks(x); ax.set_xticklabels(DEPTH_SHORT)
ax.set_xlabel("read depth of the genome (x)"); ax.set_ylabel("complete InDels per Mb (pooled)")
ax.set_ylim(bottom=0); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
ax.legend(frameon=False, loc="upper left", handlelength=1.4, borderaxespad=0.2, title="habitat (genomes)", title_fontsize=6)
ax.set_title("More reads, more InDels found", loc="left", color=INK)

# c genome size class
ax = fig.add_subplot(gs[0, 2]); panel(ax, "c")
x = np.arange(len(SIZE_LABELS)); w = 0.36
pm = [pooled(s[s.size_class == c]) for c in SIZE_LABELS]
ax.bar(x, pm, width=0.6, color="#0072B2", edgecolor="white", linewidth=0.6)
for xi, c, v in zip(x, SIZE_LABELS, pm):
    d = s[s.size_class == c]
    ax.text(xi, v + max(pm) * 0.02, f"{v:.1f}\n{100 * (d.n_event > 0).mean():.0f} % of {len(d)}", ha="center", va="bottom", color=INK, fontsize=5.5)
ax.set_xticks(x); ax.set_xticklabels(SIZE_SHORT)
ax.set_xlabel("genome size (kb)"); ax.set_ylabel("complete InDels per Mb (pooled)"); ax.set_ylim(0, max(pm) * 1.3)
ax.set_title("By genome size", loc="left", color=INK)
ax.text(0.98, 0.98, "label: per Mb,\n% of genomes with an InDel", transform=ax.transAxes, ha="right", va="top", color=MUTED, fontsize=5.5)

# d lengths
ax = fig.add_subplot(gs2[0, 0]); panel(ax, "d")
c = r[r.complete & r.type.isin(["INS", "DEL", "REP"])]
bins = np.logspace(np.log10(50), np.log10(4e5), 28)
for t in ["REP", "INS", "DEL"]:
    v = c.event_bp[c.type == t].values
    h, e = np.histogram(v, bins=bins)
    ax.step(e[:-1], h, where="post", color=TYPE_COL[t], lw=1.2, label=f"{t}: {len(v)}, median {int(np.median(v)):,} bp")
ax.set_xscale("log"); ax.set_xlabel("event length (bp)"); ax.set_ylabel("complete records")
ax.set_ylim(0, ax.get_ylim()[1] * 1.42); ax.legend(frameon=False, loc="upper left", handlelength=1.4, borderaxespad=0.1)
ax.set_title("Lengths", loc="left", color=INK)

# e mechanisms
ax = fig.add_subplot(gs2[0, 1]); panel(ax, "e")
ci = r[r.complete & r.type.isin(["INS", "DEL", "REP"])]
order = ci.mechanism.value_counts()
order = order[order.index != "not screened"]
y = np.arange(len(order))[::-1]
left = np.zeros(len(order))
for t in ["INS", "DEL", "REP"]:
    v = np.array([int(((ci.mechanism == m) & (ci.type == t)).sum()) for m in order.index])
    ax.barh(y, v, left=left, height=0.62, color=TYPE_COL[t], edgecolor="white", linewidth=0.6, label=t)
    left += v
for yi, tot in zip(y, left):
    ax.text(tot + 5, yi, f"{int(tot)}", va="center", ha="left", color=INK)
ax.set_yticks(y); ax.set_yticklabels([MECH_SHORT.get(m, m) for m in order.index])
ax.set_xlabel("complete INS / DEL / REP records"); ax.set_xlim(0, left.max() * 1.15)
ax.legend(frameon=False, loc="lower right", handlelength=1, ncol=3, columnspacing=0.8, borderaxespad=0.2)
ax.set_title("What the events are", loc="left", color=INK)

# f PHROG categories: removed and brought-in genes against the genome background
ax = fig.add_subplot(gs2[0, 2]); panel(ax, "f")
y = np.arange(len(CATS))[::-1]
for k, (name, mk, dy) in enumerate((("removed", "o", 0.17), ("brought in", "s", -0.17))):
    d = f[f.gene_set == name].set_index("category").reindex(CATS)
    orr = pd.to_numeric(d.odds_ratio, errors="coerce")
    lx = np.log2(orr.where(orr > 0))
    sig = pd.to_numeric(d.q_bh, errors="coerce") < 0.05
    ax.scatter(lx[sig], (y + dy)[sig.values], marker=mk, s=16, color=SET_COL[name], edgecolor="white", linewidth=0.5, zorder=3,
               label=f"{name} ({int(d.genes_in_set.iloc[0]):,} genes)")
    ax.scatter(lx[~sig], (y + dy)[~sig.values], marker=mk, s=16, facecolor="white", edgecolor=SET_COL[name], linewidth=0.8, zorder=3)
ax.axvline(0, color=MUTED, lw=0.6)
ax.set_yticks(y); ax.set_yticklabels([CAT_SHORT.get(c, c) for c in CATS])
ax.set_xlabel("log2 odds ratio against the genome genes\n(filled: q < 0.05)")
ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.3, -0.27), handletextpad=0.2, borderaxespad=0.0, ncol=2, columnspacing=1.0)
ax.set_title("Gene functions (PHROG)", loc="left", color=INK)
save(fig, "phage_indel_landscape")

# =========================================================================================== supplement
fig = plt.figure(figsize=(183 * MM, 75 * MM))
gs = fig.add_gridspec(1, 3, wspace=0.75, left=0.07, right=0.985, top=0.9, bottom=0.2, width_ratios=[1, 1, 0.8])
ax = fig.add_subplot(gs[0, 0]); panel(ax, "a")
ax.scatter(s.depth_used, s.n_event, s=5, color="#0072B2", alpha=0.45, linewidth=0)
ax.set_xscale("log"); ax.set_yscale("symlog", linthresh=1); ax.set_ylim(-0.25, s.n_event.max() * 1.3)
ax.set_yticks([0, 1, 2, 5, 10, 20]); ax.set_yticklabels(["0", "1", "2", "5", "10", "20"])
ax.set_xlabel("read depth of the genome (x)"); ax.set_ylabel("complete InDels per genome")
ax.set_title(f"Depth and events ({len(s):,} genomes at >= 5x)", loc="left", color=INK)
ax = fig.add_subplot(gs[0, 1]); panel(ax, "b")
x = np.arange(len(DEPTH_LABELS))
for c, col in zip(SIZE_LABELS, ["#56B4E9", "#0072B2", "#E69F00", "#D55E00"]):
    d = s[s.size_class == c]
    yv = [pooled(d[d.depth_bin == b]) if (d.depth_bin == b).sum() >= 5 else np.nan for b in DEPTH_LABELS]
    ax.plot(x, yv, "-o", color=col, lw=1.2, ms=3.5, mec="white", mew=0.5, label=f"{c} ({len(d)})")
ax.set_xticks(x); ax.set_xticklabels(DEPTH_SHORT); ax.set_xlabel("read depth of the genome (x)"); ax.set_ylabel("complete InDels per Mb (pooled)")
ax.set_ylim(0, ax.get_ylim()[1] * 1.3); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
ax.legend(frameon=False, loc="upper left", handlelength=1.4, title="genome size (genomes)", title_fontsize=6)
ax.set_title("Genome size at equal depth", loc="left", color=INK)
ax = fig.add_subplot(gs[0, 2]); panel(ax, "c")
gg = s[s.genus_label.str.startswith("G")]
tab = pd.DataFrame([dict(genus_label=k, n=len(d), pm=pooled(d), depth=d.depth_used.median(), hab=d.habitat.mode().iloc[0], votus=d.votu.nunique())
                    for k, d in gg.groupby("genus_label")]).set_index("genus_label").sort_values("n", ascending=False).head(15)
y = np.arange(len(tab))[::-1]
ax.barh(y, tab.pm, height=0.62, color=[HAB_COL.get(h, "#999999") for h in tab.hab], edgecolor="white", linewidth=0.6)
for yi, (lab, row) in zip(y, tab.iterrows()):
    ax.text(row.pm + tab.pm.max() * 0.02, yi, f"{row.pm:.1f}  ({row.depth:.0f}x)", va="center", ha="left", color=INK, fontsize=5.5)
ax.set_yticks(y); ax.set_yticklabels([f"{lab.split(' ')[0]} {row.hab} ({int(row.n)})" for lab, row in tab.iterrows()])
ax.set_xlabel("complete InDels per Mb (pooled)\n(group size; label: median depth)"); ax.set_xlim(0, tab.pm.max() * 1.45)
ax.set_title("Genus-like groups", loc="left", color=INK)
save(fig, "phage_indel_landscape_supp")

print("source data:", f"{D}/phage_indel_landscape_source_data.csv", f"{D}/phage_indel_landscape_genomes_source_data.csv",
      f"{D}/phage_indel_landscape_function_source_data.csv")
print("key numbers: records", len(r), "| genomes", len(g), "at >= 5x", len(s), "| events", int(s.n_event.sum()),
      "| pooled per Mb", round(pooled(s), 2), "| genomes with an event %", round(100 * (s.n_event > 0).mean(), 1))
for hab in HAB_COL:
    d = s[s.habitat == hab]
    print(f"  {hab}: genomes {len(d)}, pooled per Mb {pooled(d):.2f}, by depth",
          [None if (d.depth_bin == b).sum() < 5 else round(pooled(d[d.depth_bin == b]), 1) for b in DEPTH_LABELS])
