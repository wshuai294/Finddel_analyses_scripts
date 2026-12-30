"""Fig 0: depth-adjusted frequency of InDels with >= 3 genes per lineage (forest plot).

Drawn: one row per lineage (28, pooled level "other" dropped), sorted by estimate (highest on top). Point = events per
Mb of genome at 30x depth, line = 95 % bootstrap interval (resampling samples). Colour = host group; CPR classes in
bold. Right column = genomes of the model set.
Model: negative binomial regression of the InDel count (>= 3 genes) on depth (quadratic) + lineage, offset log genome
Mb ("D+P"). Lineage given depth: likelihood-ratio test in model_fit_all_indels.tsv.
Inputs: model_estimates_all_indels.tsv, all_indels_genome_counts.csv, model_fit_all_indels.tsv (fig2_indel_landscape,
read only). Output: PDF + PNG (600 dpi) + source data CSVs.

Usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_fig0_indels_ge3genes_by_lineage.py --out-dir DIR

Since 2026-12-13 the paper folder holds no copy of this figure (shuai: the plot is panel a of the main Figure 2,
bench/plot_indel_landscape.py --layout showcase); the last paper copy with its source data is in the data root's
backup/fig0_indels_ge3genes_by_lineage_2026-12-13. --out-dir has no default for that reason.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import pandas as pd  # noqa: E402

SRC = "/home/shuaiw/Finddel/bench/figures/paper_final_v2/fig2_indel_landscape/source_data/phylum_merged_2026-11-25/"
RESP = "InDels with >= 3 genes"
# copied from GROUP_COLORS in bench/release_stats.py (importing it pulls in other plot modules)
COL = {"CPR": "#D55E00", "DPANN": "#0072B2", "bacteria (other)": "#999999", "archaea (other)": "#56B4E9"}
LAB = {"CPR": "CPR (classes)", "DPANN": "DPANN", "bacteria (other)": "other bacteria",
       "archaea (other)": "other archaea"}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--estimates", default=SRC + "model_estimates_all_indels.tsv")
    ap.add_argument("--counts", default=SRC + "all_indels_genome_counts.csv")
    ap.add_argument("--fit", default=SRC + "model_fit_all_indels.tsv")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir + "/source_data", exist_ok=True)

    e = pd.read_csv(a.estimates, sep="\t")
    e = e[(e.response == RESP) & (e.model == "D+P") & (e.level != "other")]
    e = e.sort_values("est_per_mb", ascending=False).reset_index(drop=True)
    assert len(e) == 28, len(e)
    fit = pd.read_csv(a.fit, sep="\t")
    lr = fit[(fit.response == RESP) & (fit.table == "lr_test") & (fit.model == "D+P vs D")].iloc[0]

    out = e.rename(columns={"level": "lineage"})[["lineage", "host_group", "genomes", "samples", "events",
                                                   "est_per_mb", "ci_lo", "ci_hi", "raw_pooled_per_mb"]]
    out.to_csv(a.out_dir + "/source_data/fig0_source_data_estimates.csv", index=False)
    c = pd.read_csv(a.counts)
    c = c[(c.is_representative == 1) & c.phylum_model.isin(e.level)].rename(columns={"phylum_model": "lineage"})
    c[["genome_id", "sample", "habitat", "host_group", "lineage", "genome_length", "depth_used", "n_genes3"]].to_csv(
        a.out_dir + "/source_data/fig0_source_data_genomes.csv", index=False)

    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                         "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 6.5, "axes.linewidth": 0.5})
    mm = 1 / 25.4
    fig = plt.figure(figsize=(89 * mm, 100 * mm))
    ax = fig.add_axes([0.36, 0.09, 0.50, 0.86])
    n = len(e)
    ys = [n - 1 - i for i in range(n)]
    for y in ys[::2]:
        ax.axhspan(y - 0.5, y + 0.5, color="#f2f2f2", lw=0, zorder=0)
    ax.set_xlim(0, 18)
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xticks(range(0, 16, 5))
    ax.grid(axis="x", color="#dddddd", lw=0.4, zorder=0.5)
    ax.set_axisbelow(True)
    for y, r in zip(ys, e.itertuples()):
        col = COL[r.host_group]
        ax.plot([r.ci_lo, r.ci_hi], [y, y], color=col, lw=1.0, solid_capstyle="round", zorder=2)
        ax.scatter([r.est_per_mb], [y], s=16, color=col, edgecolor="white", linewidth=0.4, zorder=3)
        cpr = r.host_group == "CPR"
        ax.text(-0.025, y, r.level, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.5,
                fontweight="bold" if cpr else "normal", color=col if cpr else "#222222")
        ax.text(1.12, y, str(r.genomes), transform=ax.get_yaxis_transform(), ha="right", va="center",
                fontsize=6, color="#777777")
    ax.text(1.12, n - 0.4 + 0.15, "genomes", transform=ax.get_yaxis_transform(), ha="right", va="bottom",
            fontsize=6, color="#777777")
    ax.set_yticks([])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="x", width=0.5, length=2.5)
    ax.set_xlabel("InDels with ≥ 3 genes per Mb at 30x depth", fontsize=6.5)
    h = [Line2D([], [], marker="o", ls="", ms=4, mfc=COL[k], mec="white", mew=0.4, label=LAB[k]) for k in COL]
    h.append(Line2D([], [], color="#444444", lw=1.0, marker="o", ms=3.5, mfc="#444444", mec="white", mew=0.4,
                    label="point: estimate at 30x\nline: 95 % bootstrap CI"))
    ax.legend(handles=h, loc="lower left", bbox_to_anchor=(0.30, 0.0), frameon=False, fontsize=6, handletextpad=0.4, labelspacing=0.3,
              borderaxespad=0.2, alignment="left")
    for ext, kw in (("pdf", {}), ("png", {"dpi": 600})):
        fig.savefig(f"{a.out_dir}/Fig0_indels_ge3genes_by_lineage.{ext}", **kw)
    print(out.to_string(index=False))
    print(f"LR test lineage | depth: chi2={lr.lr_chi2} df={lr.df} p={lr.p:.3g}")


if __name__ == "__main__":
    main()
