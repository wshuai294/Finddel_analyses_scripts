#!/usr/bin/env python3
"""Figure: spacers read from single reads and the MGE-host links they add.

a  CRISPR spacers per sample: in the assembled arrays, and only in reads that hold those arrays.
b  MGE-host links (host genome, target contig; target an MGE by geNomad; >= 2 matching spacers): from the spacers of
   the assembled arrays, and with the read-level spacers added.
Reads only source_data/crispr_spacer_linkage_source_data.csv (bench/crispr_spacer_linkage_fig_data.py).

Usage: python bench/plot_crispr_spacer_linkage.py [--dir bench/figures/crispr_spacer_linkage]
"""
import argparse
import os
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

plt.rcParams.update({"font.size": 6.5, "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6.5,
                     "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2,
                     "ytick.major.size": 0, "pdf.fonttype": 42, "font.family": "DejaVu Sans", "legend.fontsize": 6})
MM = 1 / 25.4
ASM_C, READ_C = "#9A9A9A", "#0072B2"
NAMES = {"hotspring_1": "Hot spring 1", "hotspring_2": "Hot spring 2", "sludge_1": "Activated sludge 1",
         "madison_200702a": "Activated sludge 2", "bnr_1": "BNR wastewater", "soil_s3_1": "Soil",
         "cow_bioreactor_1": "Rumen bioreactor", "mealworm_2": "Mealworm gut", "infant_27": "Infant gut",
         "96plex": "Mock community"}
FULL = "/groups/banfield/projects/multienv/findel/bench/figures/crispr_spacer_linkage"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures", "crispr_spacer_linkage"))
    a = ap.parse_args()
    src = f"{a.dir}/source_data/crispr_spacer_linkage_source_data.csv"
    d = pd.read_csv(src, keep_default_na=False)
    d = d.sort_values("spacers_read_only", ascending=True).reset_index(drop=True)      # largest at the top
    y = range(len(d))
    labels = [f"{NAMES.get(s, s)} ({n})" for s, n in zip(d["sample"], d.host_genomes)]
    fig = plt.figure(figsize=(183 * MM, 70 * MM))
    ax = fig.add_axes([0.165, 0.17, 0.36, 0.72])
    bx = fig.add_axes([0.60, 0.17, 0.36, 0.72])

    # a: stacked bars, assembly + read only
    ax.barh(y, d.spacers_assembly, color=ASM_C, height=0.62, label="in the assembled arrays")
    ax.barh(y, d.spacers_read_only, left=d.spacers_assembly, color=READ_C, height=0.62, label="only in reads")
    top = (d.spacers_assembly + d.spacers_read_only).max()
    for i, r in d.iterrows():
        tot = r.spacers_assembly + r.spacers_read_only
        ax.text(tot + 0.012 * top, i, f"+{r.spacers_read_only:,} ({tot / r.spacers_assembly:.1f}x)", va="center", ha="left", fontsize=5.6)
    ax.set_yticks(list(y))
    ax.set_yticklabels(labels)
    ax.set_xlim(0, top * 1.33)
    ax.set_xlabel("CRISPR spacers")
    ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(4000))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{int(v):,}"))
    ax.legend(frameon=False, loc="lower right", handlelength=1.0, handletextpad=0.4, borderaxespad=0.2)

    # b: grouped bars, links from assembly spacers and with the read-level spacers
    h = 0.34
    A, R = d.mge_links_2plus_assembly, d.mge_links_2plus_with_reads
    bx.barh([i + h / 2 for i in y], A, color=ASM_C, height=h, label="spacers of the assembled arrays")
    bx.barh([i - h / 2 for i in y], R, color=READ_C, height=h, label="with read-level spacers")
    top = max(R.max(), A.max())
    for i in y:                                           # one label per row, at the end of the longer bar
        lab = f"{A[i]} to {R[i]}  (+{R[i] - A[i]})" if R[i] > A[i] else f"{A[i]}"
        bx.text(max(A[i], R[i]) + 0.012 * top, i, lab, va="center", ha="left", fontsize=5.6)
    bx.set_yticks(list(y))
    bx.set_yticklabels([])
    bx.set_xlim(0, top * 1.22)
    bx.set_xlabel("MGE-host links (geNomad MGE, >= 2 matching spacers)")
    bx.legend(frameon=False, loc="lower right", handlelength=1.0, handletextpad=0.4, borderaxespad=0.2)
    for axis, letter in ((ax, "a"), (bx, "b")):
        axis.spines[["top", "right"]].set_visible(False)
        axis.set_ylim(-0.6, len(d) - 0.4)
    fig.text(0.008, 0.03, "(n) genomes with CRISPR arrays", fontsize=5.6, color="#555555")
    fig.text(0.008, 0.955, "a", fontsize=9, fontweight="bold")
    fig.text(0.565, 0.955, "b", fontsize=9, fontweight="bold")
    for ext in ("pdf", "png"):
        fig.savefig(f"{a.dir}/crispr_spacer_linkage.{ext}", dpi=300)
    os.makedirs(FULL, exist_ok=True)
    for f in ("crispr_spacer_linkage.pdf", "crispr_spacer_linkage.png"):
        shutil.copy(f"{a.dir}/{f}", f"{FULL}/{f}")
    shutil.copytree(f"{a.dir}/source_data", f"{FULL}/source_data", dirs_exist_ok=True)
    print("figure:", f"{a.dir}/crispr_spacer_linkage.pdf", "| source data:", src)
    print(f"a: spacers in the assembled arrays {d.spacers_assembly.sum():,}, only in reads {d.spacers_read_only.sum():,} "
          f"({(d.spacers_assembly.sum() + d.spacers_read_only.sum()) / d.spacers_assembly.sum():.2f}x)")
    print(f"b: MGE-host links with >= 2 spacers {A.sum()} -> {R.sum()} (+{R.sum() - A.sum()})")
    print(d[["sample", "host_genomes", "spacers_assembly", "spacers_read_only", "mge_links_2plus_assembly",
             "mge_links_2plus_with_reads"]].iloc[::-1].to_string(index=False))


if __name__ == "__main__":
    main()
