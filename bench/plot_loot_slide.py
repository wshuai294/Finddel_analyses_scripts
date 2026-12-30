#!/usr/bin/env python
"""Slide of the LOOT RNA (Rfam RF03000) in the CPR genomes (shuai 2026-11-11): a the LOOT loci have a large serine
recombinase (LSR) nearby far more often than genome windows of the same width; b the genes on the two sides of the
LOOT are divergent (the gene before it on the other strand, the gene after it on the LOOT strand) far more often than
adjacent gene pairs of the same genomes; c the consensus secondary structure with the base pairs that covary in our
sequences. Binomial tests (one-sided) of the LOOT loci against the null fractions.

Reads only the three source data CSVs written by bench/loot_slide_data.py:
  loot_slide_loci_source_data.csv, loot_slide_null_source_data.csv, loot_slide_structure_source_data.csv
The same three files written by bench/loot_release_stats.py (the rerun on every genome of the current release, genomes
and loci dereplicated; it adds loot_slide_meta.json with the subtitle) give the release version of the slide.
usage: python bench/plot_loot_slide.py <dir> [<copy dir>] [<output stem = loot_slide>]   (env sv_bench)
"""
import json
import os
import shutil
import sys

import matplotlib
import pandas as pd
from scipy import stats

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, FancyBboxPatch, Patch, Polygon  # noqa: E402

LOOT, NULL, DARK = "#7B1F5A", "#B5B5B5", "#3A3A3A"
LSRC = "#D55E00"
PAIR = {"covarying": "#009E73", "conserved_pair": "#0072B2", "other_pair": "#C9C9C9", "unpaired": "#FFFFFF"}
PLAB = {"covarying": "pair that covaries (>= 2 Watson-Crick types)", "conserved_pair": "pair, one Watson-Crick type",
        "other_pair": "consensus pair, < 90 % canonical here", "unpaired": "unpaired"}


def fmt_p(p):
    m, e = f"{p:.1e}".split("e")
    return f"P = {m} x 10$^{{{int(e)}}}$"


def arrow(ax, x0, x1, y, h, color, direction, label="", lc="white", fs=11):
    """a gene: a box with a pointed end; direction +1 = to the right"""
    a, b = (x0, x1) if direction > 0 else (x1, x0)
    tip = (x1 - x0) * 0.22 * (1 if direction > 0 else -1)
    pts = [(a, y - h / 2), (b - tip, y - h / 2), (b, y), (b - tip, y + h / 2), (a, y + h / 2)]
    ax.add_patch(Polygon(pts, closed=True, facecolor=color, edgecolor="none"))
    if label:
        ax.text((x0 + x1) / 2, y, label, ha="center", va="center", fontsize=fs, color=lc)


def main(d, copy="", stem="loot_slide"):
    loci = pd.read_csv(f"{d}/loot_slide_loci_source_data.csv")
    nul = pd.read_csv(f"{d}/loot_slide_null_source_data.csv")
    st = pd.read_csv(f"{d}/loot_slide_structure_source_data.csv").fillna("")
    n = len(loci)
    plt.rcParams.update({"font.size": 13, "font.family": "DejaVu Sans", "pdf.fonttype": 42, "axes.linewidth": 0.8,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(13.333, 7.5))
    fig.text(0.03, 0.955, "LOOT RNA (Rfam RF03000) in the CPR genomes", fontsize=22, fontweight="bold", ha="left", va="top")
    sub = f"{n} distinct loci in 64 CPR genomes; no hit in 35 DPANN and 272 human-gut genomes"
    if os.path.exists(f"{d}/loot_slide_meta.json"):                 # the release rerun (bench/loot_release_stats.py) writes its own counts
        sub = json.load(open(f"{d}/loot_slide_meta.json"))["subtitle"]
    fig.text(0.03, 0.895, sub, fontsize=13, ha="left", va="top", color=DARK)

    # ---- a: co-occurrence with the recombinase
    ax = fig.add_axes([0.065, 0.485, 0.27, 0.225])
    lw = nul[nul.test == "LSR_within"].reset_index(drop=True)
    for i, r in lw.iterrows():
        o, e = r.observed_k / r.observed_n * 100, r.null_k / r.null_n * 100
        p = stats.binomtest(int(r.observed_k), int(r.observed_n), r.null_k / r.null_n, alternative="greater").pvalue
        ax.bar(i - 0.2, o, width=0.38, color=LOOT)
        ax.bar(i + 0.2, e, width=0.38, color=NULL)
        ax.text(i - 0.2, o + 2, f"{o:.0f}%\n{int(r.observed_k)} / {int(r.observed_n)}", ha="center", va="bottom", fontsize=10.5)
        ax.text(i + 0.2, e + 2, f"{e:.0f}%", ha="center", va="bottom", fontsize=10.5, color=DARK)
        ax.text(i, 1.19, fmt_p(p), ha="center", va="bottom", fontsize=10, transform=ax.get_xaxis_transform())
    ax.set_xticks(range(len(lw))); ax.set_xticklabels([f"within {int(r.parameter.split()[0]) // 1000} kb" for r in lw.itertuples()])
    ax.set_ylim(0, 100); ax.set_yticks([0, 50, 100]); ax.set_ylabel("% with an LSR gene")
    ax.legend(handles=[Patch(color=LOOT, label="LOOT loci"), Patch(color=NULL, label="genome windows of the same width")], frameon=False,
              fontsize=10.5, loc="upper left", bbox_to_anchor=(-0.02, -0.16), ncol=2, handlelength=1.1, columnspacing=1.0)
    fig.text(0.03, 0.835, "a  A recombinase (LSR) is next to the LOOT", fontsize=14.5, fontweight="bold", ha="left", va="top")

    # ---- b: orientation of the flanking genes
    fig.text(0.03, 0.385, "b  The genes flanking the LOOT are divergent", fontsize=14.5, fontweight="bold", ha="left", va="top")
    sx = fig.add_axes([0.03, 0.245, 0.33, 0.085])
    sx.set_xlim(0, 100); sx.set_ylim(0, 10); sx.axis("off")
    sx.plot([2, 98], [5, 5], color=DARK, lw=1.0, zorder=0)
    arrow(sx, 3, 19, 5, 4.6, LSRC, -1, "LSR", fs=11.5)
    sx.text(23.5, 5, "//", ha="center", va="center", fontsize=13, color=DARK, bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
    arrow(sx, 28, 50, 5, 4.6, "#6E6E6E", -1, "gene before", fs=11)
    arrow(sx, 55, 65, 5, 3.4, LOOT, +1, "LOOT", fs=10)
    arrow(sx, 68, 96, 5, 4.6, "#6E6E6E", +1, "gene after", fs=11)
    nd = int((loci.arrangement == "divergent").sum()); ndn = int((loci.downstream_gene_strand_relative_to_LOOT == "+").sum())
    near = loci[loci.nearest_LSR_distance_bp <= 15000]
    nopp = int((near.LSR_strand_relative_to_LOOT == "opposite").sum())
    sx.text(39, -0.4, f"other strand\n{nd} / {n}", ha="center", va="top", fontsize=10.5, color=DARK)
    sx.text(82, -0.4, f"LOOT strand\n{ndn} / {n}", ha="center", va="top", fontsize=10.5, color=DARK)
    sx.text(11, -0.4, f"other strand\n{nopp} / {len(near)}", ha="center", va="top", fontsize=10.5, color=LSRC)
    bx = fig.add_axes([0.185, 0.06, 0.15, 0.105])
    fl = nul[nul.test == "flanking_genes_divergent"].reset_index(drop=True)
    vals = [(f"LOOT loci ({nd} / {n})", nd / n * 100, LOOT, None)]
    for r in fl.itertuples():
        p = stats.binomtest(int(r.observed_k), int(r.observed_n), r.null_k / r.null_n, alternative="greater").pvalue
        vals.append(("all adjacent gene pairs" if r.parameter.startswith("all") else "pairs with a gap >= 150 bp", r.null_k / r.null_n * 100, NULL, p))
    for i, (lab, v, col, p) in enumerate(vals):
        bx.barh(len(vals) - 1 - i, v, height=0.62, color=col)
        bx.text(v + 2, len(vals) - 1 - i, f"{v:.0f}%" + (f"  {fmt_p(p)}" if p is not None else ""), va="center", ha="left", fontsize=10)
    bx.set_yticks(range(len(vals))); bx.set_yticklabels([v[0] for v in vals][::-1], fontsize=10)
    bx.set_xlim(0, 100); bx.set_xticks([0, 50, 100]); bx.set_xlabel("% divergent", fontsize=11, labelpad=1)
    bx.tick_params(axis="x", labelsize=10.5)

    # ---- c: consensus structure
    cx = fig.add_axes([0.40, 0.12, 0.595, 0.64])
    cx.set_aspect("equal"); cx.axis("off")
    st["x"], st["y"] = -st.y, st.x                 # RNAplot layout turned by 90 degrees: the long stem lies along the slide
    xs, ys = st.x.to_numpy(), st.y.to_numpy()
    cx.plot(xs, ys, color="#9A9A9A", lw=1.2, zorder=1)
    for r in st.itertuples():
        if r.partner != "" and r.position < int(r.partner):
            q = st.iloc[int(r.partner) - 1]
            cx.plot([r.x, q.x], [r.y, q.y], color=PAIR[r.pair_class] if r.pair_class != "other_pair" else "#B0B0B0", lw=2.2, zorder=2)
    for r in st.itertuples():
        cons = r.most_common_nt_frac != "" and float(r.most_common_nt_frac) >= 0.9
        cx.add_patch(Circle((r.x, r.y), 5.4, facecolor=PAIR[r.pair_class], edgecolor="#6E6E6E" if r.pair_class == "unpaired" else "none", lw=0.6, zorder=3))
        cx.text(r.x, r.y - 0.3, r.consensus_nt, ha="center", va="center", fontsize=7.6, zorder=4, fontweight="bold" if cons else "normal",
                color="white" if r.pair_class in ("covarying", "conserved_pair") else ("black" if cons else "#555555"))
    for k, lab in ((0, "5'"), (len(st) - 1, "3'")):
        dx, dy = (xs[k] - xs[k + 1], ys[k] - ys[k + 1]) if k == 0 else (xs[k] - xs[k - 1], ys[k] - ys[k - 1])
        norm = (dx * dx + dy * dy) ** 0.5
        cx.text(xs[k] + dx / norm * 13, ys[k] + dy / norm * 13, lab, ha="center", va="center", fontsize=13, fontweight="bold")
    cx.set_xlim(xs.min() - 20, xs.max() + 20); cx.set_ylim(ys.min() - 20, ys.max() + 20)
    half = st[(st.partner != "")]
    half = half[half.position < half.partner.astype(int)]
    pc = half.pair_class.value_counts()
    fig.text(0.42, 0.835, "c  Predicted structure: four stems, supported by covariation", fontsize=14.5, fontweight="bold", ha="left", va="top")
    fig.text(0.42, 0.79, f"Rfam consensus, {len(st)} nt; {int(pc.get('covarying', 0))} of {len(half)} base pairs covary in our {int(st.n_sequences_with_nt.max())} distinct sequences",
             fontsize=11.5, ha="left", va="top", color=DARK)
    fig.legend(handles=[Patch(facecolor=PAIR[k], edgecolor="#6E6E6E" if k == "unpaired" else "none", label=PLAB[k]) for k in PAIR], frameon=False,
               fontsize=10.5, loc="lower left", bbox_to_anchor=(0.415, 0.035), handlelength=1.1, ncol=2, columnspacing=1.5)
    fig.text(0.42, 0.02, "bold letter: nucleotide conserved in >= 90 % of the sequences", fontsize=10.5, ha="left", va="bottom", color=DARK)
    for ext in ("pdf", "png"):
        fig.savefig(f"{d}/{stem}.{ext}", dpi=200)
    if copy:
        os.makedirs(copy, exist_ok=True)
        for f in (f"{stem}.pdf", f"{stem}.png", "loot_slide_loci_source_data.csv", "loot_slide_null_source_data.csv", "loot_slide_structure_source_data.csv"):
            shutil.copy(f"{d}/{f}", f"{copy}/{f}")
    print("figure:", f"{d}/{stem}.pdf", f"{d}/{stem}.png")
    print("source data:", f"{d}/loot_slide_loci_source_data.csv, loot_slide_null_source_data.csv, loot_slide_structure_source_data.csv")
    for r in nul.itertuples():
        p = stats.binomtest(int(r.observed_k), int(r.observed_n), r.null_k / r.null_n, alternative="greater").pvalue
        print(f"{r.test} {r.parameter}: {int(r.observed_k)} / {int(r.observed_n)} vs null {r.null_k / r.null_n:.3f} ({int(r.null_k)} / {int(r.null_n)}), binomial P = {p:.2g}")
    print(f"downstream gene on the LOOT strand {ndn} / {n}; LSR on the other strand {nopp} / {len(near)} (LSR within 15 kb); base pairs {dict(pc)}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "", sys.argv[3] if len(sys.argv) > 3 else "loot_slide")
