#!/usr/bin/env python
"""Supplementary figure panel: distance from each LOOT locus (Rfam RF03000, CPR) to the nearest LSR gene (1 kb bins to 15 kb, then
"> 15" and "no LSR"). The random-position null is NOT drawn (its numbers are in source_data_lsr_distance/..._null_bins.csv, for the text).
draw_distance(ax, loci) is imported by bench/plot_supp_loot_distance_transcription.py; run alone it draws the one-panel figure.
Reads ONLY source_data_lsr_distance/FigS_loot_lsr_distance_source_data_loci.csv.
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_supp_loot_lsr_distance.py [--fig-dir DIR] [--copy-dir DIR]
"""
import argparse, os, shutil, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import paper_fonts as PF  # noqa: E402
from release_stats import GROUP_COLORS  # noqa: E402

EDGE = "#222222"
LAB = [f"{k}-{k + 1} kb" for k in range(15)] + ["> 15 kb", "no LSR gene"]


def counts(loci):
    """observed loci per bin label, from the per-locus table"""
    c = loci.distance_class.value_counts()
    return np.array([int(c.get(l, 0)) for l in LAB])


def draw_distance(ax, loci, fs=PF.TEXT_PT):
    """histogram on axes ax; returns the counts drawn"""
    v = counts(loci); n = len(loci)
    assert v.sum() == n
    xs = np.r_[np.arange(15) + 0.5, 17.2, 20.4]          # bin centers in kb; the two category bars sit after a gap
    ax.bar(xs, v, width=[1] * 15 + [0.9, 0.9], color=GROUP_COLORS["CPR"], edgecolor=EDGE, linewidth=0.3, zorder=2)
    ax.set_xlim(0, 21.2)
    ax.set_xticks([0, 5, 10, 15, 17.2, 20.4]); ax.set_xticklabels(["0", "5", "10", "15", "> 15", "no LSR"])
    ax.set_xlabel("Distance from LOOT to the nearest LSR gene (kb)")
    ax.set_ylabel("LOOT loci")
    ax.set_ylim(0, 25); ax.set_yticks(range(0, 26, 5))
    w10 = int(v[:10].sum())
    ax.text(5.8, 21, f"{w10} of {n} loci within 10 kb", ha="left", va="center", fontsize=fs)
    return v


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig-dir", default=f"{HERE}/figures/paper_final_v2/fig_loot")
    ap.add_argument("--copy-dir", default="/groups/banfield/projects/multienv/findel/bench/figures/supp_loot_lsr_distance_2026-12-22")
    a = ap.parse_args()
    SD, STEM = f"{a.fig_dir}/source_data_lsr_distance", "FigS_loot_lsr_distance"
    lo = pd.read_csv(f"{SD}/{STEM}_source_data_loci.csv")
    PF.use_paper_font()
    plt.rcParams.update({"axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(figsize=(89 / 25.4, 50 / 25.4))
    fig.subplots_adjust(left=0.115, right=0.99, bottom=0.2, top=0.97)
    v = draw_distance(ax, lo)
    sizes = PF.assert_text_sizes(fig, allowed=(PF.TEXT_PT,))
    os.makedirs(a.copy_dir, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(f"{a.fig_dir}/{STEM}.{ext}", dpi=300)
        shutil.copy(f"{a.fig_dir}/{STEM}.{ext}", a.copy_dir)
    print("figure:", f"{a.fig_dir}/{STEM}.pdf", f"{a.fig_dir}/{STEM}.png", "| text sizes", sizes)
    print("source data:", SD)
    print("observed:", dict(zip(LAB, v.tolist())))
