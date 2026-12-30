#!/usr/bin/env python3
"""The repeat arena figure: greedy extension against recruit-and-assemble on insertions with repeat structure.

Reads only the source data (`<prefix>_sites.tsv` written by bench/summarize_arena.py, copied next to the figure
as <figure>_source_data.csv, one row per site per arm, raw values). Six panels:

  a  what each arm reports, per payload architecture (verdict composition)
  b  reported length / true length, one point per site (an array collapse is a point below 1)
  c  the fraction of sites closed CORRECTLY against the carrier fraction (where the assembler runs out of reads)
  d  repeat units recovered against units simulated (A1, A2)
  e  foreign bases in the reported sequence: how far each arm leaves the carrier genome
  f  seconds per site

Usage: conda activate sv_bench; python bench/plot_arena.py --sites <prefix>_sites.tsv --out-dir <dir>
"""
from __future__ import annotations

import argparse
import os
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ARMS = ["A", "B", "C"]
ARM_NAME = {"A": "greedy (pipeline)", "B": "greedy + backtracking", "C": "recruit + assemble"}
ARM_COLOR = {"A": "#D55E00", "B": "#0072B2", "C": "#009E73"}
VERDICTS = ["CLOSED_CORRECT", "CLOSED_COLLAPSED", "CLOSED_EXPANDED", "CLOSED_WRONG", "ALLELE_MISSED", "LOWER_BOUND", "NOTHING"]
V_COLOR = {"CLOSED_CORRECT": "#009E73", "CLOSED_COLLAPSED": "#F0E442", "CLOSED_EXPANDED": "#E69F00",
           "CLOSED_WRONG": "#D55E00", "ALLELE_MISSED": "#CC79A7", "LOWER_BOUND": "#56B4E9", "NOTHING": "#BBBBBB"}
V_SHORT = {"CLOSED_CORRECT": "closed, correct", "CLOSED_COLLAPSED": "closed, collapsed",
           "CLOSED_EXPANDED": "closed, too long", "CLOSED_WRONG": "closed, wrong sequence", "ALLELE_MISSED": "allele not recovered",
           "LOWER_BOUND": "lower bound", "NOTHING": "nothing"}


def jitter(n, w=0.16, rng=np.random.default_rng(0)):
    return rng.uniform(-w, w, n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sites", required=True, help="<prefix>_sites.tsv from bench/summarize_arena.py")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--name", default="repeat_arena")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    df = pd.read_csv(a.sites, sep="\t")
    df = df[df.arm.isin(ARMS)].copy()
    df["af"] = pd.to_numeric(df["af"], errors="coerce")
    src = os.path.join(a.out_dir, f"{a.name}_source_data.csv")
    df.to_csv(src, index=False)

    plt.rcParams.update({"font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7.5, "legend.fontsize": 6,
                         "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.linewidth": 0.6})
    fig = plt.figure(figsize=(183 / 25.4, 195 / 25.4))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.55, 1, 1], hspace=0.75, wspace=0.30,
                          left=0.155, right=0.985, top=0.955, bottom=0.085)

    archs = sorted(df.arch.unique())
    short = {x: x.split("_", 1)[1].replace("_", " ") for x in archs}

    # a: verdict composition per architecture and arm
    ax = fig.add_subplot(gs[0, :])
    ypos, ylab = [], []
    y = 0.0
    for arch in archs:
        for arm in ARMS:
            sub = df[(df.arch == arch) & (df.arm == arm)]
            n = len(sub)
            if n:
                left = 0.0
                for v in VERDICTS:
                    frac = (sub.verdict == v).sum() / n
                    if frac:
                        ax.barh(y, frac, 0.78, left=left, color=V_COLOR[v], edgecolor="white", lw=0.3)
                        left += frac
            ypos.append(y); ylab.append(f"{short[arch]} {arm}")
            y += 1
        y += 0.9
    ax.set_yticks(ypos); ax.set_yticklabels(ylab, fontsize=5.6)
    ax.tick_params(axis="y", length=0, pad=1)
    ax.invert_yaxis(); ax.set_xlim(0, 1); ax.set_xlabel("fraction of sites", labelpad=1)
    ax.set_title("a  what each arm reports (A greedy pipeline, B greedy + backtracking, C recruit + assemble)",
                 loc="left")
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=V_COLOR[v]) for v in VERDICTS],
              labels=[V_SHORT[v] for v in VERDICTS], ncol=4, loc="upper center",
              bbox_to_anchor=(0.5, -0.155), frameon=False, handlelength=1.2, columnspacing=1.4)

    # b: length ratio of what was reported
    ax = fig.add_subplot(gs[1, 0])
    for i, arch in enumerate(archs):
        for j, arm in enumerate(ARMS):
            sub = df[(df.arch == arch) & (df.arm == arm) & (df.closed == 1)]
            if not len(sub):
                continue
            x = i + (j - 1) * 0.26 + jitter(len(sub), 0.07)
            ax.scatter(x, sub.len_ratio, s=5, color=ARM_COLOR[arm], alpha=0.75, lw=0,
                       label=ARM_NAME[arm] if i == 0 else None)
    ax.axhline(1.0, color="0.3", lw=0.6, ls="--")
    ax.set_xticks(range(len(archs))); ax.set_xticklabels([short[x] for x in archs], rotation=35, ha="right")
    ax.set_ylabel("reported length / true length"); ax.set_yscale("log")
    ax.set_title("b  closed sites only: is the length right", loc="left")
    ax.legend(frameon=False, loc="lower left")

    # c: correct closure against carrier fraction
    ax = fig.add_subplot(gs[1, 1])
    for arm in ARMS:
        sub = df[df.arm == arm]
        g = sub.groupby("af")["verdict"].apply(lambda v: (v == "CLOSED_CORRECT").mean())
        if len(g):
            ax.plot(g.index, g.values, "-o", ms=3.5, lw=1.2, color=ARM_COLOR[arm], label=ARM_NAME[arm])
    ax.set_xlabel("carrier fraction (AF)"); ax.set_ylabel("closed with the correct sequence")
    ax.set_ylim(-0.03, 1.03)
    ax.set_title("c  where each method runs out of reads", loc="left")
    ax.legend(frameon=False, loc="upper left")

    # d: repeat units recovered
    ax = fig.add_subplot(gs[2, 0])
    sub = df[pd.to_numeric(df.units_truth, errors="coerce").fillna(0) > 0].copy()
    sub["units_found"] = pd.to_numeric(sub.units_found, errors="coerce").fillna(0)
    labels = []
    for i, arch in enumerate(sorted(sub.arch.unique())):
        labels.append(short[arch])
        for j, arm in enumerate(ARMS):
            s2 = sub[(sub.arch == arch) & (sub.arm == arm)]
            if not len(s2):
                continue
            ax.scatter(i + (j - 1) * 0.26 + jitter(len(s2), 0.07), s2.units_found, s=5,
                       color=ARM_COLOR[arm], alpha=0.75, lw=0)
        truth = sub[sub.arch == arch].units_truth.astype(float).iloc[0]
        ax.plot([i - 0.42, i + 0.42], [truth, truth], color="0.3", lw=0.8, ls="--")
    ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels, rotation=35, ha="right")
    ax.set_ylabel("repeat units recovered")
    ax.set_title("d  units found (dashed: units simulated)", loc="left")

    # e: foreign bases
    ax = fig.add_subplot(gs[2, 1])
    data = [df[df.arm == arm].foreign_bp.fillna(0).values / 1000.0 for arm in ARMS]
    bp = ax.boxplot(data, tick_labels=[ARM_NAME[x] for x in ARMS], widths=0.55, showfliers=False,
                    patch_artist=True, medianprops=dict(color="0.2", lw=0.9))
    for patch, arm in zip(bp["boxes"], ARMS):
        patch.set_facecolor(ARM_COLOR[arm]); patch.set_alpha(0.55); patch.set_linewidth(0.6)
    for i, arm in enumerate(ARMS):
        v = df[df.arm == arm].foreign_bp.fillna(0).values / 1000.0
        ax.scatter(np.full(len(v), i + 1) + jitter(len(v), 0.1), v, s=3, color=ARM_COLOR[arm], alpha=0.5, lw=0)
    ax.set_ylabel("sequence outside the payload (kb)")
    ax.set_xticklabels(["greedy", "greedy +\nbacktracking", "recruit +\nassemble"], fontsize=6)
    ax.set_title("e  how far each arm leaves the carrier genome", loc="left")

    pdf = os.path.join(a.out_dir, f"{a.name}.pdf")
    png = os.path.join(a.out_dir, f"{a.name}.png")
    fig.savefig(pdf); fig.savefig(png, dpi=300)
    plt.close(fig)

    print(f"figure      {pdf}")
    print(f"            {png}")
    print(f"source data {src}")
    agg = os.path.splitext(a.sites)[0].replace("_sites", "") + "_by_arch.tsv"
    if os.path.exists(agg):
        shutil.copy(agg, os.path.join(a.out_dir, f"{a.name}_by_arch.tsv"))
        print(f"            {os.path.join(a.out_dir, f'{a.name}_by_arch.tsv')}")
    for arm in ARMS:
        sub = df[df.arm == arm]
        if len(sub):
            print(f"arm {arm} {ARM_NAME[arm]:24s} n={len(sub):4d}  " +
                  ", ".join(f"{v} {(sub.verdict == v).sum()}" for v in VERDICTS))
    for arch in archs:
        line = f"  {short[arch]:16s}"
        for arm in ARMS:
            sub = df[(df.arch == arch) & (df.arm == arm)]
            line += f"  {arm}: {(sub.verdict == 'CLOSED_CORRECT').sum()}/{len(sub)} correct"
        print(line)


if __name__ == "__main__":
    main()
