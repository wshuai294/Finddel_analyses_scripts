#!/usr/bin/env python
"""Slide: the complete InDels (>= 500 bp) of the CPR genomes after dereplication (shuai 2026-11-11).
a records against non-redundant elements, by type; b length distribution of the elements, stacked by the mobility
machinery inside; c shares of the InDel types and of the mobility classes by CPR class; d the same by environment
(an element takes the host class and the habitat of its representative record).

Reads only <dir>/cpr_indel_stats_source_data.csv (one row per record, is_representative = 1 for the element's
representative) and cpr_indel_stats_meta.json, both written by bench/cpr_indel_stats_data.py.
usage: python bench/plot_cpr_indel_stats_slide.py <dir> [<copy dir>]   (env sv_bench)
"""
import json
import os
import shutil
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

DARK = "#3A3A3A"
TYPES = ["INS", "DEL", "REP"]
TCOL = {"INS": "#009E73", "DEL": "#D55E00", "REP": "#CC79A7"}
TLAB = {"INS": "insertion", "DEL": "deletion", "REP": "replacement"}
CLS = ["LSR", "tyrosine_recombinase", "small_serine_recombinase", "DDE_IS_transposase", "none"]
CCOL = {"LSR": "#0072B2", "tyrosine_recombinase": "#E69F00", "small_serine_recombinase": "#56B4E9", "DDE_IS_transposase": "#8C8C8C", "none": "#D4D4D4"}
CLAB = {"LSR": "large serine recombinase (LSR)", "tyrosine_recombinase": "tyrosine recombinase", "small_serine_recombinase": "small serine recombinase",
        "DDE_IS_transposase": "transposase only", "none": "no recombinase / transposase"}
CSHORT = {"LSR": "LSR", "tyrosine_recombinase": "tyrosine\nrec.", "small_serine_recombinase": "small\nserine rec.", "DDE_IS_transposase": "transposase\nonly", "none": "none"}
BINS = [(500, 1000, "0.5-1"), (1000, 2000, "1-2"), (2000, 5000, "2-5"), (5000, 10000, "5-10"), (10000, 20000, "10-20"), (20000, 10**9, "> 20")]


def main(d, copy=""):
    df = pd.read_csv(f"{d}/cpr_indel_stats_source_data.csv")
    meta = json.load(open(f"{d}/cpr_indel_stats_meta.json"))
    el = df[df.is_representative == 1]
    plt.rcParams.update({"font.size": 13, "font.family": "DejaVu Sans", "pdf.fonttype": 42, "axes.linewidth": 0.8,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(13.333, 7.5))
    fig.text(0.03, 0.955, "Complete InDels of the CPR genomes (>= 500 bp)", fontsize=22, fontweight="bold", ha="left", va="top")
    fig.text(0.03, 0.895, f"{meta['records']:,} records on {meta['genomes_with_records']} of {meta['cpr_genomes']} circular CPR genomes "
             f"({meta['cpr_genome_representatives']} at < 99 % ANI), merged at >= 95 % identity into {meta['elements']} non-redundant elements",
             fontsize=13, ha="left", va="top", color=DARK)
    H = dict(fontsize=14.5, fontweight="bold", ha="left", va="top")

    # a: records vs elements by type
    fig.text(0.03, 0.825, "a  Dereplication, by type", **H)
    ax = fig.add_axes([0.065, 0.50, 0.235, 0.24])
    for i, t in enumerate(TYPES):
        nr, ne = int((df.type == t).sum()), int((el.type == t).sum())
        ax.bar(i - 0.2, nr, width=0.38, color=TCOL[t], alpha=0.35)
        ax.bar(i + 0.2, ne, width=0.38, color=TCOL[t])
        ax.text(i - 0.2, nr + 12, f"{nr}", ha="center", va="bottom", fontsize=11, color=DARK)
        ax.text(i + 0.2, ne + 12, f"{ne}", ha="center", va="bottom", fontsize=11, fontweight="bold")
    ax.set_xticks(range(3)); ax.set_xticklabels([f"{TLAB[t]}\n{(el.type == t).mean() * 100:.0f}%" for t in TYPES], fontsize=11.5)
    ax.set_xlabel("type of the representative record; % of the elements", fontsize=10.5, labelpad=3)
    ax.set_ylabel("count"); ax.set_ylim(0, df.type.value_counts().max() * 1.18)
    ax.legend(handles=[Patch(color="#777777", alpha=0.35, label=f"records ({len(df):,})"), Patch(color="#777777", label=f"elements ({len(el)})")],
              frameon=False, fontsize=11, loc="upper right", handlelength=1.1)

    # b: length distribution
    n5, n10 = int((el.length >= 5000).sum()), int((el.length >= 10000).sum())
    fig.text(0.355, 0.825, "b  Length of the elements", **H)
    fig.text(0.355, 0.785, f"{n5} elements ({n5 / len(el) * 100:.0f}%) are >= 5 kb, {n10} ({n10 / len(el) * 100:.0f}%) are >= 10 kb, the longest is {el.length.max() / 1000:.0f} kb",
             fontsize=11.5, ha="left", va="top", color=DARK)
    ax = fig.add_axes([0.40, 0.50, 0.575, 0.24])
    edges = np.logspace(np.log10(500), np.log10(100000), 36)
    bottom = np.zeros(len(edges) - 1)
    for c in CLS[::-1]:
        h, _ = np.histogram(el[el.class_in_element == c].length, bins=edges)
        ax.bar(edges[:-1], h, width=np.diff(edges), bottom=bottom, align="edge", color=CCOL[c], edgecolor="white", linewidth=0.3)
        bottom += h
    med = el.length.median()
    ax.axvline(med, color="k", lw=1, ls=(0, (4, 3)))
    ax.text(med * 1.06, bottom.max() * 1.02, f"median {med / 1000:.1f} kb", fontsize=11, va="top", ha="left")
    ax.set_xscale("log"); ax.set_xlim(500, 100000)
    ax.set_xticks([500, 1000, 2000, 5000, 10000, 20000, 50000, 100000]); ax.set_xticklabels(["0.5", "1", "2", "5", "10", "20", "50", "100"])
    ax.minorticks_off(); ax.set_xlabel("element length (kb)", labelpad=2); ax.set_ylabel("elements")
    ax.legend(handles=[Patch(color=CCOL[c], label=f"{CLAB[c]} ({int((el.class_in_element == c).sum())})") for c in CLS], frameon=False, fontsize=10.5,
              loc="upper right", bbox_to_anchor=(1.01, 1.08), handlelength=1.1, title="mobility gene inside the element", title_fontsize=10.5, alignment="left")

    # c, d: shares of the InDel types and of the mobility classes, by CPR class and by environment (shuai 2026-11-11)
    el = el.assign(env=el.habitat.map(lambda h: "mine" if h.startswith("mine") else "rice field" if h.startswith("rice") else h))
    taxa = [t for t in el.tax_class.value_counts().index]
    envs = [e for e in ("mine", "soil", "rice field") if (el.env == e).any()]

    def shares(ax, col, groups, cats, colors, labels):
        for i, g in enumerate(groups):
            s = el[el[col] == g]
            bot = 0
            for c in cats:
                f = (s[labels] == c).mean()
                ax.bar(i, f, bottom=bot, color=colors[c], width=0.74, edgecolor="white", linewidth=0.4)
                if f >= 0.13:
                    ax.text(i, bot + f / 2, f"{f * 100:.0f}", ha="center", va="center", fontsize=9.5,
                            color="white" if colors[c] in ("#0072B2", "#8C8C8C", "#009E73", "#D55E00") else "black")
                bot += f
            ax.text(i, 1.02, f"{len(s)}", ha="center", va="bottom", fontsize=10)
        ax.set_xticks(range(len(groups))); ax.set_xticklabels(groups, fontsize=10.5, rotation=30, ha="right", rotation_mode="anchor")
        ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "50", "100"])

    fig.text(0.03, 0.385, "c  By CPR class", **H)
    fig.text(0.165, 0.381, "(% of the elements; number of elements above each bar; colours as in a and b)", fontsize=11, ha="left", va="top", color=DARK)
    fig.text(0.63, 0.385, "d  By environment", **H)
    for x0, w, col, groups in ((0.065, 0.225, "tax_class", taxa), (0.655, 0.115, "env", envs)):
        ax = fig.add_axes([x0, 0.16, w, 0.15])
        shares(ax, col, groups, TYPES, TCOL, "type")
        ax.set_ylabel("% of elements"); ax.set_title("InDel type", fontsize=12, pad=18)
        ax = fig.add_axes([x0 + w + 0.055, 0.16, w, 0.15])
        shares(ax, col, groups, CLS, CCOL, "class_in_element")
        ax.set_title("mobility gene inside", fontsize=12, pad=18)
    for ext in ("pdf", "png"):
        fig.savefig(f"{d}/cpr_indel_stats_slide.{ext}", dpi=200)
    if copy:
        os.makedirs(copy, exist_ok=True)
        for f in ("cpr_indel_stats_slide.pdf", "cpr_indel_stats_slide.png", "cpr_indel_stats_source_data.csv", "cpr_indel_stats_meta.json"):
            shutil.copy(f"{d}/{f}", f"{copy}/{f}")
    print("figure:", f"{d}/cpr_indel_stats_slide.pdf", f"{d}/cpr_indel_stats_slide.png")
    print("source data:", f"{d}/cpr_indel_stats_source_data.csv (one row per record)")
    print("records by type", df.type.value_counts().to_dict(), "| elements by type", el.type.value_counts().to_dict())
    print("element length: median", med, "quartiles", el.length.quantile([0.25, 0.75]).tolist(), ">= 5 kb", n5, ">= 10 kb", n10, "max", el.length.max())
    print("elements by machinery", el.class_in_element.value_counts().to_dict(), "| AF median", el.af.median())


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "")
