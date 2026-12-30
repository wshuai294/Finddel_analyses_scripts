#!/usr/bin/env python
"""Figure: structural changes inside the lineages of the infant gut genomes (same-strain InDels) and the genes hit by several
independent insertions. Reads only the source data written by bench/infant_active_events.py <out dir> <fig dir>:
  infant_active_events_source_data.csv   one row per same-strain record (panel a)
  infant_active_events_genomes.csv       one row per genome (panel b)
  infant_active_events_loci.csv          genes and insertions of the loci drawn (panel c)
a  same-strain records by mobility class and type.
b  same-strain records per Mb against the depth of the genome (one dot per genome; genomes without a record at the bottom).
c  one track per locus and genome: genes (the insertion targets filled), every same-strain insertion as a stem whose height is its
   allele fraction (log scale). A track is drawn with its first target gene pointing right.
Output: <fig dir>/infant_active_events.{pdf,png}.
usage: python bench/plot_infant_active_events.py <fig dir>     (env sv_bench)
"""
import collections
import csv
import math
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow

FIG = sys.argv[1]
plt.rcParams.update({"font.size": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42})
BLUE, ORANGE, GREEN, GREY, INK = "#0072B2", "#E69F00", "#009E73", "#BBBBBB", "#222222"
VERM = "#D55E00"
ev = list(csv.DictReader(open(f"{FIG}/infant_active_events_source_data.csv")))
gen = list(csv.DictReader(open(f"{FIG}/infant_active_events_genomes.csv")))
loci = list(csv.DictReader(open(f"{FIG}/infant_active_events_loci.csv")))
GROUP = {"LSR": "tyrosine / serine\nrecombinase", "tyrosine_recombinase": "tyrosine / serine\nrecombinase", "small_serine_recombinase": "tyrosine / serine\nrecombinase",
         "DDE_IS_transposase": "DDE / IS\ntransposase", "none": "no mobility gene", "lt1kb": "shorter than 1 kb\n(not classified)"}
ORDER = ["DDE / IS\ntransposase", "tyrosine / serine\nrecombinase", "no mobility gene", "shorter than 1 kb\n(not classified)"]
tracks = collections.OrderedDict()
for r in loci:
    tracks.setdefault((r["locus"], r["genome_id"]), []).append(r)
fig = plt.figure(figsize=(7.2, 2.6 + 0.8 * len(tracks)))
outer = fig.add_gridspec(2, 1, height_ratios=[2.0, 0.8 * len(tracks)], hspace=0.22, left=0.17, right=0.975, top=0.965, bottom=0.03)
top = outer[0].subgridspec(1, 2, wspace=0.42)
gs = outer[1].subgridspec(len(tracks), 1, hspace=0.55)
WINDOW = 8000  # bp drawn per track, centred on the insertions

# a
ax = fig.add_subplot(top[0, 0])
cnt = collections.Counter((GROUP[e["class"]], e["type"]) for e in ev)
left = [0] * len(ORDER)
for t, col in (("INS", BLUE), ("DEL", ORANGE), ("REP", GREEN)):
    v = [cnt[(c, t)] for c in ORDER]
    ax.barh(range(len(ORDER)), v, left=left, color=col, edgecolor="white", linewidth=0.8, height=0.62, label={"INS": "insertion", "DEL": "deletion", "REP": "replacement"}[t])
    left = [a + b for a, b in zip(left, v)]
for y, tot in enumerate(left):
    ax.text(tot + 5, y, str(tot), va="center", fontsize=6.5, color=INK)
ax.set_yticks(range(len(ORDER)))
ax.set_yticklabels(ORDER)
ax.invert_yaxis()
ax.set_xlabel(f"same-strain records (n = {len(ev)})")
ax.set_xlim(0, max(left) * 1.12)
ax.legend(frameon=False, fontsize=6.5, loc="lower right", handlelength=1.2)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.text(-0.47, 1.0, "a", transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")

# b
ax = fig.add_subplot(top[0, 1])
x = [float(g["depth"]) for g in gen]
y = [float(g["same_per_mb"]) for g in gen]
FLOOR = 0.05
ax.scatter(x, [max(v, FLOOR) for v in y], s=9, facecolor=[BLUE if v > 0 else "white" for v in y], edgecolor=BLUE, linewidth=0.5, alpha=0.8)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_ylim(FLOOR * 0.7, max(y) * 6)
ax.set_yticks([FLOOR, 0.1, 1, 10])
ax.set_yticklabels(["0", "0.1", "1", "10"])
ax.set_xticks([10, 30, 100, 300])
ax.set_xticklabels(["10", "30", "100", "300"])
ax.set_xlabel("depth of the genome (x)")
ax.set_ylabel("same-strain records per Mb")
for k, g in enumerate(sorted(gen, key=lambda g: -float(g["same_per_mb"]))[:3]):  # the three densest genomes, named in the corner
    ax.text(0.03, 0.97 - 0.085 * k, f"{k + 1}  {g['tax_species']}", transform=ax.transAxes, fontsize=6, fontstyle="italic", color=INK, va="top")
    ax.annotate(str(k + 1), (float(g["depth"]), float(g["same_per_mb"])), xytext=(-5, 0), textcoords="offset points", ha="right", va="center", fontsize=6, color=INK)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.text(-0.24, 1.0, "b", transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")

# c
AF_LO, AF_HI = 0.004, 0.6
h = lambda af: 0.3 + 1.5 * (math.log10(min(max(af, AF_LO), AF_HI)) - math.log10(AF_LO)) / (math.log10(AF_HI) - math.log10(AF_LO))
for i, ((locus, g), rows) in enumerate(tracks.items()):
    ax = fig.add_subplot(gs[i, 0])
    genes = [r for r in rows if r["row"] == "gene"]
    ins = [r for r in rows if r["row"] == "insertion"]
    mid = (min(int(r["start"]) for r in ins) + max(int(r["start"]) for r in ins)) // 2
    lo, hi = mid - WINDOW // 2, mid + WINDOW // 2
    genes = [r for r in genes if int(r["end"]) > lo and int(r["start"]) < hi]
    flip = next(r for r in genes if r["is_target"] == "1")["strand"] == "-"
    X = (lambda p: (hi - p) / 1000) if flip else (lambda p: (p - lo) / 1000)
    for r in genes:
        s, e = max(int(r["start"]), lo), min(int(r["end"]), hi)
        fwd = (r["strand"] == "+") != flip
        a, b = sorted((X(s), X(e)))
        L = b - a
        head = min(0.18, L)
        ax.add_patch(FancyArrow(a if fwd else b, 0, L if fwd else -L, 0, width=0.22, head_width=0.22, head_length=head, length_includes_head=True,
                                facecolor=VERM if r["is_target"] == "1" else GREY, edgecolor="white", linewidth=0.5))
        lab = r["label"]
        if r["is_target"] == "1" or (len(lab) <= 6 and L > 0.45):
            ax.text((a + b) / 2, -0.24, lab, ha="center", va="top", fontsize=6, fontstyle="italic", color=INK)
    for r in ins:
        xx, hh = X(int(r["start"])), h(float(r["af"]))
        ax.plot([xx, xx], [0.13, hh], color=INK, lw=0.7)
        ax.scatter([xx], [hh], s=11, color=BLUE, zorder=3, edgecolor="white", linewidth=0.3)
    ax.set_xlim(0, (hi - lo) / 1000)
    ax.set_ylim(-0.62, 1.95)
    ax.set_yticks([h(0.01), h(0.1)])
    ax.set_yticklabels(["0.01", "0.1"], fontsize=6)
    ax.tick_params(axis="y", length=2)
    for sp in ("top", "right", "bottom"):
        ax.spines[sp].set_visible(False)
    ax.spines["left"].set_bounds(h(AF_LO), h(AF_HI))
    ax.set_xticks([])
    r0 = rows[0]
    sub = r0["subject"].replace("NICU_", "NICU infant ").replace("TIPS_", "TIPS child ")
    when = f"time point {r0['visit']}" if r0["subject"].startswith("NICU") else {"1Mo": "1 month", "12Mo": "12 months"}.get(r0["visit"], r0["visit"])
    ax.text(0, 1.97, locus, fontsize=7, fontweight="bold", ha="left", va="bottom", color=INK)
    ax.text(1.0, 1.97, f"$\\it{{{r0['tax_species'].replace(' ', chr(92) + ' ')}}}$, {sub}, {when}, {len(ins)} insertion{'s' if len(ins) > 1 else ''}", fontsize=6.5, ha="right",
            va="bottom", color=INK, transform=ax.get_yaxis_transform())
    if i == len(tracks) - 1:
        ax.plot([0, 1], [-0.75, -0.75], color=INK, lw=1, clip_on=False)
        ax.text(1.06, -0.75, "1 kb", fontsize=6, va="center", clip_on=False)
    if i == 0:
        ax.text(-0.205, 1.0, "c", transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")
    if i == len(tracks) // 2:
        ax.set_ylabel("allele fraction of the insertion", fontsize=6.5)
fig.savefig(f"{FIG}/infant_active_events.pdf")
fig.savefig(f"{FIG}/infant_active_events.png", dpi=300)
print("figure", f"{FIG}/infant_active_events.pdf")
print("source data", f"{FIG}/infant_active_events_source_data.csv", f"{FIG}/infant_active_events_genomes.csv", f"{FIG}/infant_active_events_loci.csv")
print("same-strain records", len(ev), {k: v for k, v in sorted(collections.Counter(GROUP[e['class']].replace(chr(10), ' ') for e in ev).items())})
print("genomes", len(gen), "with a same-strain record", sum(float(g["same_strain"]) > 0 for g in gen), "; loci drawn", len(tracks), "insertions", sum(r["row"] == "insertion" for r in loci))
