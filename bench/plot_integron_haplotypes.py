#!/usr/bin/env python
"""Gene maps of the cassette order that single reads show at the head of three integron arrays.
(shuai 2026-12-09; source data by bench/integron_haplotypes_data.py, which see for the method.)

One panel per integron, one row per allele = one cassette order seen on reads that span attI and the first cassettes.
Every row starts at intI (black), then attI at x = 0, then the cassettes outward, to scale (one scale for all panels).
A cassette of the assembly keeps its colour and number in every row, so a copy of a cassette at a second place is
seen by its colour; a heavy outline marks a piece that the read holds in addition to the assembly (an insertion): a
coloured one is a copy of a cassette of the same array, a hatched one is sequence the genome does not hold. A red
mark = cassettes of the assembly that the read lacks.

Rows drawn: every allele when a panel has <= MAX_ROWS of them, else those with >= 2 reads (the others are counted in
the panel's note).

usage (env sv_bench): python bench/plot_integron_haplotypes.py [--dir DIR] [--copy bench/figures/integron_haplotypes]
"""
import argparse
import os
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon, Rectangle

DIR_DEFAULT = "/groups/banfield/projects/multienv/findel/bench/figures/integron_haplotypes"
MM = 1 / 25.4
# Okabe-Ito without black and grey (grey = sequence found elsewhere), then two Tol colours
OKABE = ["#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#0072B2", "#D55E00", "#F0E442", "#882255", "#44AA99"]
MAX_ROWS = 6
ROW = 6.4           # mm per row
BOX = 2.4           # mm, height of a cassette box
FIRST = 1.4         # mm more under the first row of a panel
HEAD = 110          # bp, arrow head of a gene
RED = "#C1272D"
CHAR = 1.15         # mm, width of one bold 5.2 pt character

plt.rcParams.update({"font.size": 6, "font.family": "DejaVu Sans", "pdf.fonttype": 42, "axes.linewidth": 0.5})


def tint(color, f=0.72):
    r, g, b = matplotlib.colors.to_rgb(color)
    return (r + (1 - r) * f, g + (1 - g) * f, b + (1 - b) * f)


def gene(ax, x0, x1, y, h, strand, fc, ec="black", lw=0.3):
    """A gene arrow between x0 and x1 (bp), pointing right for strand +1."""
    head = min(HEAD, 0.6 * (x1 - x0))
    if strand >= 0:
        pts = [(x0, y - h / 2), (x1 - head, y - h / 2), (x1, y), (x1 - head, y + h / 2), (x0, y + h / 2)]
    else:
        pts = [(x1, y - h / 2), (x0 + head, y - h / 2), (x0, y), (x0 + head, y + h / 2), (x1, y + h / 2)]
    ax.add_patch(Polygon(pts, closed=True, fc=fc, ec=ec, lw=lw, zorder=4, joinstyle="miter"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=DIR_DEFAULT)
    ap.add_argument("--copy", default="bench/figures/integron_haplotypes")
    a = ap.parse_args()
    pieces = pd.read_csv(f"{a.dir}/integron_haplotypes_source_data.csv", keep_default_na=False)
    feats = pd.read_csv(f"{a.dir}/integron_haplotypes_features_source_data.csv", keep_default_na=False)

    panels = []
    for P, d in pieces.groupby("panel", sort=True):
        alleles = d.drop_duplicates("row")[["row", "allele", "n_reads"]]
        shown = alleles if len(alleles) <= MAX_ROWS else alleles[(alleles.n_reads >= 2) | (alleles.row == 0)]
        hidden = alleles[~alleles.row.isin(shown.row)]
        panels.append((P, d, list(shown.row), len(hidden), int(hidden.n_reads.sum())))
    n_rows = sum(len(p[2]) for p in panels)
    x_min = pieces.x_start.min() - 150
    x_max = pieces[pieces.apply(lambda r: r.row in dict((p[0], p[2]) for p in panels)[r.panel], axis=1)].x_end.max()
    width = 183
    left, right = 16, 30                        # mm: read counts, record names
    title, gap, legend = 5.2, 2.5, 9.5          # mm
    height = n_rows * ROW + len(panels) * (title + gap + FIRST) + legend + 2
    fig = plt.figure(figsize=(width * MM, height * MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width)
    ax.set_ylim(height, 0)
    ax.axis("off")
    sc = (width - left - right) / (x_max - x_min)       # mm per bp

    def X(bp):
        return left + (bp - x_min) * sc

    y = 1.5
    numbers = []
    for P, d, rows, n_hidden, reads_hidden in panels:
        r0 = d.iloc[0]
        units = sorted(u for u in d[(d.kind == "ref") & (d.unit > 0)].unit.unique())
        extra = sorted(u for u in d[d.kind == "copy"].unit.unique() if u not in units)
        colour = {u: OKABE[k % len(OKABE)] for k, u in enumerate(units + extra)}
        n_span = int(r0.n_spanning_reads)
        ax.text(1, y + 2.6, P, fontsize=8, fontweight="bold", va="center")
        note = f" ({n_hidden} seen once, not drawn)" if n_hidden else ""
        ax.text(left - 11, y + 2.6,
                f"{r0.genus or 'unnamed genus'} ({r0.phylum}), {r0.genome_id}: {r0.n_attC} $\\it{{attC}}$ called; "
                f"{n_span} reads span $\\it{{attI}}$ and the first cassettes: {d.row.nunique()} cassette "
                f"orders{note}", fontsize=6, va="center")
        numbers.append(f"panel {P}: {r0.genome_id} {r0.integron}, {n_span} spanning reads, {d.row.nunique()} orders, "
                       f"{len(rows)} drawn")
        y += title
        for k, row in enumerate(rows):
            yc = y + ROW * 0.62
            dr = d[d.row == row].sort_values("piece")
            fr = feats[(feats.panel == P) & (feats.row == row)]
            n = int(dr.n_reads.iloc[0])
            ax.text(left - 15, yc, f"{n} read{'s' if n > 1 else ''}", va="center", fontsize=6)
            if row == 0 and "+" not in dr.allele.iloc[0] and "del" not in dr.allele.iloc[0]:
                ax.text(left - 15, yc + 2.3, "(assembly)", va="center", fontsize=5, color="#555555")
            body = dr[dr.piece >= 0]
            ax.plot([X(dr.x_start.min()), X(body.x_end.max())], [yc, yc], color="black", lw=0.5, zorder=1)
            # the end of the core: the reads go on, the row does not
            ax.plot([X(body.x_end.max()) + 0.3, X(body.x_end.max()) + 1.6], [yc, yc], color="black", lw=0.5,
                    ls=(0, (1, 1.2)), zorder=1)
            recs, name_end = [], [-1e9, -1e9]
            for p in dr.itertuples():
                x0, x1 = X(p.x_start), X(p.x_end)
                if p.kind == "intI":
                    f = fr[fr.feature == "intI"].iloc[0]
                    gene_mm(ax, x0, x1, yc, BOX * 0.8, f.strand, "black", sc)
                    if k == 0:
                        ax.text((x0 + x1) / 2, yc - BOX * 0.95, "$\\it{intI}$", ha="center", va="bottom", fontsize=6)
                        ax.plot([X(0), X(0)], [yc - BOX * 0.6, yc - BOX * 1.25], color="black", lw=0.5)
                        ax.text(X(0), yc - BOX * 1.3, "$\\it{attI}$", ha="center", va="bottom", fontsize=5.5)
                    continue
                if p.finddel_record and p.finddel_record not in [r[0] for r in recs]:
                    recs.append((p.finddel_record, p.af))
                if p.kind == "deleted":
                    lost = p_lost(p, d)
                    ax.plot([x0, x0], [yc - BOX * 0.75, yc + BOX * 0.75], color=RED, lw=1.1, zorder=6)
                    ax.text(x0, yc - BOX * 0.85, lost, color=RED, ha="center", va="bottom", fontsize=5.5)
                    continue
                added = p.kind != "ref"
                if p.kind in ("ref", "copy") and p.unit > 0:
                    fc, gc = tint(colour[p.unit]), colour[p.unit]
                    hatch = None
                elif p.kind == "new":
                    fc, gc, hatch = "white", "#BBBBBB", "////"
                else:
                    fc, gc, hatch = "#EEEEEE", "#BBBBBB", None
                ax.add_patch(Rectangle((x0, yc - BOX / 2), x1 - x0, BOX, fc=fc, ec="black" if added else "#666666",
                                       lw=0.9 if added else 0.3, hatch=hatch, zorder=2 if not added else 3))
                if hatch:
                    ax.add_patch(Rectangle((x0, yc - BOX / 2), x1 - x0, BOX, fc="none", ec="black", lw=0.9, zorder=5))
                for f in fr[fr.piece == p.piece].sort_values("x_start").itertuples():
                    fa, fb = X(f.x_start), X(f.x_end)
                    if f.feature == "orf":
                        gene_mm(ax, fa, fb, yc, BOX * 0.62, f.strand, gc, sc)
                        if f.pfam and (k == 0 or added):
                            # a name that would run into the one before it goes one line lower
                            name = f.pfam.replace("_", " ")
                            half = len(name) * CHAR * 4.6 / 5.2 / 2
                            low = (fa + fb) / 2 - half < name_end[0] + 0.5
                            name_end[0 if not low else 1] = (fa + fb) / 2 + half
                            ax.text((fa + fb) / 2, yc + BOX * 0.62 + (1.55 if low else 0), name, ha="center",
                                    va="top", fontsize=4.6, color="#333333")
                    else:
                        xm = (fa + fb) / 2
                        ax.plot([xm, xm], [yc - BOX / 2, yc - BOX * 0.82], color="black", lw=0.4, zorder=6)
                        ax.plot([xm], [yc - BOX * 0.9], marker="o", ms=2.1, mew=0.5, mec="black",
                                mfc="black" if f.feature == "attC" else "white", zorder=7)
                label = ""
                if p.unit > 0 and p.kind == "ref" and k == 0 and (p.x_end - p.x_start) > 150:
                    label = str(p.unit)
                elif p.kind == "copy":
                    # the same cassette may sit at several places of the array: all of them are named
                    same = "/".join(s for s in str(p.units_same_sequence).split(";") if s) or str(p.unit)
                    label = f"copy of {same}"
                    if len(label) * CHAR > x1 - x0 - 1.5:
                        label = f"={same}"
                elif p.kind == "new":
                    label = "new"
                elif added:
                    label = "elsewhere"
                if added and len(label) * CHAR > x1 - x0 - 0.6:
                    label = ""
                if label:
                    ax.text(x0 + 0.4, yc - BOX * 0.62, label, ha="left", va="bottom", fontsize=5.2,
                            fontweight="bold" if added else "normal", zorder=8)
            if recs:
                txt = "; ".join(f"{r.replace('findel_', '')}, AF {float(af):.2f}" if af != "" else r for r, af in recs)
                ax.text(X(body.x_end.max()) + 2.4, yc, txt, va="center", fontsize=5.5, color="#333333")
            y += ROW + (FIRST if k == 0 else 0)      # room for the gene names under the assembly row
        y += gap

    # scale bar and legend
    yb = y + 1.5
    ax.plot([X(0), X(1000)], [yb, yb], color="black", lw=0.8)
    ax.text(X(500), yb + 0.6, "1 kb", ha="center", va="top", fontsize=6)
    handles = [
        Patch(fc=tint(OKABE[1]), ec="#666666", lw=0.3, label="cassette of the assembly (number = place from $\\it{attI}$)"),
        Patch(fc=tint(OKABE[1]), ec="black", lw=0.9, label="added on the read: copy of cassette N of this array (=N)"),
        Patch(fc="white", ec="black", lw=0.9, hatch="////", label="added on the read: not in the genome"),
        Line2D([], [], color=RED, lw=1.1, label="cassettes of the assembly missing on the read"),
        Line2D([], [], marker="o", ms=2.4, mfc="black", mec="black", ls="", label="$\\it{attC}$"),
        Line2D([], [], marker="o", ms=2.4, mfc="white", mec="black", mew=0.5, ls="", label="weak $\\it{attC}$-like site"),
    ]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=((left + 22) / width, 0.0), ncol=3, frameon=False,
              fontsize=5.5, handlelength=1.6, columnspacing=1.2, labelspacing=0.35, borderaxespad=0.2)

    for ext in ("pdf", "png"):
        fig.savefig(f"{a.dir}/integron_haplotypes.{ext}", dpi=300)
    if a.copy:
        os.makedirs(a.copy, exist_ok=True)
        for fn in ("integron_haplotypes.pdf", "integron_haplotypes.png", "integron_haplotypes_source_data.csv",
                   "integron_haplotypes_features_source_data.csv", "integron_haplotypes_reads_source_data.csv",
                   "integron_haplotypes_events.tsv", "integron_haplotypes_summary.txt"):
            shutil.copy(f"{a.dir}/{fn}", a.copy)
    print(f"figure: {a.dir}/integron_haplotypes.pdf (.png); copy in {a.copy}")
    print(f"source data: {a.dir}/integron_haplotypes_source_data.csv, _features_source_data.csv, "
          f"_reads_source_data.csv")
    print("\n".join(numbers))


def gene_mm(ax, x0, x1, y, h, strand, fc, sc):
    """gene() with the arrow head given in bp."""
    global HEAD
    keep, HEAD = HEAD, HEAD * sc
    gene(ax, x0, x1, y, h, strand, fc)
    HEAD = keep


def p_lost(p, d):
    """Label of a deletion mark: the cassette numbers the allele name gives for it."""
    dels = [t for t in p.allele.split() if t.startswith("del(")]
    k = list(d[(d.row == p.row) & (d.kind == "deleted")].piece).index(p.piece)
    nums = sorted(int(n) for n in dels[k][4:-1].split(",") if n)
    if not nums:
        return "lost"
    return "lost: " + (str(nums[0]) if len(nums) == 1 else f"{nums[0]} to {nums[-1]}")


if __name__ == "__main__":
    main()
