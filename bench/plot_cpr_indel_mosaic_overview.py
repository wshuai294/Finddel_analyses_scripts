#!/usr/bin/env python
"""Overview figure of the CPR LSR elements whose homologous copy is a mosaic (identical zone + diverged zone).

usage (env sv_bench): python bench/plot_cpr_indel_mosaic_overview.py <source data dir> <figure dir>
Reads only overview_rows.csv / overview_genes.csv / overview_windows.csv (bench/cpr_indel_mosaic_overview_data.py).
One row per cluster: gene arrows (LSR gene vermillion, other mobility genes blue, rest grey) to scale, below them a
strip of 100 bp windows coloured by identity to the partner copy (blues for 80 to < 100 %, dark navy for exactly 100 %,
white = not aligned).
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import Polygon, Rectangle  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper_fonts as PF  # noqa: E402

PF.use_paper_font()
matplotlib.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
                            "mathtext.bf": "Arial:bold"})

MM = 1 / 25.4
W_MM = 183.0
LEFT_MM, PLOT_MM, RIGHT_MM = 66.0, 80.0, 37.0
ROW_MM, ARROW_MM, STRIP_MM, GAP_MM = 10.5, 3.2, 2.6, 0.7
COL_LSR, COL_MOB, COL_OTHER = "#D55E00", "#0072B2", "#BBBBBB"
COL_IDENT = "#08306B"
CMAP = LinearSegmentedColormap.from_list("id", ["#F1EEF6", "#74A9CF", "#2B8CBE"])
IDENT_LO = 0.80


def read(p):
    return list(csv.DictReader(open(p)))


def italic_name(n):
    """Italic only for names without digits (GTDB placeholder genera such as JAMDEL01 are codes)."""
    if not n:
        return ""
    if any(ch.isdigit() for ch in n):
        return n
    return "$\\mathit{" + n.replace("_", "\\_").replace("-", "\\text{-}") + "}$"


def main():
    src, out = sys.argv[1], sys.argv[2]
    rows = read(f"{src}/overview_rows.csv")
    genes, wins = {}, {}
    for g in read(f"{src}/overview_genes.csv"):
        genes.setdefault(g["row"], []).append(g)
    for w in read(f"{src}/overview_windows.csv"):
        wins.setdefault(w["row"], []).append(w)
    n = len(rows)
    maxlen = max(int(r["element_len"]) for r in rows)
    top_mm = 21.0
    H_MM = top_mm + n * ROW_MM + 3
    fig = plt.figure(figsize=(W_MM * MM, H_MM * MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W_MM)
    ax.set_ylim(H_MM, 0)
    ax.axis("off")
    x0 = LEFT_MM
    scale = PLOT_MM / maxlen
    # legend
    lx, ly = 2.0, 3.0
    for lab, col in (("LSR gene", COL_LSR), ("other mobility gene", COL_MOB), ("other gene", COL_OTHER)):
        ax.add_patch(Rectangle((lx, ly - 1.2), 4, 2.4, color=col, lw=0))
        ax.text(lx + 5, ly, lab, va="center", ha="left", fontsize=PF.TEXT_PT)
        lx += 9 + 1.25 * len(lab)
    ly2 = 8.0
    lx = 2.0
    ax.text(lx, ly2, "identity to partner copy (100 bp windows):", va="center", ha="left", fontsize=PF.TEXT_PT)
    lx += 58
    for k in range(20):
        v = IDENT_LO + (1 - IDENT_LO) * k / 19 * 0.9999
        ax.add_patch(Rectangle((lx + k * 0.9, ly2 - 1.2), 0.9, 2.4, color=CMAP((v - IDENT_LO) / (1 - IDENT_LO)), lw=0))
    ax.text(lx - 1, ly2, "80 %", va="center", ha="right", fontsize=PF.TEXT_PT)
    ax.text(lx + 19, ly2, "<100 %", va="center", ha="left", fontsize=PF.TEXT_PT)
    lx += 34
    ax.add_patch(Rectangle((lx, ly2 - 1.2), 4, 2.4, color=COL_IDENT, lw=0))
    ax.text(lx + 5, ly2, "100 %", va="center", ha="left", fontsize=PF.TEXT_PT)
    lx += 18
    ax.add_patch(Rectangle((lx, ly2 - 1.2), 4, 2.4, facecolor="white", edgecolor="#888888", lw=0.4))
    ax.text(lx + 5, ly2, "not aligned", va="center", ha="left", fontsize=PF.TEXT_PT)
    # no scale bar (gene-map rule): every row gives its element length at the right
    for i, r in enumerate(rows):
        y = top_mm + i * ROW_MM
        elen = int(r["element_len"])
        ya = y + ARROW_MM / 2
        ys = y + ARROW_MM + GAP_MM
        ax.plot([x0, x0 + elen * scale], [ya, ya], color="#666666", lw=0.4, zorder=1)
        for g in genes.get(r["row"], []):
            s, e = max(1, int(g["el_start"])), min(elen, int(g["el_end"]))
            if e <= s:
                continue
            col = {"lsr": COL_LSR, "other_mobility": COL_MOB}.get(g["gene_class"], COL_OTHER)
            xs, xe = x0 + s * scale, x0 + e * scale
            head = min(1.1, (xe - xs) * 0.6)
            h = ARROW_MM / 2
            if g["strand"] == "+":
                pts = [(xs, ya - h * 0.6), (xe - head, ya - h * 0.6), (xe - head, ya - h), (xe, ya), (xe - head, ya + h),
                       (xe - head, ya + h * 0.6), (xs, ya + h * 0.6)]
            else:
                pts = [(xe, ya - h * 0.6), (xs + head, ya - h * 0.6), (xs + head, ya - h), (xs, ya), (xs + head, ya + h),
                       (xs + head, ya + h * 0.6), (xe, ya + h * 0.6)]
            ax.add_patch(Polygon(pts, closed=True, facecolor=col, edgecolor="none", zorder=2))
        for w in wins.get(r["row"], []):
            s = int(w["el_window_start"]) - 1
            if w["state"] == "not_aligned":
                continue
            col = COL_IDENT if w["state"] == "identical" else CMAP(max(0.0, min(1.0, (float(w["identity"]) - IDENT_LO) / (1 - IDENT_LO))))
            wlen = min(100, elen - s)
            ax.add_patch(Rectangle((x0 + s * scale, ys), wlen * scale, STRIP_MM, facecolor=col, edgecolor="none", lw=0))
        ax.add_patch(Rectangle((x0, ys), elen * scale, STRIP_MM, facecolor="none", edgecolor="#888888", lw=0.3))
        rg = italic_name(r["rec_genus"])
        part = italic_name(r["q_genus"]) if r["q_genus"] else r["q_class"]
        same = "same genome" if r["same_genome"] == "1" else r["q_genome"]
        ax.text(2, y + 1.6, f"{r['genome_id']}: {r['rec_class']} {rg}", va="center", ha="left", fontsize=PF.TEXT_PT)
        ax.text(2, y + 5.4, f"vs {part} ({same})", va="center", ha="left", fontsize=PF.TEXT_PT)
        ax.text(x0 + PLOT_MM + 2, y + 1.6, f"{elen / 1000:.1f} kb, diverged zone {float(r['diverged_identity']) * 100:.1f} %",
                va="center", ha="left", fontsize=PF.TEXT_PT)
        ax.text(x0 + PLOT_MM + 2, y + 5.4, f"-log10 P {float(r['neglog10_p']):.0f}, pos3 {float(r['diverged_pos3_share']):.2f}"
                if r["diverged_pos3_share"] not in ("NA", "") else f"-log10 P {float(r['neglog10_p']):.0f}", va="center",
                ha="left", fontsize=PF.TEXT_PT)
    PF.assert_text_sizes(fig)
    os.makedirs(out, exist_ok=True)
    fig.savefig(f"{out}/cpr_indel_mosaic_overview.pdf")
    fig.savefig(f"{out}/cpr_indel_mosaic_overview.png", dpi=300)


if __name__ == "__main__":
    main()
