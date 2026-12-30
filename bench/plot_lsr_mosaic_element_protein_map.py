#!/usr/bin/env python
"""Supplementary figure: protein version of the L4 mosaic-element gene map (Nomurabacteria wwtp_slu2_4679_C above, Syntrophorhabdus wwtp_slu1_427_C
below). Gene pairs (LSR, the hypothetical gene next to it, HTH, Mod, Res, UvrD) are joined by ribbons: one polygon per window of 20 amino acids
of the upper protein, from the codon positions of the upper gene to those of the lower gene, filled by the amino acid identity of the window
(identical / alignment columns of the global alignment, edlib NW). Res of track 2 is drawn as ONE gene in the reading frame of the reads (the
assembly has six frameshifts, ticks): its protein is the Res of the Finddel insertion allele (data step).
Reads ONLY source_data/tracks.csv, protein_genes.csv, protein_pairs.csv, protein_windows.csv, protein_frameshifts.csv (bench/lsr_mosaic_element_gene_map_data.py).
Style as bench/plot_lsr_mosaic_element_gene_map.py: 7 pt Arial, 183 mm, no scale bar, Okabe-Ito gene classes, grey scale for identity (0 to 100 %).
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_lsr_mosaic_element_protein_map.py [--fig-dir DIR] [--out-stem NAME]
"""
import argparse
import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import to_rgb  # noqa: E402
from matplotlib.patches import Polygon, Rectangle  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import paper_fonts as PF  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()
ap.add_argument("--fig-dir", default=f"{F}/bench/figures/lsr_mosaic_element_L4_2026-12-14")
ap.add_argument("--out-stem", default="lsr_mosaic_element_L4_protein")
a = ap.parse_args()
D = a.fig_dir
SD = f"{D}/source_data"
PF.use_paper_font()


def tsv(n):
    return list(csv.DictReader(open(f"{SD}/{n}.csv")))


TR = {int(r["track"]): r for r in tsv("tracks")}
GE = tsv("protein_genes")
PP = tsv("protein_pairs")
PW = tsv("protein_windows")
FS = tsv("protein_frameshifts")
TRK = [2, 3]

W = 183.0
TXT = PF.TEXT_PT
INK, MUTED = "#222222", "#666666"
GH = 1.3
LANE_A, LANE_B, RIB = 4.7, 7.0, 6.0
GAP = GH + LANE_B + RIB + LANE_A + GH
TOP = 1.0
CLS = {"LSR": "#D55E00", "Mod": "#0072B2", "Res": "#009E73", "UvrD": "#E69F00", "HTH": "#CC79A7", "hypothetical": "#FFFFFF", "flanking gene": "#BDBDBD"}
TXT_ON = {"LSR": "black", "Mod": "white", "Res": "black", "UvrD": "black"}
INSIDE = ("LSR", "Mod", "Res", "UvrD")


def ident_color(v):
    f = min(max(v, 0.0), 1.0)
    lo, hi = np.array(to_rgb("#E6E6E6")), np.array(to_rgb("#262626"))
    return tuple(lo + (hi - lo) * f)


mfig = plt.figure(figsize=(W / 25.4, 40 / 25.4))
max_ = mfig.add_axes([0, 0, 1, 1])
max_.set_xlim(0, W)
max_.set_ylim(40, 0)
MREND = mfig.canvas.get_renderer()


def twidth(s, **kw):
    t = max_.text(0, 0, s, fontsize=TXT, **kw)
    w = t.get_window_extent(MREND)
    t.remove()
    inv = max_.transData.inverted()
    return inv.transform((w.x1, 0))[0] - inv.transform((w.x0, 0))[0]


def label_lines(t):
    g = TR[t]["label"]
    return [[(g, "italic" if g == "Syntrophorhabdus" else "normal")], [(TR[t]["contig"], "grey")]]


def lw_(line):
    return sum(twidth(s, fontstyle="italic" if st == "italic" else "normal") for s, st in line)


LABW = max(lw_(l) for t in TRK for l in label_lines(t))
X0 = 0.5 + LABW + 2.5
XR = W - 0.8
LMAX = max(int(TR[t]["window_length"]) for t in TRK)
SC = (XR - X0) / LMAX


def xpos(d, right_edge=False):
    return X0 + (d + (1 if right_edge else 0) - 1) * SC


YT = {t: TOP + LANE_A + GH + i * GAP for i, t in enumerate(TRK)}
LEG_TOP = YT[3] + GH + 4.6
H = LEG_TOP + 12.0
fig = plt.figure(figsize=(W / 25.4, H / 25.4))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(H, 0)
ax.axis("off")
plt.close(mfig)


def put(x, y, s, ha="left", va="center", color=INK, style="normal", z=10, bg=False):
    kw = dict(bbox=dict(fc="white", ec="none", pad=0.4)) if bg else {}
    return ax.text(x, y, s, fontsize=TXT, ha=ha, va=va, color=color, fontstyle=style, zorder=z, **kw)


def arrow(x0, x1, y, strand, fc, lw=0.35):
    hl = min(1.1, 0.6 * (x1 - x0))
    pts = ([(x0, y - GH), (x1 - hl, y - GH), (x1, y), (x1 - hl, y + GH), (x0, y + GH)] if strand == "+" else
           [(x1, y - GH), (x0 + hl, y - GH), (x0, y), (x0 + hl, y + GH), (x1, y + GH)])
    ax.add_patch(Polygon(pts, closed=True, fc=fc, ec="black", lw=lw, zorder=3))


def pct(v, diff0=False):
    return "100 %" if diff0 else f"{min(v * 100, 99.9):.1f} %"


YU = YT[2] + GH + LANE_B
YL = YT[3] - GH - LANE_A
# ---------------------------------------------------------------- ribbons: windows of 20 amino acids
for r in PW:
    if r["lower_drawn_start"] == "":
        continue
    us, ue, ls, le = int(r["upper_drawn_start"]), int(r["upper_drawn_end"]), int(r["lower_drawn_start"]), int(r["lower_drawn_end"])
    xu0, xu1, xl0, xl1 = xpos(us), xpos(ue, True), xpos(ls), xpos(le, True)
    if r["upper_strand"] != r["lower_strand"]:
        xl0, xl1 = xl1, xl0
    c = ident_color(float(r["identity"]))
    ax.add_patch(Polygon([(xu0, YU), (xu1, YU), (xl1, YL), (xl0, YL)], closed=True, fc=c, ec=c, lw=0.3, zorder=1))

# ---------------------------------------------------------------- tracks and genes
WHOLE = {r["gene"]: r for r in PP if r["part"] == "whole gene"}
TRDR = next(r for r in PP if r["part"].startswith("TRD"))
RESTR = next(r for r in PP if r["part"].startswith("Mod outside"))
for t in TRK:
    r = TR[t]
    y = YT[t]
    L = int(r["window_length"])
    lines = label_lines(t)
    for i, line in enumerate(lines):
        x = 0.5
        yy = y + (i - (len(lines) - 1) / 2) * 2.9
        for s, st in line:
            put(x, yy, s, color=MUTED if st == "grey" else INK, style="italic" if st == "italic" else "normal")
            x += twidth(s, fontstyle="italic" if st == "italic" else "normal")
    ax.plot([xpos(1), xpos(L, True)], [y, y], color="#777777", lw=0.6, zorder=2)
    put(xpos(1), y + GH + 2.0, f"{int(r['draw_left_genome']):,}", ha="left", color=MUTED)
    put(xpos(L, True), y + GH + 2.0, f"{int(r['draw_right_genome']):,}", ha="right", color=MUTED)
    below = []
    for g in [g for g in GE if int(g["track"]) == t]:
        ds, de, cl = int(g["drawn_start"]), int(g["drawn_end"]), g["class"]
        x0, x1 = xpos(ds), xpos(de, True)
        if cl == "tRNA":
            ax.add_patch(Rectangle((x0, y - 1.9), max(x1 - x0, 0.6), 3.8, fc="black", ec="none", zorder=7))
            below.append(((x0 + x1) / 2, ["tRNA-Pro"], "black"))
            continue
        arrow(x0, x1, y, g["drawn_strand"], CLS[cl])
        if cl == "Mod":
            # name right of the TRD (the TRD of the lower track is the same stretch of the gene), as in the nucleotide figure: centre of the gene
            put((x0 + x1) / 2, y, "Mod", ha="center", color=TXT_ON["Mod"], z=8)
        elif cl == "Res" and t == 2:                          # the name right of the frameshift ticks
            xr_ = xpos(int(FS[-1]["track2_drawn_position"]) + 3)
            put((xr_ + x1) / 2, y, "Res", ha="center", color=TXT_ON["Res"], z=8)
        elif cl in INSIDE and twidth(g["name"]) + 1.6 < (x1 - x0):
            put((x0 + x1) / 2, y, g["name"], ha="center", color=TXT_ON[cl], z=8)
        elif cl == "HTH":
            below.append(((x0 + x1) / 2, ["HTH 100 %" if t == 2 else "HTH"], INK))
        if cl == "Res" and t == 2:
            for f in FS:
                xf = xpos(int(f["track2_drawn_position"])) + 0.5 * SC
                ax.plot([xf, xf], [y - GH - 0.7, y + GH + 0.7], color="black", lw=0.55, zorder=9, solid_capstyle="butt")
            below.append(((x0 + x1) / 2, ["Res: reading frame of the reads", "(6 frameshifts in the assembly)"], INK))
    for xm, ls_, col in below:
        for k, s in enumerate(ls_):
            put(xm, y + GH + 2.0 + 2.9 * k, s, ha="center", color=col)

# overall amino acid identity of each pair, on its ribbon (inside when it fits)
for gname in ("LSR", "hypothetical", "Mod", "Res", "UvrD"):
    p = WHOLE[gname]
    xa, xb = xpos(int(p["track2_drawn_start"])), xpos(int(p["track2_drawn_end"]), True)
    s = pct(float(p["identity"]), int(p["identical"]) == int(p["columns"]))
    if gname == "Mod":
        continue                                             # written beside the TRD bracket
    if twidth(s) + 0.3 > xb - xa:
        continue
    full = int(p["identical"]) == int(p["columns"])
    ax.text((xa + xb) / 2, (YU + YL) / 2, s, fontsize=TXT, ha="center", va="center", color="white" if full else INK, zorder=5,
            bbox=None if full else dict(fc="white", ec="none", pad=0.5))

# TRD bracket (lane above the lower track): the TRD stretch of Mod with its own identity, and Mod outside it
yb = YT[3] - GH - 1.9
b0, b1 = int(TRDR["track3_drawn_start"]), int(TRDR["track3_drawn_end"])
xa, xb = xpos(b0), xpos(b1, True)
ax.plot([xa, xa, xb, xb], [yb + 0.7, yb, yb, yb + 0.7], color=INK, lw=0.6, zorder=6, solid_joinstyle="miter")
put(xa - 0.8, yb, f"TRD {float(TRDR['identity']) * 100:.1f} %", ha="right")
mw = WHOLE["Mod"]
put(xb + 0.8, yb, f"Mod {float(mw['identity']) * 100:.1f} %, outside the TRD {float(RESTR['identity']) * 100:.1f} %", ha="left")

# ---------------------------------------------------------------- legend and colour bar
ly = LEG_TOP + 3.0
items = [("LSR", CLS["LSR"]), ("Mod (methyltransferase)", CLS["Mod"]), ("Res (restriction subunit)", CLS["Res"]), ("UvrD helicase", CLS["UvrD"]), ("HTH", CLS["HTH"]),
         ("hypothetical (element)", CLS["hypothetical"]), ("flanking gene", CLS["flanking gene"]), ("tRNA-Pro", "tRNA"), ("frameshift in the assembly", "tick")]
x = 0.5
for i, (n, c) in enumerate(items):
    if i == 5:
        x, ly = 0.5, ly + 3.9
    if c == "tRNA":
        ax.add_patch(Rectangle((x + 1.5, ly - 1.8), 0.7, 3.6, fc="black", ec="none"))
    elif c == "tick":
        ax.plot([x + 1.8, x + 1.8], [ly - 1.8, ly + 1.8], color="black", lw=0.55)
    else:
        ax.add_patch(Rectangle((x, ly - 1.1), 3.6, 2.2, fc=c, ec="black", lw=0.35))
    put(x + 4.5, ly, n)
    x += 4.5 + twidth(n) + 3.6
cbw, cbh = 34.0, 2.2
cx0 = XR - cbw - 3.0
cy = LEG_TOP + 3.0
img = np.array([[ident_color(v) for v in np.linspace(0, 1, 256)]])
ax.imshow(img, extent=(cx0, cx0 + cbw, cy + cbh / 2, cy - cbh / 2), aspect="auto", zorder=4, interpolation="nearest")
ax.add_patch(Rectangle((cx0, cy - cbh / 2), cbw, cbh, fc="none", ec="black", lw=0.35, zorder=5))
for v in (0, 25, 50, 75, 100):
    xv = cx0 + v / 100 * cbw
    ax.plot([xv, xv], [cy + cbh / 2, cy + cbh / 2 + 0.6], color="black", lw=0.35, zorder=5)
    put(xv, cy + cbh / 2 + 2.3, str(v), ha="center")
put(cx0 - 1.2, cy, "amino acid identity, %", ha="right")
ax.set_xlim(0, W)
ax.set_ylim(H, 0)

PF.assert_text_sizes(fig)
fig.savefig(f"{D}/{a.out_stem}.pdf")
fig.savefig(f"{D}/{a.out_stem}.png", dpi=300)
print(f"page {W:.0f} x {H:.1f} mm")
