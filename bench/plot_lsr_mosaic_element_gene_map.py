#!/usr/bin/env python
"""Supplementary figure: synteny of one 9.6 kb LSR element shared by three lineages (pair L4 and the other copies), five genomes, with
nucleotide homology between adjacent tracks as ribbons coloured by identity.
Reads ONLY the CSVs of bench/lsr_mosaic_element_gene_map_data.py (source_data/tracks.csv, genes.csv, ribbons.csv, zones.csv).
Style: every text 7 pt Arial (bench/paper_fonts.py), 183 mm wide, no scale bar (the window end coordinates are written at the ends of
each track), Okabe-Ito gene classes, a sequential grey scale (85 to 100 %) for the identity of the ribbons.
Track 1 (empty site) is drawn in two halves so that its two flanks lie under the flanks of track 2; the 9.6 kb of the element is missing there.
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_lsr_mosaic_element_gene_map.py [--fig-dir DIR]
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
ap.add_argument("--tracks", default="2,3", help="tracks drawn, top to bottom (1 empty site, 2 Nomurabacteria, 3 and 4 Syntrophorhabdus, 5 Katanobacteria); ribbons join neighbours in this list")
ap.add_argument("--out-stem", default="lsr_mosaic_element_L4")
a = ap.parse_args()
D = a.fig_dir
SD = f"{D}/source_data"
NAME = a.out_stem
TRK = [int(x) for x in a.tracks.split(",")]
PAIRS_DRAWN = {f"{u}-{l}" for u, l in zip(TRK, TRK[1:])}
PF.use_paper_font()


def tsv(n):
    return list(csv.DictReader(open(f"{SD}/{n}.csv")))


TR = {int(r["track"]): r for r in tsv("tracks")}
GE = tsv("genes")
RI = tsv("ribbons")
ZO = tsv("zones")

W = 183.0
TXT = PF.TEXT_PT
INK, MUTED = "#222222", "#666666"
GH = 1.3                                    # half height of a gene arrow, mm
LANE_A, LANE_B, RIB = 4.7, 4.1, 5.6         # lane above a track (element bracket, labels), lane below (gene names, coordinates), ribbon height
GAP = GH + LANE_B + RIB + LANE_A + GH       # distance between two track lines
TOP = 1.0 if TRK[0] == 1 else 4.4        # room above the first track for the label of the unaligned block
CLS = {"LSR": "#D55E00", "Mod": "#0072B2", "Res": "#009E73", "UvrD": "#E69F00", "HTH": "#CC79A7", "hypothetical": "#FFFFFF", "flanking gene": "#BDBDBD"}
TXT_ON = {"LSR": "black", "Mod": "white", "Res": "black", "UvrD": "black", "HTH": "black"}
INSIDE = ("LSR", "Mod", "Res", "UvrD")            # classes whose name is written inside the arrow when it fits
LOW, HIGH = 0.85, 1.0


def ribbon_color(ident):
    """grey scale: 85 % light, 100 % near black (clipped below 85 %)"""
    f = (min(max(ident, LOW), HIGH) - LOW) / (HIGH - LOW)
    lo, hi = np.array(to_rgb("#E6E6E6")), np.array(to_rgb("#262626"))
    return tuple(lo + (hi - lo) * f)


def lum(c):
    return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]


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


# ---------------------------------------------------------------- track labels
def label_lines(t):
    r = TR[t]
    genus = r["label"]
    lines = [[(genus, "italic" if genus == "Syntrophorhabdus" else "normal")], [(r["contig"], "grey")]]
    if r["has_element"] != "yes":
        lines.append([("(empty site)", "grey")])
    elif r["orientation_drawn"] == "reverse":
        lines.append([("(reverse)", "grey")])
    return lines


def lw_(line):
    return sum(twidth(s, fontstyle="italic" if st == "italic" else "normal") for s, st in line)


LABW = max(lw_(l) for t in TRK for l in label_lines(t))
X0 = 0.5 + LABW + 2.5
XR = W - 0.8
LMAX = max(int(TR[t]["window_length"]) for t in TRK)
SC = (XR - X0) / LMAX                          # mm per bp, one scale for every track

# track 1: two halves; the right half is shifted by the length of the element it lacks (taken from the first ribbon right of the site)
T1_SITE = int(TR[1]["empty_site_after_drawn_pos"])
r12 = [r for r in RI if r["pair"] == "1-2"]
SHIFT1 = next(int(r["lower_start"]) - int(r["upper_start"]) for r in r12 if int(r["upper_start"]) > T1_SITE)


def xpos(t, d, right_edge=False):
    """x (mm) of drawn base d of track t; the left edge of the base unless right_edge"""
    dd = d + (1 if right_edge else 0) - 1
    if t == 1 and d > T1_SITE:
        dd += SHIFT1
    return X0 + dd * SC


YT = {t: TOP + LANE_A + GH + i * GAP for i, t in enumerate(TRK)}
LEG_TOP = YT[TRK[-1]] + GH + LANE_B + 2.0
LEG_H = 12.0
H = LEG_TOP + LEG_H
fig = plt.figure(figsize=(W / 25.4, H / 25.4))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(H, 0)
ax.axis("off")
plt.close(mfig)


def put(x, y, s, ha="left", va="center", color=INK, style="normal", z=10, bg=False):
    kw = dict(bbox=dict(fc="white", ec="none", pad=0.4)) if bg else {}
    return ax.text(x, y, s, fontsize=TXT, ha=ha, va=va, color=color, fontstyle=style, zorder=z, **kw)


def arrow(x0, x1, y, strand, fc, hatch=None, lw=0.35):
    hl = min(1.1, 0.6 * (x1 - x0))
    pts = ([(x0, y - GH), (x1 - hl, y - GH), (x1, y), (x1 - hl, y + GH), (x0, y + GH)] if strand == "+" else
           [(x1, y - GH), (x0 + hl, y - GH), (x0, y), (x0 + hl, y + GH), (x1, y + GH)])
    ax.add_patch(Polygon(pts, closed=True, fc=fc, ec="black", lw=lw, hatch=hatch, zorder=3))


# ---------------------------------------------------------------- ribbons (below the genes)
for r in RI:
    if r['pair'] not in PAIRS_DRAWN:
        continue
    tu, tl = int(r["upper_track"]), int(r["lower_track"])
    us, ue, ls, le = int(r["upper_start"]), int(r["upper_end"]), int(r["lower_start"]), int(r["lower_end"])
    yu = YT[tu] + GH + LANE_B
    yl = YT[tl] - GH - LANE_A
    xu0, xu1 = xpos(tu, us), xpos(tu, ue, True)
    xl0, xl1 = xpos(tl, ls), xpos(tl, le, True)
    if r["strand"] == "-":
        xl0, xl1 = xl1, xl0
    c = ribbon_color(float(r["identity"]))
    ax.add_patch(Polygon([(xu0, yu), (xu1, yu), (xl1, yl), (xl0, yl)], closed=True, fc=c, ec=c, lw=0.3, zorder=1))

# zone identity written on the ribbons
ZLABEL_X = {}      # (pair, zone) -> x centre of the zone on the upper track
for z in ZO:
    if z['pair'] not in PAIRS_DRAWN:
        continue
    if z["identity"] == "" or int(z["columns"]) < 1000:
        continue
    pair, zone = z["pair"], z["zone"]
    if zone.startswith("aligned"):
        continue
    tu = int(z["upper_track"])
    ud0, ud1 = int(z["upper_drawn_start"]), int(z["upper_drawn_end"])
    if tu == 1:
        pass
    xm = (xpos(tu, ud0) + xpos(tu, ud1, True)) / 2
    if zone == "middle":                        # centre of the middle zone away from the unaligned block (right of it)
        xm = (xpos(tu, int(TR[tu]["trd_block_drawn_end"]) + 1) + xpos(tu, ud1, True)) / 2 if TR[tu]["trd_block_drawn_end"] else xm
    ident = float(z["identity"])
    s = "100 %" if int(z["differences"]) == 0 else f"{min(ident * 100, 99.9):.1f} %"
    yl_ = YT[int(z["lower_track"])] - GH - LANE_A
    yu_ = YT[tu] + GH + LANE_B
    col = ribbon_color(ident)
    dark = int(z["differences"]) == 0
    ax.text(xm, (yu_ + yl_) / 2, s, fontsize=TXT, ha="center", va="center", color="white" if dark else INK, zorder=5,
            bbox=None if dark else dict(fc="white", ec="none", pad=0.5))

# ---------------------------------------------------------------- tracks
for t in TRK:
    r = TR[t]
    y = YT[t]
    L = int(r["window_length"])
    # label
    lines = label_lines(t)
    for i, line in enumerate(lines):
        x = 0.5
        yy = y + (i - (len(lines) - 1) / 2) * 2.9
        for s, st in line:
            put(x, yy, s, color=MUTED if st == "grey" else INK, style="italic" if st == "italic" else "normal")
            x += twidth(s, fontstyle="italic" if st == "italic" else "normal")
    # backbone
    if t == 1:
        ax.plot([xpos(1, 1), xpos(1, T1_SITE, True)], [y, y], color="#777777", lw=0.6, zorder=2)
        ax.plot([xpos(1, T1_SITE + 1), xpos(1, L, True)], [y, y], color="#777777", lw=0.6, zorder=2)
        ax.plot([xpos(1, T1_SITE, True), xpos(1, T1_SITE + 1)], [y, y], color="#777777", lw=0.6, dashes=(1.6, 1.2), zorder=2)
        xs = xpos(1, T1_SITE, True)
        ax.add_patch(Polygon([(xs - 0.9, y - GH - 1.0 - 1.6), (xs + 0.9, y - GH - 1.0 - 1.6), (xs, y - GH - 1.0)], closed=True, fc="black", ec="none", zorder=6))
        put(xs + 1.6, y - GH - 1.0 - 1.4, "insertion site of the element", ha="left")
    else:
        ax.plot([xpos(t, 1), xpos(t, L, True)], [y, y], color="#777777", lw=0.6, zorder=2)
    # window end coordinates (genome positions of the first and last drawn base), below the ends
    xe_l, xe_r = xpos(t, 1), xpos(t, L, True)
    put(xe_l, y + GH + 2.0, f"{int(r['draw_left_genome']):,}", ha="left", color=MUTED)
    put(xe_r, y + GH + 2.0, f"{int(r['draw_right_genome']):,}", ha="right", color=MUTED)
    # element bracket with its length
    if r["has_element"] == "yes":
        e0, e1 = int(r["element_drawn_start"]), int(r["element_drawn_end"])
        xa, xb = xpos(t, e0), xpos(t, e1, True)
        yb = y - GH - 1.9
        ax.plot([xa, xa, xb, xb], [yb + 0.7, yb, yb, yb + 0.7], color=INK, lw=0.6, zorder=6, solid_joinstyle="miter")
        put((xa + xb) / 2, yb, f"element {int(r['element_length']):,} bp", ha="center", bg=True)
    # genes
    gl = [g for g in GE if int(g["track"]) == t]
    el0, el1 = (int(r["element_drawn_start"]), int(r["element_drawn_end"])) if r["has_element"] == "yes" else (None, None)
    below = []          # names written in the lane below the track
    for g in gl:
        ds, de = int(g["drawn_start"]), int(g["drawn_end"])
        cl = g["class"]
        x0, x1 = xpos(t, ds), xpos(t, de, True)
        if cl == "tRNA":
            if t == 1:                                      # the tRNA straddles the insertion site: drawn unshifted, in the left half
                x0, x1 = X0 + (ds - 1) * SC, X0 + de * SC
            ax.add_patch(Rectangle((x0, y - 1.9), max(x1 - x0, 0.6), 3.8, fc="black", ec="none", zorder=7))
            below.append(((x0 + x1) / 2, "tRNA-Pro", 3, "black"))
            continue
        fc = CLS[cl]
        frag = g["name"] == "Res fragment"
        arrow(x0, x1, y, g["drawn_strand"], fc, hatch="//////" if frag else None)
        if cl == "Mod" and r["trd_block_drawn_start"]:
            xt = (xpos(t, int(r["trd_block_drawn_end"]) + 1) + x1) / 2
            put(xt, y, "Mod", ha="center", color=TXT_ON["Mod"], z=8)
        elif cl in INSIDE and not frag and twidth(g["name"]) + 1.6 < (x1 - x0):
            put((x0 + x1) / 2, y, g["name"], ha="center", color=TXT_ON[cl], z=8)
        elif cl == "HTH":
            below.append(((x0 + x1) / 2, "HTH", 1, INK))
        elif frag:
            below.append((None, (x0, x1), 2, INK))
    # the three Res fragments carry one name
    fr = [b for b in below if b[0] is None]
    if fr:
        xa, xb = min(b[1][0] for b in fr), max(b[1][1] for b in fr)
        below = [b for b in below if b[0] is not None]
        below.append(((xa + xb) / 2, "Res, frameshifts in the assembly", 2, INK))
    for xm, s, _, col in below:
        put(xm, y + GH + 2.0, s, ha="center", color=col)
    # the block that has no alignment to the Nomurabacteria copy (TRD of the methyltransferase)
    if r["trd_block_drawn_start"]:
        b0, b1 = int(r["trd_block_drawn_start"]), int(r["trd_block_drawn_end"])
        ax.add_patch(Rectangle((xpos(t, b0), y - GH), xpos(t, b1, True) - xpos(t, b0), 2 * GH, fc="white", ec="black", lw=0.5, hatch="\\\\\\\\\\\\", zorder=5))
        if t == 2:
            xm = (xpos(t, b0) + xpos(t, b1, True)) / 2
            yl_ = y - GH - 1.9 - 3.0
            put(xm, yl_ - 0.2, "no alignment (TRD)", ha="center")
            ax.plot([xm, xm], [yl_ + 1.2, y - GH - 0.2], color=INK, lw=0.35, zorder=6)

# ---------------------------------------------------------------- legend and colour bar
ly = LEG_TOP + 3.0
items = [("LSR", CLS["LSR"], None), ("Mod (methyltransferase)", CLS["Mod"], None), ("Res (restriction subunit)", CLS["Res"], None),
         ("UvrD helicase", CLS["UvrD"], None), ("HTH", CLS["HTH"], None),
         ("Res, frameshifts in the assembly", CLS["Res"], "//////"), ("hypothetical (element)", CLS["hypothetical"], None), ("flanking gene", CLS["flanking gene"], None),
         ("no alignment", "white", "\\\\\\"), ("tRNA-Pro", "tRNA", None)]
x = 0.5
for i, (n, c, h) in enumerate(items):
    if i == 5:
        x, ly = 0.5, ly + 3.9
    if c == "tRNA":
        ax.add_patch(Rectangle((x + 1.5, ly - 1.8), 0.7, 3.6, fc="black", ec="none"))
    else:
        ax.add_patch(Rectangle((x, ly - 1.1), 3.6, 2.2, fc=c, ec="black", lw=0.5 if h and h.startswith("\\") else 0.35, hatch=h))
    put(x + 4.5, ly, n)
    x += 4.5 + twidth(n) + 3.6
# colour bar (right end of the first legend row)
cbw, cbh = 34.0, 2.2
cx0 = XR - cbw - 3.0
cy = LEG_TOP + 3.0
grad = np.linspace(LOW, HIGH, 256)
img = np.array([[ribbon_color(v) for v in grad]])
ax.imshow(img, extent=(cx0, cx0 + cbw, cy + cbh / 2, cy - cbh / 2), aspect="auto", zorder=4, interpolation="nearest")
ax.add_patch(Rectangle((cx0, cy - cbh / 2), cbw, cbh, fc="none", ec="black", lw=0.35, zorder=5))
for v in (85, 90, 95, 100):
    xv = cx0 + (v / 100 - LOW) / (HIGH - LOW) * cbw
    ax.plot([xv, xv], [cy + cbh / 2, cy + cbh / 2 + 0.6], color="black", lw=0.35, zorder=5)
    put(xv, cy + cbh / 2 + 2.3, str(v), ha="center")
put(cx0 - 1.2, cy, "nucleotide identity, %", ha="right")
ax.set_xlim(0, W)
ax.set_ylim(H, 0)

PF.assert_text_sizes(fig)
fig.savefig(f"{D}/{NAME}.pdf")
fig.savefig(f"{D}/{NAME}.png", dpi=300)
print(f"page {W:.0f} x {H:.1f} mm; scale {SC * 1000:.3f} mm/kb; shift of track 1 right half {SHIFT1} bp")
