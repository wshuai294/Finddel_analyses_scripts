#!/usr/bin/env python
"""Simplified gene map of the element R21093: the same 10 kb LSR element 3' of a tRNA-Ser gene in a CPR genome
(sludge_1_718_C, allele INS_16_a2) and in an Acidimicrobiia contig (bnr_1_2701_L).

The reduced form of bench/plot_R21093_gene_map.py: two tracks (partner contig copy, CPR genome with the element), 5 kb of
host flank each side, ONE identity ribbon over the whole element with the overall identity written on it. Left out on
purpose: the second allele of the CPR site, the per-piece blastn shading, the per-read difference ticks, the Pfam labels of
the flank genes, the tRNA 3' end inset and the coordinate axis (all of them stay in the detailed figure).

The left labels name the environment of each sample and say what each track is: the partner copy is the assembled contig sequence (the element is fixed in the
assembly, bnr_1_2701_L was never a Finddel input), the CPR copy is the Finddel insertion allele INS_16_a2 (the assembled
genome holds the empty site; the element is in reads only).

The two inverted repeat pairs of the element (cargo unit, LSR unit; inner copies abutting) are drawn on both copies as
opposed triangles in a lane between the genes and the ribbon, to scale.

Reads ONLY CSVs: <src>/R21093_gene_map_{genes,tracks,identity}.csv (bench/R21093_gene_map_data.py) and
<src>/R21093_gene_map_repeats.csv (bench/R21093_gene_map_repeats.py).
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_R21093_gene_map_simple.py <src dir> [<out dir>]   (out dir default
= src dir; writes R21093_gene_map_simple.pdf, .png (300 dpi) and R21093_gene_map_simple_source_data.csv = every drawn feature)
"""
import csv
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Polygon, Rectangle  # noqa: E402

SRC = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else SRC
P = f"{SRC}/R21093_gene_map"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6, "pdf.fonttype": 42, "ps.fonttype": 42})

FLANK = 5000.0                                       # bp of host flank shown each side
W, H = 150.0, 58.0                                   # mm
X0, X1 = 41.0, 148.0                                 # plotting span (mm)
Y = {"partner": 36.0, "cpr_a2": 14.0}
AH = 2.6                                             # half height of a gene arrow (mm)
LANE = 2.8                                           # height of the repeat lane between the genes and the ribbon (mm)
RCOL = {"cargo unit": "#111111", "LSR unit": "#6A3D9A"}

# environment of each sample (docs/DATASETS.md: bnr_1 = SRR30545106, PRJNA1156690, biological nutrient removal pilot plant, Virginia, 2024;
# sludge_1 = SRR24881069, PRJNA981667, anaerobic ammonium-oxidation reactor sludge, 2023)
ENV = {"bnr_1": "wastewater treatment plant", "sludge_1": "anammox reactor sludge"}
COL = {"LSR": "#D55E00", "R-M": "#CC79A7", "type IV": "#0072B2", "regulator": "#F0E442", "hypothetical": "#FFFFFF", "host": "#9A9A9A", "tRNA": "#009E73"}
NAME = {"LSR": "LSR recombinase", "R-M": "restriction-modification", "type IV": "type IV restriction", "regulator": "regulator",
        "hypothetical": "hypothetical", "host": "flanking gene", "tRNA": "tRNA"}
SHORT = {"restriction endonuclease": "REase", "HsdS / HsdM": "HsdS/M", "GmrSD-like": "GmrSD", "XRE regulator": "XRE"}


def rows(name, conv=()):
    R = list(csv.DictReader(open(f"{P}_{name}.csv")))
    for r in R:
        for k in conv:
            r[k] = float(r[k])
    return R


genes = [g for g in rows("genes", ("el_start", "el_end")) if g["track"] in Y]
tracks = {r["track"]: r for r in rows("tracks")}
ID = {r["metric"]: r["value"] for r in rows("identity")}
reps = rows("repeats", ("el_start", "el_end"))
ELEN = {t: int(tracks[t]["element_length"]) for t in Y}
B0, B1 = -FLANK, max(ELEN.values()) + FLANK          # bp shown
MM = (B1 - B0) / (X1 - X0)                           # bp per mm


def X(bp):
    return X0 + (bp - B0) / MM


def tw(s, fs=6.0):
    return len(s) * fs * 0.178                       # approx text width in mm (sans)


fig = plt.figure(figsize=(W / 25.4, H / 25.4))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(0, H)
ax.axis("off")
clip = Rectangle((X0, 0), X1 - X0, H, transform=ax.transData, fc="none", ec="none")
ax.add_patch(clip)


def arrow(x0, x1, y, strand, color):
    """gene arrow between bp x0..x1 (strand + points right), clipped at the window"""
    a, b = X(x0), X(x1)
    hl = min(1.6, 0.6 * (b - a))
    if strand == "+":
        pts = [(a, y - AH), (b - hl, y - AH), (b, y), (b - hl, y + AH), (a, y + AH)]
    else:
        pts = [(b, y - AH), (a + hl, y - AH), (a, y), (a + hl, y + AH), (b, y + AH)]
    p = Polygon(pts, closed=True, fc=color, ec="#222222", lw=0.4, zorder=3)
    ax.add_patch(p)
    p.set_clip_path(clip)


# ---- one identity ribbon over the whole element ----
ya, yb = Y["partner"] - AH - 1.0 - LANE, Y["cpr_a2"] + AH + 1.0 + LANE
ax.add_patch(Polygon([(X(0), ya), (X(ELEN["partner"]), ya), (X(ELEN["cpr_a2"]), yb), (X(0), yb)], closed=True, fc="#DADADA", ec="none", zorder=1))
xm = X(ELEN["cpr_a2"] / 2)
ax.text(xm, (ya + yb) / 2 + 1.4, f"{float(ID['identity_pct']):.2f} % nucleotide identity", fontsize=7, ha="center", va="center", fontweight="bold", zorder=5)
ax.text(xm, (ya + yb) / 2 - 1.6, f"{int(ID['matches']):,} of {int(ID['aligned_columns']):,} aligned columns", fontsize=6, ha="center", va="center", zorder=5)

# ---- tracks ----
drawn = []
for t, y in Y.items():
    side = "above" if t == "partner" else "below"
    ax.add_patch(Rectangle((X(0), y - AH - 1.0 - (LANE if t == "partner" else 0)), X(ELEN[t]) - X(0), 2 * AH + 2.0 + LANE, fc="#FBE3D0", ec="none", zorder=0))
    # inverted repeats: a triangle over the true extent of each copy; outer arms point into the element, each inner copy the other way
    yr = y - AH - 0.5 - LANE / 2 if t == "partner" else y + AH + 0.5 + LANE / 2
    for r in [r for r in reps if r["track"] == t]:
        a, b = X(r["el_start"] - 1), X(r["el_end"])
        right = (r["copy"] == "outer arm") == (r["unit"] == "cargo unit")
        pts = [(a, yr - LANE / 2 + 0.3), (b, yr), (a, yr + LANE / 2 - 0.3)] if right else [(b, yr - LANE / 2 + 0.3), (a, yr), (b, yr + LANE / 2 - 0.3)]
        ax.add_patch(Polygon(pts, closed=True, fc=RCOL[r["unit"]], ec=RCOL[r["unit"]], lw=0.3, zorder=4))
    ax.plot([X(B0), X(min(B1, ELEN[t] + FLANK))], [y, y], color="#555555", lw=0.5, zorder=2)
    placed = []
    for g in [g for g in genes if g["track"] == t]:
        s, e = g["el_start"], g["el_end"]
        if e < B0 or s > ELEN[t] + FLANK:
            continue
        drawn.append(g)
        if g["feature"] == "tRNA":
            r = Rectangle((X(s - 1), y - AH * 0.55), max(X(e) - X(s - 1), 0.5), AH * 1.1, fc=COL["tRNA"], ec="#222222", lw=0.4, zorder=3)
            ax.add_patch(r)
            r.set_clip_path(clip)
            if ELEN[t] < s <= ELEN[t] + 10:          # the tRNA the element is integrated into
                ax.text(X(e) + 1.6, y + AH + 0.9, g["label"], fontsize=6, ha="left", va="bottom", color="#006B4F", zorder=5)
            continue
        cl = g["class"]
        arrow(s - 1, e, y, g["strand"], COL.get(cl, "#FFFFFF"))
        lab = SHORT.get(g["label"], g["label"])
        if g["kind"] != "element" or not lab:
            continue
        xc = X((s + e) / 2 - 0.5)
        if tw(lab) + 1.4 < (e - s + 1) / MM:
            ax.text(xc, y, lab, fontsize=6, ha="center", va="center", color="white" if cl in ("LSR", "type IV") else "black", zorder=5)
        else:
            lvl = 0
            while any(abs(xc - px) < (tw(lab) + tw(pl)) / 2 + 0.6 for px, pl, pv in placed if pv == lvl):
                lvl += 1
            placed.append((xc, lab, lvl))
            yy = (y + AH + 1.3 + lvl * 2.5) if side == "above" else (y - AH - 1.3 - lvl * 2.5)
            ax.text(xc, yy, lab, fontsize=6, ha="center", va="bottom" if side == "above" else "top", zorder=5)

# ---- left labels ----
LL = {"partner": ("Acidimicrobiia", "(Actinomycetota)", ENV[tracks["partner"]["sample"]], "contig " + tracks["partner"]["genome"], "assembled sequence, not an InDel"),
      "cpr_a2": ("Minisyncoccia (CPR)", ENV[tracks["cpr_a2"]["sample"]], "genome " + tracks["cpr_a2"]["genome"],
                 f"insertion allele, {tracks['cpr_a2']['reads_with_element']} reads")}
for t, y in Y.items():
    for i, s in enumerate(LL[t]):
        ax.text(1.5, y + 1.35 * (len(LL[t]) - 1) - 2.7 * i, s, fontsize=6.5 if i == 0 else 6, ha="left", va="center", fontweight="bold" if i == 0 else "normal")

# ---- scale bar ----
ys = 4.0
ax.plot([X(B0), X(B0 + 2000)], [ys, ys], color="black", lw=1.2, solid_capstyle="butt")
ax.text(X(B0 + 2000) + 1.0, ys, "2 kb", fontsize=6, ha="left", va="center")

# ---- title + legend (one row) ----
ax.text(1.5, H - 2.8, f"R21093: the same {ELEN['cpr_a2'] / 1000:.0f} kb LSR element 3' of a tRNA-Ser gene in a CPR genome and a non-CPR contig", fontsize=7, ha="left", va="center", fontweight="bold")
x, yl = 1.5, H - 7.2
for k in ("LSR", "R-M", "type IV", "regulator", "hypothetical", "host", "tRNA"):
    ax.add_patch(Rectangle((x, yl - 1.1), 3.2, 2.2, fc=COL[k], ec="#222222", lw=0.4))
    t = ax.text(x + 4.0, yl, NAME[k], fontsize=6, ha="left", va="center")
    x = ax.transData.inverted().transform_bbox(t.get_window_extent(fig.canvas.get_renderer())).x1 + 1.6      # measured text width
x, yl = 1.5, yl - 3.6
for u in ("cargo unit", "LSR unit"):
    rr = [r for r in reps if r["unit"] == u and r["track"] == "cpr_a2"][0]
    ax.add_patch(Polygon([(x, yl - 1.1), (x + 1.5, yl), (x, yl + 1.1)], closed=True, fc=RCOL[u], ec=RCOL[u], lw=0.3))
    ax.add_patch(Polygon([(x + 3.2, yl - 1.1), (x + 1.7, yl), (x + 3.2, yl + 1.1)], closed=True, fc=RCOL[u], ec=RCOL[u], lw=0.3))
    t = ax.text(x + 4.0, yl, f"inverted repeat of the {u} ({int(rr['repeat_bp'])} bp)", fontsize=6, ha="left", va="center")
    x = ax.transData.inverted().transform_bbox(t.get_window_extent(fig.canvas.get_renderer())).x1 + 3.0

fig.savefig(f"{OUT}/R21093_gene_map_simple.pdf")
fig.savefig(f"{OUT}/R21093_gene_map_simple.png", dpi=300)
KEEP = ("track", "feature", "kind", "contig", "contig_start", "contig_end", "el_start", "el_end", "strand", "class", "label")
with open(f"{OUT}/R21093_gene_map_simple_source_data.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(KEEP + ("identity_pct", "matches", "aligned_columns", "sample", "environment"))
    for g in drawn:
        sm = tracks[g["track"]]["sample"]
        w.writerow([int(g[k]) if k in ("el_start", "el_end") else g[k] for k in KEEP] + [ID["identity_pct"], ID["matches"], ID["aligned_columns"], sm, ENV[sm]])
print(len(drawn), "features drawn; legend row ends at", round(x, 1), "mm of", W)
print(f"{OUT}/R21093_gene_map_simple.pdf")
