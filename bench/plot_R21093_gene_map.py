#!/usr/bin/env python
"""Gene map of the element R21093: a 10 kb large serine recombinase (LSR) element, integrated 3' of a tRNA-Ser
gene in a CPR genome (sludge_1_718_C, allele INS_16_a2) and in an Acidimicrobiia contig (bnr_1_2701_L).

Reads ONLY the CSVs written by bench/R21093_gene_map_data.py (<src>/R21093_gene_map_{genes,ribbons,ticks,tracks,trna_ends,identity}.csv).
Three tracks in element orientation (x = bp from the first element base, 8 kb of host flank each side), top to bottom: partner
contig copy, CPR genome with the element (built from flanks + insert; the assembly holds the empty site), the second allele of
the CPR site (INS_15_a1). Ribbons = blastn pieces (500 aligned columns) coloured by identity; ticks = positions where the
release consensus differs from the partner copy; inset = the two tRNA 3' ends.
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_R21093_gene_map.py <src dir> [<out dir>]   (out dir default = src dir;
writes R21093_gene_map.pdf and .png (300 dpi))
"""
import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle  # noqa: E402

SRC = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else SRC
P = f"{SRC}/R21093_gene_map"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6, "pdf.fonttype": 42, "ps.fonttype": 42})

W, H = 183.0, 124.0                                  # mm
X0, X1 = 60.0, 180.0                                 # plotting span (mm)
B0, B1 = -8150.0, 18150.0                            # bp shown
MM = (B1 - B0) / (X1 - X0)                           # bp per mm
Y = {"partner": 94.0, "cpr_a2": 66.0, "cpr_a1": 40.0}
AH = 2.6                                             # half height of a gene arrow (mm)

COL = {"LSR": "#D55E00", "R-M": "#CC79A7", "type IV": "#0072B2", "regulator": "#F0E442", "other": "#56B4E9", "hypothetical": "#FFFFFF", "host": "#9A9A9A", "tRNA": "#009E73"}
NAME = {"LSR": "large serine recombinase (LSR)", "R-M": "restriction-modification (type I HsdR / HsdS / HsdM, REase, MTase)", "type IV": "type IV restriction (GmrSD-like)",
        "regulator": "regulator (XRE)", "other": "other annotated (RadC-like)", "hypothetical": "hypothetical", "host": "host flank gene (grey; label = Pfam domain)", "tRNA": "tRNA"}
SHORT = {"restriction endonuclease": "REase", "HsdS / HsdM": "HsdS/M", "GmrSD-like": "GmrSD-like", "XRE regulator": "XRE", "DNA MTase": "MTase", "RadC-like": "RadC-like"}
RIBCOL = [(99.9, "#3C3C3C", ">= 99.9 %"), (99.0, "#7A7A7A", "99-99.9 %"), (95.0, "#A9A9A9", "95-99 %"), (80.0, "#C9D6E6", "80-95 %"), (0.0, "#E8EEF5", "70-80 %")]


COMP = str.maketrans("ACGT", "TGCA")


def rc(q):
    return q.translate(COMP)[::-1]


def X(bp):
    return X0 + (bp - B0) / MM


def rows(name, conv=()):
    R = list(csv.DictReader(open(f"{P}_{name}.csv")))
    for r in R:
        for k in conv:
            r[k] = float(r[k])
    return R


genes = rows("genes", ("el_start", "el_end"))
ribs = rows("ribbons", ("a_el_start", "a_el_end", "b_el_start", "b_el_end", "identity_pct", "aln_cols"))
ticks = rows("ticks")
tracks = {r["track"]: r for r in rows("tracks")}
tends = rows("trna_ends")

fig = plt.figure(figsize=(W / 25.4, H / 25.4))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(0, H)
ax.axis("off")


def tw(s, fs=6.0):
    return len(s) * fs * 0.178              # approx text width in mm (sans)


def arrow(x0, x1, y, strand, color, ec="#222222", lw=0.4, z=3):
    """gene arrow between bp x0..x1 (strand + points right)"""
    a, b = X(x0), X(x1)
    hl = min(1.6, 0.6 * (b - a))
    if strand == "+":
        pts = [(a, y - AH), (b - hl, y - AH), (b, y), (b - hl, y + AH), (a, y + AH)]
    else:
        pts = [(b, y - AH), (a + hl, y - AH), (a, y), (a + hl, y + AH), (b, y + AH)]
    ax.add_patch(Polygon(pts, closed=True, fc=color, ec=ec, lw=lw, zorder=z))


def lab_color(c):
    return "white" if c in ("LSR", "type IV") else "black"


# ---- ribbons (behind the tracks) ----
def ribbon(a0, a1, ya, b0, b1, yb, ident):
    for thr, col, _ in RIBCOL:
        if ident >= thr:
            break
    ax.add_patch(Polygon([(X(a0 - 1), ya), (X(a1), ya), (X(b1), yb), (X(b0 - 1), yb)], closed=True, fc=col, ec=col, lw=0.15, alpha=0.9, zorder=1))


for r in ribs:
    if r["track_a"] == "partner":
        ribbon(r["a_el_start"], r["a_el_end"], Y["partner"] - AH - 0.4, r["b_el_start"], r["b_el_end"], Y["cpr_a2"] + AH + 0.4, r["identity_pct"])
    else:
        ribbon(r["a_el_start"], r["a_el_end"], Y["cpr_a2"] - AH - 0.4, r["b_el_start"], r["b_el_end"], Y["cpr_a1"] + AH + 0.4, r["identity_pct"])

# ---- tracks ----
LEN = {t: max(g["el_end"] for g in genes if g["track"] == t and g["kind"] == "element") for t in Y}
for t, y in Y.items():
    tl = tracks[t]
    el_len = int(tl["element_length"])
    ax.add_patch(Rectangle((X(0), y - AH - 1.0), X(el_len) - X(0), 2 * AH + 2.0, fc="#FBE3D0", ec="none", zorder=0))
    hosts = [g for g in genes if g["track"] == t and g["kind"] == "host"]
    lo = min(-8000.0, 0)
    right = el_len + 8000
    ax.plot([X(max(B0, -8000)), X(min(B1, right))], [y, y], color="#555555", lw=0.5, zorder=2)
    # element bracket
    yb = y + AH + 1.6 if t == "partner" else y - AH - 1.6
    # genes
    placed = {"above": [], "below": []}
    side = "above" if t == "partner" else "below"
    for g in [g for g in genes if g["track"] == t]:
        s, e = g["el_start"], g["el_end"]
        if g["feature"] == "tRNA":
            ax.add_patch(Rectangle((X(s - 1), y - AH * 0.55), max(X(e) - X(s - 1), 0.5), AH * 1.1, fc=COL["tRNA"], ec="#222222", lw=0.4, zorder=3))
            if "Ser" in g["label"]:
                ha = "left" if s > 0 else "right"
                xx = X(e) + 0.4 if ha == "left" else X(s - 1) - 0.4
                ax.text(xx, y + AH + 1.6 if t == "partner" else y + AH + 1.0, g["label"], fontsize=6, ha=ha, va="bottom", color="#006B4F", zorder=5) if t != "partner" else \
                    ax.text(xx, y + AH + 1.0, g["label"], fontsize=6, ha=ha, va="bottom", color="#006B4F", zorder=5)
            continue
        cl = g["class"]
        arrow(s - 1, e, y, g["strand"], COL.get(cl, "#FFFFFF"))
        lab = SHORT.get(g["label"], g["label"])
        if not lab:
            continue
        wmm = (e - s + 1) / MM
        if tw(lab) + 1.4 < wmm:
            ax.text(X((s + e) / 2 - 0.5), y, lab, fontsize=6, ha="center", va="center", color=lab_color(cl), zorder=5)
        elif g["kind"] == "element":
            xm = X((s + e) / 2 - 0.5)
            lvl = 0
            while any(abs(xm - px) < (tw(lab) + tw(pl)) / 2 + 0.6 for px, pl, pv in placed[side] if pv == lvl):
                lvl += 1
            placed[side].append((xm, lab, lvl))
            yy = (y + AH + 0.7 + lvl * 2.5) if side == "above" else (y - AH - 0.7 - lvl * 2.5)
            ax.text(xm, yy, lab, fontsize=6, ha="center", va="bottom" if side == "above" else "top", zorder=5)
    # (placed entries are (x, label, level))
    ax.plot([X(0), X(el_len)], [y - AH - 1.0, y - AH - 1.0] if t != "partner" else [y + AH + 1.0, y + AH + 1.0], color="#C77A3A", lw=0.0)

# element span labels (bracket under the element in each track, kb)
for t, y in Y.items():
    el_len = int(tracks[t]["element_length"])
    yy = y + AH + 1.15 if t == "partner" else y - AH - 1.15
    ax.plot([X(0), X(el_len)], [yy, yy], color="#C77A3A", lw=1.0, solid_capstyle="butt", zorder=2)

# ticks: consensus (a2) vs partner copy, drawn on the a2 track
for r in ticks:
    p = int(r["a2_pos"])
    one = r["read_class"] == "one_cpr_read"
    ax.plot([X(p - 0.5)] * 2, [Y["cpr_a2"] + AH + 0.5, Y["cpr_a2"] + AH + 3.6], color="black" if one else "#E69F00", lw=0.6 if one else 1.0, zorder=6)

# identity of the two copies, written beside the ribbon
ID = {r["metric"]: r["value"] for r in rows("identity")}
NCL = {k: int(ID["differences_" + k]) for k in ("one_cpr_read", "cpr_reads_split", "partner_reads_split", "fixed")}
idl = [f"{float(ID['identity_pct']):.2f} % identity",
       f"{ID['differences']} differences in {int(ID['aligned_columns']):,} aligned columns",
       f"({ID['snv']} SNVs, {ID['single_base_indels']} single-base indels;",
       "Finddel consensus vs partner copy)",
       "fixed differences (all CPR reads",
       f"vs all partner reads): {NCL['fixed']}"]
for i, t in enumerate(idl):
    ax.text(X(-250), (Y["partner"] + Y["cpr_a2"]) / 2 + 6.5 - 2.6 * i, t, fontsize=6.5 if i == 0 else 6, ha="right", va="center", fontweight="bold" if i in (0, 4, 5) else "normal")

# left labels
LL = {"partner": ("bnr_1_2701_L (sample bnr_1)", "Acidimicrobiia (Actinomycetota)", "genus JAGPDB01", "copy 590345-600367 (-), shown", "reverse complemented, 3' of tRNA-Ser(GGA)"),
      "cpr_a2": ("sludge_1_718_C (sample sludge_1)", "Minisyncoccia (Patescibacteriota),", "family GWA2-44-9", "INS_16_a2 at 463525|463526,", "3' of tRNA-Ser(GCT); allele built from", "flanks + insert (assembly = empty site)"),
      "cpr_a1": ("same site, other allele: INS_15_a1", f"{int(tracks['cpr_a1']['element_length']):,} bp, LSR 76.6 % aa to a2", "same flanks as the track above")}
RD = {"partner": (f"reads: {tracks['partner']['reads_junction_J1']} across J1 (tRNA side), {tracks['partner']['reads_junction_J2']} across J2,", f"{tracks['partner']['reads_through_copy']} through the copy, {tracks['partner']['reads_empty_site']} empty-site read"),
      "cpr_a2": (f"reads: {tracks['cpr_a2']['reads_with_element']} with this element (AF 0.14),", f"{tracks['cpr_a2']['reads_other_allele']} with INS_15_a1, {tracks['cpr_a2']['reads_empty_site']} empty site"),
      "cpr_a1": (f"reads: {tracks['cpr_a1']['reads_with_element']} with this element,", f"{tracks['cpr_a1']['reads_other_allele']} with INS_16_a2, {tracks['cpr_a1']['reads_empty_site']} empty site")}
for t, y in Y.items():
    lines = LL[t]
    y0 = y + 2.6 * (len(lines) + len(RD[t])) / 2 - 1.0
    for i, s in enumerate(lines):
        ax.text(1.5, y0 - 2.55 * i, s, fontsize=6, ha="left", va="center", fontweight="bold" if i == 0 else "normal")
    for j, s in enumerate(RD[t]):
        ax.text(1.5, y0 - 2.55 * (len(lines) + j), s, fontsize=6, ha="left", va="center", color="#444444")

# x axis (kb relative to the first element base) + scale bar
ya = 23.5
ax.plot([X(-8000), X(18000)], [ya, ya], color="black", lw=0.5)
for k in range(-8, 19, 2):
    ax.plot([X(k * 1000)] * 2, [ya, ya - 0.9], color="black", lw=0.5)
    ax.text(X(k * 1000), ya - 1.2, f"{k}", fontsize=6, ha="center", va="top")
ax.text(X(5000), ya - 4.4, "position in the element (kb); 0 = first element base (distal end), element reads into the tRNA at the right", fontsize=6, ha="center", va="top")
ax.plot([X(-7800), X(-5800)], [ya + 3.2, ya + 3.2], color="black", lw=1.2, solid_capstyle="butt")
ax.text(X(-6800), ya + 3.9, "2 kb", fontsize=6, ha="center", va="bottom")

# inset: tRNA 3' ends
bx0, by0, bw, bh = 1.5, 0.8, 140.0, 13.2
ax.add_patch(FancyBboxPatch((bx0, by0), bw, bh, boxstyle="round,pad=0,rounding_size=1.0", fc="#F6F6F6", ec="#888888", lw=0.4, zorder=0))
ax.text(bx0 + 1.5, by0 + bh - 1.2, "tRNA 3' ends at the two integration sites (tRNA sense, 5' to 3'); the element is inserted right after the acceptor end", fontsize=6, ha="left", va="top", fontweight="bold")
CW = 6 * 0.6021 * 0.3528                                  # mm per monospace character at 6 pt (DejaVu Sans Mono)
te = {r["track"]: r for r in tends}
lines = [("CPR tRNA-Ser(GCT)", te["cpr_a2"]["trna_3prime_20nt"], "| element end " + rc(te["cpr_a2"]["element_last_14nt_before_tRNA"])),
         ("partner tRNA-Ser(GGA)", te["partner"]["trna_3prime_20nt"], "| element end " + rc(te["partner"]["element_last_14nt_before_tRNA"]))]
for i, (nm, seq, tail) in enumerate(lines):
    yy = by0 + bh - 4.6 - 2.9 * i
    ax.text(bx0 + 1.5, yy, nm, fontsize=6, ha="left", va="center")
    xs = bx0 + 32.0
    ax.text(xs, yy, "5'-..." + seq[:-6], fontsize=6, family="DejaVu Sans Mono", ha="left", va="center")
    xc = xs + (len(seq) - 6 + 6) * CW
    ax.text(xc, yy, seq[-6:], fontsize=6, family="DejaVu Sans Mono", ha="left", va="center", color="#D55E00", fontweight="bold")
    ax.text(xc + 6 * CW + 0.8, yy, "-3'  " + tail, fontsize=6, family="DejaVu Sans Mono", ha="left", va="center", color="#555555")
de = te["element_distal_end"]
yy = by0 + 1.9
ax.text(bx0 + 1.5, yy, "element distal end", fontsize=6, ha="left", va="center")
xs = bx0 + 32.0
ax.text(xs, yy, "5'-..." + de["trna_3prime_20nt"][:-6], fontsize=6, family="DejaVu Sans Mono", ha="left", va="center")
ax.text(xs + (len(de["trna_3prime_20nt"]) - 6 + 6) * CW, yy, de["trna_3prime_20nt"][-6:], fontsize=6, family="DejaVu Sans Mono", ha="left", va="center", color="#D55E00", fontweight="bold")
ax.text(xs + (len(de["trna_3prime_20nt"]) + 6) * CW + 0.8, yy, "-3'  (reverse complement of element bases 1-20: the shared core CCGCCA)", fontsize=6, ha="left", va="center", color="#555555")

# legend (flow layout)
items = [("patch", COL[k], NAME[k]) for k in ("LSR", "R-M", "type IV", "regulator", "other", "hypothetical", "host", "tRNA")]
items2 = [("rib", c, "blastn pieces " + n) for _, c, n in RIBCOL] + [("tick", "black", f"consensus base held by ONE CPR read only, the other covering CPR read differs ({sum(1 for r in ticks if r['read_class'] == 'one_cpr_read')})"),
                                                                  ("tick", "#E69F00", f"reads of one sample hold both states ({sum(1 for r in ticks if r['read_class'] != 'one_cpr_read')}: positions " + ", ".join(r["a2_pos"] for r in ticks if r["read_class"] != "one_cpr_read") + ")")]


def flow(items, y, x=1.5, xmax=W - 1.5, step=3.7):
    for kind, c, txt in items:
        w = 4.2 + tw(txt) + 2.0
        if x + w > xmax:
            x, y = 1.5, y - 3.4
        if kind == "patch":
            ax.add_patch(Rectangle((x, y - 1.1), 3.2, 2.2, fc=c, ec="#222222", lw=0.4))
        elif kind == "rib":
            ax.add_patch(Rectangle((x, y - 1.1), 3.2, 2.2, fc=c, ec=c, lw=0.2))
        else:
            ax.plot([x + 1.6] * 2, [y - 1.3, y + 1.3], color=c, lw=1.0)
        ax.text(x + 4.2, y, txt, fontsize=6, ha="left", va="center")
        x += w
    return y


yl = H - 3.2
ax.text(1.5, yl, "R21093: one 10 kb LSR element (with type I R-M and GmrSD-like genes) at the 3' end of a tRNA-Ser gene in two organisms", fontsize=7, ha="left", va="center", fontweight="bold")
yl = flow(items, yl - 5.0)
yl = flow(items2, yl - 3.6)
fig.savefig(f"{OUT}/R21093_gene_map.pdf")
fig.savefig(f"{OUT}/R21093_gene_map.png", dpi=300)
tot = sum(r["aln_cols"] * r["identity_pct"] for r in ribs if r["pair"] == "partner~cpr_a2")
n = sum(r["aln_cols"] for r in ribs if r["pair"] == "partner~cpr_a2")
print("partner~cpr_a2 ribbons:", sum(1 for r in ribs if r["pair"] == "partner~cpr_a2"), "pieces,", int(n), "aligned columns, mean identity", round(tot / n, 3), "%")
print(f"{OUT}/R21093_gene_map.pdf")
