#!/usr/bin/env python
"""Fig_omni_supp1 (paper_final_v2, 2026-12-07): the supplementary figure of Fig_omni. 120 mm wide. Size terms after West-Roberts
et al. 2023 (bioRxiv, DOI 10.1101/2023.11.21.568195): a gene longer than 30,000 bp (10,000 aa) is large, a gene of at least
90,000 bp (>= 30,000 aa) is giant. Complete genomes only.

One panel: findel_DEL_13 of susan2_1189_C, a 90,563 bp conjugative element with a large serine recombinase that carries the
whole gene g00738 (9,476 aa, below the size of a large gene); gene map in the style of the other paper figures
(bench/plot_fig5_lsr_host.py, bench/cpr_gene_map_common.py), reference above, the allele without the element below. (The
repeat content of the ten large genes and the paralogue pair were panels of earlier versions: 6165df6, a15dbd6.)

Text inside the panels is labels only (shuai 2026-12-07); every number and explanation is in the legend (CAPTION_supp1.md) and
the README of the figure folder. Palette of bench/plot_fig_omni.py.

Style since 2026-12-09: every text 7 pt Arial (via bench/paper_fonts.py), page re-laid out for it.

Since 2026-12-28 (shuai: "去除scale，避免说deletion，可以说small allele"): the figure does not say which allele is the older one. The lower
track is the "small allele" (was "deletion allele"), the label under the element is "90,563 bp indel" (was "90,563 bp deleted"), and the scale
bar (5,000 aa) is gone: the label gives the element's length, the names give the lengths of the LSR, of dprA and of the cargo gene. The keys of
the source data (del_first_base, del_support, overlaps_deleted, ...) keep their names: they are the fields of the record findel_DEL_13.

Reads ONLY <fig dir>/source_data/ (written by bench/fig_omni_data.py --supp-dir). Coordinates 1-based closed.
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_fig_omni_supp1.py [--fig-dir DIR] [--repo-copy DIR]
       (writes fig_omni_supp1.pdf / .png at 600 dpi; --repo-copy also writes Fig_omni_supp1_conjugative_element.{pdf,png}
       and the folder source_data_supp1 there; not drawn tables not_drawn_*.csv are copied with it)
"""
import argparse
import csv
import os
import shutil
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Polygon, Rectangle  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cpr_gene_map_common as GMC  # noqa: E402
import paper_fonts as PF  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()
ap.add_argument("--fig-dir", default=f"{F}/bench/figures/fig_omni_supp1_2026-12-28_small_allele")
ap.add_argument("--repo-copy", default="")
a = ap.parse_args()
D = a.fig_dir
SD = f"{D}/source_data"
SRC = "fig_omni_supp1_source_data"
REPO_NAME = "Fig_omni_supp1_conjugative_element"


def rows(name):
    with open(f"{SD}/{SRC}_{name}.csv") as f:
        return list(csv.DictReader(f))


def kv(name):
    return {r["key"]: r["value"] for r in rows(name)}


# ---- style and palette of bench/plot_fig_omni.py
PF.use_paper_font()
plt.rcParams.update({"axes.linewidth": 0.4,
                     "xtick.major.width": 0.4, "ytick.major.width": 0.4, "xtick.major.size": 1.8, "ytick.major.size": 1.8, "hatch.linewidth": 0.35})
INK, MUTED, AXIS = "#222222", "#666666", "#8C8C8C"
W = 183.0                                              # 2026-12-09: 7 pt text needs the full width (was 120 mm)
XT, XR = 30.0, W - 4.0                                  # the common left and right edge of every panel (mm); labels left of XT
GH = 1.3                                                # half height of a gene arrow, mm
FS = FSL = FSE = PF.TEXT_PT                            # text sizes: names, small labels, grey second rows
LW = 0.25                                               # outlines
PALE = GMC.OTHER[1]                                     # another tandem array / an annotated gene (#C4DCF0)
CLS_C = {"large serine recombinase (LSR)": GMC.LSR[1], "other recombinase / transposase / IS": GMC.CCOL["other recombinase / transposase / IS"],
         "conjugation": GMC.CCOL["conjugation"], "other annotated": PALE, "unknown": GMC.HYP[1], "flanking gene": GMC.HOST[1]}

# ---- page: panel boxes in mm, y grows downwards
TOP = 1.0
GLAB_C, GAP_C = 14.0, 12.0
H_C = 1.5 + GLAB_C + GAP_C + 9.5
Y_C = TOP
H = Y_C + H_C + 0.5
fig = plt.figure(figsize=(W / 25.4, H / 25.4))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(H, 0)
ax.axis("off")


def left_text(y, line1, line2, italic1=False, italic2=False, x=0.5):
    ax.text(x, y - 1.7, line1, fontsize=FS, ha="left", va="center", color=INK, fontstyle="italic" if italic1 else "normal")
    ax.text(x, y + 1.7, line2, fontsize=FSE, ha="left", va="center", color=MUTED, fontstyle="italic" if italic2 else "normal")


def arrow(x0, x1, y, strand, color, flat=False, gh=GH, z=3):
    """The gene arrow of the paper's gene maps; flat = the gene leaves the window at its head side (no head drawn)."""
    hl = 0 if flat else min(1.1, 0.6 * (x1 - x0))
    pts = ([(x0, y - gh), (x1 - hl, y - gh), (x1, y), (x1 - hl, y + gh), (x0, y + gh)] if strand == "+" else
           [(x1, y - gh), (x0 + hl, y - gh), (x0, y), (x0 + hl, y + gh), (x1, y + gh)])
    p = Polygon(pts, closed=True, fc=color, ec=INK, lw=LW, zorder=z)
    ax.add_patch(p)
    return p, pts


def slanted(x, y, txt, color=INK, x_gene=None):
    """A slanted name over a gene; x_gene = the gene it belongs to when the name was moved aside (a thin leader)."""
    if x_gene is not None and abs(x_gene - x) > 0.3:
        ax.plot([x_gene, x - 0.2], [y - GH - 0.1, y - GH - 0.75], color=MUTED, lw=0.3, zorder=2)
    ax.text(x - 0.4, y - GH - 0.8, txt, rotation=45, rotation_mode="anchor", ha="left", va="bottom", fontsize=FSL, color=color)


def inside_name(x, y, txt):
    ax.text(x, y, txt, fontsize=FSL, ha="center", va="center_baseline", color=INK, zorder=7)


def text_mm(t):
    """Width of a text of the page axes in mm."""
    fig.canvas.draw()
    bb = t.get_window_extent(renderer=fig.canvas.get_renderer())
    return bb.width / fig.dpi * 25.4


def key_box(x, y, name, color, ec=INK, hatch=None, w=3.0):
    """A key entry; returns the x where the next entry may start."""
    ax.add_patch(Rectangle((x, y - 1.1), w, 2.2, fc=color, ec=ec, lw=LW, hatch=hatch))
    t = ax.text(x + w + 1.2, y, name, fontsize=FSL, ha="left", va="center", color=INK)
    return x + w + 1.2 + text_mm(t) + 4.0


# ======================================================================================================== the element (one panel, no letter)
scm = kv("summary")
E0, E1 = int(scm["window_start"]), int(scm["window_end"])
DS, DE = int(scm["del_first_base"]), int(scm["del_last_base"])
DLEN = DE - DS + 1
SC = (XR - XT) / (E1 - E0 + 1)                          # mm per bp
genes_c = rows("genes")


def XE(p):                                              # left edge of base p on the upper track (mm)
    return XT + (p - E0) * SC


def XE_alt(p):                                          # the same on the lower track (the small allele): right of the element everything moves left
    return XE(p if p <= DS else max(DS, p - DLEN))


yu = Y_C + 1.5 + GLAB_C
yl = yu + GAP_C
ax.plot([XE(E0), XE(E1 + 1)], [yu, yu], color=AXIS, lw=0.5, zorder=2)
ax.plot([XE_alt(E0), XE_alt(E1 + 1)], [yl, yl], color=AXIS, lw=0.5, zorder=2)
for r0, r1 in ((E0, DS), (DE + 1, E1 + 1)):             # grey bands = the sequence shared by the two tracks
    ax.add_patch(Polygon([(XE(r0), yu + GH + 0.4), (XE(r1), yu + GH + 0.4), (XE_alt(r1), yl - GH - 0.4), (XE_alt(r0), yl - GH - 0.4)],
                         fc="#4D4D4D", alpha=0.12, ec="none", zorder=1))
left_text(yu, scm["taxon"], "Omnitrophota", italic1=True)
left_text(yl, "small allele", "%s reads, AF %s" % (scm["del_support"], scm["del_af"]))
ax.text(XE(DS) + 13.0, yu + GH + 0.4 + 2.3, "%s bp indel" % f"{DLEN:,}", fontsize=PF.TEXT_PT, fontweight="bold", ha="left", va="center", color=INK, zorder=2)
NAMES = {scm["dprA_n_part"]: "dprA, N part", scm["lsr_gene"]: "LSR (%s aa)" % scm["lsr_aa"], scm["dprA_c_part"]: "dprA, C part"}
lab = []
for g in genes_c:
    s, e = int(g["start"]), int(g["end"])
    flat = (g["strand"] == "+" and e > E1) or (g["strand"] == "-" and s < E0)
    s, e = max(s, E0), min(e, E1)
    arrow(XE(s), XE(e + 1), yu, g["strand"], CLS_C[g["cls"]], flat)
    if g["gid"] == scm["cargo_gene"]:
        inside_name((XE(s) + XE(e + 1)) / 2, yu, "%s (%s aa)" % (g["gid"], f"{int(g['aa']):,}"))
    if g["gid"] in NAMES:
        lab.append(((XE(s) + XE(e + 1)) / 2, g["gid"]))
    if g["overlaps_deleted"] == "0":
        arrow(XE_alt(s), XE_alt(e + 1), yl, g["strand"], CLS_C[g["cls"]], flat)
lab.sort()
for (xg, gid), xl_ in zip(lab, GMC.spread([x for x, _ in lab], 4.4)):
    slanted(xl_, yu, NAMES[gid], x_gene=xg)
# the small allele: dprA is one gene (its N part left of the element, its C part right of it)
seg = [tuple(int(v) for v in p.split("-")) for p in scm["dprA_rebuilt_segments"].split("|")]
assert seg[0][1] == DS - 1 and seg[1][0] == DE + 1, "the two parts of dprA meet at the junction"
xa0, xa1 = XE_alt(seg[0][0]), XE_alt(seg[1][1] + 1)
arrow(xa0, xa1, yl, "+", CLS_C["flanking gene"])
ax.text((xa0 + xa1) / 2, yl + GH + 0.9, "dprA (%s aa)" % scm["dprA_rebuilt_aa"], ha="center", va="top", fontsize=FSL, color=INK)
# key right of the lower track in two rows of three (no scale bar since 2026-12-28)
KEY = (("large serine recombinase (LSR)", "LSR"), ("conjugation", "conjugation"), ("other recombinase / transposase / IS", "transposase / recombinase"),
       ("other annotated", "annotated"), ("unknown", "unknown"), ("flanking gene", "flank"))
KROW = 3.6
for r_ in range(2):
    kx = XE_alt(E1 + 1) + 4.5
    for cls, name in KEY[3 * r_:3 * r_ + 3]:
        kx = key_box(kx, yl + r_ * KROW, name, CLS_C[cls])
    assert kx - 4.0 <= XR, "row %d of the key does not fit" % (r_ + 1)

PF.assert_text_sizes(fig)
fig.savefig(f"{D}/fig_omni_supp1.png", dpi=600)
fig.savefig(f"{D}/fig_omni_supp1.pdf", dpi=600)
print(f"figure: {D}/fig_omni_supp1.pdf, {D}/fig_omni_supp1.png ({W:.0f} x {H:.1f} mm)")
print(f"source data: {SD}/")
print("findel_DEL_13 %s-%s = %s bp, support %s, AF %s, audit %s; %s genes wholly inside (%s conjugation, %s other recombinase / transposase, %s other annotated, %s unknown); LSR %s %s aa; cargo gene %s %s aa; window %s-%s (%.3f mm per kb)" % (
    f"{DS:,}", f"{DE:,}", f"{DLEN:,}", scm["del_support"], scm["del_af"], scm["del_audit"], scm["genes_wholly_inside"], scm["genes_conjugation"],
    scm["genes_other_recombinase_transposase"], scm["genes_other_annotated"], scm["genes_unknown"], scm["lsr_gene"], scm["lsr_aa"], scm["cargo_gene"],
    f"{int(scm['cargo_gene_aa']):,}", f"{E0:,}", f"{E1:,}", 1000 * SC))
if a.repo_copy:
    R = a.repo_copy
    if os.path.isdir(f"{R}/source_data_supp1"):
        shutil.rmtree(f"{R}/source_data_supp1")
    os.makedirs(R, exist_ok=True)
    for ext in ("pdf", "png"):
        shutil.copy(f"{D}/fig_omni_supp1.{ext}", f"{R}/{REPO_NAME}.{ext}")
    shutil.copytree(SD, f"{R}/source_data_supp1")
    print(f"repo copy: {R}/{REPO_NAME}.pdf, {R}/{REPO_NAME}.png, {R}/source_data_supp1/")
