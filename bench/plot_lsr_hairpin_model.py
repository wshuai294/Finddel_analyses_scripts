#!/usr/bin/env python
"""Schematic (no data): the PI's hairpin / relaxase hypothesis for CPR LSR elements.

Panel a (FACT, layout of many LSR elements): the integrated element reads
  host flank - s . U1 . rc(s) | rc(e) . U2 . e - host flank (tRNA on the LSR-unit side),
two units back to back, each bounded by its own inverted repeat pair (arms about 150 bp,
about 100 % identical): a cargo unit (cargo genes, median about 3.5 kb) and an LSR unit
(LSR gene only, about 1.7 kb, next to the tRNA); the two inner copies abut at the
"internal site" (gap 0 bp in 62 of 68 elements). Source:
ladder/reports/lsr_inverted_junction_2026-11-16.md.
The LSR gene and its repeat (FACT, 74 elements with a called LSR-unit repeat; source data of
bench/plot_lsr_arm_vs_lsr.py, arms.csv, and inverted_junction/arch_elements.tsv): the gene reads from
the internal site toward the tRNA end (74 / 74); the OUTER copy of the LSR unit's repeat is the 3' end
of the LSR coding sequence (65 / 74, the whole repeat inside the CDS in 63; in the other 9 the repeat
lies after the stop codon); the INNER copy lies before the start codon (73 / 74, median 116 nt before
it; R21435 overlaps the 5' end by 62 nt). The gene is therefore drawn from just after the inner copy
THROUGH the outer copy, up to the element boundary; in panels c and d it runs along the loop and down
the stem strand of the outer copy.
The part of the gene beyond the element (FACT; ladder/reports/lsr_stop_vs_tRNA_2026-11-19.tsv, aragorn +
tRNAscan-SE on the contexts): the reading frame has no stop codon inside the element in 63 / 74 and
continues past the element end (median 79 nt), antisense to the tRNA (60 / 60 with a tRNA at the boundary);
the stop codon lies inside the tRNA gene in 27 and beyond the tRNA's 5' end in 33 (median 44 nt further).
It is drawn hatched (orange) from the element boundary to the far end of the tRNA: about one tRNA length.
A gene-call fact (pyrodigal, translation table 11); whether the protein uses this tail is not tested.
52 / 74 elements have the whole drawn layout (gene direction, outer copy in the CDS, inner copy outside
it, a called cargo repeat pair, the two inner copies within 6 bp of each other). Colors / conventions follow
bench/plot_lsr_inverted_repeat_examples.py (panel a).
The core (yellow; FACT, checked 2026-11-19 on the 68 elements with two clean repeat pairs):
the outer copy of each repeat starts at the element boundary (offset 0 in 74 / 74 LSR-side and
71 / 71 cargo-side repeats); the element starts with a short core (2-10 bp, mostly 3-7) and the
same core follows directly after its other end, where it is the last bases of the tRNA (the
element end sits at the tRNA 3' end in 71 / 74); each repeat read to its full length includes
the core, so at the internal site the two inner copies share exactly the core and nothing else
(60 / 68). Thick dashed lines = the element boundaries at the RIGHTMOST of the equivalent
placements (shuai 2026-11-19): the core is identical at both ends, so both boundaries can sit
anywhere within one core length; rightmost = the insertion site is after the core, inside the
tRNA, the core copy next to the cargo unit stays with the host flank and the element ends with
the core copy that completes the tRNA. Finddel's VCF reports the leftmost placement (both lines
one core length further left). The exchange point lies somewhere inside the core. The zoom under panel a is the internal site of R20935 (sludge_1_470_C, tRNA-Ala(GGC),
element positions 5,989-6,012, core GTG, CAC at the site).

Panel a also draws the empty site (the genome without the element): one copy of the core, as
the last bases of the tRNA; integration leaves one core copy at each element end (the tRNA
stays whole), so the element carries a copy of the tRNA's last 2-10 bp and no more of it.

Panel b (the excised circle; sequence FACT about a predicted molecule): the circle sequence is the element end joined to
the element start (predicted from the integrated element, not a read-supported assembly; head-to-tail reads exist for
10 of 274 element clusters). In the circle the LSR reading frame continues from e across the core into the cargo-side
outer repeat copy s and stops there (stop codon inside the cargo outer copy in 48 of 56 elements with a called cargo
repeat; excised-form tail median 51.5 nt over the 62 elements with a host tail and a stop found). The peptide R-T-x-F
occurs in the excised-form tail of 38 of 63 elements and in the integrated (host-encoded) tail of 1 of 63. For LSR pairs
of >= 0.7 protein identity the excised-form tails are 0.79 identical (median) versus 0.44 for the integrated tails
(72 pairs); the integrated tails of unrelated LSRs are at the shuffled level (0.29-0.31 vs 0.26). So the
conserved 3' end of the LSR reading frame is whole only in the circle; in the integrated element its last residues
are host-encoded (an inference from sequence). Sequence
comparison only: no protein or expression data. Sources: ladder/reports/lsr_tail_conservation_2026-11-19.md,
bench/lsr_tail_conservation.py and its output directory
/groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16/stop_vs_trna/tail/.

Panel c (GEOMETRY that follows from the sequence): on ONE strand s pairs with rc(s) and
rc(e) with e, so each unit folds into one stem-loop (stem = repeat pair, loop = unit
interior) and the two stems stand side by side, touching at the internal site. In the LSR stem-loop
the strand that returns to the tRNA end (the outer copy) is the 3' end of the LSR gene. The core copy
at the internal site is drawn at the base of the cargo stem (the left-normalised placement);
it could equally pair with the core copy at the tRNA end, but not with both at once.

Panel d (HYPOTHESIS, not shown by data): a relaxase recognises the two adjacent hairpins
and transfers the single strand (no nick site is drawn: none is known); each hairpin might be handled as a unit
(whole element, LSR unit alone, cargo unit alone). Every hypothetical item carries "?".

All geometry is defined here (mm units on a 183 mm wide canvas); there is no input data.

Usage:
  /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_lsr_hairpin_model.py [OUTDIR]
"""
import os
import re
import shutil
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, FancyBboxPatch, FancyArrow

OUT = sys.argv[1] if len(sys.argv) > 1 else \
    "/groups/banfield/projects/multienv/findel/bench/figures/lsr_hairpin_model_2026-11-19"
os.makedirs(OUT, exist_ok=True)

C_CARGO, C_LSRP, C_LSR = "#CC79A7", "#56B4E9", "#D55E00"
C_GENES, C_RELAX = "#DDDDDD", "#009E73"
C_CORE = "#F0E442"
DARK, GREY = "#333333", "#777777"
plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "font.size": 7, "hatch.linewidth": 0.7})
C_EXT = "#B34E00"                       # label colour of the part of the LSR gene outside the element

DH = 68.0                                # height of the panel b band (the old canvas was 174 mm)
W, H = 183.0, 174.0 + DH
fig = plt.figure(figsize=(W / 25.4, H / 25.4))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
pt = lambda mm: mm * 72 / 25.4          # mm -> points


def T(x, y, s, **kw):
    kw.setdefault("fontsize", 7); kw.setdefault("ha", "center"); kw.setdefault("va", "center")
    kw.setdefault("color", "black")
    return ax.text(x, y, s, **kw)


def L(xs, ys, **kw):
    kw.setdefault("color", DARK); kw.setdefault("lw", 1.0)
    kw.setdefault("solid_capstyle", "round"); kw.setdefault("solid_joinstyle", "round")
    return ax.plot(xs, ys, **kw)


def tri(x0, x1, y, h, col, right):
    pts = [(x0, y - h), (x0, y + h), (x1, y)] if right else [(x1, y - h), (x1, y + h), (x0, y)]
    ax.add_patch(Polygon(pts, closed=True, fc=col, ec="none", zorder=3))


def gene_ext(x0, x1, y, hh, lw=0.8, z=6):
    """the part of the LSR gene beyond the element end: hatched, pointed end (3' end) at x1"""
    tip = min(1.4 * hh, 0.5 * (x1 - x0))
    ax.add_patch(Polygon([(x0, y - hh), (x1 - tip, y - hh), (x1, y), (x1 - tip, y + hh), (x0, y + hh)], closed=True,
                         fc="none", ec=C_LSR, lw=lw, hatch="//////", zorder=z))


def label_arrow(xy_from, xy_to, col=GREY):
    ax.annotate("", xy=xy_to, xytext=xy_from,
                arrowprops=dict(arrowstyle="-|>", color=col, lw=0.6, shrinkA=0, shrinkB=0,
                                mutation_scale=6), zorder=4)


# ---------------------------------------------------------------- hairpin geometry
def hairpin(P0, u, n, w, Ls, R):
    """One stem-loop. Strand A starts at P0 and runs up along u, strand C starts at P0 + w n
    and returns; the loop is the long arc of the circle of radius R through both tips."""
    P0, u, n = map(np.asarray, (P0, u, n))
    s = np.sqrt(R * R - w * w / 4)
    c = P0 + (w / 2) * n + (Ls + s) * u
    eps = np.arcsin(w / 2 / R)
    return dict(P0=P0, u=u, n=n, w=w, Ls=Ls, R=R, c=c, t0=-(np.pi - eps), t1=np.pi - eps)


def arc(h, ta, tb, N=80):
    t = np.linspace(ta, tb, N)[:, None]
    return h["c"] + h["R"] * (np.cos(t) * h["u"] + np.sin(t) * h["n"])


def draw_hairpin(h, stemcol, genes=None, gw=2.2, tick_step=1.7, lw_stem=1.5, lw_loop=1.0, ext=0.0):
    P0, u, n, w, Ls = h["P0"], h["u"], h["n"], h["w"], h["Ls"]
    # base-pair ticks
    k = 1.2
    while k < Ls - 0.9:
        a = P0 + k * u
        L([a[0], a[0] + w * n[0]], [a[1], a[1] + w * n[1]], color=stemcol, lw=0.6, zorder=2)
        k += tick_step
    # loop outline (dark), then stem strands (colored)
    q = arc(h, h["t0"], h["t1"])
    L(q[:, 0], q[:, 1], color=DARK, lw=lw_loop, zorder=2)
    for P in (P0, P0 + w * n):
        a, b = P, P + Ls * u
        L([a[0], b[0]], [a[1], b[1]], color=stemcol, lw=lw_stem, zorder=3)
    # genes drawn as thick arcs on the loop
    if genes:
        m = 0.62
        ta, tb = h["t0"] + m, h["t1"] - m
        if genes == "lsr":
            # the gene starts after the inner copy (stem strand A), runs along the loop and DOWN the stem strand of
            # the outer copy (strand C): the outer copy of the repeat is the 3' end of the LSR gene
            hl = 1.5 * gw                                           # arrow head length along the strand
            C0 = P0 + w * n
            q = np.vstack([arc(h, ta, h["t1"]), C0 + (0.0 if ext else hl) * u])
            L(q[:, 0], q[:, 1], color="black", lw=pt(gw) + 0.8, solid_capstyle="butt", zorder=4)
            L(q[:, 0], q[:, 1], color=C_LSR, lw=pt(gw), solid_capstyle="butt", zorder=5)
            if ext:                                                 # the gene continues past the element end (host flank)
                gene_ext(C0[0], C0[0] + ext, C0[1], 0.7 * gw, lw=0.7)
            else:
                base = C0 + hl * u
                pts = [base + n * gw * 0.8, base - n * gw * 0.8, C0]
                ax.add_patch(Polygon(pts, closed=True, fc=C_LSR, ec="black", lw=0.4, zorder=5))
            # the repeat (stem strand and base-pair ticks) stays visible on top of the gene
            L([C0[0], C0[0] + Ls * u[0]], [C0[1], C0[1] + Ls * u[1]], color=stemcol, lw=lw_stem, zorder=6)
            k = 1.2
            while k < Ls - 0.9:
                a = P0 + k * u
                L([a[0] + 0.5 * w * n[0], a[0] + w * n[0]], [a[1] + 0.5 * w * n[1], a[1] + w * n[1]],
                  color=stemcol, lw=0.6, zorder=6)
                k += tick_step
        else:
            q = arc(h, ta, tb)
            L(q[:, 0], q[:, 1], color="black", lw=pt(gw) + 0.8, solid_capstyle="butt", zorder=4)
            L(q[:, 0], q[:, 1], color=C_GENES, lw=pt(gw), solid_capstyle="butt", zorder=5)


THETA = np.deg2rad(35)


def double(B, sc, flank_l, flank_r, genes=True, gw=2.2, tick_step=1.7, lw_stem=1.5, lw_loop=1.0, ext=0.0):
    """Two adjacent stem-loops sharing the base point B (= internal site)."""
    B = np.asarray(B, float)
    w, Ls = 4.4 * sc, 15.0 * sc
    R1, R2 = 12.0 * sc, 8.0 * sc
    th = THETA
    u1 = np.array([-np.sin(th), np.cos(th)]); nL = np.array([-np.cos(th), -np.sin(th)])
    u2 = np.array([np.sin(th), np.cos(th)]); nR = np.array([np.cos(th), -np.sin(th)])
    P1 = B + w * nL
    P2 = B + w * nR
    h1 = hairpin(P1, u1, -nL, w, Ls, R1)
    h2 = hairpin(B, u2, nR, w, Ls, R2)
    draw_hairpin(h1, C_CARGO, "cargo" if genes else None, gw, tick_step, lw_stem, lw_loop)
    draw_hairpin(h2, C_LSRP, "lsr" if genes else None, gw, tick_step, lw_stem, lw_loop, ext)
    L([P1[0] - flank_l, P1[0]], [P1[1], P1[1]], color=DARK, lw=lw_loop, zorder=2)
    L([P2[0], P2[0] + flank_r], [P2[1], P2[1]], color=DARK, lw=lw_loop, zorder=2)
    return dict(B=B, P1=P1, P2=P2, h1=h1, h2=h2)


def single(Pb, sc, stemcol, genes, fl=3.0, gw=1.2, tick_step=1.2):
    w, Ls, R = 4.4 * sc, 15.0 * sc, (12.0 if genes == "cargo" else 8.0) * sc
    h = hairpin(Pb, (0, 1), (1, 0), w, Ls, R)
    draw_hairpin(h, stemcol, genes, gw, tick_step, 1.2, 0.9)
    L([Pb[0] - fl, Pb[0]], [Pb[1], Pb[1]], color=DARK, lw=0.9)
    L([Pb[0] + w, Pb[0] + w + fl], [Pb[1], Pb[1]], color=DARK, lw=0.9)
    return h


# ================================================================ panel a
T(2, H - 2.5, "a", fontsize=10, fontweight="bold", ha="left")
T(8, H - 2.5, "The genome without and with the element (double-stranded)", ha="left", fontsize=7.5)
ya = H - 40
x0, xe = 5, 178
# the empty site: host flank - core (= last bases of the tRNA) - rest of the tRNA - host flank
y0, xj = ya + 24, 73.0
for dy in (-0.6, 0.6):
    L([x0, xe], [y0 + dy, y0 + dy], color=GREY, lw=0.7, zorder=1)
ax.add_patch(Rectangle((xj, y0 - 1.7), 11, 3.4, fc="black", ec="none", zorder=3))
ax.add_patch(Rectangle((xj, y0 - 1.7), 1.5, 3.4, fc=C_CORE, ec="black", lw=0.3, zorder=5))
T(xj + 3.0, y0 + 4.6, "tRNA; its last bases = the core (one copy), where the exchange happens", ha="left", fontsize=6.5)
T(xj - 0.5, y0 + 4.6, "insertion site", ha="right", fontsize=6.5)
BND = dict(color="black", lw=1.2, ls=(0, (3.5, 2)), solid_capstyle="butt", dash_capstyle="butt", zorder=8)
CW = 1.5                                                     # core mark width; boundaries = the rightmost placement


def boundary(x, ylo, yhi, ybox, hbox):
    """thick dashed boundary; white under it where it crosses the black tRNA box"""
    L([x, x], [ybox - hbox, ybox + hbox], color="white", lw=1.2, solid_capstyle="butt", zorder=7)
    L([x, x], [ylo, yhi], **BND)


boundary(xj + CW, y0 - 3.6, y0 + 6.4, y0, 1.7)               # the insertion site in the empty site: after the core
T(x0, y0 + 4.4, "without the element (empty site)", ha="left", fontsize=7)
T(x0, ya + 17.2, "with the element", ha="left", fontsize=7)
for xb in (17 + CW, 129 + CW):                               # element boundaries, the rightmost of the equivalent placements
    L([xj + CW, xb], [y0 - 3.6, ya + 12.3], color=GREY, lw=0.4, ls=(0, (3, 2)))
    boundary(xb, ya - 9.2, ya + 12.3, ya, 1.7 if xb > 100 else 0)
    T(xb, ya - 11.0, "element boundary", fontsize=6.5)
T(150, ya - 16.8, "boundaries drawn at the\nrightmost of the equivalent\nplacements", ha="left", fontsize=6, color=GREY,
  linespacing=1.15)
T(112, ya + 19.3, "after integration: one core copy at each end", ha="left", fontsize=6.5, color=GREY)
for dy in (-0.6, 0.6):
    L([x0, xe], [ya + dy, ya + dy], color=GREY, lw=0.7, zorder=1)
hh = 3.3
tri(17, 26, ya, hh, C_CARGO, True)
ax.add_patch(Rectangle((28, ya - 2.3), 38, 4.6, fc=C_GENES, ec="black", lw=0.4, zorder=3))
T(47, ya, "cargo genes", fontsize=6.5, zorder=6)
tri(68, 77, ya, hh, C_CARGO, False)
tri(77, 86, ya, hh, C_LSRP, True)
# the LSR gene: starts after the inner copy, its 3' end runs through the outer copy of the repeat (the gene outline is
# repeated on top of the repeat so that the overlap is visible) and continues past the element boundary, antisense to
# the tRNA (hatched: the part outside the element, drawn to the far end of the tRNA)
GENE = [(90, ya - 2.3), (129 + CW, ya - 2.3), (129 + CW, ya + 2.3), (90, ya + 2.3)]
ax.add_patch(Polygon(GENE, closed=True, fc=C_LSR, ec="black", lw=0.4, zorder=3))
T(105, ya, "LSR", fontsize=6.5, color="white", fontweight="bold", zorder=6)
ax.add_patch(Polygon([(129, ya - hh), (129, ya + hh), (120, ya)], closed=True, fc=C_LSRP, ec="none", alpha=0.72, zorder=4))
ax.add_patch(Polygon(GENE, closed=True, fc="none", ec="black", lw=0.4, zorder=5))
T(129, ya + 5.3, "outer repeat copy = 3' end of the LSR gene", ha="right", fontsize=6, color="#2A86B8")
gene_ext(129 + CW, 140, ya, 2.3)
T(141.5, ya - 4.3, "LSR gene continues past the\nelement end (antisense to the tRNA)", ha="left", fontsize=6, color=C_EXT,
  linespacing=1.15)
ax.add_patch(Rectangle((129, ya - 1.7), 11, 3.4, fc="black", ec="none", zorder=3))
T(134.5, ya + 5.2, "tRNA")
cwa = 1.5                                                    # core mark width (mm)
for xc0, hc in ((17, hh), (77 - cwa / 2, hh), (129, 1.7)):   # element start, internal site, after the element end (in the tRNA)
    ax.add_patch(Rectangle((xc0, ya - hc), cwa, 2 * hc, fc=C_CORE, ec="black", lw=0.3, zorder=5))
ax.add_patch(Rectangle((150, ya - 11.0), cwa, 3.0, fc=C_CORE, ec="black", lw=0.3, zorder=5))
T(153, ya - 9.5, "core (2-10 bp) =\nlast bases of the tRNA", ha="left", fontsize=6.5, linespacing=1.15)
T(10, ya + 5.2, "host flank", color=GREY, fontsize=6.5)
T(162, ya + 5.2, "host flank", color=GREY, fontsize=6.5)
for xs, xt, name in ((17 + 1.5, 77, "cargo unit"), (77, 129 + 1.5 + 0.5, "LSR unit")):
    yb = ya + 8.5
    L([xs, xs, xt - 0.5, xt - 0.5], [yb - 1.5, yb, yb, yb - 1.5], lw=0.7)
    T((xs + xt) / 2, yb + 2.4, name)
L([77, 77], [ya - 5.5, ya + 8], lw=0.7, ls=(0, (2, 1.6)), zorder=6)
T(77, ya - 8.6, "internal site", fontsize=6.5)
T(16.4, ya - 6.8, "s", style="italic", fontsize=7)
T(128.0, ya - 6.8, "e", style="italic", fontsize=7)

# zoom: the internal site at base level (R20935, sludge_1_470_C, element positions 5,989-6,012)
SEQ_L, SEQ_R, NCORE = "ATAAACAGGCAC", "CCAACCCCGACC", 3
cw, yz = 2.0, ya - 22.0
zl, zr = 77 - (len(SEQ_L) + 0.8) * cw, 77 + (len(SEQ_R) + 0.8) * cw
for xa, xb in ((77, zl), (77, zr)):
    L([xa, xb], [ya - 10.6, yz + 7.6], color=GREY, lw=0.4)
ax.add_patch(Rectangle((77 - NCORE * cw, yz - 1.8), NCORE * cw, 3.6, fc=C_CORE, ec="black", lw=0.3, zorder=2))
for i, ch in enumerate(SEQ_L + SEQ_R):
    T(77 + (i - len(SEQ_L) + 0.5) * cw, yz - 0.1, ch, fontsize=7, family="DejaVu Sans Mono", zorder=4)
for x in (zl + 0.2, zr - 0.2):
    T(x, yz, "...", fontsize=7, color=GREY)
ax.add_patch(Rectangle((zl, yz + 2.7), 77 - zl, 1.3, fc=C_CARGO, ec="none", zorder=3))
T(zl, yz + 5.6, "cargo repeat, inner copy", ha="left", fontsize=6.5, color="#A8527F")
ax.add_patch(Rectangle((77 - NCORE * cw, yz - 4.0), zr - (77 - NCORE * cw), 1.3, fc=C_LSRP, ec="none", zorder=3))
T(zr, yz - 5.9, "LSR repeat, inner copy", ha="right", fontsize=6.5, color="#2A86B8")
T(77 - NCORE * cw - 1.0, yz - 3.4, "core: in both repeats", ha="right", fontsize=6.5)
T(zr + 2.5, yz, "example: sludge_1_470_C,\ntRNA-Ala", ha="left", fontsize=6, color=GREY, linespacing=1.15)

# ================================================================ panel b (the excised circle)
# C-terminal peptides encoded after the junction in the excised circle; source:
# /groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16/stop_vs_trna/tail/per_element.tsv
# (column excised_tail_peptide; records R00044, R01501, R00701, R20935, R26225; made by bench/lsr_tail_conservation.py)
PEPTIDES = [("Doudnabacteria", "tRNA-Leu", "WCSILELVRTHFAACGGEEIPPRKFGKAAEPHR"),
            ("Minisyncoccia", "tRNA-Arg", "SILNFARTHFERN"),
            ("Patescibacteriia", "tRNA-Pro", "QLLNEARTFFERKTLE"),
            ("Microgenomatia", "tRNA-Ala", "VPVYNLARTYFTTNF"),
            ("Saccharimonadia", "tRNA-Ser", "CAFEKIRTDFAQNL")]
C_MOTIF = "#5A2400"
T0 = 103.0 + DH
T(2, T0 - 3.5, "b", fontsize=10, fontweight="bold", ha="left")
T(8, T0 - 3.5, "The excised circle (element ends joined at the core): the LSR gene ends in the other element end",
  ha="left", fontsize=7.5)

# --- left: the ring, clockwise from 12 o'clock (phi in degrees)
cx, cy, RR = 31.0, T0 - 33.0, 15.0


def pol(r, phi):
    p = np.deg2rad(phi)
    return (cx + r * np.sin(p), cy + r * np.cos(p))


def band(r0, r1, pa, pb, **kw):
    ph = np.linspace(pa, pb, max(3, int(abs(pb - pa) / 1.5) + 2))
    pts = [pol(r1, p) for p in ph] + [pol(r0, p) for p in ph[::-1]]
    ax.add_patch(Polygon(pts, closed=True, **kw))


th = np.linspace(0, 360, 361)
L([pol(RR, p)[0] for p in th], [pol(RR, p)[1] for p in th], color=DARK, lw=1.0, zorder=1)
HB, HG = 2.0, 1.4                                           # half thickness of repeat bands / of genes (mm)
band(RR - HB, RR + HB, 0, 30, fc=C_CARGO, ec="none", zorder=3)                 # s
band(RR - HG, RR + HG, 35, 186, fc=C_GENES, ec="black", lw=0.4, zorder=3)      # cargo genes
band(RR - HB, RR + HB, 192, 222, fc=C_CARGO, ec="none", zorder=3)              # rc(s)
band(RR - HB, RR + HB, 223, 253, fc=C_LSRP, ec="none", zorder=3)               # rc(e)
# the LSR gene: after rc(e), clockwise through e, across the junction, ends one third into s (10 of 30 degrees)
g0, g1, tipd = 258.0, 372.0, 5.0
ph = np.linspace(g0, g1 - tipd, 90)
gpts = [pol(RR + HG, p) for p in ph] + [pol(RR, g1)] + [pol(RR - HG, p) for p in ph[::-1]]
ax.add_patch(Polygon(gpts, closed=True, fc=C_LSR, ec="black", lw=0.4, zorder=4))
band(RR - HG, RR + HG, 363.2, 365.8, fc=C_MOTIF, ec="none", zorder=5)          # conserved motif (solid tail)
band(RR - HB, RR + HB, 330, 360, fc=C_LSRP, ec="none", alpha=0.72, zorder=5)   # e, on top of the gene
# junction = core
q = [pol(RR - 2.7, 0), pol(RR + 2.7, 0)]
L([q[0][0], q[1][0]], [q[0][1], q[1][1]], color="black", lw=3.4, solid_capstyle="butt", zorder=7)
L([q[0][0], q[1][0]], [q[0][1], q[1][1]], color=C_CORE, lw=2.6, solid_capstyle="butt", zorder=8)
# internal site
q = [pol(RR - 5.5, 222.5), pol(RR + 4.5, 222.5)]
L([q[0][0], q[1][0]], [q[0][1], q[1][1]], color=DARK, lw=0.7, ls=(0, (2, 1.6)), zorder=6)
T(cx - 14.5, cy - 15.6, "internal site", ha="right", fontsize=6.5)
T(cx + 13.0, cy + 21.0, "s", style="italic", fontsize=7)
T(cx - 13.0, cy + 21.0, "e", style="italic", fontsize=7)
T(cx, cy + 21.0, "junction = core", fontsize=6.5)
T(cx + RR + 4.2, cy + 3, "cargo\ngenes", ha="left", fontsize=6.5, linespacing=1.15)
T(cx - RR - 4.0, cy + 6, "LSR", ha="right", fontsize=6.5, color=C_LSR, fontweight="bold")
T(cx, T0 - 59.0, "circle sequence = the two element ends joined\n(predicted from the integrated element)",
  fontsize=6, color=GREY, linespacing=1.15)

# --- right: zoom on the 3' end of the LSR gene, two tracks aligned at the junction
xc, y1, y2, CWb = 118.0, T0 - 16.0, T0 - 31.0, 1.5
xl = 82.0
EW = 18.0                                                    # drawn length of a repeat copy (about 150 bp) in the zoom
for y in (y1, y2):
    for dy in (-0.6, 0.6):
        L([xl - 1.5, 178], [y + dy, y + dy], color=GREY, lw=0.7, zorder=1)
L([xc, xc], [y2 - 5.0, y1 + 5.0], color="black", lw=0.6, ls=(0, (2.5, 2)), zorder=9)
T(62, y1, "integrated", ha="left", fontsize=7)
T(62, y2, "excised circle", ha="left", fontsize=7)
for y in (y1, y2):
    ax.add_patch(Polygon([(xc - 0.75 - EW, y - hh), (xc - 0.75 - EW, y + hh), (xc - 0.75, y)], closed=True, fc=C_LSRP, ec="none", alpha=0.72, zorder=5))
    T(xc - 9.0, y - 5.4, "e", style="italic", fontsize=7)
# upper: gene through e, core, hatched tail over the tRNA, host flank
ax.add_patch(Polygon([(xl, y1 - 2.3), (xc + 0.75, y1 - 2.3), (xc + 0.75, y1 + 2.3), (xl, y1 + 2.3)], closed=True, fc=C_LSR,
                     ec="black", lw=0.4, zorder=3))
T(xl + 12, y1, "LSR", fontsize=6.5, color="white", fontweight="bold", zorder=6)
ax.add_patch(Rectangle((xc - 0.75, y1 - 1.7), 11, 3.4, fc="black", ec="none", zorder=3))
ax.add_patch(Rectangle((xc - 0.75, y1 - 1.7), CWb, 3.4, fc=C_CORE, ec="black", lw=0.3, zorder=7))
gene_ext(xc + 0.75, xc + 10.25, y1, 2.3)
T(xc + 6.0, y1 + 5.2, "tRNA", fontsize=6.5)
T(xc + 13.5, y1 + 5.2, "host-encoded tail (median 79 nt):\nnot conserved", ha="left", fontsize=6, color=C_EXT, linespacing=1.15)
# lower: gene through e and the core, solid tail pointing into s
ax.add_patch(Polygon([(xc - 0.75, y2 - hh), (xc - 0.75, y2 + hh), (xc - 0.75 + EW, y2)], closed=True, fc=C_CARGO, ec="none", zorder=3))
tipx = xc - 0.75 + EW / 3                                    # one third of s (about 50 of 150 nt)
ax.add_patch(Polygon([(xl, y2 - 2.3), (tipx - 1.6, y2 - 2.3), (tipx, y2), (tipx - 1.6, y2 + 2.3), (xl, y2 + 2.3)], closed=True,
                     fc=C_LSR, ec="black", lw=0.4, zorder=4))
T(xl + 12, y2, "LSR", fontsize=6.5, color="white", fontweight="bold", zorder=6)
ax.add_patch(Rectangle((xc + 1.9, y2 - 2.3), 1.45, 4.6, fc=C_MOTIF, ec="none", zorder=5))
ax.add_patch(Rectangle((xc - 0.75, y2 - hh), CWb, 2 * hh, fc=C_CORE, ec="black", lw=0.3, zorder=7))
ax.add_patch(Rectangle((xc + 20.0, y2 - 2.3), 174 - xc - 20.0, 4.6, fc=C_GENES, ec="black", lw=0.4, zorder=3))
T(xc + 20.0 + (174 - xc - 20.0) / 2, y2, "cargo genes", fontsize=6.5, zorder=6)
T(xc + 11.0, y2 - 5.4, "s", style="italic", fontsize=7)
T(xc + 2.5, y2 + 7.5, "element-encoded tail (about 50 nt,\nstop codon inside s): conserved", ha="left",
  fontsize=6, color=C_MOTIF, linespacing=1.15)

# --- peptide alignment
cwp, xa, yh = 1.55, 100.0, T0 - 42.0
T(64, yh, "C-terminus encoded after the junction (excised circle), five classes, five tRNAs", ha="left", fontsize=6.5)
rows = []
for cls, trna, pep in PEPTIDES:
    m = re.search(r"RT.F", pep)
    rows.append((cls, trna, pep, m.start()))
PRE = max(r[3] for r in rows)
ytop, step = yh - 4.0, 2.9
ax.add_patch(Rectangle((xa + PRE * cwp, ytop - (len(rows) - 0.5) * step), 4 * cwp, len(rows) * step, fc="#E3E3E3", ec="none",
                       zorder=1))
for i, (cls, trna, pep, m0) in enumerate(rows):
    y = ytop - i * step
    T(64, y, cls + ", " + trna, ha="left", fontsize=6, color=GREY)
    shown, more = (pep[:24], True) if len(pep) > 24 else (pep, False)
    for j, ch in enumerate(shown):
        col = PRE - m0 + j
        inm = m0 <= j < m0 + 4
        T(xa + (col + 0.5) * cwp, y - 0.1, ch, fontsize=6.5, family="DejaVu Sans Mono", fontweight="bold" if inm else "normal", zorder=3)
    col = PRE - m0 + len(shown)
    T(xa + (col + 0.5) * cwp, y - (0.1 if more else 0.75), "..." if more else "*", fontsize=6.5, family="DejaVu Sans Mono",
      ha="left" if more else "center", zorder=3)
ye = ytop - len(rows) * step - 1.9
T(64, ye, "R-T-x-F in 38 of 63 elements (5 CPR classes, 18 tRNAs);\nin the host-encoded tail of the integrated form: 1 of 63",
  ha="left", fontsize=6.5, linespacing=1.2)
T(149, ytop - 2 * step, "sequence comparison only;\nno protein or expression data", ha="left", fontsize=6, style="italic",
  color=GREY, linespacing=1.15)

# ================================================================ panel c
yb_title = 100.5
T(2, yb_title, "c", fontsize=10, fontweight="bold", ha="left")
T(8, yb_title, "Single strand of the integrated element: each repeat pair folds into a stem-loop", ha="left", fontsize=7.5)

Bb = (88.0, 62.0)
sc_b = 0.95
d = double(Bb, sc_b, 46, 40, gw=2.3, ext=0.8 + 10)            # the gene continues to the far end of the tRNA box
h1, h2 = d["h1"], d["h2"]
P1, P2, B = d["P1"], d["P2"], np.asarray(Bb)
# tRNA on the right flank
xt0, ht = P2[0] + 0.8, 1.15           # the box starts just clear of the stem strand that ends at P2
ax.add_patch(Rectangle((xt0, P2[1] - ht), 10, 2 * ht, fc="black", ec="none", zorder=4))
T(xt0 + 6.0, P2[1] - 4.6, "tRNA")
T(xt0 + 11.5, P2[1] + 3.3, "LSR gene continues past\nthe element end", ha="left", fontsize=6, color=C_EXT, linespacing=1.15)
# the three core copies: element start (base of s), internal site (end of rc(s)), after the element end (in the tRNA)
cl = 2.2
for Pc in (P1, B):
    q = np.array([Pc, Pc + cl * h1["u"]])
    L(q[:, 0], q[:, 1], color="black", lw=3.4, solid_capstyle="butt", zorder=6)
    L(q[:, 0], q[:, 1], color=C_CORE, lw=2.6, solid_capstyle="butt", zorder=7)
ax.add_patch(Rectangle((xt0, P2[1] - ht), 1.5, 2 * ht, fc=C_CORE, ec="black", lw=0.3, zorder=7))
T(P2[0] + 33, P2[1] - 4.6, "host flank", color=GREY, fontsize=6.5)
T(P1[0] - 33, P1[1] - 4.6, "host flank", color=GREY, fontsize=6.5)
T(P1[0], P1[1] - 3.0, "s", style="italic", fontsize=7)
T(P2[0] - 1.6, P2[1] - 3.0, "e", style="italic", fontsize=7)
# loop labels (inside)
T(h1["c"][0], h1["c"][1] - 0.5, "loop =\ncargo unit", fontsize=6.5, linespacing=1.15)
T(h2["c"][0], h2["c"][1] - 0.5, "loop =\nLSR unit", fontsize=6.5, linespacing=1.15)
T(h2["c"][0] + 4, h2["c"][1] + h2["R"] + 3.2, "LSR gene", fontsize=6.5, color=C_LSR)
# stem labels
m1 = h1["P0"] + 0.5 * h1["Ls"] * h1["u"]
m2 = h2["P0"] + 0.5 * h2["Ls"] * h2["u"] + h2["w"] * h2["n"]
T(48, Bb[1] + 12, "stem = inverted\nrepeat pair\n(about 150 bp)", color="#A8527F", fontsize=6.5, linespacing=1.15)
label_arrow((58, Bb[1] + 7.5), (m1[0] - 1.0, m1[1] + 0.2), "#A8527F")
T(129, Bb[1] + 14.5, "stem = inverted\nrepeat pair\n(about 150 bp);\nthis strand = 3' end\nof the LSR gene", color="#2A86B8",
  fontsize=6.5, linespacing=1.15)
label_arrow((118, Bb[1] + 7.5), (m2[0] + 1.6, m2[1] + 0.2), "#2A86B8")
# internal site
T(Bb[0], Bb[1] - 12.5, "internal site: the two stems abut (no spacer)\nand share the core (yellow)", fontsize=6.5, linespacing=1.15)
label_arrow((Bb[0], Bb[1] - 8.4), (Bb[0], Bb[1] - 0.9), "black")

# ================================================================ panel d
yc = 41.0
T(2, yc, "d", fontsize=10, fontweight="bold", ha="left")
T(8, yc, "Hypothesis: a relaxase recognises the paired hairpins and starts transfer",
  ha="left", fontsize=7.5)
Bc = (48.0, 17.0)
dc = double(Bc, 0.62, 20, 20, genes=True, gw=1.4, tick_step=1.3, lw_stem=1.3, lw_loop=0.9, ext=7.0)
bx, by = Bc[0], Bc[1] - 5.5                                 # just under the flank line: the gene's host part stays visible
ax.add_patch(FancyBboxPatch((bx - 9, by - 2.8), 18, 5.6, boxstyle="round,pad=0,rounding_size=2.6",
                            fc=C_RELAX, ec="none", alpha=0.92, zorder=6))
T(bx, by, "relaxase ?", color="white", fontsize=6.5, fontweight="bold", zorder=7)
# transfer arrow
ya_c = Bc[1] + 12
ax.add_patch(FancyArrow(80, ya_c, 32, 0, width=3.6, head_width=8, head_length=6,
                        length_includes_head=True, fc="#C9C9C9", ec="none", zorder=2))
T(96, ya_c + 7.2, "transfer of the single strand ?", fontsize=6.5)
# outcomes
T(120, yc - 4.0, "possible outcomes ?", ha="left", fontsize=6.5, color=GREY)
yy = 17.0
for xc, lab, kind in ((128, "whole\nelement ?", "both"), (149, "LSR unit\nalone ?", "lsr"),
                      (169, "cargo unit\nalone ?", "cargo")):
    if kind == "both":
        double((xc, yy), 0.30, 4, 4, genes=True, gw=0.9, tick_step=1.0, lw_stem=1.0, lw_loop=0.7)
    elif kind == "lsr":
        single((xc - 1.2, yy), 0.42, C_LSRP, "lsr", fl=5, gw=1.0, tick_step=1.0)
    else:
        single((xc - 1.2, yy), 0.42, C_CARGO, "cargo", fl=5, gw=1.0, tick_step=1.0)
    T(xc, 9.0, lab, fontsize=6.5, linespacing=1.15)
T(W - 2, 1.6, "model, not shown by data", ha="right", fontsize=6.5, style="italic", color=GREY)

COPY = "/home/shuaiw/Finddel/bench/figures/lsr_hairpin_model"      # the repo copy (PDF, PNG)
os.makedirs(COPY, exist_ok=True)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, "lsr_hairpin_model." + ext), dpi=300)
    shutil.copy(os.path.join(OUT, "lsr_hairpin_model." + ext), os.path.join(COPY, "lsr_hairpin_model." + ext))
print("wrote", OUT, "and", COPY)
