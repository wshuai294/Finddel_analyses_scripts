"""Finddel workflow schematic (BioRender-like), redrawn 2026-11-04 for main at 45a35eb; panel a redrawn the same day
for the one-genome mapping (dev_noncomp_only: all reads against one genome, no secondary alignments).

Stages: map (one genome), signals, big-events (candidates), extend (iterative extension, one-sided
walks, cross-sample reads), refine (annotates), the junction graph (the only decision), circle test, VCF.

A drawn schematic, not data: the only "source data" is the stage table written beside the figure
(pipeline_stages_source_data.csv), which lists every stage, its command, input, output and the rule drawn.
Usage: python bench/plot_pipeline.py [out_dir]
"""
import csv
import os
import sys

import matplotlib
import numpy as np
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, FancyArrowPatch, Rectangle

OUT = sys.argv[1] if len(sys.argv) > 1 else "/groups/banfield/projects/multienv/findel/bench/figures/pipeline"
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
                     "font.size": 6.5, "pdf.fonttype": 42})

# Okabe-Ito
ORANGE, SKY, GREEN, YELLOW, BLUE, VERM, PURPLE = ("#E69F00", "#56B4E9", "#009E73", "#F0E442",
                                                  "#0072B2", "#D55E00", "#CC79A7")
REF = "#4D5B6A"      # reference contig
READ = "#B9C2CC"     # aligned read body
FAINT = "#E3E7EB"
TXT = "#222222"
PANEL_BG = "#F7F9FB"
PANEL_EDGE = "#C9D3DD"

STAGES = [
    ("a", "Map and filter", "finddel map", "HiFi reads of the whole metagenome + ONE genome (--ref = its contigs)",
     "identity-filtered BAM (>= 0.98), primary and supplementary alignments only (--secondary=no); raw read pool kept",
     "non-competitive single-genome mapping: no relative in --ref competes for the primaries, a secondary inside one "
     "genome is a repeat re-placement and is not recorded (DESIGN: One-genome non-competitive mapping, no secondary "
     "alignments, 2026-11-04)"),
    ("b", "Read signals", "finddel signals", "filtered BAM",
     "signals TSV: CIGAR_DEL / CIGAR_INS / SPLIT_* / CLIP_R / CLIP_L with read identity (analysis cutoff 0.995)",
     "a supplementary with MAPQ < 20 or a block with a second copy defines no junction; the read keeps its clip; "
     "identity excludes the event gap"),
    ("c", "Candidates", "finddel big-events", "signals TSV (with sequences) + reference",
     "candidate rows (DEL, INS, REP, INV, DUP, one-sided clips) + exported sequences",
     "placements merged by aligning junction sequences (edlib >= 0.99); clip tails clustered by sequence into "
     "alleles; an insertion closes when its CLIP_R and CLIP_L tails overlap, else it goes to extension"),
    ("d", "Iterative extension", "finddel extend [--pool-sources]",
     "unclosed insertion sites + one-sided rows + raw read pool (+ other samples' raw reads)",
     "closed insertion alleles, LOWER_BOUND partial walks, one-sided BND tails",
     "pair walks: both walks grow from recruited reads until they meet (overlap), both re-enter, or one read spans; "
     "one-sided walk: one tail, 100 kb budget, walk-off at its own breakpoint = insertion candidate; other samples' "
     "reads extend and close but are never counted in the censuses (strain test >= 50 reads at 0.99)"),
    ("e", "Refine", "finddel refine", "candidate rows + BAM + reference",
     "exact breakpoints, HOMLEN / TSD, repeat / mixed verdict (annotation)",
     "one supporting read per breakpoint re-aligned; refine annotates, the junction graph decides"),
    ("f", "Junction graph", "finddel refine (finddel/graph.py, runs inside refine)", "annotated rows + reads of every window",
     "per-record verdict selected / demoted (BND) / duplicate / unsupported; GRAPH_SUPPORT / REF / OTHER / AF / STATUS",
     "records are walks through a graph, reads are paths; the fewest walks that explain every read, each with >= "
     "min_support exclusive reads fitting it strictly better; compound walks need a read crossing a junction "
     "of every member"),
    ("g", "Circle test", "finddel vcf --reuse-pool (or finddel circle)", "complete records + the sample's read pool",
     "INFO CIRCULAR, CIRC_STATUS, CIRC_READS, CIRC_OTHER (information only)",
     "reads crossing the END-START junction of the element at >= 0.99 with >= 500 bp each side; reads compete "
     "between elements; LOWER_BOUND, BND, INV not tested"),
    ("h", "VCF", "finddel vcf (+ finddel annotate)", "refined rows + graph verdicts + sequences",
     "VCF 4.2 with SUPPORT, AF, SPANNING, ID_MEDIAN / ID_MIN / ID_MAX, baseline identity header, GRAPH_*, CLOSURE, CROSS_SAMPLE, CIRC_*",
     "every record carries the alignment identity of its supporting reads (per read, median, min) against the "
     "sample baseline; only selected and demoted records are printed"),
]


# ---------------------------------------------------------------- primitives
def rbox(ax, x, y, w, h, fc, ec="none", lw=0.6, r=1.2, z=1, alpha=1.0, ls="-"):
    p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw,
                       zorder=z, alpha=alpha, ls=ls)
    ax.add_patch(p)
    return p


def read(ax, x0, x1, y, color=READ, h=1.6, strand=1, z=3, alpha=1.0, head=True):
    """A read as a rounded bar with an arrow tip on its 3' end."""
    hl = min(1.4, abs(x1 - x0) * 0.35) if head else 0
    if strand > 0:
        body = (x0, x1 - hl)
    else:
        body = (x0 + hl, x1)
    rbox(ax, body[0], y - h / 2, max(body[1] - body[0], 0.01), h, color, r=h / 2 * 0.9, z=z, alpha=alpha)
    if head:
        if strand > 0:
            tri = [(x1 - hl - 0.05, y - h / 2), (x1, y), (x1 - hl - 0.05, y + h / 2)]
        else:
            tri = [(x0 + hl + 0.05, y - h / 2), (x0, y), (x0 + hl + 0.05, y + h / 2)]
        ax.add_patch(Polygon(tri, closed=True, fc=color, ec="none", zorder=z, alpha=alpha))


def seg(ax, x0, x1, y, color, h=1.6, z=3, alpha=1.0, r=None):
    rbox(ax, x0, y - h / 2, x1 - x0, h, color, r=(h / 2 * 0.9 if r is None else r), z=z, alpha=alpha)


def contig(ax, x0, x1, y, label=None, h=2.4, color=REF, lab_side="left"):
    rbox(ax, x0, y - h / 2, x1 - x0, h, color, r=h / 2, z=2)
    if label:
        if lab_side == "left":
            ax.text(x0, y - h / 2 - 1.4, label, ha="left", va="top", fontsize=5.8, color=REF)
        else:
            ax.text(x1, y - h / 2 - 1.4, label, ha="right", va="top", fontsize=5.8, color=REF)


def arrow(ax, x0, y0, x1, y1, color=TXT, lw=0.9, style="-|>", ms=6, ls="-", cs="arc3,rad=0", z=4):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style, mutation_scale=ms, color=color,
                                 lw=lw, ls=ls, connectionstyle=cs, zorder=z, shrinkA=0, shrinkB=0))


def ticks(ax, x0, x1, y, n, color=VERM, h=1.6, rng=None):
    import random
    rng = rng or random.Random(7)
    for _ in range(n):
        x = rng.uniform(x0 + 0.5, x1 - 1.5)
        ax.plot([x, x], [y - h / 2, y + h / 2], color=color, lw=0.7, zorder=4)


def panel(fig, rect, letter, title, cmd):
    ax = fig.add_axes(rect)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")
    rbox(ax, 0.3, 0.3, 99.4, 99.4, PANEL_BG, ec=PANEL_EDGE, lw=0.7, r=2.5, z=0)
    ax.text(2.2, 96.2, letter, fontsize=10, fontweight="bold", va="top", ha="left", color=TXT)
    ax.text(7.0, 96.0, title, fontsize=8, fontweight="bold", va="top", ha="left", color=TXT)
    ax.text(97.8, 96.0, cmd, fontsize=6, va="top", ha="right", family="monospace", color=BLUE,
            bbox=dict(boxstyle="round,pad=0.3,rounding_size=0.6", fc="white", ec=PANEL_EDGE, lw=0.5))
    return ax


def note(ax, x, y, s, fs=5.8, ha="left", va="top", color="#444444", **kw):
    ax.text(x, y, s, fontsize=fs, ha=ha, va=va, color=color, linespacing=1.25, **kw)


# ---------------------------------------------------------------- insertion loop (panels c, d)
# Every panel's axes run 0-100 in x and y but are not square in mm, so anything drawn on a circle
# is placed in mm and converted with the axes' own scale.
MM2PT = 72 / 25.4
OPEN_L, OPEN_R = 258.0, -78.0     # where the loop leaves the reference (degrees): left / right walk start


def mm_per_unit(ax):
    bb = ax.get_position()
    return bb.width * W * 25.4 / 100.0, bb.height * H * 25.4 / 100.0


def polar(ax, cx, cy, r, t):
    sx, sy = mm_per_unit(ax)
    t = np.radians(t)
    return cx + r * np.cos(t) / sx, cy + r * np.sin(t) / sy


def arc(ax, cx, cy, r, t0, t1, color, w=1.2, z=3, alpha=1.0, ls="-", lw=None):
    """A band along a circle from angle t0 to t1; r (mm) may be an array over the angles."""
    t = np.linspace(t0, t1, max(16, int(abs(t1 - t0) * 2)))
    r = r(t) if callable(r) else r
    xs, ys = polar(ax, cx, cy, r, t)
    ax.plot(xs, ys, color=color, lw=(w * MM2PT if lw is None else lw), solid_capstyle="round", ls=ls,
            zorder=z, alpha=alpha)


def arc_read(ax, cx, cy, r, t0, t1, color, w=0.9, z=3):
    """A read along a circle, 5' end at angle t0, arrow tip at its 3' end t1."""
    head = np.degrees(1.1 / r) * np.sign(t1 - t0)
    arc(ax, cx, cy, r, t0, t1 - head, color, w=w, z=z)
    tri = [polar(ax, cx, cy, r - w / 2, t1 - head), polar(ax, cx, cy, r, t1),
           polar(ax, cx, cy, r + w / 2, t1 - head)]
    ax.add_patch(Polygon(tri, closed=True, fc=color, ec="none", zorder=z))


def sector(ax, cx, cy, r0, r1, t0, t1, color, z=2):
    t = np.linspace(t0, t1, 80)
    xo, yo = polar(ax, cx, cy, r1, t)
    xi, yi = polar(ax, cx, cy, r0, t[::-1])
    pts = np.c_[np.r_[xo, xi], np.r_[yo, yi]]
    ax.add_patch(Polygon(pts, closed=True, fc=color, ec="none", alpha=0.16, zorder=z))
    ax.add_patch(Polygon(pts, closed=True, fc="none", ec=color, lw=0.7, ls="--", zorder=z + 1.5))


def insertion_loop(ax, bp, y_ref, r, p, lane=1.3, off=0.85, flank=3.0, ref_h=2.0, box=True):
    """An insertion drawn as a loop standing on the reference at its breakpoint bp.

    The left walk (CLIP_R tails, ORANGE) climbs the left side of the loop from the breakpoint, the right
    walk (CLIP_L tails, SKY) the right side; p = degrees each walk has grown (the loop is 336 degrees).
    Where both walks cover the same stretch (p > 168) they split into two tracks, ORANGE outside and SKY
    inside, over a green band: that stretch is the overlap. Returns the loop centre (cx, cy)."""
    sx, sy = mm_per_unit(ax)
    cy = y_ref + ref_h / 2 + (r * np.sin(np.radians(78)) + lane / 2 + 0.1) / sy
    seg(ax, bp - (r + flank) / sx, bp + (r + flank) / sx, y_ref, REF, h=ref_h)
    a, b = OPEN_L - p, OPEN_R + p                  # tips of the left and right walk
    if a > b:                                      # the walks have not met: the insert between is unread
        arc(ax, bp, cy, r, b, a, "#9AA7B4", lw=0.8, ls=(0, (2, 2)), z=2)
        r_left = r_right = r
    else:
        ramp = 16.0

        def r_left(t):
            return r + off * np.clip((b + ramp - t) / ramp, 0, 1)

        def r_right(t):
            return r - off * np.clip((t - (a - ramp)) / ramp, 0, 1)
        if box:                                    # padded by the round caps of the two tips
            cap = np.degrees((lane / 2 + 0.3) / r)
            sector(ax, bp, cy, r - off - lane / 2 - 0.5, r + off + lane / 2 + 0.5, a - cap, b + cap, GREEN)
    arc(ax, bp, cy, r_left, OPEN_L, a, ORANGE, w=lane, z=4)
    arc(ax, bp, cy, r_right, OPEN_R, b, SKY, w=lane, z=4)
    return bp, cy


# ---------------------------------------------------------------- figure
W, H = 183 / 25.4, 277 / 25.4
fig = plt.figure(figsize=(W, H))

# layout (figure fractions)
m = 3 / 277
row_h = [52 / 277, 43 / 277, 66 / 277, 54 / 277, 44 / 277]
gap = 3 / 277
tops = []
y = 1 - m
for h in row_h:
    tops.append(y)
    y -= h + gap


def rect(col0, col1, row):
    x0 = m + col0 * (1 - 2 * m)
    x1 = m + col1 * (1 - 2 * m)
    return [x0, tops[row] - row_h[row], x1 - x0 - (0.006 if col1 < 1 else 0), row_h[row]]


# ================= a. map and filter
ax = panel(fig, rect(0, 0.46, 0), "a", "Map and filter", "finddel map")
# metagenome read cloud
rbox(ax, 4, 30, 30, 52, "white", ec=PANEL_EDGE, lw=0.6, r=3, z=1)
note(ax, 19, 80, "HiFi reads\n(whole metagenome)", ha="center", fs=6, color=TXT)
import random
rng = random.Random(3)
cols = [READ, READ, READ, "#C7B9A6", "#A8A29A", "#9CA3AF", "#B9AE9D"]  # decorative only,
# deliberately avoids SKY/PURPLE/GREEN: those hues carry fixed meanings from panel b onward
# (SKY = right walk / CLIP_L, PURPLE = inverted segment, GREEN = closed/complete allele)
for i in range(9):
    yy = 64 - i * 3.6
    x0 = 6 + rng.uniform(0, 8)
    read(ax, x0, x0 + rng.uniform(10, 17), yy, color=cols[i % len(cols)], h=1.9, alpha=0.75,
         strand=1 if i % 3 else -1)
note(ax, 19, 29.3, "many genomes, strains", ha="center", fs=5.4)
# pool
rbox(ax, 4, 5, 30, 17, "#FFF4DC", ec=ORANGE, lw=0.7, r=2.5, z=1)
note(ax, 19, 19.5, "raw read pool\n(all reads, one\nminimap2 index)", ha="center", fs=5.6, color="#7A5200")
arrow(ax, 19, 25.2, 19, 22.3, color=ORANGE, lw=0.8)
# arrow to contig
arrow(ax, 36, 56, 45, 56, lw=1.0)
note(ax, 40.5, 52.5, "minimap2", ha="center", va="top", fs=5.3)
# contig with reads
contig(ax, 47, 97, 17, "one genome (--ref: its contigs)")
for i, (a0, a1) in enumerate([(48, 64), (53, 72), (60, 80), (66, 86), (72, 94), (50, 70), (78, 96)]):
    read(ax, a0, a1, 24 + (i % 4) * 3.3 + (i // 4) * 1.6, strand=1 if i % 2 else -1)
# relative's reads: faded, many mismatches, crossed
for j, (a0, a1) in enumerate([(55, 75), (70, 90)]):
    yy = 44 + j * 3.3
    read(ax, a0, a1, yy, color="#D6DCE2", strand=1)
    ticks(ax, a0, a1, yy, 8, rng=random.Random(11 + j))
note(ax, 72, 54.8, "relative, identity < 0.98: removed", ha="center", va="bottom", fs=5.4, color=VERM)
rbox(ax, 40, 61, 58, 28, "white", ec=PANEL_EDGE, lw=0.5, r=2, z=1)
note(ax, 69, 85.5, "keep alignments at >= 98% identity", ha="center", fs=5.6, color=TXT, fontweight="bold")
note(ax, 42, 80, "all reads of the metagenome against ONE genome:\n"
     "no relative competes for the primaries\n"
     "(non-competitive single-genome mapping);\n"
     "secondary alignments are not recorded\n"
     "(--secondary=no); primaries + supplementaries",
     ha="left", fs=4.9, color=TXT)

# ================= b. signals
ax = panel(fig, rect(0.46, 1, 0), "b", "Read signals", "finddel signals")
cells = [("CIGAR deletion", "del"), ("CIGAR insertion", "ins"), ("split read (SA)", "split"),
         ("soft clips", "clip")]
cw = 24.0
for k, (name, kind) in enumerate(cells):
    x = 2 + k * cw
    rbox(ax, x + 0.4, 20, cw - 0.8, 66, "white", ec=PANEL_EDGE, lw=0.5, r=2, z=1)
    note(ax, x + cw / 2, 83, name, ha="center", fs=6, color=TXT, fontweight="bold")
    x0, x1 = x + 2.5, x + cw - 2.5
    L = x1 - x0
    ry = 32
    if kind == "del":
        contig(ax, x0, x1, ry)
        d0, d1 = x0 + 0.33 * L, x0 + 0.64 * L
        ax.add_patch(Rectangle((d0, ry - 1.2), d1 - d0, 2.4, fc=VERM, ec="none", zorder=3))
        for i in range(3):
            yy = 44 + i * 6
            seg(ax, x0 + 0.5 + i * 0.6, d0, yy, READ)
            ax.plot([d0, d1], [yy, yy], color=VERM, lw=0.8, zorder=2)
            read(ax, d1, x1 - 0.5 - i * 0.6, yy)
        note(ax, x + cw / 2, 29, "gap in one\nalignment", ha="center", fs=5.2)
    elif kind == "ins":
        contig(ax, x0, x1, ry)
        ip = x0 + 0.47 * L
        for i in range(3):
            yy = 42 + i * 8
            seg(ax, x0 + 0.5 + i * 0.6, ip, yy, READ)
            ax.add_patch(Polygon([(ip, yy), (ip - 1.8, yy + 5), (ip + 1.8, yy + 5)], fc=ORANGE,
                                 ec="none", zorder=4))
            read(ax, ip, x1 - 0.5 - i * 0.6, yy)
        ax.plot([ip, ip], [ry + 1.2, 38], color=ORANGE, lw=0.6, ls=":")
        note(ax, x + cw / 2, 29, "insert inside\nthe read", ha="center", fs=5.2)
    elif kind == "split":
        piece = 0.32 * L
        contig(ax, x0, x0 + piece, ry)
        contig(ax, x1 - piece, x1, ry)
        ax.plot([x0 + piece + 0.8, x1 - piece - 0.8], [ry, ry], color=REF, lw=1.0, ls=(0, (1.5, 1.5)))
        for i in range(2):
            yy = 48 + i * 9
            seg(ax, x0 + 0.3 + i * 0.6, x0 + piece, yy, READ)
            read(ax, x1 - piece, x1 - 0.3 - i * 0.6, yy)
            arrow(ax, x0 + piece, yy, x1 - piece, yy, color=BLUE, lw=0.6, style="-", ls="--",
                  cs="arc3,rad=-0.35")
        note(ax, x + cw / 2, 29, "primary + suppl.\n(MAPQ >= 20, unique)", ha="center", fs=5.0)
    else:
        contig(ax, x0, x1, ry)
        bp = x0 + 0.45 * L
        tl = 0.36 * L
        ax.plot([bp, bp], [ry + 1.2, 78], color=TXT, lw=0.5, ls=":")
        for i in range(2):
            yy = 42 + i * 5
            seg(ax, x0 + 0.3 + i, bp, yy, READ)
            ax.add_patch(Polygon([(bp, yy - 0.8), (bp + tl, yy + 3.4), (bp + tl, yy + 5.0),
                                  (bp, yy + 0.8)], fc=ORANGE, ec="none", zorder=3))
        for i in range(2):
            yy = 58 + i * 5
            ax.add_patch(Polygon([(bp - tl, yy + 3.4), (bp, yy - 0.8), (bp, yy + 0.8),
                                  (bp - tl, yy + 5.0)], fc=SKY, ec="none", zorder=3))
            read(ax, bp, x1 - 0.3 - i, yy)
        note(ax, x + cw / 2, 29, "CLIP_R / CLIP_L:\ntail = unaligned", ha="center", fs=5.0)
note(ax, 50, 16.5, "Per signal: position (1-based), read, MAPQ, clipped sequence,\n"
     "and the read's alignment identity (NM / CIGAR, event gap excluded; carried to the VCF).\n"
     "Analysis identity >= 0.995, events >= 50 bp, clips >= 200 bp.", ha="center", fs=5.0)

# ================= c. candidates (full width, three cells)
ax = panel(fig, rect(0, 1, 1), "c", "Cluster signals into candidate events", "finddel big-events")
CW = 32
for k in range(3):
    rbox(ax, 1.8 + k * (CW + 0.6), 5, CW, 83, "white", ec=PANEL_EDGE, lw=0.5, r=2, z=1)
# cell 1: one deletion, two representations
x = 1.8
note(ax, x + CW / 2, 85, "one deletion, two alignment forms", ha="center", fs=6, color=TXT, fontweight="bold")
contig(ax, x + 2, x + CW - 2, 27)
d0, d1 = x + 11, x + 21
ax.add_patch(Rectangle((d0, 25.8), d1 - d0, 2.4, fc=VERM, ec="none", zorder=3))
for i in range(2):
    yy = 38 + i * 6
    seg(ax, x + 3 + i, d0, yy, READ)
    ax.plot([d0, d1], [yy, yy], color=VERM, lw=0.8)
    read(ax, d1, x + CW - 3 - i, yy)
note(ax, x + CW - 2, 49.5, "CIGAR", ha="right", fs=5.2, va="center")
for i in range(2):
    yy = 58 + i * 7
    seg(ax, x + 3 + i, d0 + 0.6, yy, READ)
    arrow(ax, d0 + 0.6, yy, d1 - 0.6, yy, color=BLUE, lw=0.6, style="-", ls="--", cs="arc3,rad=-0.35")
    read(ax, d1 - 0.6, x + CW - 3 - i, yy)
note(ax, x + CW - 2, 72, "split", ha="right", fs=5.2, va="center")
note(ax, x + CW / 2, 19, "junction sequences aligned read vs read\n(edlib >= 0.99) = one event;\n"
     "merged by sequence, never by distance", ha="center", fs=5.3, color="#00553F")
# cell 2: clip pile, alleles
x = 1.8 + CW + 0.6
note(ax, x + CW / 2, 85, "insertion site: tails form alleles", ha="center", fs=6, color=TXT, fontweight="bold")
contig(ax, x + 2, x + CW - 2, 27)
bp = x + 15
ax.plot([bp, bp], [28.4, 78], color=TXT, lw=0.5, ls=":")
for i, c in enumerate([ORANGE, ORANGE, ORANGE, YELLOW, YELLOW]):
    yy = 35 + i * 4.3
    seg(ax, x + 3 + (i % 3) * 2, bp, yy, READ, h=1.6)
    seg(ax, bp, bp + 7 + (i % 3) * 1.8, yy, c, h=1.6)
for i in range(3):
    yy = 60 + i * 4.3
    seg(ax, bp - 7 - i * 1.5, bp, yy, SKY, h=1.6)
    read(ax, bp, x + CW - 3 - i * 1.5, yy, h=1.6)
note(ax, x + CW - 2, 39.5, "allele 1", ha="right", fs=5.2, color="#9A6A00", va="center")
note(ax, x + CW - 2, 49, "allele 2", ha="right", fs=5.2, color="#7F7600", va="center")
note(ax, x + 2.5, 76, "CLIP_L", ha="left", fs=5.2, color="#1C6E93", va="center")
note(ax, x + 2.5, 31.5, "CLIP_R", ha="left", fs=5.2, color="#9A6A00", va="center")
note(ax, x + CW / 2, 19, "clip tails clustered by sequence (union-\nfind, error budget from read identity);\n"
     "each allele is extended on its own", ha="center", fs=5.3, color="#00553F")
# cell 3: an insertion's two sides, drawn as a loop standing on the reference
x = 1.8 + 2 * (CW + 0.6)
note(ax, x + CW / 2, 85, "close an insertion: do the tails meet?", ha="center", fs=6, color=TXT,
     fontweight="bold")
y_ref = 31
bp_s, bp_l = x + 8.5, x + 23.5
cx, cy = insertion_loop(ax, bp_s, y_ref, 5.2, 220, flank=2.6)
note(ax, bp_s, 75.5, "short insert", ha="center", fs=5.4, color=TXT, fontweight="bold")
note(ax, bp_s, polar(ax, cx, cy, 8.0, 90)[1], "overlap: closed", ha="center", va="bottom", fs=5.3,
     color=GREEN, fontweight="bold")
cx, cy = insertion_loop(ax, bp_l, y_ref, 6.6, 105, flank=2.6)
note(ax, bp_l, 75.5, "long insert", ha="center", fs=5.4, color=TXT, fontweight="bold")
note(ax, bp_l, polar(ax, cx, cy, 7.5, 90)[1], "gap: extension (d)", ha="center", va="bottom", fs=5.3,
     color=TXT)
note(ax, bp_l, cy, "?", ha="center", va="center", fs=8, color="#9AA7B4", fontweight="bold")
note(ax, x + CW / 2, 19, "the insert as a loop: CLIP_R tails climb one side,\nCLIP_L tails the other; "
     "overlapping tails close\nthe site, a gap goes on to extension (d)", ha="center", fs=5.3,
     color="#00553F")

# ================= d. iterative extension (walks left, rules right)
ax = panel(fig, rect(0, 1, 2), "d", "Iterative extension: insertions longer than any read", "finddel extend")
# legend of the loop drawing
LEG_Y = 86.5
lx = 3.0
for kind, label in [("left", "left walk (CLIP_R)"), ("right", "right walk (CLIP_L)"),
                    ("reads", "recruited reads"), ("gap", "unread insert")]:
    if kind == "left":
        seg(ax, lx, lx + 3.2, LEG_Y, ORANGE, h=1.9)
    elif kind == "right":
        seg(ax, lx, lx + 3.2, LEG_Y, SKY, h=1.9)
    elif kind == "reads":
        read(ax, lx, lx + 3.2, LEG_Y + 0.9, color="#F6D38A", h=1.3)
        read(ax, lx, lx + 3.2, LEG_Y - 0.9, color="#B5DDF2", h=1.3, strand=-1)
    else:
        ax.plot([lx, lx + 3.2], [LEG_Y, LEG_Y], color="#9AA7B4", lw=0.8, ls=(0, (2, 2)))
    note(ax, lx + 4.0, LEG_Y, label, va="center", fs=5.3, color=TXT)
    lx += 15.5
# rounds: the loop of panel c, both walks growing round it from the breakpoint
R_LOOP = 7.8
Y_REF = 41
rounds = [("seed: tails (c)", 10.5, 40, None),
          ("round 1", 26.5, 85, [(30, 85), (36, 73)]),
          ("round 2", 42.5, 130, [(65, 130), (77, 118)]),
          ("round k: closed", 58.5, 205, [(118, 205)])]
centres = []
for name, bp, p, reads in rounds:
    cx, cy = insertion_loop(ax, bp, Y_REF, R_LOOP, p, flank=3.2)
    centres.append((cx, cy))
    # recruited reads: the left walk's outside the loop, the right walk's inside; in the closing round
    # they keep clear of the overlap band
    gap = 3.4 if p > 168 else 2.4
    for j, (s0, s1) in enumerate(reads or []):
        arc_read(ax, cx, cy, R_LOOP + gap + j * 1.05, OPEN_L - s0, OPEN_L - s1, "#F6D38A")
        arc_read(ax, cx, cy, R_LOOP - gap - j * 1.05, OPEN_R + s0, OPEN_R + s1, "#B5DDF2")
    col = GREEN if p > 168 else TXT
    note(ax, bp, Y_REF - 3.2, name, ha="center", fs=5.8, color=col, fontweight="bold")
for (c0, y0), (c1, _) in zip(centres, centres[1:]):
    arrow(ax, c0 + 7.0, y0, c1 - 7.0, y0, color="#8896A5", lw=0.8)
cx, cy = centres[-1]
note(ax, cx, polar(ax, cx, cy, R_LOOP + 4.3, 90)[1], "overlap", ha="center", va="bottom", fs=5.6,
     color=GREEN, fontweight="bold")
# result: the closed loop opened at the breakpoint
yy = 17
L0, L1, R0, R1 = 7, 13, 60, 66
seg(ax, L0, L1, yy, REF, h=3.6)
seg(ax, L1, R0, yy, GREEN, h=3.6)
seg(ax, R0, R1, yy, REF, h=3.6)
note(ax, 1.5, yy, "result", ha="left", va="center", fs=5.8, color=TXT, fontweight="bold")
note(ax, (L1 + R0) / 2, yy, "complete allele (ALT), every base from reads", ha="center", va="center",
     fs=5.5, color="white", fontweight="bold")
note(ax, L0, yy - 3.2, "left flank", ha="left", fs=5.3, color=REF)
note(ax, R1, yy - 3.2, "right flank", ha="right", fs=5.3, color=REF)
arrow(ax, cx, Y_REF - 8.2, cx, yy + 2.6, color=GREEN, lw=0.9)
note(ax, cx - 1.2, (Y_REF - 8.2 + yy + 2.6) / 2, "loop opened at the breakpoint", ha="right", va="center",
     fs=5.3, color=GREEN)
# pool icons feeding recruitment
rbox(ax, 68, 80, 31, 11.5, "#FFF4DC", ec=ORANGE, lw=0.7, r=2)
note(ax, 83.5, 90.2, "own raw read pool (panel a)", ha="center", fs=5.5, color="#7A5200", fontweight="bold")
note(ax, 83.5, 86.6, "all reads, also those that never\naligned to the contig", ha="center", fs=5.1, color="#7A5200")
rbox(ax, 68, 65, 31, 13.5, "white", ec=BLUE, lw=0.7, r=2, ls="--")
note(ax, 83.5, 77.2, "other samples' raw reads", ha="center", fs=5.5, color=BLUE, fontweight="bold")
note(ax, 83.5, 73.8, "screened once against the tips; extend\nand close, never in the depth censuses", ha="center",
     fs=4.8, color=BLUE)
# lands on the recruited reads of round k, the round that closes
arrow(ax, 68, 84, *polar(ax, cx, cy, R_LOOP + 4.0, 55), color=ORANGE, lw=0.8, cs="arc3,rad=0.2")
arrow(ax, 68, 71, *polar(ax, cx, cy, R_LOOP + 3.0, 35), color=BLUE, lw=0.7, ls="--", cs="arc3,rad=0.15")
# rules
rbox(ax, 68, 2.5, 31, 60, "white", ec=PANEL_EDGE, lw=0.6, r=2)
blocks = [
    ("Each round", TXT, ["recruit reads at >= 0.99 over the", "overlap that add new sequence;", "extend each walk"]),
    ("Pair walk closes", GREEN, ["overlap: the two walks meet", "reentry_both: each lands at the", "  other breakpoint",
                                 "spanning_read: one read crosses"]),
    ("One-sided walk (BND row, 100 kb)", PURPLE, ["one tail walked; never closes alone;", "walk-off at its own breakpoint",
                                                  "(+-300 bp) = insertion candidate"]),
    ("Stops: LOWER_BOUND (partial)", VERM, ["brake (tip shared with other genomes),", "no growth, walk-off, budget"]),
]
yy = 60.5
for head, col, lines in blocks:
    ax.text(69.2, yy, head, fontsize=5.5, fontweight="bold", color=col, va="top")
    yy -= 3.9
    for ln in lines:
        ax.text(69.6, yy, ln, fontsize=5.0, color=TXT, va="top")
        yy -= 3.3
    yy -= 1.2

# ================= e. refine (annotates)
ax = panel(fig, rect(0, 0.42, 3), "e", "Refine: pin and annotate", "finddel refine")
note(ax, 25, 87, "unique anchor", ha="center", fs=6, color=TXT, fontweight="bold")
contig(ax, 4, 46, 52, "reference")
ax.plot([24, 24], [53.4, 78], color=TXT, lw=0.5, ls=":")
seg(ax, 8, 24, 66, READ)
seg(ax, 24, 36, 66, ORANGE)
ax.add_patch(Rectangle((7.5, 62.5), 17, 7, fc="none", ec=GREEN, lw=0.8, ls="--", zorder=5))
note(ax, 16, 71, "contiguous anchor", ha="center", va="bottom", fs=5.2, color=GREEN)
arrow(ax, 16, 62.2, 16, 54, color=GREEN, lw=0.7)
ax.text(41, 74, "✓", fontsize=13, color=GREEN, ha="center", va="center", fontweight="bold")
note(ax, 25, 40, "exact base, left-aligned,\nHOMLEN / TSD", ha="center", fs=5.4)
note(ax, 75, 87, "anchor in a repeat", ha="center", fs=6, color=TXT, fontweight="bold")
contig(ax, 54, 96, 52, "reference")
for rx in (58, 82):
    ax.add_patch(Rectangle((rx, 50.8), 10, 2.4, fc="white", ec=REF, lw=0.6, hatch="////", zorder=3))
ax.plot([68, 68], [53.4, 78], color=TXT, lw=0.5, ls=":")
seg(ax, 58, 68, 66, READ)
seg(ax, 68, 78, 66, ORANGE)
ax.add_patch(Rectangle((57.5, 62.5), 11, 7, fc="none", ec=VERM, lw=0.8, ls="--", zorder=5))
arrow(ax, 63, 62.2, 63, 54, color=VERM, lw=0.7)
arrow(ax, 66, 62.2, 86, 54, color=VERM, lw=0.7, ls="--", cs="arc3,rad=0.25")
ax.text(91, 74, "?", fontsize=13, color=VERM, ha="center", va="center", fontweight="bold")
note(ax, 75, 40, "fits two copies: verdict\nrepeat / mixed, kept as a note", ha="center", fs=5.4)
rbox(ax, 4, 4, 92, 25, "white", ec=PANEL_EDGE, lw=0.6, r=2)
note(ax, 50, 26.5, "one supporting read per breakpoint re-aligned (up to 3 tried;\n"
     "minimap2 all chains + edlib), same test for every type.\n"
     "Refine annotates; the junction graph (f) decides: a repeat\n"
     "verdict stands unless a chosen walk holds the row", ha="center", fs=5.2)

# ================= f. junction graph
ax = panel(fig, rect(0.42, 1, 3), "f", "Junction graph: the only decision", "finddel/graph.py")
note(ax, 2.5, 87, "walks (nodes) and reads (paths)", ha="left", fs=5.8, color=TXT, fontweight="bold")
JX = (12.5, 26.5)
for jx, jn in zip(JX, ("J1", "J2")):
    ax.plot([jx, jx], [39, 80], color=TXT, lw=0.5, ls=":", zorder=1)
    note(ax, jx, 38.3, jn, ha="center", va="top", fs=5.2)
seg(ax, 2.5, 11.5, 74, REF, h=4.4)
seg(ax, 13.5, 25.5, 74, ORANGE, h=4.4)
seg(ax, 27.5, 36.5, 74, REF, h=4.4)
note(ax, 7, 74, "flank", ha="center", va="center", fs=4.8, color="white")
note(ax, 19.5, 74, "insert", ha="center", va="center", fs=4.8, color="white")
note(ax, 32, 74, "flank", ha="center", va="center", fs=4.8, color="white")
ax.plot([11.5, 13.5], [74, 74], color=REF, lw=0.8)
ax.plot([25.5, 27.5], [74, 74], color=REF, lw=0.8)
ax.plot([7, 7, 32, 32], [71.6, 66, 66, 71.6], color="#9AA7B4", lw=0.8)
note(ax, 19.5, 64.6, "reference walk", ha="center", va="top", fs=4.9, color="#6A7785")
reads = [("fits the INS walk", ORANGE, 2.5, 36.5, 54), ("fits the reference", READ, 2.5, 36.5, 48.5),
         ("crosses J1 only", "#C9B38A", 2.5, 20, 43), ("ignored", "#DDE2E7", 28, 36.5, 38.5)]
for lab, col, x0, x1, yy in reads:
    seg(ax, x0, x1, yy, col, h=2.0)
    note(ax, 38.2, yy, lab, ha="left", va="center", fs=4.9, color=TXT)
note(ax, 2.5, 33, "each record gets one verdict", ha="left", fs=5.6, color=TXT, fontweight="bold")
for k, (lab, col, tc) in enumerate([("selected", GREEN, "white"), ("demoted (BND)", "#8C8C8C", "white"),
                                    ("dropped", VERM, "white")]):
    xx = 2.5 + k * 17.3
    rbox(ax, xx, 17, 16.4, 9, col, r=2, alpha=0.92)
    ax.text(xx + 8.2, 21.5, lab, fontsize=4.7, ha="center", va="center", color=tc, fontweight="bold")
note(ax, 2.5, 14, "demoted: the walk stands at one junction only;\ndropped: duplicate or unsupported, not printed", ha="left",
     fs=4.8, color="#444444")
rbox(ax, 55, 4, 43, 81, "white", ec=PANEL_EDGE, lw=0.6, r=2)
blocks = [
    ("Walks", TXT, ["reference; one walk per row (flank + allele", "+ flank); one-sided forms; compounds",
                    "from reads carrying >= 2 rows"]),
    ("Reads as paths", TXT, ["each read fitted to each walk within its", "own error budget (edlib, minimap2 rescue);",
                             "it decides only where it crosses a", "junction of the walk"]),
    ("Choice", GREEN, ["fewest walks that explain every read;", "each needs >= min_support (2) exclusive",
                       "reads that fit it strictly better; a tie", "counts for neither; a compound needs a",
                       "read crossing a junction of every member"]),
]
yy = 82.0
for head, col, lines in blocks:
    ax.text(56.5, yy, head, fontsize=5.6, fontweight="bold", color=col, va="top")
    yy -= 5.0
    for ln in lines:
        ax.text(57, yy, ln, fontsize=5.0, color=TXT, va="top")
        yy -= 4.3
    yy -= 2.2

# ================= g. circle test
ax = panel(fig, rect(0, 0.46, 4), "g", "Circle test of complete elements", "finddel vcf")
sx, sy = mm_per_unit(ax)
ccx, ccy, rc = 18.0, 45.0, 8.5
arc(ax, ccx, ccy, rc, 0, 360, GREEN, w=1.4, z=3)
jx_, jy_ = polar(ax, ccx, ccy, rc, 90)
ax.plot([jx_, jx_], [jy_ - 7.5, jy_ + 8.5], color=TXT, lw=0.5, ls=":", zorder=5)
note(ax, jx_, jy_ + 9.5, "END | START", ha="center", va="bottom", fs=5.0)
arc_read(ax, ccx, ccy, rc + 2.0, 45, 142, "#F6D38A", w=1.2, z=5)
note(ax, ccx, 17, "a circle read:\nwraps round the junction", ha="center", va="top", fs=5.0, color="#7A5200")
note(ax, ccx, ccy, "element", ha="center", va="center", fs=5.2, color=GREEN, fontweight="bold")
rbox(ax, 36, 4, 62, 82, "white", ec=PANEL_EDGE, lw=0.6, r=2)
yy = 82.5
for t, bold in [("probe", True), ("element written round its END -> START", False), ("junction (or repeated if shorter than a read)", False),
                ("a CIRCLE read", True), (">= 500 bp each side at >= 0.99, aligned end", False), ("to end; reads compete between elements", False),
                ("information only", True), ("INFO CIRCULAR, CIRC_STATUS, CIRC_READS,", False), ("CIRC_OTHER; LOWER_BOUND / BND / INV untested", False)]:
    ax.text(38, yy, t, fontsize=5.4 if bold else 5.0, fontweight="bold" if bold else "normal",
            color=GREEN if bold else TXT, va="top")
    yy -= 5.6 if not bold else 5.4
    if bold:
        pass

# ================= h. VCF
ax = panel(fig, rect(0.46, 1, 4), "h", "Output: VCF 4.2", "finddel vcf")
types = [("DEL", VERM, "white"), ("INS", ORANGE, "white"), ("REP", YELLOW, "#4A4400"),
         ("INV", PURPLE, "white"), ("DUP", BLUE, "white"), ("BND", "#8C8C8C", "white")]
for k, (t, c, tc) in enumerate(types):
    xx = 3 + k * 16
    rbox(ax, xx, 78, 14, 11, c, r=2, alpha=0.9)
    ax.text(xx + 7, 83.5, t, fontsize=6.5, ha="center", va="center", color=tc, fontweight="bold")
rbox(ax, 3, 24, 94, 49, "white", ec=PANEL_EDGE, lw=0.6, r=2)
fields = [("SVTYPE, SVLEN, END", "event and exact size; BND carries no SVLEN / END"),
          ("SUPPORT, SPANNING, AF", "carrier reads, reference reads, allele fraction"),
          ("ID_MEDIAN, ID_MIN, ID_MAX", "identity of supporting reads vs header baseline"),
          ("GRAPH_SUPPORT / REF / AF", "reads choosing the walk / the reference"),
          ("CLOSURE, CROSS_SAMPLE", "overlap / reentry; other samples' reads"),
          ("CIRCULAR, CIRC_*", "circle test"),
          ("FILTER", "PASS, LOWER_BOUND, LOW_IDENTITY, WEAK_CLOSURE ...")]
yy = 70.5
for k, v in fields:
    ax.text(5, yy, k, fontsize=5.0, family="monospace", color=BLUE, va="top")
    ax.text(41, yy, v, fontsize=4.9, color=TXT, va="top")
    yy -= 6.5
rbox(ax, 3, 4, 94, 15, "#EEF7F3", ec=GREEN, lw=0.6, r=2)
note(ax, 50, 16.8, "complete sequences go on to finddel annotate (bakta + geNomad + satellite markers): IS,\nintegrative "
     "element, ICE, phage satellite, prophage, plasmid, defense island", ha="center", fs=5.0, color="#00553F")

# ---------------------------------------------------------------- save
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, f"finddel_pipeline.{ext}"), dpi=300)
with open(os.path.join(OUT, "pipeline_stages_source_data.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["panel", "stage", "command", "input", "output", "rule_drawn"])
    w.writerows(STAGES)
print(os.path.join(OUT, "finddel_pipeline.pdf"))
