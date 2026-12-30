"""Figure 1 of the paper: the method in five schematic panels and the isolate-pair benchmark in two.

a  reads at breakpoints cut the contig into segments          (worked locus of plot_graph_method.py)
b  a long insertion no read spans: seed and extend            (finddel/extend.py, schematic)
c  the junction graph                                         (nodes = segments, edges = reads)
d  candidate walks                                            (the variant type is read off the walk)
e  exact selection of the walks (branch and bound)            (traced by the rules of finddel.graph.select)
f  recall of insertions by insertion length                   (isolate pairs, depth 30, allele fraction >= 0.1)
g  recall of insertions by allele fraction                    (isolate pairs, depth 30, allele fraction >= 0.1)

Text style since 2026-12-09: every text 7 pt Arial (bench/paper_fonts.py), panel letters 9 pt bold; the layout is unchanged
(183 x 94 mm); plot() asserts the sizes before saving.
The figure carries labels only; every explanation is in the legend (README.md of the output folder).
Benchmark input: events.tsv of bench/summarize_pairs.py (one row per truth event x case x caller).

Layouts (--layout): full (default, a-g in one 183 x 94 mm figure), method (a-e only at their positions in the full figure, Fig1_method.*, no
benchmark data read), benchmark (the two recall panels alone, 89 x 52 mm, Fig_isolate_pair_recall.*). --reads-per-breakpoint N draws N
reads for the clipped, vermilion and green signals of panel a; --tool-name labels the tool's own curve.
--mapping-panel (method layout) makes the one-genome mapping of all reads panel a; the five method panels follow as
b-f, three per row (mapping, breakpoints, seed and extend / junction graph, walks, selection).
--pileup draws the breakpoints panel as a pileup: clipped reads on both sides of the insertion, both junctions of the
inversion (reads over S5), grey reference-allele reads through every breakpoint.

Usage (env sv_bench):
  python bench/plot_fig1.py --eval /groups/banfield/projects/multienv/findel/sim/iso_pair_v1/cases_M195_2cccb49/eval_clean \
      --out-dir bench/figures/paper_final/fig1_method_benchmark
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_graph_method import CHOSEN, EDGES, FINDDEL, MU_EPS_FIG, NODES, OKABE, OPS, READ_PATHS, WALKS, _subpath  # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import normalize_frame

import paper_fonts  # noqa: E402
MM = 1 / 25.4
FIG_W, FIG_H = 183.0, 94.0                       # mm; the schematic panels are drawn in mm on one full-figure axes
INK, MUTED, GRID = "#222222", "#666666", "#DDDDDD"          # the text / axis colours of Figure 2
BLUE, ORANGE, GREEN, VERM, PURPLE = FINDDEL, OKABE["orange"], OKABE["green"], OKABE["verm"], OKABE["purple"]
NEUTRAL = ("#EDEDED", "#8C8C8C")                 # (fill, outline) of a segment: a tint and its hue
SEG = {"S1": NEUTRAL, "S3": NEUTRAL, "S5": NEUTRAL, "S2": ("#D6E9F6", BLUE), "S4": ("#D2EEE4", GREEN),
       "N": ("#FBE8C2", ORANGE)}
# callers of panels f / g (events.tsv arm, label, colour, marker, line style); one hue per tool, the two Sniffles2
# modes share theirs; none of the hues is a segment colour of the schematic except Finddel's own blue
CALLERS = [("Finddel_anyfilter", "Finddel", BLUE, "o", "-"), ("sniffles2", "Sniffles2", PURPLE, "s", "-"),
           ("sniffles2_besteffort", "Sniffles2 mosaic", PURPLE, "s", (0, (2.5, 1.5))),
           ("cuteSV", "cuteSV", "#8C8C8C", "D", "-"), ("SVIM", "SVIM", "#333333", "^", "-")]
SIZE_BINS = [("0.5-2kb", "0.5\u20132"), ("2-10kb", "2\u201310"), ("10-50kb", "10\u201350"), (">=50kb", "\u2265 50")]


# ------------------------------------------------------------------------------------------------ benchmark data
def benchmark(eval_dir: str, depth: float, af_min_size: int, min_af: float, sv_type: str = "INS"):
    """Recall of the core insertions (sv_type="DEL": deletions) (TP / core events x cases) by size bin and by allele fraction, per caller."""
    import pandas as pd
    e = normalize_frame(pd.read_csv(os.path.join(eval_dir, "events.tsv"), sep="\t"))
    e = e[e.core & e.type.eq(sv_type) & e.depth.eq(depth) & e.bg.eq(0) & (e.a >= min_af - 1e-9)].copy()
    e["tp"] = e.status.eq("TP")
    n_pairs = e.case.str.split("/").str[0].nunique()

    def table(d, key):
        t = d.groupby(["arm", key]).agg(n=("tp", "size"), TP=("tp", "sum"), events=("event_id", "nunique"),
                                        cases=("case", "nunique")).reset_index()
        t["recall"] = (t.TP / t.n).round(4)
        return t

    by_size = table(e, "size_bin")
    by_af = table(e[e["size"] >= af_min_size], "a")
    return by_size, by_af, n_pairs, e.event_id.nunique()


# ------------------------------------------------------------------------------------------------ selection tree
def trace_tree():
    """The branch and bound on the worked locus, by the rules of graph.select: candidates in order, include first,
    bound = walks so far + mu x reads no available candidate explains. Returns (events, order, incumbent cost)."""
    mu = 1 / 2 + MU_EPS_FIG
    paths = {lab: p for lab, p, _ in WALKS}
    order = ["W1", "W2", "W3", "W4"]             # W5 has no read of its own and leaves before the search
    total = sum(n for _, n in READ_PATHS)

    def score(S):
        S = ["W0"] + S
        unexpl, excl = 0, {w: 0 for w in S}
        for rp, n in READ_PATHS:
            fits = [w for w in S if _subpath(rp, paths[w])]
            if not fits:
                unexpl += n
            elif len(fits) == 1:
                excl[fits[0]] += n
        cost = sum(1 + 0.001 * OPS[w] for w in S if w != "W0") + mu * unexpl
        return cost, all(excl[w] >= 2 for w in S if w != "W0")

    def explained(S):
        return sum(n for rp, n in READ_PATHS if any(_subpath(rp, paths[w]) for w in S))

    inc, inc_cost = [], score([])[0]
    while True:                                  # greedy start = the incumbent
        best = None
        for w in order:
            if w not in inc:
                c, ok = score(inc + [w])
                if ok and c < inc_cost - 1e-9 and (best is None or c < best[0]):
                    best = (c, w)
        if best is None:
            break
        inc, inc_cost = inc + [best[1]], best[0]
    events = []                                  # (decisions, kind, bound or cost)

    def dfs(k, S, bits):
        bound = len(S) + mu * (total - explained(["W0"] + S + order[k:]))
        if bound >= inc_cost - 1e-9:
            events.append((bits, "optimum" if k == len(order) and set(S) == set(inc) else "cut", bound))
            return
        if k == len(order):
            events.append((bits, "optimum" if set(S) == set(inc) else "leaf", score(S)[0]))
            return
        events.append((bits, "node", bound))
        dfs(k + 1, S + [order[k]], bits + "1")
        dfs(k + 1, S, bits + "0")
    dfs(0, [], "")
    return events, order, inc_cost


# ---------------------------------------------------------------------------------------------------------- plot
def draw_benchmark(fig, head, by_size, by_af, g_xscale, tool_name, fig_w, fig_h, rect_f, rect_g, letters, legend_xy,
                   xlabel="insertion length (kb)", legend=True):
    """The two recall panels: rect_* = (x, y, w, h) in mm of the axes, letters = ((x, y, letter), (x, y, letter)),
    legend_xy = (x, y) mm of the bottom centre of the caller legend. Returns the (f, g) axes."""
    axf = fig.add_axes([rect_f[0] / fig_w, rect_f[1] / fig_h, rect_f[2] / fig_w, rect_f[3] / fig_h])
    axg = fig.add_axes([rect_g[0] / fig_w, rect_g[1] / fig_h, rect_g[2] / fig_w, rect_g[3] / fig_h])
    for x, y, letter in letters:
        head(x, y, letter)
    afs = sorted(by_af.a.unique())
    gpos = list(range(len(afs))) if g_xscale == "even" else afs      # even = the tested fractions at equal steps, as f
    for arm, label, col, mk, ls in CALLERS:
        main, open_ = arm.startswith("Finddel"), arm == "sniffles2_besteffort"
        style = dict(color=col, marker=mk, ls=ls, lw=1.6 if main else 1.0, ms=4.2 if main else 3.4,
                     mfc="white" if open_ else col, mec=col if open_ else "white", mew=0.7 if open_ else 0.5,
                     label=tool_name if main else label, zorder=4 if main else 3, clip_on=False, solid_capstyle="round")
        s_ = by_size[by_size.arm == arm].set_index("size_bin").recall
        axf.plot(range(len(SIZE_BINS)), [s_[b] for b, _ in SIZE_BINS], **style)
        t_ = by_af[by_af.arm == arm].set_index("a").recall
        axg.plot(gpos, [t_[a] for a in afs], **style)
    axf.set_xticks(range(len(SIZE_BINS))); axf.set_xticklabels([lab for _, lab in SIZE_BINS])
    axf.set_xlim(-0.25, len(SIZE_BINS) - 0.75); axf.set_xlabel(xlabel)
    axf.set_ylabel("recall")
    if g_xscale == "log":
        axg.set_xscale("log"); axg.set_xlim(afs[0] * 0.88, afs[-1] * 1.13)
    else:
        pad = 0.25 * (gpos[-1] - gpos[0]) / (len(gpos) - 1)
        axg.set_xlim(gpos[0] - pad, gpos[-1] + pad)
    axg.set_xticks(gpos); axg.set_xticklabels([f"{a:g}" for a in afs]); axg.minorticks_off()
    axg.set_xlabel("allele fraction")
    for a_ in (axf, axg):
        a_.set_ylim(0, 1); a_.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
        a_.tick_params(axis="both", pad=1.8)
        a_.grid(axis="y", lw=0.4, color=GRID); a_.set_axisbelow(True)
    axf.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"]); axg.set_yticklabels([])
    if legend:
        hs, ls_ = axf.get_legend_handles_labels()
        order_ = [0, 3, 1, 4, 2]                     # column-wise fill -> row 1: tool, Sniffles2, Sniffles2 mosaic
        fig.legend([hs[i] for i in order_], [ls_[i] for i in order_], loc="lower center", ncol=3, frameon=False,
                   bbox_to_anchor=(legend_xy[0] / fig_w, legend_xy[1] / fig_h), handlelength=2.3,
                   columnspacing=1.2, handletextpad=0.5, labelspacing=0.35, borderaxespad=0)
    return axf, axg, afs


def plot(eval_dir: str, out_dir: str, depth: float, af_min_size: int, min_af: float, g_xscale: str = "even",
         layout: str = "full", reads_per_bp: int = 1, tool_name: str = "Finddel", mapping_panel: bool = False,
         pileup: bool = False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.patheffects as pe
    from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle
    import paper_fonts as PF
    PF.use_paper_font()
    T = PF.TEXT_PT
    plt.rcParams.update({"axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                         "xtick.major.size": 2.2, "ytick.major.size": 2.2, "hatch.linewidth": 0.5,
                         "axes.spines.top": False, "axes.spines.right": False, "text.color": INK,
                         "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK})
    src = os.path.join(out_dir, "source_data")
    os.makedirs(src, exist_ok=True)
    FIG_W_, FIG_H_ = (89.0, 52.0) if layout == "benchmark" else (FIG_W, FIG_H)
    fig = plt.figure(figsize=(FIG_W_ * MM, FIG_H_ * MM))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, FIG_W_); ax.set_ylim(0, FIG_H_); ax.axis("off")   # 1 unit = 1 mm

    def head(x, y, letter, title=""):
        ax.text(x, y, letter, fontsize=PF.LETTER_PT, fontweight="bold", va="top", ha="left")
        if title:
            ax.text(x + 4.2, y - 0.25, title, fontsize=T, va="top", ha="left")

    def read(x0, x1, y, c=INK, lw=1.5, **kw):
        ax.plot([x0, x1], [y, y], color=c, lw=lw, solid_capstyle="butt", **kw)

    def chip(x, y, w, h, name, fs=7.0, dim=False, zorder=3):
        """A segment: rounded, tinted, outlined in its hue; a trailing '-' = read on the minus strand (hatched)."""
        seg, minus = name.rstrip("-"), name.endswith("-")
        fill, edge = SEG[seg]
        a = 0.4 if dim else 1.0
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.7", fc=fill, ec=edge, lw=0.6,
                                    hatch="/////" if minus else None, alpha=a, zorder=zorder))
        ax.text(x + w / 2, y + h / 2 - 0.05, seg, ha="center", va="center", fontsize=fs, alpha=0.55 if dim else 1.0,
                zorder=zorder + 1, path_effects=[pe.withStroke(linewidth=1.6, foreground=fill)] if minus else None)

    def arrow(p0, p1, c, lw=0.9, rad=0.0, scale=5.5, **kw):
        ax.add_patch(FancyArrowPatch(p0, p1, connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>,head_length=0.55,head_width=0.26",
                                     mutation_scale=scale, lw=lw, color=c, shrinkA=0, shrinkB=0, capstyle="butt",
                                     joinstyle="miter", zorder=2, **kw))

    def breakpoint(x, y0, y1, label):
        ax.plot([x, x], [y0, y1], color=MUTED, lw=0.5, ls=(0, (2.5, 2)), zorder=1)
        ax.text(x, y1 + 0.7, label, ha="center", va="bottom", fontsize=T, color=MUTED)

    R1, R2 = 54.0, 2.5                           # bottom of the two rows of panels
    T1, T2 = FIG_H - 1.0, 49.0                   # top of their headers
    if layout == "benchmark":
        by_size, by_af, n_pairs, n_events = benchmark(eval_dir, depth, af_min_size, min_af)
        by_size.to_csv(os.path.join(src, "recall_by_insertion_length.csv"), index=False)
        by_af.to_csv(os.path.join(src, "recall_by_allele_fraction.csv"), index=False)
        fx, gx, pw, ph, py0 = 12.0, 54.0, 32.0, 24.0, 10.5
        draw_benchmark(fig, head, by_size, by_af, g_xscale, tool_name, FIG_W_, FIG_H_, (fx, py0, pw, ph),
                       (gx, py0, pw, ph), ((1.0, py0 + ph + 4.2, "a"), (gx - 10.0, py0 + ph + 4.2, "b")),
                       ((fx + gx + pw) / 2, py0 + ph + 5.0))
        PF.assert_text_sizes(fig)
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(out_dir, f"Fig_isolate_pair_recall.{ext}"), dpi=400)
        print("figure:", os.path.join(out_dir, "Fig_isolate_pair_recall.pdf"))
        _print_benchmark(by_size, by_af, n_pairs, n_events, depth, tool_name)
        return
    method_only = layout == "method"
    # row 2 geometry is the same in every layout (shuai 2026-12-03: "layout不要变"): the method layout leaves the place
    # of f / g empty, d and e stay where they are in the full figure
    cw, pitch_d = 5.3, 6.7
    ox_e, col_dx = 58.0, 9.6
    # panel slots: (ox, bottom of the row, top of the header, letter). With --mapping-panel (method layout) the
    # one-genome mapping is panel a and the five method panels follow as b-f, three per row (shuai 2026-12-03)
    map_first = mapping_panel and method_only
    if map_first:
        SL = {"map": (2.0, R1, T1, "a"), "bp": (62.0, R1, T1, "b"), "seed": (123.5, R1, T1, "c"),
              "graph": (2.0, R2, T2, "d"), "walks": (63.0, R2, T2, "e"), "sel": (124.0, R2, T2, "f")}
    else:
        SL = {"bp": (2.0, R1, T1, "a"), "seed": (63.0, R1, T1, "b"), "graph": (123.5, R1, T1, "c"),
              "walks": (2.0, R2, T2, "d"), "sel": (ox_e, R2, T2, "e")}
    yn_off = 17.0 if map_first else 12.6        # the graph's reference row above the bottom of its row of panels

    # ---- breakpoints and segments
    ox, oy, top, let = SL["bp"]
    head(ox - 1.0, top, let, "Breakpoints")
    seg_w, x0 = 10.6, ox + 1.0
    u = lambda v: x0 + v * (5 * seg_w) / 100.0   # noqa: E731  locus coordinate (0-100) -> mm
    for k_, b in enumerate((20, 40, 60, 80)):
        breakpoint(u(b), oy + 0.2, oy + 30.2, f"b{k_ + 1}")
    if pileup:
        # the reads as a pileup, several per row (shuai 2026-12-03): the insertion at b1 has clipped reads from BOTH sides,
        # the inversion of S4 has the reads of BOTH its junctions (b3 and b4, the second pair continues in S5), and
        # grey reads of the reference allele run through every breakpoint. Two reads per signal share its breakpoint.
        GREY, DOT = "#B5B5B5", (0, (1, 0.8))
        rows = [oy + 27.4 - (27.4 - 7.7) / 7 * r for r in range(8)]
        for r_, (a_, e_, a2, e2) in enumerate([(4, 27, 66, 93), (9, 24, 70, 97)]):
            read(u(a_), u(20), rows[r_]); read(u(20), u(e_), rows[r_], c=ORANGE, ls=DOT)            # right-clipped at b1
            read(u(a2), u(80), rows[r_], c=VERM); read(u(80), u(e2), rows[r_])                      # out of S4's start into S5
        for r_, (a_, e_, a2, e2) in enumerate([(13, 34, 48, 72), (16, 30, 52, 69)], start=2):
            read(u(a_), u(20), rows[r_], c=ORANGE, ls=DOT); read(u(20), u(e_), rows[r_])            # left-clipped at b1
            read(u(a2), u(60), rows[r_]); read(u(60), u(e2), rows[r_], c=VERM)                      # S3 into S4's end
        read(u(12), u(20), rows[4]); read(u(40), u(52), rows[4]); read(u(20), u(40), rows[4], c=INK, lw=0.4)   # split
        read(u(9), u(20), rows[5]); read(u(40), u(47), rows[5]); read(u(20), u(40), rows[5], c=INK, lw=0.4, ls=(0, (2, 2)))  # gap
        for r_, (a_, e_) in enumerate([(62, 86), (66, 83)], start=4):
            read(u(a_), u(80), rows[r_]); read(u(80), u(e_), rows[r_], c=GREEN)                     # split back into S4
        for r_, spans in enumerate([[(27, 56), (70, 95)], [(6, 33), (45, 73), (77, 99)]], start=6):
            for a_, e_ in spans:
                read(u(a_), u(e_), rows[r_], c=GREY)                                                # reference allele
    else:
        # reads per breakpoint: each of the clipped / vermilion / green signals is drawn n_rp times with the same breakpoint
        # and different outer ends; the two deletion reads and the grey read stay one each
        n_rp = max(1, reads_per_bp)
        n_rows = 3 + 3 * n_rp
        pitch_a = 3.5 if n_rp == 1 else (27.4 - 7.7) / (n_rows - 1)   # 3.5 mm (original) or fit above the segment chips
        rows = [oy + 27.4 - pitch_a * r for r in range(n_rows)]
        shifts = [(0, 0), (4, -3), (-3, 2), (6, -5)][:n_rp]           # (outer start, outer tail end) offsets in locus units
        r_ = 0
        for ds, de in shifts:                                                                           # clipped, novel tail
            read(u(5 + ds), u(20), rows[r_]); read(u(20), u(27 + de), rows[r_], c=ORANGE, ls=(0, (1, 0.8))); r_ += 1
        read(u(12), u(20), rows[r_]); read(u(40), u(52), rows[r_]); read(u(20), u(40), rows[r_], c=INK, lw=0.4); r_ += 1   # split
        read(u(9), u(20), rows[r_]); read(u(40), u(47), rows[r_]); read(u(20), u(40), rows[r_], c=INK, lw=0.4, ls=(0, (2, 2))); r_ += 1  # gap
        for ds, de in shifts:                                                                           # split, minus strand
            read(u(48 + ds), u(60), rows[r_]); read(u(60), u(72 + de), rows[r_], c=VERM); r_ += 1
        for ds, de in shifts:                                                                           # split back into S4
            read(u(62 + ds), u(80), rows[r_]); read(u(80), u(86 + de), rows[r_], c=GREEN); r_ += 1
        read(u(27), u(56), rows[r_], c="#B5B5B5")                                                       # runs through b2
    for k_ in range(5):
        chip(u(20 * k_) + 0.3, oy + 1.2, seg_w - 0.6, 5.0, f"S{k_ + 1}", fs=T)

    # ---- seed and extend (same row as the breakpoints panel: it starts at that panel's top read row)
    ox, oy, top, let = SL["seed"]
    head(ox - 1.0, top, let, "Seed and extend")
    xl, xr, w_s = ox + 1.0, ox + 54.0, 7.4                   # S1 | N | S2 with the insertion opened up
    jl, jr = xl + w_s + 0.25, xr - w_s - 0.25
    for x in (jl, jr):
        breakpoint(x, oy + 0.2, oy + 30.2, "b1")
    y_seed, y_1, y_2 = rows[0], rows[0] - 3.5, rows[0] - 7.0
    read(xl + 1.0, jl, y_seed); read(jl, jl + 10.0, y_seed, c=ORANGE)                 # seeds: the longest clipped tails
    read(jr, xr - 1.0, y_seed); read(jr - 10.0, jr, y_seed, c=ORANGE)
    steps = [(jl + 6.0, jl + 18.5, y_1), (jl + 14.5, jl + 27.5, y_2), (jr - 18.0, jr - 6.0, y_1)]   # recruited reads
    for a_, b_, y in steps:
        read(a_, b_, y, c=ORANGE)
    for a_, b_, ya, yb in [(jl + 6.0, jl + 10.0, y_seed, y_1), (jl + 14.5, jl + 18.5, y_1, y_2),
                           (jr - 18.0, jl + 27.5, y_1, y_2), (jr - 10.0, jr - 6.0, y_seed, y_1)]:   # overlaps
        ax.add_patch(Rectangle((a_, yb), b_ - a_, ya - yb, fc=SEG["N"][0], ec="none", zorder=1))
    ax.text(jl + 5.0, y_seed + 0.9, "seed", ha="center", va="bottom", fontsize=T, color=MUTED)
    ax.text(jr - 5.0, y_seed + 0.9, "seed", ha="center", va="bottom", fontsize=T, color=MUTED)
    arrow((jl + 11.0, y_seed), (jl + 13.6, y_seed), ORANGE, lw=0.6, scale=4.5)        # direction of the two walks
    arrow((jr - 11.0, y_seed), (jr - 13.6, y_seed), ORANGE, lw=0.6, scale=4.5)
    xm = (jl + jr) / 2
    ax.text(xm, y_2 - 1.6, "recruited reads", ha="center", va="top", fontsize=T, color=MUTED)
    arrow((xm, y_2 - 5.2), (xm, oy + 7.2), INK, lw=0.6, scale=5)
    chip(xl, oy + 1.2, w_s, 5.0, "S1", fs=T); chip(jl + 0.25, oy + 1.2, jr - jl - 0.5, 5.0, "N", fs=T)
    chip(xr - w_s, oy + 1.2, w_s, 5.0, "S2", fs=T)

    # ---- the junction graph
    ox, oy, top, let = SL["graph"]
    head(ox - 1.0, top, let, "Junction graph")
    nw, nh, yn = 8.6, 5.2, oy + yn_off
    X = {f"S{k_ + 1}": ox + 4.8 + 12.0 * k_ for k_ in range(5)}
    Y = {n: yn for n in X}
    X["N"], Y["N"] = (X["S1"] + X["S2"]) / 2, yn + 11.4
    lw = lambda n: 0.4 + 0.2 * n                 # noqa: E731  edge width = reads
    for a_, b_, n, kind in EDGES:
        if kind == "reference":                  # a butt line and a filled head, so the width stays the reads'
            tip, hl, hh = X[b_] - nw / 2 - 0.15, 1.5, lw(n) * 0.353 / 2 + 0.5
            ax.plot([X[a_] + nw / 2 + 0.15, tip - hl + 0.1], [yn, yn], color="#4D4D4D", lw=lw(n), solid_capstyle="butt")
            ax.add_patch(Polygon([(tip, yn), (tip - hl, yn + hh), (tip - hl, yn - hh)], closed=True, fc="#4D4D4D", ec="none"))
            ax.text((X[a_] + X[b_]) / 2, yn + 1.7, str(n), ha="center", va="bottom", fontsize=T, color=MUTED)
    cnt = dict(fontsize=T, ha="center", va="center")
    arrow((X["S1"] + 2.0, yn - nh / 2 - 0.2), (X["S3"] - 2.0, yn - nh / 2 - 0.2), BLUE, lw=lw(5), rad=0.42)   # S1 -> S3
    ax.text((X["S1"] + X["S3"]) / 2, yn - nh / 2 - 6.7, "5", color=BLUE, **cnt)
    arrow((X["S1"] + 1.2, yn + nh / 2 + 0.2), (X["N"] - 1.6, Y["N"] - nh / 2 - 0.2), ORANGE, lw=lw(4))        # through N
    arrow((X["N"] + 1.6, Y["N"] - nh / 2 - 0.2), (X["S2"] - 1.2, yn + nh / 2 + 0.2), ORANGE, lw=lw(4))
    ax.text(X["S1"] + 0.6, yn + 6.2, "4", color=ORANGE, **cnt); ax.text(X["S2"] - 0.6, yn + 6.2, "4", color=ORANGE, **cnt)
    arrow((X["S3"] + 2.0, yn - nh / 2 - 0.2), (X["S4"] + 2.6, yn - nh / 2 - 0.2), VERM, lw=lw(3), rad=0.5)     # into S4's end
    arrow((X["S4"] - 2.6, yn - nh / 2 - 0.2), (X["S5"] - 2.0, yn - nh / 2 - 0.2), VERM, lw=lw(3), rad=0.5)     # out of its start
    ax.text(X["S3"] + 5.2, yn - nh / 2 - 4.6, "3", color=VERM, **cnt); ax.text(X["S5"] - 5.2, yn - nh / 2 - 4.6, "3", color=VERM, **cnt)
    arrow((X["S4"] + 2.2, yn + nh / 2 + 0.2), (X["S4"] - 2.2, yn + nh / 2 + 0.2), GREEN, lw=lw(2), rad=1.5)    # S4's end -> its start
    ax.text(X["S4"], yn + nh / 2 + 4.6, "2", color=GREEN, **cnt)
    for n in X:
        chip(X[n] - nw / 2, Y[n] - nh / 2, nw, nh, n, fs=T)

    # ---- walks
    ox, oy, top, let = SL["walks"]
    head(ox - 1.0, top, let, "Walks")
    ch, gap, pitch = 4.0, 0.55, pitch_d
    for r, (lab, path, t) in enumerate(WALKS):
        y = oy + 35.6 - pitch * r
        dim = lab not in CHOSEN
        ax.text(ox, y + ch / 2, lab, fontsize=T, va="center", color="#A8A8A8" if dim else INK)
        x = ox + 6.2
        for node in path.split():
            chip(x, y, cw, ch, node, fs=T, dim=dim)
            x += cw + gap
        ax.text(x + 0.7, y + ch / 2, t, fontsize=T, va="center", color="#A8A8A8" if dim else (MUTED if lab == "W0" else INK))

    # ---- exact selection
    ox, oy, top, let = SL["sel"]
    head(ox - 1.0, top, let, "Selection")
    events, order, inc_cost = trace_tree()
    # a tidy left-to-right tree: one column per decided walk, one row per end point (search order, top to bottom);
    # a kept walk branches up (blue), a walk left out branches down (grey); elbow connectors
    kinds = {bits: kind for bits, kind, _ in events}
    vals = {bits: val for bits, _, val in events}
    terminals = [bits for bits, kind, _ in events if kind != "node"]
    row_top, row_dy = oy + 34.6, 4.55
    ys = {bits: row_top - k_ * row_dy for k_, bits in enumerate(terminals)}
    for bits in sorted(kinds, key=len, reverse=True):
        if kinds[bits] == "node":
            ys[bits] = (ys[bits + "1"] + ys[bits + "0"]) / 2
    col0 = ox + 3.5
    xk = lambda bits: col0 + len(bits) * col_dx                              # noqa: E731
    for k_, w in enumerate(order):                                           # the walk decided in each column
        ax.text(col0 + (k_ + 0.5) * col_dx, oy + 39.4, w, fontsize=T, ha="center", va="center")
        if k_ % 2 == 0:                                                      # a faint band under every other column
            ax.add_patch(Rectangle((col0 + k_ * col_dx, oy + 0.6), col_dx, 37.0, fc="#F4F4F4", ec="none", zorder=0))
    for kept in (False, True):                                               # grey first, blue on top
        for bits in kinds:
            if bits and (bits[-1] == "1") == kept:
                px, py = xk(bits[:-1]), ys[bits[:-1]]
                ax.plot([px, px, xk(bits)], [py, ys[bits], ys[bits]], color=BLUE if kept else "#B5B5B5",
                        lw=1.2 if kept else 0.7, zorder=2 if kept else 1, solid_joinstyle="round", solid_capstyle="round")
    for bits, kind, val in events:
        x, y = xk(bits), ys[bits]
        if kind == "node":
            ax.add_patch(Circle((x, y), 0.7, fc="white", ec=INK, lw=0.6, zorder=3))
            if bits:                                                         # the bound, on the branch into the node
                ax.text(x - 1.2, y + 0.55, f"{val:.2f}", fontsize=T, ha="right", va="bottom", color=MUTED)
            else:
                ax.text(x + 1.4, y, f"{val:.2f}", fontsize=T, ha="left", va="center", color=MUTED)
        elif kind == "optimum":
            ax.add_patch(Circle((x, y), 1.0, fc=BLUE, ec="white", lw=0.5, zorder=3))
            ax.text(x + 1.7, y, f"{val:.2f}", fontsize=T, ha="left", va="center", fontweight="bold")
        elif kind == "cut":                      # the bound reaches the incumbent
            for sgn in (1, -1):
                ax.plot([x - 0.6, x + 0.6], [y - 0.6 * sgn, y + 0.6 * sgn], color=VERM, lw=0.9, zorder=3,
                        solid_capstyle="round")
            ax.text(x + 1.4, y, f"{val:.2f}", fontsize=T, ha="left", va="center", color=MUTED)
        else:                                    # a leaf that is not the minimum
            ax.add_patch(Circle((x, y), 0.7, fc="white", ec=VERM, lw=0.7, zorder=3))
            ax.text(x + 1.4, y, f"{val:.2f}", fontsize=T, ha="left", va="center", color=MUTED)

    # ---- the input (method layout, --mapping-panel): all reads of the metagenome mapped to ONE genome, panel a. Black =
    # reads of the genome's own population (they align, some with a breakpoint signal drawn as in the breakpoints
    # panel), purple = reads of other organisms (they do not).
    if map_first:
        ox, oy, top, let = SL["map"]
        head(ox - 1.0, top, let, "One-genome mapping")
        xl, wid = ox + 1.0, 53.0
        xm, k = xl + wid / 2, wid / 61.0                 # the reads below were laid out on a 61 mm wide genome
        ax.text(xm, oy + 30.9, "all reads of the metagenome", fontsize=T, ha="center", va="bottom", color=MUTED)
        pool = [[(0, 11, 1), (14, 22, 0), (25, 37, 1), (41, 50, 0), (53, 61, 1)],        # (start, end, own genome?)
                [(3, 12, 1), (15, 27, 1), (30, 38, 1), (42, 53, 0), (55, 61, 1)],        # 12 own reads = the 12 mapped below
                [(0, 9, 1), (12, 23, 0), (26, 34, 1), (37, 48, 1), (51, 60, 0)],
                [(5, 16, 1), (19, 27, 0), (31, 42, 0), (45, 56, 1)]]
        for r, row in enumerate(pool):
            for a_, b_, own in row:
                read(xl + k * a_, xl + k * b_, oy + 27.4 - 2.4 * r, c=INK if own else PURPLE)
        arrow((xm, oy + 18.4), (xm, oy + 15.0), INK, lw=0.6, scale=5)
        mapped = [[(1, 13), (16, 27), (31, 43), (47, 58)], [(6, 18), (38, 49), (53, 61)], [(0, 9), (12, 24), (28, 39)]]
        ym = [oy + 13.2 - 2.4 * r for r in range(3)]
        for r, row in enumerate(mapped):
            for a_, b_ in row:
                read(xl + k * a_, xl + k * b_, ym[r])
        read(xl + k * 21, xl + k * 26, ym[1]); read(xl + k * 31, xl + k * 36, ym[1])                 # a split read
        read(xl + k * 26, xl + k * 31, ym[1], c=INK, lw=0.4)
        read(xl + k * 43, xl + k * 50, ym[2]); read(xl + k * 50, xl + k * 54, ym[2], c=ORANGE, ls=(0, (1, 0.8)))  # a clipped read
        ax.add_patch(FancyBboxPatch((xl + 0.3, oy + 1.2), wid - 0.6, 5.0, boxstyle="round,pad=0,rounding_size=0.7",
                                    fc=NEUTRAL[0], ec=NEUTRAL[1], lw=0.6, zorder=3))
        ax.text(xm, oy + 3.65, "one genome", ha="center", va="center", fontsize=T, zorder=4)

    # ---- f / g: the isolate-pair benchmark (full layout only)
    n_pairs = n_events = 0
    if layout == "full":
        by_size, by_af, n_pairs, n_events = benchmark(eval_dir, depth, af_min_size, min_af)
        by_size.to_csv(os.path.join(src, "fig1_f_recall_by_insertion_length.csv"), index=False)
        by_af.to_csv(os.path.join(src, "fig1_g_recall_by_allele_fraction.csv"), index=False)
        pw, ph, py0 = 27.5, 27.0, R2 + 8.0
        fx, gx = 120.5, 153.5
        draw_benchmark(fig, head, by_size, by_af, g_xscale, tool_name, FIG_W, FIG_H, (fx, py0, pw, ph), (gx, py0, pw, ph),
                       ((fx - 9.5, T2, "f"), (gx - 4.0, T2, "g")), ((fx + gx + pw) / 2, py0 + ph + 1.2))

    # ---- source data of the schematic
    for name, header, rows_ in (
            ("fig1_graph_nodes.csv", ["node", "kind", "ref_start", "ref_end"], NODES),
            ("fig1_graph_edges.csv", ["from", "to", "reads", "kind"], EDGES),
            ("fig1_walks.csv", ["walk", "path", "type", "chosen"], [(l, p, t, int(l in CHOSEN)) for l, p, t in WALKS]),
            ("fig1_read_paths.csv", ["read_path", "reads"] + [l for l, _, _ in WALKS],
             [[rp, n] + [int(_subpath(rp, p)) for _, p, _ in WALKS] for rp, n in READ_PATHS]),
            ("fig1_selection_tree.csv", ["decisions_W1_to_W4", "kind", "bound_or_cost"],
             [(b, k_, round(v, 3)) for b, k_, v in events])):
        with open(os.path.join(src, name), "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(header); w.writerows(rows_)

    stem = "Fig1_method" if method_only else "Fig1_method_benchmark"
    PF.assert_text_sizes(fig)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out_dir, f"{stem}.{ext}"), dpi=400)
    print("figure:", os.path.join(out_dir, f"{stem}.pdf"))
    print(f"incumbent cost {inc_cost:.2f}, {sum(1 for e in events if e[1] == 'cut')} branches cut")
    if layout == "full":
        _print_benchmark(by_size, by_af, n_pairs, n_events, depth, tool_name)


def _print_benchmark(by_size, by_af, n_pairs, n_events, depth, tool_name):
    afs = sorted(by_af.a.unique())
    print(f"benchmark: {n_pairs} pairs, {n_events} core insertions, depth {depth:g}")
    for arm, label, *_ in CALLERS:
        label = tool_name if arm.startswith("Finddel") else label
        s_ = by_size[by_size.arm == arm].set_index("size_bin")
        t_ = by_af[by_af.arm == arm].set_index("a")
        print(f"  {label:17s} length " + " ".join(f"{lab}:{s_.recall[b]:.3f}" for b, lab in SIZE_BINS) +
              " | a " + " ".join(f"{a:g}:{t_.recall[a]:.3f}" for a in afs))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--eval", default="/groups/banfield/projects/multienv/findel/sim/iso_pair_v1/cases_M195_2cccb49/eval_clean")
    ap.add_argument("--out-dir", default="bench/figures/paper_final/fig1_method_benchmark")
    ap.add_argument("--depth", type=float, default=30.0, help="depth arm of the grid (allele fractions 0.05-1.0 exist at 30)")
    ap.add_argument("--af-min-size", type=int, default=500, help="panel g: insertions of at least this length (bp)")
    ap.add_argument("--min-af", type=float, default=0.1,
                    help="panels f and g: lowest allele fraction used (shuai 2026-11-13: 0.1; the grid also has 0.05)")
    ap.add_argument("--g-xscale", default="even", choices=["even", "log", "linear"],
                    help="panel g x axis: the tested fractions at equal steps (default), or a log / linear scale")
    ap.add_argument("--layout", default="full", choices=["full", "method", "benchmark"],
                    help="full = panels a-g (default); method = a-e only (Fig1_method.*); benchmark = the two recall panels")
    ap.add_argument("--reads-per-breakpoint", type=int, default=1,
                    help="panel a: reads drawn for the clipped, vermilion and green signals (1 = one each)")
    ap.add_argument("--tool-name", default="Finddel", help="label of the tool's own curve in the benchmark legend")
    ap.add_argument("--pileup", action="store_true",
                    help="breakpoints panel as a pileup: clipped reads on both sides of the insertion, both junctions of "
                         "the inversion, reference-allele reads through every breakpoint (overrides --reads-per-breakpoint)")
    ap.add_argument("--mapping-panel", action="store_true",
                    help="method layout: panel a = all reads of the metagenome mapped to one genome; the method panels follow as b-f")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    plot(a.eval, a.out_dir, a.depth, a.af_min_size, a.min_af, a.g_xscale, a.layout, a.reads_per_breakpoint, a.tool_name, a.mapping_panel, a.pileup)
