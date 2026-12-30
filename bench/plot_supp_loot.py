#!/usr/bin/env python
"""Supplementary figure, the LOOT RNA (Rfam RF03000) of the CPR elements (shuai 2026-11-15: "一张独立的大图，作为附图";
the four points: many CPR InDels carry a LOOT RNA, LOOT and the recombinase occur together, the genes before and
after LOOT point in opposite directions, LOOT is transcribed; plus, chosen from the offered extras, the secondary
structure with its covariation and the transcript ends). Reads only the files of bench/supp_loot_data.py.

  a  share of the non-redundant LSR elements (the elements of Figure 3) with a LOOT RNA, CPR against the other
     bacteria, and the CPR transposase-only elements; under it the genomes with a LOOT RNA per host group
  b  distinct LOOT loci of the CPR genomes with an LSR gene within 5 / 10 / 15 kb (bar) against genome windows of the
     same width (tick), binomial P
  c  the arrangement: the gene before LOOT (and the LSR) on the other strand, the gene after it on the LOOT strand;
     share of loci with divergent flanking genes against the adjacent gene pairs of the same genomes
  d  the Rfam consensus structure, base pairs coloured by what the distinct LOOT sequences of our genomes show
  e  RNA-seq (public groundwater metatranscriptomes, six runs pooled): depth by strand at the best covered locus with
     its genes, and the sense depth of every locus with reads (each row scaled to its own maximum)
  f  LOOT loci with reads on each strand against the number expected from intergenic windows of the same genomes
  g  the ends of the sense fragments at the locus of e, and the sequence behind the LOOT 3' end
The default (--rna simple, shuai 2026-11-15: "能不能一张简单的panel解释", then "下半可以去掉") has ONE RNA-seq panel e: the
depth by strand at the best covered locus with its genes (strand and direction written in the boxes). The loci with
reads against the expectation are printed, not drawn. The window is +- 2 kb with every neighbouring gene, and under it
the mean depth of the reference RNAs of the same genome (shuai 2026-11-15: "LOOT 附近其他基因有表达的吗？可以也画进去，作为参考":
the neighbouring ORFs and the LSR have no read, RNase P RNA and tmRNA do). The example locus is LOOT_35 (100 fragments, 37 distinct; both
flanking ORFs on the LOOT strand). shuai 2026-11-15 looked at LOOT_34, a locus with divergent flanking genes as in
panel c, and went back: it has 3 fragments, 1 distinct. No locus has both the divergent arrangement and many reads. The e, f, g above are the form --rna full (supp_loot_rna_full).
Style of Figure 2 / Figure 3 (bench/plot_indel_landscape.py, bench/plot_fig3_cpr.py): panel letters only, bars with a
thin ink outline and "k / n" at the end, a null or expected value = a black tick, one colour = one thing (LOOT purple,
LSR blue, CPR orange). No intervals on the bars (shuai 2026-11-15 on Figure 3d: an interval on 0 / n misleads).
Style since 2026-12-09 (shuai): every text 7.0 pt Arial (panel letters 9 pt bold) through bench/paper_fonts.py, no monospace (the sequence in g is
drawn one character per column in Arial, the column pitch 2.3 mm); the layout is in mm below, the full form has the rows a | b, c, d | e, f | g.
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_supp_loot.py [--fig-dir DIR] [--repo-copy bench/figures/supp_loot_rna]
           [--paper-copy bench/figures/paper_final/fig_loot]
"""
import argparse, glob, json, os, shutil, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import Circle, Patch, Polygon  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from release_stats import GROUP_COLORS  # noqa: E402
import paper_fonts as PF  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--fig-dir", default="/groups/banfield/projects/multienv/findel/bench/figures/supp_loot_rna")
ap.add_argument("--repo-copy", default="")
ap.add_argument("--paper-copy", default="",
                help="the paper folder (bench/figures/paper_final/fig_loot, shuai 2026-11-16: the figure may become a main figure): the simple form "
                     "as Fig_loot, the full form as Fig_loot_full, the tables under source_data/")
ap.add_argument("--rna", default="simple", choices=["simple", "full"],
                help="simple (shuai 2026-11-15: one simple panel): e = depth by strand at one locus with its genes + loci with reads against "
                     "the expectation; full = the earlier e, f, g (heat strip of every locus, fragment ends), written as supp_loot_rna_full")
a = ap.parse_args()
D, SIMPLE = a.fig_dir, a.rna == "simple"
STEM = "supp_loot_rna" if SIMPLE else "supp_loot_rna_full"
PF.use_paper_font()
plt.rcParams.update({"axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "axes.spines.top": False, "axes.spines.right": False})
T = PF.TEXT_PT
MM, W, H = 1 / 25.4, 183.0, 207.0 if SIMPLE else 245.0
# layout in mm (origin top left); a | b on top in both forms; simple form: c | d, then e; full form: c, d | e, f | g
LY = dict(a=(1, 1.5), a1=(48, 6, 26, 15), a2=(48, 36, 26, 20), b=(88, 1.5), b1=(108, 6, 30, 17), bleg=(108, 36))
if SIMPLE:
    LY.update(c=(1, 68), c1=(6, 74, 85, 21.0), cy=(16, 1), c2=(48, 112, 30, 14), d=(96, 68), d1=(93, 66, 88, 65), dleg=(98, 133.0), dnote=151.5)
else:
    LY.update(c=(1, 66), c1=(6, 69, 85, 21.0), cy=(16, 1), c2=(138, 70, 22, 14), d=(1, 95), d1=(2, 94, 88, 65), dleg=(3, 161.0), dnote=180.0)
INK, MUTED, GRID = "#222222", "#666666", "#DDDDDD"
LOOT, LSRC, GENE, NULLC = "#7B1F5A", "#0072B2", "#8C8C8C", "#B5B5B5"
PAIR = {"covarying": "#009E73", "conserved_pair": "#E69F00", "other_pair": "#C9C9C9", "unpaired": "#FFFFFF"}
PLAB = {"covarying": "base pair that covaries (>= 2 Watson-Crick types)", "conserved_pair": "base pair, one Watson-Crick type",
        "other_pair": "consensus pair, < 90 % canonical in our sequences", "unpaired": "unpaired"}
GLAB = {"CPR": "CPR", "DPANN": "DPANN", "bacteria (other)": "other bacteria", "archaea (other)": "other archaea", "virus": "viruses"}


def box(l, b, w, h):
    """axes rectangle from mm (origin top left)"""
    return [l / W, 1 - (b + h) / H, w / W, h / H]


def panel(letter, x, y):
    fig.text(x / W, 1 - y / H, letter, fontsize=PF.LETTER_PT, fontweight="bold", va="top", ha="left", color=INK)


def pval(p):
    if p >= 0.01:
        return f"P = {p:.2f}"
    m, e = f"{p:.0e}".split("e")
    return f"P = {m} x 10$^{{{int(e)}}}$"


def bars(ax, shares, labels, colors, texts, xmax, ticks=None, xt=None):
    yy = np.arange(len(shares))
    ax.barh(yy, shares, height=0.66, color=colors, edgecolor=INK, linewidth=0.3, zorder=2)
    tk = list(ticks) if ticks is not None else [None] * len(yy)
    for yi, s, t, k in zip(yy, shares, texts, tk):         # the text goes behind the bar, or behind the tick when that is further out
        ax.text(max(s, k if k is not None else 0) + xmax * 0.03, yi, t, va="center", ha="left", fontsize=T, color=INK, clip_on=False)
    ms = max(7.5, 1.15 * 0.66 * ax.get_position().height * H / (len(shares) + 0.2) / 0.3528)      # the tick is a little taller than the bar
    for yi, k in zip(yy, tk):
        if k is not None:                                   # a white halo keeps the tick visible on a dark bar
            ax.plot(k, yi, marker="|", ms=ms + 0.7, mew=2.0, color="white", zorder=4)
            ax.plot(k, yi, marker="|", ms=ms, mew=0.9, color=INK, zorder=5)
    ax.set_yticks(yy); ax.set_yticklabels(labels); ax.set_ylim(len(shares) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, xmax); ax.tick_params(axis="x", pad=1.5)
    if xt is not None:
        ax.set_xticks(xt)


def gene(ax, x0, x1, y, h, color, direction, text="", tc="white", fs=T, head=None):
    """a gene as a box with a pointed end (direction +1 = pointing right)"""
    hd = min(head if head is not None else h * 0.9, (x1 - x0) * 0.6)
    pts = ([(x0, y - h / 2), (x1 - hd, y - h / 2), (x1, y), (x1 - hd, y + h / 2), (x0, y + h / 2)] if direction > 0 else
           [(x1, y - h / 2), (x0 + hd, y - h / 2), (x0, y), (x0 + hd, y + h / 2), (x1, y + h / 2)])
    ax.add_patch(Polygon(pts, closed=True, fc=color, ec="none", zorder=3))
    if text:
        ax.text((x0 + x1) / 2, y, text, ha="center", va="center", fontsize=fs, color=tc, zorder=4)


fig = plt.figure(figsize=(W * MM, H * MM))
meta = json.load(open(f"{D}/supp_loot_meta.json"))

# ------------------------------------------------------------------------------------------------- a
sa = pd.read_csv(f"{D}/supp_loot_a_summary.csv")
panel("a", *LY["a"])
e = sa[sa.block == "elements"]
ax = fig.add_axes(box(*LY["a1"]))
bars(ax, 100 * e.share, [g.replace("CPR, ", "CPR: ").replace("other bacteria, ", "other bacteria: ") for g in e.group],
     [GROUP_COLORS["CPR"], GROUP_COLORS["bacteria (other)"], GROUP_COLORS["CPR"]], [f"{int(r.with_loot)} / {int(r.n)}" for r in e.itertuples()],
     20, xt=[0, 10, 20])
ax.set_xlabel("elements with a LOOT RNA (%)", loc="right")
g = sa[sa.block == "genomes"]
ax = fig.add_axes(box(*LY["a2"]))
bars(ax, 100 * g.share, [GLAB[x] for x in g.group], [GROUP_COLORS.get(x, NULLC) for x in g.group],
     [f"{int(r.with_loot)} / {int(r.n):,}" for r in g.itertuples()], 60, xt=[0, 30, 60])
ax.set_xlabel("genomes with a LOOT RNA (%)", loc="right")

# ------------------------------------------------------------------------------------------------- b
t = pd.read_csv(f"{D}/supp_loot_bc_tests.csv")
cnt = pd.read_csv(f"{D}/supp_loot_c_counts.csv").iloc[0]
panel("b", *LY["b"])
x = t[t.test == "LSR_within"]
ax = fig.add_axes(box(*LY["b1"]))
bars(ax, 100 * x.share, ["within " + p.replace("000 bp", " kb") for p in x.parameter], [LOOT] * len(x),
     [f"{int(r.observed_k)} / {int(r.observed_n)}, {pval(r.p_binomial_greater)}" for r in x.itertuples()], 100, ticks=list(100 * x.null_share),
     xt=[0, 50, 100])
ax.set_xlabel("LOOT loci with an LSR gene (%)")
fig.legend(handles=[Patch(fc=LOOT, ec=INK, lw=0.3, label=f"LOOT loci ({int(cnt.loci)})"),
                    plt.Line2D([], [], marker="|", ls="", ms=7, mew=0.9, color=INK, label="genome windows of the same width")],
           frameon=False, loc="upper left", bbox_to_anchor=(LY["bleg"][0] / W, 1 - LY["bleg"][1] / H), handlelength=1.0, handletextpad=0.5, labelspacing=0.3,
           borderaxespad=0.0)

# ------------------------------------------------------------------------------------------------- c
panel("c", *LY["c"])
ax = fig.add_axes(box(*LY["c1"])); ax.set_xlim(0, 47); ax.set_ylim(*LY["cy"]); ax.axis("off")
ax.plot([0.5, 46.5], [5, 5], color=INK, lw=0.6, zorder=1)
gene(ax, 1.0, 8.5, 5, 4.0, LSRC, -1, "LSR", fs=T, head=2.0)
ax.text(10.0, 5, "//", ha="center", va="center", fontsize=T, color=INK, bbox=dict(fc="white", ec="none", pad=0.6), zorder=2)
gene(ax, 11.5, 25.0, 5, 4.0, GENE, -1, " gene before", fs=T, head=2.0)
gene(ax, 26.5, 33.5, 5, 4.0, LOOT, 1, "LOOT ", fs=T, head=2.0)
gene(ax, 35.0, 46.5, 5, 4.0, GENE, 1, "gene after ", fs=T, head=2.0)
for xc, top, k, n, c in ((4.75, "other strand", cnt.lsr_other_strand, cnt.lsr_within_15kb, LSRC), (18.25, "other strand", cnt.gene_before_other_strand, cnt.loci, MUTED),
                         (40.75, "LOOT strand", cnt.gene_after_loot_strand, cnt.loci, MUTED)):
    ax.text(xc, 9.3, f"{top}\n{int(k)} / {int(n)}", ha="center", va="top", fontsize=T, color=c, linespacing=1.15)
x = t[t.test == "flanking_genes_divergent"]
ax = fig.add_axes(box(*LY["c2"]))
sh = [100 * x.share.iloc[0]] + list(100 * x.null_share)
bars(ax, sh, [f"LOOT loci ({int(cnt.loci)})", "all adjacent gene pairs", "pairs with a gap >= 150 bp"], [LOOT, NULLC, NULLC],
     [f"{int(x.observed_k.iloc[0])} / {int(x.observed_n.iloc[0])}"] + [f"{100 * r.null_share:.0f} %, {pval(r.p_binomial_greater)}" for r in x.itertuples()],
     100, xt=[0, 50, 100])
ax.set_xlabel("divergent (%)")

# ------------------------------------------------------------------------------------------------- d: structure
panel("d", *LY["d"])
st = pd.read_csv(f"{D}/supp_loot_d_structure.csv").fillna("")
ax = fig.add_axes(box(*LY["d1"])); ax.set_aspect("equal"); ax.axis("off")
st["x"], st["y"] = -st.y, st.x                         # RNAplot layout turned by 90 degrees: the long stem lies along the panel
xs, ys = st.x.to_numpy(), st.y.to_numpy()
ax.plot(xs, ys, color="#9A9A9A", lw=0.6, zorder=1)
for r in st.itertuples():
    if r.partner != "" and r.position < int(r.partner):
        q = st.iloc[int(r.partner) - 1]
        ax.plot([r.x, q.x], [r.y, q.y], color=PAIR[r.pair_class] if r.pair_class != "other_pair" else "#B0B0B0", lw=1.1, zorder=2)
for r in st.itertuples():
    cons = r.most_common_nt_frac != "" and float(r.most_common_nt_frac) >= 0.9
    ax.add_patch(Circle((r.x, r.y), 7.0, fc=PAIR[r.pair_class], ec="#6E6E6E" if r.pair_class == "unpaired" else "none", lw=0.35, zorder=3))
    ax.text(r.x, r.y - 0.3, r.consensus_nt, ha="center", va="center", fontsize=T, zorder=4, fontweight="bold" if cons else "normal",
            color="white" if r.pair_class == "covarying" else (INK if cons else "#555555"))
for k, lab in ((0, "5'"), (len(st) - 1, "3'")):
    dx, dy = (xs[k] - xs[k + 1], ys[k] - ys[k + 1]) if k == 0 else (xs[k] - xs[k - 1], ys[k] - ys[k - 1])
    nrm = (dx * dx + dy * dy) ** 0.5
    ax.text(xs[k] + dx / nrm * 21, ys[k] + dy / nrm * 21, lab, ha="center", va="center", fontsize=T, fontweight="bold", color=INK)
ax.set_xlim(xs.min() - 18, xs.max() + 18); ax.set_ylim(ys.min() - 18, ys.max() + 18)
half = st[st.partner != ""]
half = half[half.position < half.partner.astype(int)]
fig.legend(handles=[Patch(fc=PAIR[k], ec="#6E6E6E" if k == "unpaired" else "none", lw=0.35,
                          label=PLAB[k] + (f" ({int((half.pair_class == k).sum())})" if k != "unpaired" else "")) for k in PAIR],
           frameon=False, loc="upper left", bbox_to_anchor=(LY["dleg"][0] / W, 1 - LY["dleg"][1] / H), handlelength=1.0, handletextpad=0.5, labelspacing=0.25,
           borderaxespad=0.0, ncol=1)
fig.text(LY["dleg"][0] / W, 1 - LY["dnote"] / H, f"bold letter: the same nucleotide in >= 90 % of the\n{meta['distinct_loot_sequences']} distinct LOOT sequences", ha="left",
         va="center", fontsize=T, color=MUTED, linespacing=1.2)

# ------------------------------------------------------------------------------------------------- e: transcription
panel("e", *((1, 157) if SIMPLE else (92, 95)))
pr = pd.read_csv(f"{D}/supp_loot_e_profiles.csv")
le = pd.read_csv(f"{D}/supp_loot_e_loci.csv")
gn = pd.read_csv(f"{D}/supp_loot_e_genes.csv").fillna("")
ex = gn.locus.iloc[0]
exl = le[le.locus == ex].iloc[0]
X0, XW = 114.0, 67.0
if SIMPLE:
    # one locus with its neighbouring genes (+- 2 kb), and under it the reference RNAs of the same genome
    wp = pd.read_csv(f"{D}/supp_loot_e_wide_profile.csv")
    wg = pd.read_csv(f"{D}/supp_loot_e_wide_genes.csv").fillna("")
    rf = pd.read_csv(f"{D}/supp_loot_e_reference.csv").fillna("")
    XL = (int(wp.rel_pos.min()), int(wp.rel_pos.max()))
    X0, XW = 16.0, 104.0
    ax = fig.add_axes(box(X0, 161, XW, 28))
    ax.fill_between(wp.rel_pos, 0, wp.sense, step="mid", color=LOOT, lw=0, zorder=2)
    ax.fill_between(wp.rel_pos, 0, -wp.antisense, step="mid", color=GENE, lw=0, zorder=2)
    ax.axhline(0, color=INK, lw=0.5, zorder=3)
    ym = float(wp.sense.max())
    ax.set_xlim(*XL); ax.set_ylim(-0.16 * ym, 1.08 * ym); ax.set_yticks([0, 100, 200]); ax.tick_params(axis="x", labelbottom=False, length=0)
    ax.set_ylabel("read depth"); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
    ax.text(exl.loot_length + 60, 0.52 * ym, "LOOT", ha="left", va="center", fontsize=T, fontweight="bold", color=LOOT)
    ax.text(XL[0] + 50, 0.86 * ym, "RNA reads on\nthe LOOT strand", ha="left", va="center", fontsize=T, color=LOOT)
    ax.text(XL[0] + 50, -0.09 * ym, "other strand: no read", ha="left", va="center", fontsize=T, color=MUTED)
    ax.text(XL[1], 0.86 * ym, "groundwater\nmetatranscriptomes,\nsix runs pooled", ha="right", va="center", fontsize=T, color=MUTED, linespacing=1.2)
    ax = fig.add_axes(box(X0, 190.5, XW, 7.0)); ax.set_xlim(*XL); ax.set_ylim(-1.55, 1); ax.set_yticks([])
    for s_ in ("left", "top", "right"):
        ax.spines[s_].set_visible(False)
    ax.set_xlabel("position from the LOOT 5' end (nt), LOOT reading to the right")
    ax.set_xticks([-2000, -1000, 0, 1000, 2000]); ax.set_xticklabels(["-2,000", "-1,000", "0", "1,000", "2,000"])
    ax.plot(XL, [0, 0], color=INK, lw=0.5, zorder=1)
    for r in wg.itertuples():
        s_, e_ = max(r.rel_start, XL[0]), min(r.rel_end, XL[1])
        d_ = 1 if r.strand_relative_to_LOOT == "+" else -1
        cut = (d_ > 0 and r.rel_end > XL[1]) or (d_ < 0 and r.rel_start < XL[0])        # the pointed end lies outside the window
        gene(ax, s_ + 12, e_ - 12, 0, 1.3, LOOT if r.type == "LOOT" else GENE, d_, head=0.01 if cut else (60 if r.type == "LOOT" else 130))
    orf = wg[wg.type == "CDS"]
    # the reference: mean depth of the RNAs of the same genome on their own strand, log axis (no bar = no read)
    ctl = rf[rf.type == "ncRNA"].sort_values("sense_depth", ascending=False)
    lsr = rf[rf.role.astype(str).str.startswith("LSR")]
    CN = {"RNaseP_bact_a": "RNase P RNA", "tmRNA": "tmRNA", "Bacteria_small_SRP": "SRP RNA"}
    rr = [(CN.get(r.name, r.name), r.sense_depth, NULLC) for r in ctl.itertuples()] + [("LOOT RNA", float(rf[rf.type == "LOOT"].sense_depth.iloc[0]), LOOT)]
    # the rows of the ORFs and of the LSR gene (both 0) are not drawn (shuai 2026-11-15); they stay in the source data and the print
    ax = fig.add_axes(box(148, 165, 24, 3.6 * len(rr)))
    yy = np.arange(len(rr))
    v = np.array([x[1] for x in rr])
    ax.barh(yy, np.where(v >= 1, np.log10(np.maximum(v, 1)), 0), height=0.66, color=[x[2] for x in rr], edgecolor=INK, linewidth=0.3, zorder=2)
    for yi, x in zip(yy, v):
        ax.text((np.log10(x) if x >= 1 else 0) + 0.12, yi, f"{x:,.0f}x" if x >= 1 else "0", va="center", ha="left", fontsize=T, color=INK, clip_on=False)
    ax.set_yticks(yy); ax.set_yticklabels([x[0] for x in rr]); ax.set_ylim(len(rr) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 4); ax.set_xticks([0, 1, 2, 3, 4]); ax.set_xticklabels(["1", "10", "10$^2$", "10$^3$", "10$^4$"]); ax.tick_params(axis="x", pad=1.5)
    ax.set_xlabel("mean read depth, same genome")
else:
    p = pr[(pr.study == "groundwater") & (pr.locus == ex)]
    XL = (int(pr.rel_pos.min()), int(pr.rel_pos.max()))
    ax = fig.add_axes(box(X0, 98, XW, 22))
    ax.axvspan(0, exl.loot_length - 1, color=LOOT, alpha=0.10, lw=0, zorder=0)
    ax.fill_between(p.rel_pos, 0, p.sense, step="mid", color=LOOT, lw=0, zorder=2)
    ax.fill_between(p.rel_pos, 0, -p.antisense, step="mid", color=GENE, lw=0, zorder=2)
    ax.axhline(0, color=INK, lw=0.5, zorder=3)
    ym = float(p.sense.max())
    ax.set_xlim(*XL); ax.set_ylim(-0.16 * ym, 1.08 * ym); ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=3, integer=True)); ax.tick_params(axis="x", labelbottom=False)
    ax.set_ylabel("read depth")
    ax.text(XL[0] + 12, 0.80 * ym, "RNA reads on\nthe LOOT strand", ha="left", va="center", fontsize=T, color=LOOT)
    ax.text(XL[0] + 12, -0.09 * ym, "other strand: no read", ha="left", va="center", fontsize=T, color=MUTED)
    ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
    if SIMPLE:                                              # the gene map carries the position axis
        ax.tick_params(axis="x", length=0)
        ax.text(XL[1], 0.80 * ym, "groundwater\nmetatranscriptomes,\nsix runs pooled", ha="right", va="center", fontsize=T, color=MUTED,
                linespacing=1.2)
        ax = fig.add_axes(box(X0, 103.5, XW, 7.0)); ax.set_xlim(*XL); ax.set_ylim(-1.55, 1); ax.set_yticks([])
        for s_ in ("left", "top", "right"):
            ax.spines[s_].set_visible(False)
        ax.set_xlabel("position from the LOOT 5' end (nt), LOOT reading to the right")
    else:
        ax = fig.add_axes(box(X0, 121.5, XW, 6.0)); ax.set_xlim(*XL); ax.set_ylim(-1, 1); ax.axis("off")
    ax.plot(XL, [0, 0], color=INK, lw=0.5, zorder=1)
    for r in gn.itertuples():
        s_, e_ = max(r.rel_start, XL[0]), min(r.rel_end, XL[1])
        d_ = 1 if r.strand_relative_to_LOOT == "+" else -1
        if r.type == "LOOT":
            gene(ax, s_, e_, 0, 1.3, LOOT, 1, "LOOT", fs=T, head=25)
        else:
            cut = (d_ > 0 and r.rel_end > XL[1]) or (d_ < 0 and r.rel_start < XL[0])        # the pointed end lies outside the window
            lab = "ORF"                                     # simple form: the strand and the direction are written in the box
            if SIMPLE:
                lab = "ORF, LOOT strand \u2192" if d_ > 0 else "\u2190 ORF, other strand"
            gene(ax, s_, e_, 0, 1.3, GENE, d_, lab, fs=T, head=0.01 if cut else 25)
rows = le[le.pooled_sense_depth > 0].sort_values(["study", "pooled_sense_depth"], ascending=[False, False]).reset_index(drop=True)
if not SIMPLE:
    # every locus with sense reads, one row each, scaled to its own maximum
    xg = np.arange(XL[0], XL[1] + 1)
    M = np.full((len(rows), len(xg)), np.nan)
    for i, r in enumerate(rows.itertuples()):
        q = pr[(pr.study == r.study) & (pr.locus == r.locus)]
        v = pd.Series(q.sense.to_numpy(), index=q.rel_pos.to_numpy()).reindex(xg)
        M[i] = v / v.max()
    cmap = LinearSegmentedColormap.from_list("loot", ["#FFFFFF", "#D9B3CB", LOOT]); cmap.set_bad("#EEEEEE")
    ax = fig.add_axes(box(X0, 138, XW, 3.2 * len(rows)))
    ax.imshow(M, aspect="auto", cmap=cmap, vmin=0, vmax=1, extent=(XL[0] - 0.5, XL[1] + 0.5, len(rows) - 0.5, -0.5), interpolation="nearest")
    for yi in range(1, len(rows)):
        ax.axhline(yi - 0.5, color="white", lw=0.8)
    for xv in (0, None):
        pass
    ax.axvline(0, color=INK, lw=0.4, ls=(0, (2, 2))); ax.axvline(float(rows.loot_length.median()), color=INK, lw=0.4, ls=(0, (2, 2)))
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([f"{r.pooled_sense_depth:.0f}x" if r.pooled_sense_depth >= 9.5 else f"{r.pooled_sense_depth:.1f}x" for r in rows.itertuples()])
    ax.tick_params(axis="y", length=0); ax.set_xlim(*XL)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(True)
    ax.set_xlabel("position from the LOOT 5' end (nt),\nLOOT reading to the right"); ax.set_xticks([-200, 0, 200, 400])
    ngw = int((rows.study == "groundwater").sum())
    for y0, y1, lab in ((0, ngw - 1, "groundwater"), (ngw, len(rows) - 1, "digester")):
        if y1 >= y0:
            ax.plot([-0.17, -0.17], [y0 - 0.35, y1 + 0.35], color=INK, lw=0.6, transform=ax.get_yaxis_transform(), clip_on=False)
            ax.text(-0.19, (y0 + y1) / 2, lab, transform=ax.get_yaxis_transform(), ha="right" if y1 == y0 else "center", va="center",
                    rotation=0 if y1 == y0 else 90, fontsize=T, color=INK)
    ax.text(1.0, 1.03, "sense depth, each locus scaled to its\nmaximum (left: mean depth over LOOT)", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=T, color=MUTED, linespacing=1.15)

# ------------------------------------------------------------------------------------------------- loci with reads
en = pd.read_csv(f"{D}/supp_loot_e_enrichment.csv")
en = en[en.study == "groundwater"].set_index("strand").loc[["sense", "antisense"]]
if not SIMPLE:
    # ------------------------------------------------------------------------------------------------- f: enrichment
    Y4 = 187.0
    panel("f", 1, Y4)
    ax = fig.add_axes(box(20, Y4 + 5, 14, 9))
    bars(ax, 100 * en.loci_with_reads / en.loci, ["sense", "antisense"], [LOOT, GENE],
         [f"{int(r.loci_with_reads)} / {int(r.loci)}" + (f", {pval(r.p_poisson_binomial)}" if r.p_poisson_binomial < 0.05 else "") for r in en.itertuples()],
         30, ticks=list(100 * en.expected_from_intergenic_windows / en.loci), xt=[0, 10, 20, 30])
    ax.set_xlabel("LOOT loci with reads (%)")
    fig.legend(handles=[plt.Line2D([], [], marker="|", ls="", ms=7, mew=0.9, color=INK, label="expected from intergenic\nwindows of the same genomes")],
               frameon=False, loc="upper left", bbox_to_anchor=(6 / W, 1 - (Y4 + 26) / H), handletextpad=0.3, borderaxespad=0.0)

    # ------------------------------------------------------------------------------------------------- g: fragment ends
    panel("g", 68, Y4)
    fe = pd.read_csv(f"{D}/supp_loot_f_fragments.csv")
    sq = pd.read_csv(f"{D}/supp_loot_f_sequence.csv")
    nf = int(fe.pairs.sum())
    for col, x0, w, xl, lab in (("start_vs_loot_5p", 92, 28, (-30, 30), "fragment 5' end, from the\nLOOT 5' end (nt)"),
                                ("end_vs_loot_3p", 140, 41, (-72, 26), "fragment 3' end, from the\nLOOT 3' end (nt)")):
        c = fe.groupby(col).pairs.sum()
        ax = fig.add_axes(box(x0, Y4 + 5, w, 19))
        ax.bar(c.index, c.values, width=0.9, color=LOOT, lw=0, zorder=2)
        ax.axvline(0, color=INK, lw=0.4, ls=(0, (2, 2)), zorder=1)
        ax.set_xlim(*xl); ax.set_xlabel(lab); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
        if col == "start_vs_loot_5p":
            ax.set_ylabel(f"fragments\n(of {nf})")
    # the sequence behind the LOOT 3' end, the stretch -10 .. +24: one Arial character per column (pitch SQW / 35.4 mm), the axis height is in mm
    ZL = (-10, 24)
    SQX, SQW, SQH = 90.0, 83.0, 19.0
    ax = fig.add_axes(box(SQX, Y4 + 39, SQW, SQH)); ax.set_xlim(ZL[0] - 0.7, ZL[1] + 0.7); ax.set_ylim(0, SQH); ax.axis("off")
    s = sq[(sq.pos_vs_loot_3p >= ZL[0]) & (sq.pos_vs_loot_3p <= ZL[1])]
    seq = "".join(sq.nt)
    off = int(sq.pos_vs_loot_3p.iloc[0])
    gb = seq.find("GUGGUGGGC"); ut = seq.find("UUUUU", gb if gb >= 0 else 0)
    GB = (gb + off, gb + off + 8) if gb >= 0 else None
    UT = (ut + off, ut + off + 4) if ut >= 0 else None
    for r in s.itertuples():
        inside = r.pos_vs_loot_3p <= 0
        ax.text(r.pos_vs_loot_3p, 10.4, r.nt, ha="center", va="center", fontsize=T,
                color=LOOT if inside else INK, fontweight="bold" if inside else "normal")
    ax.plot([0.5, 0.5], [8.8, 12.2], color=INK, lw=0.4, ls=(0, (2, 2)))
    ax.text(ZL[0] - 0.4, 14.8, "LOOT (Rfam model)", ha="left", va="center", fontsize=T, color=LOOT)
    for iv, lab in ((GB, "G-rich block"), (UT, "U-tract")):
        if iv:
            ax.plot([iv[0] - 0.3, iv[1] + 0.3], [7.4, 7.4], color=INK, lw=0.7)
            ax.text((iv[0] + iv[1]) / 2, 6.6, lab, ha="center", va="top", fontsize=T, color=INK)
    last = fe[fe.end_vs_loot_3p > 0]
    if len(last):
        c = last.groupby("end_vs_loot_3p").pairs.sum()
        for pos, n in c.items():
            if ZL[0] <= pos <= ZL[1]:
                ax.plot(pos, 13.0, marker="v", ms=2.2 + 0.5 * n, color=LOOT, mec="none")
        ax.text(ZL[1] + 0.5, 17.6, f"fragment 3' ends behind LOOT ({int(last.pairs.sum())} of {nf})", ha="right", va="center", fontsize=T, color=LOOT)
    for pos in (-10, 0, 10, 20):
        ax.text(pos, 1.4, f"{pos:+d}" if pos else "0", ha="center", va="center", fontsize=T, color=MUTED)

PF.assert_text_sizes(fig)
for ext in ("pdf", "png"):
    fig.savefig(f"{D}/{STEM}.{ext}", dpi=300)
plt.close(fig)
if a.repo_copy:
    os.makedirs(a.repo_copy, exist_ok=True)
    for f in [f"{D}/{STEM}.pdf", f"{D}/{STEM}.png"] + [x for x in glob.glob(f"{D}/supp_loot_*.csv") + glob.glob(f"{D}/supp_loot_*.json")
                                                                      if os.path.getsize(x) < 3e6]:
        shutil.copy(f, a.repo_copy)
if a.paper_copy:
    os.makedirs(f"{a.paper_copy}/source_data", exist_ok=True)
    for ext in ("pdf", "png"):
        shutil.copy(f"{D}/{STEM}.{ext}", f"{a.paper_copy}/{'Fig_loot' if SIMPLE else 'Fig_loot_full'}.{ext}")
    for x in glob.glob(f"{D}/supp_loot_*.csv") + glob.glob(f"{D}/supp_loot_*.json"):
        shutil.copy(x, f"{a.paper_copy}/source_data")
    print("paper copy:", a.paper_copy)
print("figure:", f"{D}/{STEM}.pdf", f"{D}/{STEM}.png")
print("source data:", f"{D}/supp_loot_*.csv")
print("a:", "; ".join(f"{r.group} {int(r.with_loot)}/{int(r.n)}" for r in sa.itertuples()))
print("b, c:", "; ".join(f"{r.test} {r.parameter} {int(r.observed_k)}/{int(r.observed_n)} null {100 * r.null_share:.1f} % P {r.p_binomial_greater:.2g}" for r in t.itertuples()),
      "|", {k: (int(v) if float(v).is_integer() else float(v)) for k, v in cnt.items()})
print("d:", {k: int((half.pair_class == k).sum()) for k in PAIR if k != "unpaired"}, "pairs;", meta["distinct_loot_sequences"], "sequences")
print("e:", ex, "|", "; ".join(f"{r.study} {r.locus} {r.pooled_sense_depth:.2f}x" for r in rows.itertuples()))
if SIMPLE:
    print("e reference:", "; ".join(f"{x[0]} {x[1]:.0f}x" for x in rr), "| ORFs of the window", len(orf), "max mean depth", float(orf.mean_depth_own_strand.max()),
          "| LSR gene", "; ".join(f"{r.sense_depth}x at {r.distance_to_example_bp:.0f} bp" for r in lsr.itertuples()))
print("loci with reads:", "; ".join(f"{k} {int(r.loci_with_reads)}/{int(r.loci)} expected {r.expected_from_intergenic_windows:.2f} P {r.p_poisson_binomial:.2g}" for k, r in en.iterrows()))
if not SIMPLE:
    print("g:", nf, "fragments; G-rich block", GB, "U-tract", UT)
