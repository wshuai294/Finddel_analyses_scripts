#!/usr/bin/env python
"""Supplementary figure, ONE panel: the LOOT RNA (Rfam RF03000) is transcribed (shuai 2026-12-17: "给我整理一个LOOT RNA 附图，
一个panel，证明这个RNA可以transcribe").

The panel is panel e of the former Fig_loot (bench/plot_supp_loot.py --rna simple, the form shuai fixed on 2026-11-15; that figure
left the paper on 2026-12-13), drawn alone and without a panel letter:
  left   RNA read depth by strand in the +- 2 kb window around the best covered locus (LOOT_35, genome GCA_023267215.1; public
         groundwater metatranscriptomes PRJNA699054, six runs pooled), LOOT reading to the right, with every gene of the window
  right  mean depth of LOOT against the reference RNAs of the same genome (RNase P RNA, tmRNA), log axis
The neighbouring ORFs and the LSR gene of the locus have no read: they are in the source data and the print, not drawn as bars
(shuai 2026-11-15). The loci with reads against the expectation (9 / 45 sense, 0 / 45 antisense) are printed for the caption.

Reads the RNA-seq tables of bench/supp_loot_data.py (unchanged since 2026-11-24, independent of the release) and writes the rows it
draws to <out>/source_data_transcription/.
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_supp_loot_transcription.py
           [--tables bench/figures/paper_final_v2/fig_loot/source_data] [--out bench/figures/paper_final_v2/fig_loot]
"""
import argparse, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Polygon  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import paper_fonts as PF  # noqa: E402


PF.use_paper_font()
plt.rcParams.update({"axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "axes.spines.top": False, "axes.spines.right": False})
T = PF.TEXT_PT
MM, W, H = 1 / 25.4, 183.0, 51.0
INK, MUTED, GRID = "#222222", "#666666", "#DDDDDD"
LOOT, GENE, NULLC = "#7B1F5A", "#8C8C8C", "#B5B5B5"       # the colours of bench/plot_supp_loot.py


def gene(ax, x0, x1, y, h, color, direction, head):
    """a gene as a box with a pointed end (direction +1 = pointing right)"""
    hd = min(head, (x1 - x0) * 0.6)
    pts = ([(x0, y - h / 2), (x1 - hd, y - h / 2), (x1, y), (x1 - hd, y + h / 2), (x0, y + h / 2)] if direction > 0 else
           [(x1, y - h / 2), (x0 + hd, y - h / 2), (x0, y), (x0 + hd, y + h / 2), (x1, y + h / 2)])
    ax.add_patch(Polygon(pts, closed=True, fc=color, ec="none", zorder=3))


def load_tables(D):
    return dict(wp=pd.read_csv(f"{D}/supp_loot_e_wide_profile.csv"), wg=pd.read_csv(f"{D}/supp_loot_e_wide_genes.csv").fillna(""),
                rf=pd.read_csv(f"{D}/supp_loot_e_reference.csv").fillna(""), le=pd.read_csv(f"{D}/supp_loot_e_loci.csv"),
                en=pd.read_csv(f"{D}/supp_loot_e_enrichment.csv"))


def draw_transcription(fig, tb, box, X0=16.0, XW=104.0, BX=148.0, BW=24.0, xlabel="position from the LOOT 5' end (nt), LOOT reading to the right",
                       barlabel="mean read depth, same genome"):
    """draw the two parts into fig. box(l, b, w, h) maps mm (origin top left of the drawing region) to figure fractions;
    X0, XW = left and width (mm) of the depth + gene axes; BX, BW = left and width of the bar chart. Returns (rr, XL, exl, ex)."""
    wp, wg, rf, le = tb["wp"], tb["wg"], tb["rf"], tb["le"]
    ex = wg.locus.iloc[0]
    assert set(wp.locus) == {ex}, "the wide profile holds one locus"
    exl = le[le.locus == ex].iloc[0]
    XL = (int(wp.rel_pos.min()), int(wp.rel_pos.max()))
    no_antisense = int(wp.antisense.sum()) == 0                # the label "no read" is written only when it is true
    # depth by strand: the LOOT strand up, the other strand down
    ax = fig.add_axes(box(X0, 3, XW, 28))
    ax.fill_between(wp.rel_pos, 0, wp.sense, step="mid", color=LOOT, lw=0, zorder=2)
    ax.fill_between(wp.rel_pos, 0, -wp.antisense, step="mid", color=GENE, lw=0, zorder=2)
    ax.axhline(0, color=INK, lw=0.5, zorder=3)
    ym = float(wp.sense.max())
    ax.set_xlim(*XL); ax.set_ylim(-0.16 * ym, 1.08 * ym); ax.set_yticks([0, 100, 200]); ax.tick_params(axis="x", labelbottom=False, length=0)
    ax.set_ylabel("read depth"); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
    ax.text(exl.loot_length + 60, 0.52 * ym, "LOOT", ha="left", va="center", fontsize=T, fontweight="bold", color=LOOT)
    ax.text(XL[0] + 50, 0.86 * ym, "RNA reads on\nthe LOOT strand", ha="left", va="center", fontsize=T, color=LOOT)
    ax.text(XL[0] + 50, -0.09 * ym, "other strand: no read" if no_antisense else "other strand", ha="left", va="center", fontsize=T, color=MUTED)
    ax.text(XL[1], 0.86 * ym, "groundwater\nmetatranscriptomes,\nsix runs pooled", ha="right", va="center", fontsize=T, color=MUTED, linespacing=1.2)
    # the genes of the window; this axis carries the position scale
    ax = fig.add_axes(box(X0, 32.5, XW, 7.0)); ax.set_xlim(*XL); ax.set_ylim(-1.55, 1); ax.set_yticks([])
    for s_ in ("left", "top", "right"):
        ax.spines[s_].set_visible(False)
    ax.set_xlabel(xlabel)
    ax.set_xticks([-2000, -1000, 0, 1000, 2000]); ax.set_xticklabels(["-2,000", "-1,000", "0", "1,000", "2,000"])
    ax.plot(XL, [0, 0], color=INK, lw=0.5, zorder=1)
    for r in wg.itertuples():
        s_, e_ = max(r.rel_start, XL[0]), min(r.rel_end, XL[1])
        d_ = 1 if r.strand_relative_to_LOOT == "+" else -1
        cut = (d_ > 0 and r.rel_end > XL[1]) or (d_ < 0 and r.rel_start < XL[0])        # the pointed end lies outside the window
        gene(ax, s_ + 12, e_ - 12, 0, 1.3, LOOT if r.type == "LOOT" else GENE, d_, head=0.01 if cut else (60 if r.type == "LOOT" else 130))
    # the reference: mean depth of the RNAs of the same genome on their own strand, log axis
    CN = {"RNaseP_bact_a": "RNase P RNA", "tmRNA": "tmRNA", "Bacteria_small_SRP": "SRP RNA"}
    ctl = rf[rf.type == "ncRNA"].sort_values("sense_depth", ascending=False)
    rr = [(CN.get(r.name, r.name), r.sense_depth, NULLC) for r in ctl.itertuples()] + [("LOOT RNA", float(rf[rf.type == "LOOT"].sense_depth.iloc[0]), LOOT)]
    ax = fig.add_axes(box(BX, 7, BW, 3.6 * len(rr)))
    yy = np.arange(len(rr))
    v = np.array([x[1] for x in rr])
    assert (v >= 1).all(), "a bar below depth 1 has no place on this log axis"
    ax.barh(yy, np.log10(v), height=0.66, color=[x[2] for x in rr], edgecolor=INK, linewidth=0.3, zorder=2)
    for yi, x in zip(yy, v):
        ax.text(np.log10(x) + 0.12, yi, f"{x:,.0f}x", va="center", ha="left", fontsize=T, color=INK, clip_on=False)
    ax.set_yticks(yy); ax.set_yticklabels([x[0] for x in rr]); ax.set_ylim(len(rr) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 4); ax.set_xticks([0, 1, 2, 3, 4]); ax.set_xticklabels(["1", "10", "10$^2$", "10$^3$", "10$^4$"]); ax.tick_params(axis="x", pad=1.5)
    ax.set_xlabel(barlabel)
    return rr, XL, exl, ex


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--tables", default=f"{HERE}/figures/paper_final_v2/fig_loot/source_data")
    ap.add_argument("--out", default=f"{HERE}/figures/paper_final_v2/fig_loot")
    a = ap.parse_args()
    D, OUT, STEM = a.tables, a.out, "FigS_loot_transcription"
    SD = f"{OUT}/source_data_transcription"
    os.makedirs(SD, exist_ok=True)
    tb = load_tables(D)
    wp, wg, rf, en = tb["wp"], tb["wg"], tb["rf"], tb["en"]
    fig = plt.figure(figsize=(W * MM, H * MM))
    rr, XL, exl, ex = draw_transcription(fig, tb, lambda l, b, w, h: [l / W, 1 - (b + h) / H, w / W, h / H])
    sizes = PF.assert_text_sizes(fig, allowed=(T,))
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/{STEM}.{ext}", dpi=300)
    plt.close(fig)

    # source data: every value drawn (depth per position and strand, the genes, the RNAs of the bar chart) and the test quoted in the caption
    wp.to_csv(f"{SD}/{STEM}_source_data_depth.csv", index=False)
    wg.to_csv(f"{SD}/{STEM}_source_data_genes.csv", index=False)
    rf.to_csv(f"{SD}/{STEM}_source_data_reference_rnas.csv", index=False)
    en.to_csv(f"{SD}/{STEM}_source_data_loci_with_reads.csv", index=False)

    orf = wg[wg.type == "CDS"]
    lsr = rf[rf.role.astype(str).str.startswith("LSR")]
    gw = en[en.study == "groundwater"].set_index("strand")
    print("figure:", f"{OUT}/{STEM}.pdf", f"{OUT}/{STEM}.png", "| text sizes", sizes)
    print("source data:", SD)
    print("locus:", ex, exl.genome, exl.contig, f"{int(exl.start)}-{int(exl.end)} ({exl.strand})", f"{int(exl.loot_length)} nt", "| window", XL,
          "| sense max depth", int(wp.sense.max()), "| antisense bases", int(wp.antisense.sum()))
    print("reference:", "; ".join(f"{x[0]} {x[1]:.0f}x" for x in rr), "| ORFs of the window", len(orf), "max mean depth", float(orf.mean_depth_own_strand.max()),
          "| LSR gene", "; ".join(f"{r.sense_depth}x at {r.distance_to_example_bp:.0f} bp" for r in lsr.itertuples()))
    print("loci with reads (groundwater):", "; ".join(f"{k} {int(r.loci_with_reads)}/{int(r.loci)} expected {r.expected_from_intergenic_windows:.2f} "
                                                       f"P {r.p_poisson_binomial:.2g}" for k, r in gw.iterrows()))
