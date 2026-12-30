"""The benchmark figure of paper_final_v2: isolate pairs (recall and precision of insertions and deletions), Sacchari-3, HG002.

a, b  recall of insertions by insertion length and by allele fraction   (isolate pairs; the former f / g of Figure 1)
c, d  precision of the insertion calls behind a / b                      (isolate pairs; an insertion call = an INS
      record of >= 500 bp; replacement records are not counted, shuai 2026-12-05; a point needs >= 10 calls)
e, f  recall of deletions by deletion length and by allele fraction      (the same pairs, depth, allele fractions)
g, h  precision of the deletion calls behind e / f                       (a deletion call = a DEL record of >= 500 bp;
      replacement records are not counted; a point needs >= 10 calls)
i     Sacchari-3: the 17 manually curated sequences of one metagenome x caller (bench/sacchari3_tools_compare.py
      and bench/plot_sacchari3.py write the table given as --sacchari; on the original contig).
j, k  HG002: recall against precision per caller (GIAB Tier1 v0.6, truvari --pick multi) on the development
      chromosomes and on the held-out one. With --hg002-summary the numbers are read from the summary.tsv of
      bench/run_hg002_score.sh (branch dev_hg002_v2) for one run folder: the pooled rows DEV and HELDOUT of the
      Tier1 truth, caller `findel` = records that are not BND, LOWER_BOUND or REFINE_INCONSISTENT. Without it, the
      table of bench/plot_fig1_supp.py (the Mac runs of 2026-09-29 and 2026-10-03, chr20-22 and chr19).

Nothing is computed here that the two older scripts do not compute: the recall tables are bench/plot_fig1.py
`benchmark` (sv_type INS or DEL), the precision tables, the HG002 table, the Sacchari-3 rows and the drawing functions
are bench/plot_fig1_supp.py's. The figure carries labels only; the legend is README.md of the output folder.

Style: since 2026-12-09 the figure follows the paper text style (bench/paper_fonts.py): Arial, every text 7 pt, panel
letters 9 pt bold. plot_fig1.py / plot_fig1_supp.py hard-code smaller sizes (5 to 6.5 pt) in their drawing functions;
they are not edited: here `_unify_text` sets every drawn text of the figure to 7 pt after drawing (letters stay 9 pt).

--panels pairs draws only a-h (the isolate-pair panels) at today's sizes and positions, reads no Sacchari-3 or HG002
input and writes no source data of i-k; --figure-name sets the file stem (default Fig_benchmark), --pairs-width the page
width of that mode (default 183 mm, the a-h block itself is 85 mm wide). --pairs-layout 2x4 (with --panels pairs) puts
the eight panels in two rows of four, a-d the insertions and e-h the deletions (recall by length, recall by allele
fraction, precision by length, precision by allele fraction), one caller key in one line above them, on a 183 x 83 mm
page; the default 4x2 is the block of the full figure. The script writes no README / COMMAND text and no platform
name: the platform (HiFi, Nanopore) is only in the --eval folder the caller gives.

Usage (env sv_bench, about 30 s):
  python bench/plot_fig_benchmark.py --tool-name Finddel --out-dir bench/figures/paper_final_v2/fig_benchmark
  python bench/plot_fig_benchmark.py --panels pairs --figure-name Fig_benchmark_ont --eval <eval folder> --out-dir <out>
  python bench/plot_fig_benchmark.py --panels pairs --pairs-layout 2x4 --figure-name Fig_benchmark_ont --eval <eval folder> --out-dir <out>
"""
from __future__ import annotations

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_fig1 import CALLERS, GRID, MUTED, MM, SIZE_BINS, benchmark, draw_benchmark  # noqa: E402
import paper_fonts as PF  # noqa: E402
from plot_fig1_supp import (HG002, HG002_SETS, RC, draw_hg002, draw_precision, insertion_calls,  # noqa: E402
                            precision_table, sacchari_rows)

W, H = 183.0, 136.0                              # mm
KEY_OFFSET = -93.2                               # the key of the Sacchari-3 fills, mm below the top edge
HG002_SOURCE = "docs/BENCH.md (Mac runs 2026-09-29 chr20-22, 2026-10-03 chr19; truvari --pick multi)"


HG002_CALLER = {"findel": "Finddel_anyfilter", "finddel": "Finddel_anyfilter", "sniffles2": "sniffles2",
                "sniffles2_besteffort": "sniffles2_besteffort", "cutesv": "cuteSV", "svim": "SVIM"}


def hg002_from_summary(path: str, dev_label: str, heldout_label: str):
    """The HG002 table from the scorer's summary.tsv: Tier1, truvari --pick multi, the pooled rows of the development
    and of the held-out chromosomes (chrom = DEV / HELDOUT). Returns the frame of the figure (set, truth_events, arm,
    TP, FN, FP, recall, precision) and the two (set name, panel title) pairs."""
    import pandas as pd
    t = pd.read_csv(path, sep="\t", dtype=str)
    t = t[(t.truth == "tier1") & (t.pick == "multi") & t.chrom.isin(["DEV", "HELDOUT"]) & t.caller.isin(HG002_CALLER)]
    rows = []
    for r in t.itertuples():
        tp, fn, fp = int(r.TP), int(r.FN), int(r.FP)
        rows.append((dev_label if r.chrom == "DEV" else heldout_label, tp + fn, HG002_CALLER[r.caller], tp, fn, fp,
                     round(tp / (tp + fn), 4), round(tp / (tp + fp), 4)))
    hg = pd.DataFrame(rows, columns=["set", "truth_events", "arm", "TP", "FN", "FP", "recall", "precision"])
    missing = [(s_, a_) for s_ in (dev_label, heldout_label) for a_ in set(HG002_CALLER.values())
               if not ((hg.set == s_) & (hg.arm == a_)).any()]
    if missing:
        raise SystemExit(f"{path}: no Tier1 --pick multi row for {missing}")
    return hg, ((dev_label, f"HG002, {dev_label.replace('-', '–')}"), (heldout_label, f"HG002, {heldout_label} (held out)"))


def _unify_text(fig):
    """Every text of the figure to PF.TEXT_PT (helpers hard-code 5 to 6.5 pt); the 9 pt panel letters stay."""
    import matplotlib.text
    fig.canvas.draw()
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_text().strip() and round(float(t.get_fontsize()), 2) != PF.LETTER_PT:
            t.set_fontsize(PF.TEXT_PT)
        t.set_fontfamily(PF.FAMILY)


def draw_sacchari(ax, head, rows, ox, top, letter, tool_name="Finddel", key_y=3.0):
    """Local copy of plot_fig1_supp.draw_sacchari for 7 pt text: wider cells (10.2 mm, the column heads Finddel and
    Sniffles2 touched at 9.6 mm), 7 pt everywhere, the key one line lower. Same rows, fills, hatches and counts."""
    from matplotlib.colors import to_rgb
    from matplotlib.patches import FancyBboxPatch
    head(ox, top - 1.0, letter, "Sacchari-3, curated sequences")
    cw, chh, x0, ytop = 10.2, 3.95, ox + 37.0, top - 15.5
    T = PF.TEXT_PT
    for j, (arm, label, col, *_r) in enumerate(CALLERS):
        label = tool_name if arm.startswith("Finddel") else label
        ax.text(x0 + (j + 0.5) * cw, ytop + 1.3, label.replace(" ", "\n"), ha="center", va="bottom", fontsize=T, linespacing=1.05)
    ax.text(x0 - 29.5, ytop + 1.3, "site", ha="right", va="bottom", fontsize=T, color=MUTED)
    ax.text(x0 - 1.8, ytop + 1.3, "length", ha="right", va="bottom", fontsize=T, color=MUTED)
    for i, q in enumerate(rows):
        y = ytop - (i + 1) * chh
        ax.text(x0 - 1.8, y + chh / 2, f"{q['length_bp'] / 1000:.1f} kb", ha="right", va="center", fontsize=T)
        ax.text(x0 - 12.2, y + chh / 2, q["curated_class"].replace("INS tail", "INS, one side"), ha="right", va="center",
                fontsize=T, color=MUTED)
        ax.text(x0 - 29.5, y + chh / 2, f"{q['site_kb']} kb", ha="right", va="center", fontsize=T, color=MUTED)
        for j, (arm, label, col, *_r) in enumerate(CALLERS):
            lv = q[arm]
            tint = tuple(0.62 + 0.38 * c for c in to_rgb(col))
            fc = {"min_support_2": col, "min_support_1": tint, "partial": "white", "none": "white"}[lv]
            ec = {"partial": col, "none": GRID}.get(lv, "none")
            ax.add_patch(FancyBboxPatch((x0 + j * cw + 0.35, y + 0.3), cw - 0.7, chh - 0.6,
                                        boxstyle="round,pad=0,rounding_size=0.5", fc=fc, lw=0 if ec == "none" else 0.5,
                                        ec=ec, hatch="/////" if lv == "partial" else None))
    ybot = ytop - len(rows) * chh
    for j, (arm, *_r) in enumerate(CALLERS):
        n1 = sum(q[arm] in ("min_support_2", "min_support_1") for q in rows); n2 = sum(q[arm] == "min_support_2" for q in rows)
        ax.text(x0 + (j + 0.5) * cw, ybot - 1.2, f"{n1}", ha="center", va="top", fontsize=T, fontweight="bold")
        ax.text(x0 + (j + 0.5) * cw, ybot - 4.4, f"{n2}", ha="center", va="top", fontsize=T, color=MUTED)
    ax.text(x0 - 1.8, ybot - 1.2, f"reported, of {len(rows)}", ha="right", va="top", fontsize=T)
    ax.text(x0 - 1.8, ybot - 4.4, "with ≥ 2 reads", ha="right", va="top", fontsize=T, color=MUTED)
    kx, ky = ox + 9.0, key_y
    for lab, fc, hatch in (("≥ 2 reads", "#555555", None), ("1 read", "#C4C4C4", None), ("part of the sequence", "white", "/////")):
        ax.add_patch(FancyBboxPatch((kx, ky), 3.2, 2.4, boxstyle="round,pad=0,rounding_size=0.4", fc=fc,
                                    ec="#555555" if hatch else "none", lw=0.5 if hatch else 0, hatch=hatch))
        ax.text(kx + 4.2, ky + 1.2, lab, va="center", fontsize=T)
        kx += 6.5 + 1.45 * len(lab)


def _axis(lo: float, hi: float, grid: float, step: float):
    """Limits on a `grid` that hold [lo, hi] with a margin, and the ticks every `step` inside them."""
    import math
    a = math.floor((lo - 0.4 * step) / grid + 1e-9) * grid
    b = math.ceil((hi + 0.4 * step) / grid - 1e-9) * grid
    ticks = [round(k * step, 4) for k in range(math.ceil(a / step - 1e-9), math.floor(b / step + 1e-9) + 1)]
    return (round(a, 4), round(b, 4)), ticks


def plot(eval_dir: str, sacchari_csv: str, out_dir: str, depth: float, min_af: float, af_min_size: int, tool_name: str,
         hg002_summary: str = "", hg002_source: str = "", hg002_dev: str = "chr20-22", hg002_heldout: str = "chr18",
         panels: str = "all", figure_name: str = "Fig_benchmark", pairs_width: float = W, pairs_layout: str = "4x2"):
    full = panels == "all"
    wide = pairs_layout == "2x4"                      # a-h in two rows of four (only without the right column)
    assert not (full and wide), "--pairs-layout 2x4 needs --panels pairs"
    W_ = W if full else pairs_width                   # page width, mm (panel positions are absolute mm from the left)
    PW2, PH2, GAP2 = 32.0, 22.5, 16.0                 # 2x4: panel size, and the gap between the two rows of axes
    H_ = 12.5 + PH2 + GAP2 + PH2 + 9.5 if wide else H  # page height, mm
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    plt.rcParams.update(RC)
    PF.use_paper_font()
    src = os.path.join(out_dir, "source_data"); os.makedirs(src, exist_ok=True)

    # ---- data, each table written as source data
    rec_size, rec_af, n_pairs, n_events = benchmark(eval_dir, depth, af_min_size, min_af)
    rec_size.to_csv(os.path.join(src, "recall_by_insertion_length.csv"), index=False)
    rec_af.to_csv(os.path.join(src, "recall_by_allele_fraction.csv"), index=False)
    calls = insertion_calls(eval_dir, depth, min_af, with_rep=False)
    pre_size, pre_af = precision_table(calls, "size_bin"), precision_table(calls, "a")
    pre_size.to_csv(os.path.join(src, "precision_by_insertion_length.csv"), index=False)
    pre_af.to_csv(os.path.join(src, "precision_by_allele_fraction.csv"), index=False)
    drec_size, drec_af, _np, n_del = benchmark(eval_dir, depth, af_min_size, min_af, sv_type="DEL")
    drec_size.to_csv(os.path.join(src, "deletion_recall_by_length.csv"), index=False)
    drec_af.to_csv(os.path.join(src, "deletion_recall_by_allele_fraction.csv"), index=False)
    dcalls = insertion_calls(eval_dir, depth, min_af, sv_type="DEL", with_rep=False)
    dpre_size, dpre_af = precision_table(dcalls, "size_bin"), precision_table(dcalls, "a")
    dpre_size.to_csv(os.path.join(src, "deletion_precision_by_length.csv"), index=False)
    dpre_af.to_csv(os.path.join(src, "deletion_precision_by_allele_fraction.csv"), index=False)
    drawn = pd.concat([dpre_size[dpre_size.drawn == 1].precision, dpre_af[dpre_af.drawn == 1].precision])
    dylim = (0.5, 1.0) if drawn.min() >= 0.5 else (0.0, 1.0)     # clip_on=False: no drawn value may leave its axes
    idrawn = pd.concat([pre_size[pre_size.drawn == 1].precision, pre_af[pre_af.drawn == 1].precision])
    iylim = (0.5, 1.0) if not (idrawn.min() < 0.5) else (0.0, 1.0)   # same rule for the insertion panels (0.5 to 1 as before when it holds)
    if full:
        if hg002_summary:
            hg, hg_sets = hg002_from_summary(hg002_summary, hg002_dev, hg002_heldout)
            (hx0, hx1), hxt = _axis(hg.recall.min(), hg.recall.max(), 0.005, 0.02)
            (hy0, hy1), hyt = _axis(hg.precision.min(), hg.precision.max(), 0.025, 0.05)
            hg_axes = dict(sets=hg_sets, xlim=(hx0, hx1), ylim=(hy0, hy1), xticks=hxt, yticks=hyt)
        else:
            hg = pd.DataFrame(HG002, columns=["set", "truth_events", "arm", "recall", "precision"])
            hg_axes = dict(sets=HG002_SETS)
        hg["f1"] = (2 * hg.recall * hg.precision / (hg.recall + hg.precision)).round(4)
        hg["source"] = hg002_source or (hg002_summary if hg002_summary else HG002_SOURCE)
        hg.to_csv(os.path.join(src, "hg002.csv"), index=False)
        rows = sacchari_rows(sacchari_csv)
        pd.DataFrame(rows).to_csv(os.path.join(src, "sacchari3_sequences.csv"), index=False)

    fig = plt.figure(figsize=(W_ * MM, H_ * MM))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W_); ax.set_ylim(0, H_); ax.axis("off")      # 1 unit = 1 mm

    def head(x, y, letter, title=""):
        ax.text(x, y, letter, fontsize=9, fontweight="bold", va="top", ha="left")
        if title:
            ax.text(x + 4.2, y - 0.25, title, fontsize=PF.TEXT_PT, va="top", ha="left")

    def axes(x, y, w, h):
        return fig.add_axes([x / W_, y / H_, w / W_, h / H_])

    def draw_pairs_wide():
        """a-h in two rows of four: row 1 the insertions, row 2 the deletions; in a row recall by length, recall by
        allele fraction, precision by length, precision by allele fraction. Every panel keeps its x tick labels and
        its x label (no axis is shared); the caller key is one line above row 1."""
        xs = (14.0, 56.5, 103.5, 146.0)           # left edges; the 1st and 3rd carry a y label and its tick labels
        lx = (1.0, xs[1] - 5.5, xs[2] - 13.0, xs[3] - 5.5)
        rows_ = ((H_ - 12.5 - PH2, "abcd", "Isolate pairs, insertions", "insertion length (kb)", rec_size, rec_af,
                  pre_size, pre_af, iylim),
                 (H_ - 12.5 - PH2 - GAP2 - PH2, "efgh", "Isolate pairs, deletions", "deletion length (kb)", drec_size,
                  drec_af, dpre_size, dpre_af, dylim))
        for py, let, title, xlabel, r_size, r_af, p_size, p_af, ylim in rows_:
            ly = py + PH2 + 4.0                    # letter line, as above the precision rows of the 4x2 block
            axa, _axb, _afs = draw_benchmark(fig, head, r_size, r_af, "even", tool_name, W_, H_, (xs[0], py, PW2, PH2),
                                             (xs[1], py, PW2, PH2), ((lx[0], ly, let[0]), (lx[1], ly, let[1])), (0, 0),
                                             xlabel=xlabel, legend=False)
            ax.text(lx[0] + 4.2, ly - 0.25, title, fontsize=PF.TEXT_PT, va="top", ha="left")
            draw_precision(fig, axes, head, p_size, p_af, W_, H_, xs[2], xs[3], PW2, py, PH2,
                           ((lx[2], ly, let[2]), (lx[3], ly, let[3])), legend_y=None, tool_name=tool_name,
                           xlabel=xlabel, ylim=ylim)
            if let == "abcd":                      # the key: the callers in the order of CALLERS, one line
                hs, ls_ = axa.get_legend_handles_labels()
                fig.legend(hs, ls_, loc="lower center", ncol=len(hs), frameon=False,
                           bbox_to_anchor=((xs[0] + xs[3] + PW2) / 2 / W_, (ly + 2.2) / H_), handlelength=2.3,
                           columnspacing=1.6, handletextpad=0.5, borderaxespad=0)

    # ---- left block, 2 columns x 4 rows (top down: insertion recall, insertion precision, deletion recall, deletion
    # precision); the caller key above the first row. The matrix of the right column hangs from the top edge, the two
    # HG002 panels sit below its key with their bottoms on the bottom of row 4.
    if wide:
        draw_pairs_wide()
    else:
        pw, xa, xb, ph = 30.0, 14.0, 54.5, 21.0
        GAP = 16.0                                    # between the axes of rows 2 and 3 (tick labels, x label, letter line)
        py_r1 = H - 12.5 - ph                          # bottoms of the four rows
        py_p1 = py_r1 - 28.0
        py_r2 = py_p1 - GAP - ph
        py_p2 = py_r2 - 28.0
        axr1, axr2, _afs = draw_benchmark(fig, head, rec_size, rec_af, "even", tool_name, W_, H, (xa, py_r1, pw, ph),
                                    (xb, py_r1, pw, ph), ((1.0, H - 1.0, "a"), (xb - 5.5, H - 1.0, "b")),
                                    ((xa + xb + pw) / 2, py_r1 + ph + 1.4))
        for a_ in (axr1, axr2):                       # a recall row shares its x axes with the precision row below
            a_.set_xlabel(""); a_.set_xticklabels([])
        ax.text(5.2, H - 1.25, "Isolate pairs, insertions", fontsize=PF.TEXT_PT, va="top", ha="left")
        draw_precision(fig, axes, head, pre_size, pre_af, W_, H, xa, xb, pw, py_p1, ph,
                       ((1.0, py_p1 + ph + 4.0, "c"), (xb - 5.5, py_p1 + ph + 4.0, "d")), legend_y=None, tool_name=tool_name, ylim=iylim)
        ytop2 = py_r2 + ph + 4.0                       # letter line of row 3, as the letters of the precision rows
        axd1, axd2, _afs = draw_benchmark(fig, head, drec_size, drec_af, "even", tool_name, W_, H, (xa, py_r2, pw, ph),
                                    (xb, py_r2, pw, ph), ((1.0, ytop2, "e"), (xb - 5.5, ytop2, "f")),
                                    (0, 0), xlabel="deletion length (kb)", legend=False)
        for a_ in (axd1, axd2):
            a_.set_xlabel(""); a_.set_xticklabels([])
        ax.text(5.2, ytop2 - 0.25, "Isolate pairs, deletions", fontsize=PF.TEXT_PT, va="top", ha="left")
        draw_precision(fig, axes, head, dpre_size, dpre_af, W_, H, xa, xb, pw, py_p2, ph,
                       ((1.0, py_p2 + ph + 4.0, "g"), (xb - 5.5, py_p2 + ph + 4.0, "h")), legend_y=None, tool_name=tool_name,
                       xlabel="deletion length (kb)", ylim=dylim)

    # ---- right column: the Sacchari-3 matrix, its key, the two HG002 panels
    if full:
        draw_sacchari(ax, head, rows, 92.0, H, "i", tool_name=tool_name, key_y=KEY_OFFSET + H)
        draw_hg002(axes, head, hg, (106.0, 147.5), py_p2, 22.5, pw, ((92.0, "j"), (147.5 - 5.5, "k")), **hg_axes)

    for a_ in fig.axes:
        for t_ in a_.texts:
            if t_.get_text().endswith(" events"):
                t_.set_y(0.93); t_.set_va("top")
    _unify_text(fig)
    PF.assert_text_sizes(fig)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out_dir, f"{figure_name}.{ext}"), dpi=400)
    plt.close(fig)
    print("figure:", os.path.join(out_dir, f"{figure_name}.pdf"))
    print(f"isolate pairs: {n_pairs} pairs, {n_events} core insertions, depth {depth:g}, allele fraction >= {min_af:g}")
    print(f"deletions: {n_del} core events, {len(dcalls)} calls; deletion precision axis {dylim}")
    tot = calls.groupby("arm").agg(calls=("tp", "size"), TP=("tp", "sum"))
    for arm, label, *_ in CALLERS:
        label = tool_name if arm.startswith("Finddel") else label
        r_ = rec_size[rec_size.arm == arm].set_index("size_bin").recall
        line = (f"  {label:17s} recall by length " + " ".join(f"{lab}:{r_[b]:.3f}" for b, lab in SIZE_BINS if b in r_.index) +
                f" | precision all {tot.TP[arm] / tot.calls[arm]:.3f} (n {tot.calls[arm]})" if arm in tot.index else f"  {label:17s} no calls")
        if full:
            g = hg[hg.arm == arm].set_index("set")
            line += (" | HG002 " + " ".join(f"{k} {g.recall[k]:.3f}/{g.precision[k]:.3f}" for k in g.index) +
                     " | Sacchari-3 " + " ".join(f"{k}:{sum(q[arm] == k for q in rows)}" for k in
                                                 ("min_support_2", "min_support_1", "partial", "none")))
        print(line)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--eval", default="/groups/banfield/projects/multienv/findel/sim/iso_pair_v1/cases_M195_2cccb49/eval_clean")
    ap.add_argument("--sacchari", default="/groups/banfield/projects/multienv/findel/bench/figures/paper/fig5_sacchari3/"
                                          "sacchari3_sequences_source_data.csv")
    ap.add_argument("--out-dir", default="bench/figures/paper_final_v2/fig_benchmark")
    ap.add_argument("--depth", type=float, default=30.0)
    ap.add_argument("--min-af", type=float, default=0.1, help="allele fractions >= this (the grid also has 0.05)")
    ap.add_argument("--af-min-size", type=int, default=500, help="panel b: insertions of at least this length (bp)")
    ap.add_argument("--tool-name", default="Finddel", help="label of the tool's own curve, points and matrix column")
    ap.add_argument("--hg002-summary", default="", help="summary.tsv of bench/run_hg002_score.sh for the run whose "
                    "pooled Tier1 rows (DEV, HELDOUT) are panels j, k; default: the Mac table of plot_fig1_supp.py")
    ap.add_argument("--hg002-source", default="", help="provenance written into source_data/hg002.csv")
    ap.add_argument("--hg002-dev", default="chr20-22", help="name of the development set (panel j)")
    ap.add_argument("--hg002-heldout", default="chr18", help="name of the held-out set (panel k)")
    ap.add_argument("--panels", choices=("all", "pairs"), default="all",
                    help="all = a-k; pairs = only a-h (no Sacchari-3 / HG002 input read, no source data of i-k)")
    ap.add_argument("--figure-name", default="Fig_benchmark", help="file stem of the .pdf / .png")
    ap.add_argument("--pairs-width", type=float, default=W, help="page width (mm) with --panels pairs; panels keep their "
                    "positions from the left edge (the a-h block ends at 84.5 mm)")
    ap.add_argument("--pairs-layout", choices=("4x2", "2x4"), default="4x2",
                    help="with --panels pairs: 4x2 = the block of the full figure (four rows of two panels); 2x4 = two "
                    "rows of four (a-d insertions, e-h deletions) on a 183 mm page")
    a = ap.parse_args()
    plot(a.eval, a.sacchari, a.out_dir, a.depth, a.min_af, a.af_min_size, a.tool_name, a.hg002_summary, a.hg002_source,
         a.hg002_dev, a.hg002_heldout, a.panels, a.figure_name, a.pairs_width, a.pairs_layout)
