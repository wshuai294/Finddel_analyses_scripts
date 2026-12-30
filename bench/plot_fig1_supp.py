"""Supplementary figure of Figure 1 (real data only), one figure in the style of bench/plot_fig1.py.

a, b  precision of the insertion calls behind Fig 1f / 1g (isolate pairs, depth 30, allele fraction >= 0.1): by
      insertion length and by allele fraction. An insertion call = an INS record, or a Finddel REP record whose inserted
      side (INFO INSLEN) is >= 500 bp; precision = TP / (TP + FALSE) with the classes of bench/summarize_pairs.py
      (records in unalignable zones or carried only by background reads are in neither).
c     Sacchari-3: the 17 manually curated sequences of one metagenome x caller (bench/sacchari3_tools_compare.py).
d, e  HG002 chr20-22 and chr19 (held out) against GIAB Tier1 v0.6: recall and precision per caller (truvari, pick
      multi). The HG002 numbers are the tables of docs/BENCH.md (runs of 2026-09-29 / 2026-10-03 on the Mac; the
      result folders are not on the cluster), written out as source data with their provenance.

Usage (env sv_bench):
  python bench/plot_fig1_supp.py --out-dir bench/figures/paper_final/fig1_method_benchmark
"""
from __future__ import annotations

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_fig1 import CALLERS, GRID, INK, MM, MUTED, SIZE_BINS  # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf, normalize_frame

MIN_CALLS = 10                                   # a precision point is drawn only from at least this many calls
RC = {"font.size": 6.5, "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
      "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans", "axes.linewidth": 0.5,
      "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.2, "ytick.major.size": 2.2,
      "hatch.linewidth": 0.5, "axes.spines.top": False, "axes.spines.right": False, "text.color": INK,
      "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK}

# HG002 against GIAB HG002 SVs Tier1 v0.6 (GRCh37), GIAB HiFi 15+20 kb reads at 30x, truvari --pick multi, events
# >= 50 bp inside the Tier1 bed. Transcribed from docs/BENCH.md: chr20-22 pooled = "HG002 chr20-22 after M67 + M68"
# (Finddel, code of 2026-09-29) and "Pooled chr20 + 21 + 22 (629 truth events, pick multi)" (competitors, unchanged
# VCFs); chr19 = "HG002 chr19 held out, rerun at HEAD" (code f341e60 of 2026-10-03).
HG002 = [  # (set, truth events, caller arm, recall, precision)
    ("chr20-22", 629, "Finddel_anyfilter", 0.9825, 0.9307), ("chr20-22", 629, "sniffles2", 0.956, 0.920),
    ("chr20-22", 629, "sniffles2_besteffort", 0.960, 0.903), ("chr20-22", 629, "cuteSV", 0.946, 0.911),
    ("chr20-22", 629, "SVIM", 0.949, 0.790),
    ("chr19", 325, "Finddel_anyfilter", 0.9662, 0.9297), ("chr19", 325, "sniffles2", 0.9446, 0.9251),
    ("chr19", 325, "sniffles2_besteffort", 0.9662, 0.9073), ("chr19", 325, "cuteSV", 0.9569, 0.8937),
    ("chr19", 325, "SVIM", 0.9354, 0.8243)]
SACCHARI_ARM = {"Finddel_anyfilter": "Finddel_id0.98", "sniffles2": "sniffles2", "sniffles2_besteffort": "sniffles2_besteffort",
                "cuteSV": "cuteSV", "SVIM": "SVIM"}


def kb_bin(s: float) -> str:
    return "0.5-2kb" if s < 2000 else "2-10kb" if s < 10000 else "10-50kb" if s < 50000 else ">=50kb"


def marker_style(arm, col, mk, ms_main, ms):
    open_ = arm == "sniffles2_besteffort"
    return dict(color=col, marker=mk, ms=ms_main if arm.startswith("Finddel") else ms, mfc="white" if open_ else col,
                mec=col if open_ else "white", mew=0.8 if open_ else 0.5, zorder=4 if arm.startswith("Finddel") else 3,
                clip_on=False)


# ------------------------------------------------------------------------------------------------ a, b: precision
def insertion_calls(eval_dir: str, depth: float, min_af: float, sv_type: str = "INS", with_rep: bool = True):
    """One row per insertion call (class TP or FALSE) of the depth arm: INS records and REP records with INSLEN >= 500.
    sv_type="DEL": one row per deletion call = a DEL record of size >= 500 or a REP record whose deleted span
    (end - pos + 1, 1-based closed; the table's REP size is end - pos) is >= 500; column ins_len then holds that length.
    with_rep=False (shuai 2026-12-05, the benchmark figure): the records of `sv_type` only, no REP record: the truth
    of the isolate pairs holds insertions and deletions, a replacement record has no truth row to be judged against."""
    import pandas as pd
    r = normalize_frame(pd.read_csv(os.path.join(eval_dir, "records.tsv"), sep="\t", low_memory=False))
    r = r[r.depth.eq(depth) & r.bg.eq(0) & (r.a >= min_af - 1e-9) & r["class"].isin(["TP", "FALSE"]) &
          r.type.isin([sv_type, "REP"] if with_rep else [sv_type])].copy()
    r["ins_len"] = r["size"].astype(float)
    if sv_type == "DEL":
        r["ins_len"] = (r["end"] - r["pos"] + 1).astype(float).where(r.type.eq("REP"), r["size"].astype(float))
        r = r[r.ins_len >= 500].copy()
        r["size_bin"] = r.ins_len.map(kb_bin)
        r["tp"] = r["class"].eq("TP")
        return r
    cases = os.path.dirname(os.path.abspath(eval_dir))
    rep = r[r.type.eq("REP")]
    for case, g in rep.groupby("case"):          # the inserted length of a replacement is in the VCF, not the table
        want, got = set(g.id), {}
        with open(find_vcf(os.path.join(cases, case, "sim"))) as fh:
            for line in fh:
                if line[0] == "#":
                    continue
                f = line.split("\t", 8)
                if f[2] in want:
                    got[f[2]] = float(next(x[7:] for x in f[7].split(";") if x.startswith("INSLEN=")))
        assert want == set(got), (case, want - set(got))
        r.loc[g.index, "ins_len"] = [got[i] for i in g.id]
    r = r[r.ins_len >= 500].copy()
    r["size_bin"] = r.ins_len.map(kb_bin)
    r["tp"] = r["class"].eq("TP")
    return r


def precision_table(r, key):
    t = r.groupby(["arm", key]).agg(calls=("tp", "size"), TP=("tp", "sum")).reset_index()
    t["FALSE"] = t.calls - t.TP
    t["precision"] = (t.TP / t.calls).round(4)
    t["drawn"] = (t.calls >= MIN_CALLS).astype(int)
    return t


# ------------------------------------------------------------------------------- drawing, shared with other figures
def sacchari_rows(sacchari_csv: str) -> list:
    """One dict per curated Sacchari-3 sequence: site, class, length, name and per caller arm the level reported
    (min_support_2 / min_support_1 = verbatim with >= 2 reads / with one read, partial, none)."""
    import pandas as pd
    s = normalize_frame(pd.read_csv(sacchari_csv))
    s = s[(s.curated_class != "reference copy") & s.caller.isin(SACCHARI_ARM.values())].copy()
    seqs = s.drop_duplicates("manual_name").sort_values(["site_kb", "manual_len"], ascending=[True, False])
    stat = {(c, n, m): st for c, n, m, st in zip(s.caller, s.manual_name, s.min_support, s.status)}

    def level(caller, name):
        if stat.get((caller, name, 2)) == "verbatim":
            return "min_support_2"
        return {"verbatim": "min_support_1", "partial": "partial"}.get(stat.get((caller, name, 1)), "none")
    return [dict(site_kb=q.site_kb, curated_class=q.curated_class, length_bp=q.manual_len, sequence=q.manual_name,
                 **{arm: level(SACCHARI_ARM[arm], q.manual_name) for arm, *_ in CALLERS}) for q in seqs.itertuples()]


def draw_precision(fig, axes, head, by_size, by_af, W, H, xa, xb, pw, py, ph, letters, legend_y=None,
                   tool_name: str = "Finddel", xlabel: str = "insertion length (kb)", ylim=(0.5, 1.0)):
    """Precision by insertion length (axes at xa) and by allele fraction (at xb); all positions in mm of a W x H
    figure. letters = ((x, y, letter), (x, y, letter)); legend_y = bottom of the caller key, None = no key."""
    axa, axb = axes(xa, py, pw, ph), axes(xb, py, pw, ph)
    for x, y, letter in letters:
        head(x, y, letter)
    afs = sorted(by_af.a.unique())
    for arm, label, col, mk, ls in CALLERS:
        st = dict(ls=ls, lw=1.6 if arm.startswith("Finddel") else 1.0, solid_capstyle="round", **marker_style(arm, col, mk, 4.2, 3.4))
        s_ = by_size[(by_size.arm == arm) & (by_size.drawn == 1)].set_index("size_bin").precision
        xs = [i for i, (b, _) in enumerate(SIZE_BINS) if b in s_.index]
        axa.plot(xs, [s_[SIZE_BINS[i][0]] for i in xs], label=tool_name if arm.startswith("Finddel") else label, **st)
        t_ = by_af[(by_af.arm == arm) & (by_af.drawn == 1)].set_index("a").precision
        xs = [i for i, a in enumerate(afs) if a in t_.index]
        axb.plot(xs, [t_[afs[i]] for i in xs], **st)
    axa.set_xticks(range(len(SIZE_BINS))); axa.set_xticklabels([lab for _, lab in SIZE_BINS])
    axa.set_xlim(-0.25, len(SIZE_BINS) - 0.75); axa.set_xlabel(xlabel); axa.set_ylabel("precision")
    axb.set_xticks(range(len(afs))); axb.set_xticklabels([f"{a:g}" for a in afs])
    axb.set_xlim(-0.25, len(afs) - 0.75); axb.set_xlabel("allele fraction")
    for a_ in (axa, axb):
        a_.set_ylim(*ylim); a_.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0] if ylim[0] == 0.5 else [0, 0.25, 0.5, 0.75, 1.0])
        a_.tick_params(axis="both", pad=1.8); a_.grid(axis="y", lw=0.4, color=GRID); a_.set_axisbelow(True)
    axa.set_yticklabels(["0.5", "0.6", "0.7", "0.8", "0.9", "1"] if ylim[0] == 0.5 else ["0", "0.25", "0.5", "0.75", "1"]); axb.set_yticklabels([])
    if legend_y is not None:
        hs, ls_ = axa.get_legend_handles_labels()    # one key for the callers of every panel
        order_ = [0, 3, 1, 4, 2]                     # column-wise fill -> row 1: Finddel, Sniffles2, Sniffles2 mosaic
        fig.legend([hs[i] for i in order_], [ls_[i] for i in order_], loc="lower center", ncol=3, frameon=False,
                   bbox_to_anchor=((xa + xb + pw) / 2 / W, legend_y / H), handlelength=2.3, columnspacing=1.2,
                   handletextpad=0.5, labelspacing=0.35, borderaxespad=0)
    return axa, axb


HG002_SETS = (("chr20-22", "HG002, chr20–22"), ("chr19", "HG002, chr19 (held out)"))


def draw_hg002(axes, head, hg, xs, py, ph, pw, letters, sets=HG002_SETS, xlim=(0.925, 0.99), ylim=(0.775, 0.95),
               xticks=(0.93, 0.95, 0.97, 0.99), yticks=(0.80, 0.85, 0.90, 0.95)):
    """HG002, recall against precision, one panel per set (`sets` = (name in hg.set, title), by default chr20-22 and
    chr19 held out) at xs; letters = ((head x, letter), (head x, letter)); the first panel carries the y label. The
    axis limits and ticks are the caller's when the numbers are not the Mac table's."""
    for k, ((name, title), x, (hx, letter)) in enumerate(zip(sets, xs, letters)):
        a_ = axes(x, py, pw, ph)
        head(hx, py + ph + 6.4, letter, title)
        g = hg[hg.set == name].set_index("arm")
        for arm, label, col, mk, ls in CALLERS:
            a_.plot(g.recall[arm], g.precision[arm], ls="none", **marker_style(arm, col, mk, 5.6, 4.6))
        a_.set_xlim(*xlim); a_.set_ylim(*ylim)
        a_.set_xticks(list(xticks)); a_.set_yticks(list(yticks))
        a_.set_xlabel("recall"); a_.tick_params(axis="both", pad=1.8)
        a_.grid(lw=0.4, color=GRID); a_.set_axisbelow(True)
        a_.text(0.96, 0.05, f"{int(g.truth_events.iloc[0])} events", transform=a_.transAxes, fontsize=5.5, color=MUTED,
                ha="right")
        if k == 0:
            a_.set_ylabel("precision")
        else:
            a_.set_yticklabels([])


def draw_sacchari(ax, head, rows, ox, top, letter, tool_name: str = "Finddel", key_y: float = 3.0):
    """The Sacchari-3 matrix (curated sequence x caller) on the mm axes `ax`: its header at (ox, top - 1), the
    rows below, the two count rows and the key of the cell fills at key_y."""
    from matplotlib.colors import to_rgb
    from matplotlib.patches import FancyBboxPatch
    head(ox, top - 1.0, letter, "Sacchari-3, curated sequences")
    cw, chh, x0, ytop = 9.6, 3.95, ox + 40.0, top - 15.5
    for j, (arm, label, col, *_r) in enumerate(CALLERS):
        label = tool_name if arm.startswith("Finddel") else label
        ax.text(x0 + (j + 0.5) * cw, ytop + 1.3, label.replace(" ", "\n"), ha="center", va="bottom", fontsize=5.5,
                linespacing=1.05)
    ax.text(x0 - 30.5, ytop + 1.3, "site", ha="right", va="bottom", fontsize=5.5, color=MUTED)
    ax.text(x0 - 1.8, ytop + 1.3, "length", ha="right", va="bottom", fontsize=5.5, color=MUTED)
    for i, q in enumerate(rows):
        y = ytop - (i + 1) * chh
        ax.text(x0 - 1.8, y + chh / 2, f"{q['length_bp'] / 1000:.1f} kb", ha="right", va="center", fontsize=5.5)
        ax.text(x0 - 12.0, y + chh / 2, q["curated_class"].replace("INS tail", "INS, one side"), ha="right", va="center",
                fontsize=5.5, color=MUTED)
        ax.text(x0 - 30.5, y + chh / 2, f"{q['site_kb']} kb", ha="right", va="center", fontsize=5.5, color=MUTED)
        for j, (arm, label, col, *_r) in enumerate(CALLERS):
            lv = q[arm]
            tint = tuple(0.62 + 0.38 * c for c in to_rgb(col))
            fc = {"min_support_2": col, "min_support_1": tint, "partial": "white", "none": "white"}[lv]
            ec = {"partial": col, "none": GRID}.get(lv, "none")
            ax.add_patch(FancyBboxPatch((x0 + j * cw + 0.35, y + 0.3), cw - 0.7, chh - 0.6,
                                        boxstyle="round,pad=0,rounding_size=0.5", fc=fc, lw=0 if ec == "none" else 0.5,
                                        ec=ec, hatch="/////" if lv == "partial" else None))
    ybot = ytop - len(rows) * chh
    for j, (arm, *_r) in enumerate(CALLERS):       # sequences reported at min support 1, and of those at 2
        n1 = sum(q[arm] in ("min_support_2", "min_support_1") for q in rows); n2 = sum(q[arm] == "min_support_2" for q in rows)
        ax.text(x0 + (j + 0.5) * cw, ybot - 1.2, f"{n1}", ha="center", va="top", fontsize=6.5, fontweight="bold")
        ax.text(x0 + (j + 0.5) * cw, ybot - 4.2, f"{n2}", ha="center", va="top", fontsize=6, color=MUTED)
    ax.text(x0 - 1.8, ybot - 1.2, f"reported, of {len(rows)}", ha="right", va="top", fontsize=6)
    ax.text(x0 - 1.8, ybot - 4.2, "with ≥ 2 reads", ha="right", va="top", fontsize=6, color=MUTED)
    kx, ky = ox + 9.0, key_y                      # key of the cell fills, in neutral greys
    for lab, fc, hatch in (("≥ 2 reads", "#555555", None), ("1 read", "#C4C4C4", None), ("part of the sequence", "white", "/////")):
        ax.add_patch(FancyBboxPatch((kx, ky), 3.2, 2.4, boxstyle="round,pad=0,rounding_size=0.4", fc=fc,
                                    ec="#555555" if hatch else "none", lw=0.5 if hatch else 0, hatch=hatch))
        ax.text(kx + 4.2, ky + 1.2, lab, va="center", fontsize=5.5)
        kx += 6.5 + 1.25 * len(lab)


# ------------------------------------------------------------------------------------------------------- figure
def plot(eval_dir: str, sacchari_csv: str, out_dir: str, depth: float, min_af: float):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    from matplotlib.colors import to_rgb
    from matplotlib.patches import FancyBboxPatch
    plt.rcParams.update(RC)
    src = os.path.join(out_dir, "source_data"); os.makedirs(src, exist_ok=True)

    # ---- data
    r = insertion_calls(eval_dir, depth, min_af)
    by_size, by_af = precision_table(r, "size_bin"), precision_table(r, "a")
    by_size.to_csv(os.path.join(src, "fig1_supp1_a_precision_by_insertion_length.csv"), index=False)
    by_af.to_csv(os.path.join(src, "fig1_supp1_b_precision_by_allele_fraction.csv"), index=False)
    rows = sacchari_rows(sacchari_csv)
    pd.DataFrame(rows).to_csv(os.path.join(src, "fig1_supp1_c_sacchari3_sequences.csv"), index=False)
    hg = pd.DataFrame(HG002, columns=["set", "truth_events", "arm", "recall", "precision"])
    hg["f1"] = (2 * hg.recall * hg.precision / (hg.recall + hg.precision)).round(4)
    hg["source"] = "docs/BENCH.md (Mac runs 2026-09-29 chr20-22, 2026-10-03 chr19; truvari --pick multi)"
    hg.to_csv(os.path.join(src, "fig1_supp1_de_hg002.csv"), index=False)

    W, H = 183.0, 100.0
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")      # 1 unit = 1 mm

    def head(x, y, letter, title=""):
        ax.text(x, y, letter, fontsize=9, fontweight="bold", va="top", ha="left")
        if title:
            ax.text(x + 4.2, y - 0.25, title, fontsize=7, va="top", ha="left")

    def axes(x, y, w, h):
        return fig.add_axes([x / W, y / H, w / W, h / H])

    # ---- a, b: precision (left column, top)
    pw, xa, xb = 30.0, 14.0, 54.5
    ph1, py1 = 26.0, 60.5
    draw_precision(fig, axes, head, by_size, by_af, W, H, xa, xb, pw, py1, ph1,
                   ((1.0, H - 1.0, "a"), (xb - 5.5, H - 1.0, "b")), legend_y=py1 + ph1 + 1.4)
    afs = sorted(by_af.a.unique())

    # ---- d, e: HG002, recall against precision (left column, bottom)
    ph2, py2 = 29.5, 9.5
    draw_hg002(axes, head, hg, (xa, xb), py2, ph2, pw, ((1.0, "d"), (xb - 5.5, "e")))

    # ---- c: Sacchari-3 (right column)
    draw_sacchari(ax, head, rows, 93.0, H, "c")

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out_dir, f"Fig1_supp1_benchmarks.{ext}"), dpi=400)
    plt.close(fig)
    print("figure:", os.path.join(out_dir, "Fig1_supp1_benchmarks.pdf"))
    tot = r.groupby("arm").agg(calls=("tp", "size"), TP=("tp", "sum"))
    for arm, label, *_ in CALLERS:
        s_ = by_size[by_size.arm == arm].set_index("size_bin"); t_ = by_af[by_af.arm == arm].set_index("a")
        print(f"  {label:17s} precision all {tot.TP[arm] / tot.calls[arm]:.3f} (n {tot.calls[arm]}) | length " +
              " ".join(f"{lab}:{s_.precision.get(b, float('nan')):.3f}({int(s_.calls.get(b, 0))})" for b, lab in SIZE_BINS) +
              " | a " + " ".join(f"{a:g}:{t_.precision.get(a, float('nan')):.3f}({int(t_.calls.get(a, 0))})" for a in afs) +
              " | Sacchari-3 " + " ".join(f"{k}:{sum(q[arm] == k for q in rows)}" for k in
                                          ("min_support_2", "min_support_1", "partial", "none")))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--eval", default="/groups/banfield/projects/multienv/findel/sim/iso_pair_v1/cases_M195_2cccb49/eval_clean")
    ap.add_argument("--sacchari", default="/groups/banfield/projects/multienv/findel/bench/figures/paper/fig5_sacchari3/"
                                          "sacchari3_sequences_source_data.csv")
    ap.add_argument("--out-dir", default="bench/figures/paper_final/fig1_method_benchmark")
    ap.add_argument("--depth", type=float, default=30.0)
    ap.add_argument("--min-af", type=float, default=0.1, help="as Fig 1f / 1g")
    a = ap.parse_args()
    plot(a.eval, a.sacchari, a.out_dir, a.depth, a.min_af)
