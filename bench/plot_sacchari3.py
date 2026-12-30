"""Sacchari-3 real-data benchmark figure: Finddel against sniffles2 / sniffles2 best-effort / cuteSV / SVIM on the
19 curated sequences of sacchari-3-indels.fasta (bench/sacchari3_tools_compare.py output).

Panels: (a) every curated sequence x caller at min support 1 (Finddel's setting on this benchmark), cell = status by
sequence (verbatim >= 99 % / partial / site only / none; the two reference-copy sequences greyed out);
(b) sequences recovered per caller at min support 1 and 2; (c) record census per caller (records at a curated site,
at the circular junction, elsewhere).

Reads ONLY the source data written next to the figure: sacchari3_sequences_source_data.csv (one row per curated
sequence x caller x min support) and sacchari3_census_source_data.csv. Colours Okabe-Ito, fixed per caller across
every Finddel figure.
usage: plot_sacchari3.py --tools-dir results/geneious_example/tools_cmp --out-dir /groups/banfield/projects/multienv/findel/bench/figures/sacchari3
"""
import argparse, os, shutil
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import normalize_frame

COLOR = {"Finddel": "#D55E00", "sniffles2": "#0072B2", "sniffles2_besteffort": "#E69F00", "cuteSV": "#009E73",
         "SVIM": "#CC79A7"}
LABEL = {"Finddel_id0.995": "Finddel\nid 0.995", "Finddel_id0.98": "Finddel\nid 0.98", "sniffles2": "sniffles2",
         "sniffles2_besteffort": "sniffles2\nbest-effort", "cuteSV": "cuteSV", "SVIM": "SVIM"}
ORDER = ["Finddel_id0.995", "Finddel_id0.98", "sniffles2", "sniffles2_besteffort", "cuteSV", "SVIM"]
STATUS = ["verbatim", "partial", "site_only", "none"]
STATUS_LABEL = {"verbatim": "sequence reported verbatim (>= 99 %)", "partial": "part of the sequence (one tail)",
                "site_only": "record at the site, no sequence", "none": "nothing", "reference_copy": "reference copy (not a variant)"}
STATUS_COLOR = {"verbatim": "#D55E00", "partial": "#F0A070", "site_only": "#F8D5C0", "none": "white",
                "reference_copy": "#BBBBBB"}
# what each curated sequence IS (docs/rhz_manual_truth.md): the two deletions and the 349 kb insertion are complete
# alleles; every other insertion sequence is ONE clipped tail of a site whose full length is unknown (single reads,
# or the R and L tails of one unbridged / multi-allelic site), so its length is the tail's, not the insertion's
CLASS = {"157": "DEL", "178": "DEL", "349": "INS", "845": "reference copy", "848": "reference copy"}


def curated_class(site):
    return CLASS.get(str(site), "INS tail")


def caller_color(c):
    return COLOR["Finddel"] if c.startswith("Finddel") else COLOR[c]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tools-dir", required=True); ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    seq = pd.concat([normalize_frame(pd.read_csv(f"{a.tools_dir}/sacchari3_sequences_ms{m}.tsv", sep="\t")) for m in (1, 2)])
    cen = pd.concat([normalize_frame(pd.read_csv(f"{a.tools_dir}/sacchari3_census_ms{m}.tsv", sep="\t")) for m in (1, 2)])
    seq["curated_class"] = seq.site_kb.astype(str).map(curated_class)
    seq.to_csv(f"{a.out_dir}/sacchari3_sequences_source_data.csv", index=False)
    cen.to_csv(f"{a.out_dir}/sacchari3_census_source_data.csv", index=False)
    plt.rcParams.update({"font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                         "legend.fontsize": 6, "axes.titlesize": 8, "pdf.fonttype": 42})
    fig = plt.figure(figsize=(183 / 25.4, 118 / 25.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1], height_ratios=[1, 1], wspace=0.5, hspace=0.6, left=0.2,
                          right=0.99, top=0.92, bottom=0.16)
    # (a) heatmap at min support 1
    ax = fig.add_subplot(gs[:, 0])
    s1 = seq[seq.min_support == 1].copy()
    s1["type"] = s1.site_kb.astype(str).map(lambda k: "INS" if curated_class(k) == "reference copy" else curated_class(k))
    rows = (s1[s1.caller == ORDER[0]].sort_values(["site_kb", "manual_len"], ascending=[True, False])
            [["site_kb", "manual_name", "manual_len", "type"]].reset_index(drop=True))
    for i, r in rows.iterrows():
        for j, c in enumerate(ORDER):
            st = s1[(s1.caller == c) & (s1.manual_name == r.manual_name)].status.iloc[0]
            ax.add_patch(Rectangle((j, i), 1, 1, facecolor=STATUS_COLOR[st], edgecolor="0.6", lw=0.4,
                                   hatch="///" if st == "reference_copy" else None))
            frac = s1[(s1.caller == c) & (s1.manual_name == r.manual_name)].fraction.iloc[0]
            if st in ("verbatim", "partial"):
                ax.text(j + 0.5, i + 0.5, f"{frac*100:.0f}", ha="center", va="center", fontsize=5,
                        color="white" if st == "verbatim" else "black")
    ax.set_xlim(0, len(ORDER)); ax.set_ylim(len(rows), 0)
    ax.set_xticks(np.arange(len(ORDER)) + 0.5); ax.set_xticklabels([LABEL[c] for c in ORDER], rotation=0)
    ax.set_yticks(np.arange(len(rows)) + 0.5)
    ax.set_yticklabels([f"{r.site_kb} kb {r.type} {r.manual_len:,} bp" for _, r in rows.iterrows()])
    ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
    ax.set_title("a  Sacchari-3, 19 curated sequences (min support 1)", loc="left")
    ax.set_ylabel("site, curated sequence (tail = one side of an unclosed insertion)", fontsize=6)
    ax.legend(handles=[Patch(facecolor=STATUS_COLOR[s], edgecolor="0.6", label=STATUS_LABEL[s],
                             hatch="///" if s == "reference_copy" else None)
                       for s in STATUS + ["reference_copy"] if (s1.status == s).any()],
              loc="upper center", bbox_to_anchor=(0.5, -0.06), ncol=2, frameon=False, handlelength=1.2)
    # (b) sequences recovered per caller, min support 1 vs 2
    ax = fig.add_subplot(gs[0, 1])
    real = seq[seq.status != "reference_copy"]
    n_real = real[(real.caller == ORDER[0]) & (real.min_support == 1)].shape[0]
    x = np.arange(len(ORDER)); w = 0.38
    for k, ms in enumerate((1, 2)):
        off = x + (k - 0.5) * (w + 0.04)
        bottom = np.zeros(len(ORDER))
        for st, alpha in (("verbatim", 1.0), ("partial", 0.55), ("site_only", 0.25)):
            vals = np.array([((real.caller == c) & (real.min_support == ms) & (real.status == st)).sum() for c in ORDER])
            ax.bar(off, vals, w, bottom=bottom, color=[caller_color(c) for c in ORDER], alpha=alpha,
                   edgecolor="white", lw=0.3, hatch="////" if ms == 2 else None)
            bottom += vals
        for xi, b in zip(off, bottom):
            ax.text(xi, b + 0.2, f"{int(b)}", ha="center", va="bottom", fontsize=5.5)
    ax.set_xticks(x); ax.set_xticklabels([LABEL[c] for c in ORDER], fontsize=5.5)
    ax.set_ylabel(f"curated sequences (of {n_real})"); ax.set_ylim(0, n_real + 8)
    ax.set_yticks([0, 5, 10, 15])
    ax.axhline(n_real, color="0.7", lw=0.5, ls=":")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("b  sequences recovered", loc="left")
    ax.legend(handles=[Patch(facecolor="0.4", label="verbatim"), Patch(facecolor="0.4", alpha=0.55, label="partial"),
                       Patch(facecolor="0.4", alpha=0.25, label="site only"),
                       Patch(facecolor="white", edgecolor="0.4", label="min support 1"),
                       Patch(facecolor="white", edgecolor="0.4", hatch="////", label="min support 2")],
              loc="upper right", ncol=2, frameon=False, handlelength=1.2, columnspacing=0.8)
    # (c) record census
    ax = fig.add_subplot(gs[1, 1])
    for k, ms in enumerate((1, 2)):
        off = x + (k - 0.5) * (w + 0.04)
        bottom = np.zeros(len(ORDER))
        for col, alpha in (("at_curated_site", 1.0), ("elsewhere", 0.45), ("circular_junction", 0.15)):
            vals = np.array([cen[(cen.caller == c) & (cen.min_support == ms)][col].iloc[0] for c in ORDER])
            ax.bar(off, vals, w, bottom=bottom, color=[caller_color(c) for c in ORDER], alpha=alpha,
                   edgecolor="white", lw=0.3, hatch="////" if ms == 2 else None)
            bottom += vals
        for xi, b in zip(off, bottom):
            ax.text(xi, b + 0.2, f"{int(b)}", ha="center", va="bottom", fontsize=5.5)
    ax.set_xticks(x); ax.set_xticklabels([LABEL[c] for c in ORDER], fontsize=5.5)
    ax.set_ylabel("VCF records"); ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("c  records reported", loc="left")
    ax.legend(handles=[Patch(facecolor="0.4", label="at a curated site"), Patch(facecolor="0.4", alpha=0.45, label="elsewhere"),
                       Patch(facecolor="0.4", alpha=0.15, label="circular junction")],
              loc="upper right", frameon=False, handlelength=1.2)
    ax.set_ylim(0, cen.records.max() * 1.45)
    for ext in ("pdf", "png"):
        fig.savefig(f"{a.out_dir}/sacchari3_tools.{ext}", dpi=300)
    shutil.copy(__file__, a.out_dir)
    print(f"figure: {os.path.abspath(a.out_dir)}/sacchari3_tools.pdf|.png")
    print(f"source data: {os.path.abspath(a.out_dir)}/sacchari3_sequences_source_data.csv, sacchari3_census_source_data.csv")
    for ms in (1, 2):
        for c in ORDER:
            d = real[(real.caller == c) & (real.min_support == ms)]
            cc = cen[(cen.caller == c) & (cen.min_support == ms)].iloc[0]
            print(f"min support {ms} {c:22s} verbatim {int((d.status=='verbatim').sum()):2d} partial {int((d.status=='partial').sum())} "
                  f"site_only {int((d.status=='site_only').sum())} none {int((d.status=='none').sum()):2d} of {n_real} | "
                  f"records {cc.records} at site {cc.at_curated_site} elsewhere {cc.elsewhere} junction {cc.circular_junction}")


if __name__ == "__main__":
    main()
