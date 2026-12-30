#!/usr/bin/env python
"""Figure for the GIAB HG002 chr20 pilot (truth = HG002 SVs Tier1 v0.6, scored by truvari).

Reads the truvari output of bench/run_hg002_truvari.sh and draws one figure:
  a) precision / recall / F1 per caller (whole Tier1 chr20 set),
  b) recall by truth size bin, per caller,
  c) recall by type (INS / DEL), per caller, with FP counts printed.

Source data (one row per truth record per caller, raw status, never only the means):
  hg002_chr20_source_data.csv; the caller summaries as a second file.

Usage (env sv_bench):
  python bench/plot_hg002.py --truvari-dir <.../truvari> --out-dir </groups/banfield/projects/multienv/findel/bench/figures/hg002_chr20>
"""
import argparse
import gzip
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

CALLERS = ["findel", "sniffles2", "sniffles2_besteffort", "cutesv", "svim"]
COLOR = {"findel": "#D55E00", "sniffles2": "#0072B2", "sniffles2_besteffort": "#E69F00",
         "cutesv": "#009E73", "svim": "#CC79A7"}
LABEL = {"findel": "Finddel", "sniffles2": "sniffles2", "sniffles2_besteffort": "sniffles2\nbest-effort",
         "cutesv": "cuteSV", "svim": "SVIM"}
BINS = [(50, 100), (100, 300), (300, 1000), (1000, 2500), (2500, 10000), (10000, 10**9)]
BIN_LABEL = ["50-100", "100-300", "300-1k", "1k-2.5k", "2.5k-10k", ">10k"]


def truth_records(vcf_gz, status):
    rows = []
    with gzip.open(vcf_gz, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            d = len(f[4]) - len(f[3])
            svtype = "INS" if d > 0 else "DEL"
            rows.append({"chrom": f[0], "pos": int(f[1]), "id": f[2],
                         "svtype": svtype, "size": abs(d), "status": status})
    return rows


def size_bin(s):
    for (lo, hi), lab in zip(BINS, BIN_LABEL):
        if lo <= s < hi:
            return lab
    return BIN_LABEL[-1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truvari-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--chrom", default="20", help="chromosome label (file names and panel a title)")
    ap.add_argument("--pick", choices=["multi", "single"], default="multi",
                    help="which truvari run the figure shows (the summary CSV always holds both)")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    per_rec, summaries = [], []
    for c in CALLERS:
        for pick, sub in (("single", c), ("multi", c + "_pickmulti")):
            d = os.path.join(a.truvari_dir, sub)
            if not os.path.exists(os.path.join(d, "summary.json")):
                continue
            s = json.load(open(os.path.join(d, "summary.json")))
            summaries.append({"caller": c, "pick": pick, "TP": s["TP-base"], "FN": s["FN"],
                              "FP": s["FP"], "recall": s["recall"], "precision": s["precision"],
                              "f1": s["f1"]})
            if pick != a.pick:
                continue
            for st, vcf in (("tp", "tp-base.vcf.gz"), ("fn", "fn.vcf.gz")):
                for r in truth_records(os.path.join(d, vcf), st):
                    r["caller"] = c
                    r["pick"] = pick
                    per_rec.append(r)

    rec = pd.DataFrame(per_rec)
    rec["size_bin"] = rec["size"].map(size_bin)
    summ_all = pd.DataFrame(summaries)
    summ = summ_all[summ_all["pick"] == a.pick]
    rec.to_csv(os.path.join(a.out_dir, f"hg002_chr{a.chrom}_source_data.csv"), index=False)
    summ_all.to_csv(os.path.join(a.out_dir, f"hg002_chr{a.chrom}_summary.csv"), index=False)

    callers = [c for c in CALLERS if c in set(summ.caller)]
    fig, axes = plt.subplots(1, 3, figsize=(183 / 25.4, 55 / 25.4))
    plt.rcParams.update({"font.size": 7})

    ax = axes[0]
    metrics = ["precision", "recall", "f1"]
    w = 0.8 / len(callers)
    for i, c in enumerate(callers):
        row = summ[summ.caller == c].iloc[0]
        ax.bar([j + i * w for j in range(3)], [row[m] for m in metrics], w,
               color=COLOR[c], label=LABEL[c].replace("\n", " "))
    ax.set_xticks([j + w * (len(callers) - 1) / 2 for j in range(3)])
    ax.set_xticklabels(["precision", "recall", "F1"], fontsize=7)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("value", fontsize=7)
    ax.set_title(f"a  Tier1 v0.6 chr{a.chrom}, pick={a.pick}", fontsize=7, loc="left")

    ax = axes[1]
    # callers tie in most bins (sniffles2 == best-effort in 5 of 6), so coincident lines
    # need a small x offset and distinct markers to stay visible
    marker = {"findel": "o", "sniffles2": "s", "sniffles2_besteffort": "^",
              "cutesv": "D", "svim": "v"}
    for i, c in enumerate(callers):
        sub = rec[rec.caller == c]
        y = [((sub.size_bin == b) & (sub.status == "tp")).sum() / max(1, (sub.size_bin == b).sum())
             for b in BIN_LABEL]
        dx = (i - (len(callers) - 1) / 2) * 0.06
        ax.plot([j + dx for j in range(len(BIN_LABEL))], y, marker=marker[c], ms=3, lw=1,
                color=COLOR[c], alpha=0.9)
    n_by_bin = [((rec.caller == callers[0]) & (rec.size_bin == b)).sum() for b in BIN_LABEL]
    ax.set_xticks(range(len(BIN_LABEL)))
    ax.set_xticklabels([f"{b}\n(n={n})" for b, n in zip(BIN_LABEL, n_by_bin)], fontsize=6)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("recall", fontsize=7)
    ax.set_xlabel("truth size (bp)", fontsize=7)
    ax.set_title("b  recall by size", fontsize=7, loc="left")

    ax = axes[2]
    w = 0.8 / len(callers)
    for i, c in enumerate(callers):
        sub = rec[rec.caller == c]
        y = [((sub.svtype == t) & (sub.status == "tp")).sum() / max(1, (sub.svtype == t).sum())
             for t in ("INS", "DEL")]
        ax.bar([j + i * w for j in range(2)], y, w, color=COLOR[c])
    n_ins = ((rec.caller == callers[0]) & (rec.svtype == "INS")).sum()
    n_del = ((rec.caller == callers[0]) & (rec.svtype == "DEL")).sum()
    ax.set_xticks([j + w * (len(callers) - 1) / 2 for j in range(2)])
    ax.set_xticklabels([f"INS (n={n_ins})", f"DEL (n={n_del})"], fontsize=7)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("recall", fontsize=7)
    ax.set_title("c  recall by type", fontsize=7, loc="left")

    for ax in axes:
        ax.tick_params(labelsize=6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(facecolor=COLOR[c], label=LABEL[c].replace("\n", " ")) for c in callers],
               loc="lower center", ncol=len(callers), fontsize=6, frameon=False,
               bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out_dir, f"hg002_chr{a.chrom}.{ext}"), dpi=300)

    print(f"figure: {a.out_dir}/hg002_chr{a.chrom}.pdf|.png")
    print(f"source data: {a.out_dir}/hg002_chr{a.chrom}_source_data.csv (+ hg002_chr{a.chrom}_summary.csv)")
    print(summ.to_string(index=False))


if __name__ == "__main__":
    main()
