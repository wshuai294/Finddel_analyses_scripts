#!/usr/bin/env python
"""Figure for the HG002 low-AF dilution benchmark (bench/run_hg002_lowaf.sh).

Reads every results/mac_hg002_lowaf/chr<C>_f<f>/truvari/ and draws:
  a) recall, b) precision, c) F1 vs the HG002 read fraction f, per caller (pick multi, the
     human-benchmark headline since 2026-09-28; single pick is in the summary CSV),
  d) recall vs the expected AF of the event, split by truth genotype (1/1 -> f, 0/1 -> f/2),
  e) recall by truth size bin at one f (default 0.2).

Source data (raw values, one row per truth record per caller per f): hg002_lowaf_source_data.csv;
per-caller summaries (both picks) hg002_lowaf_summary.csv; every FP record hg002_lowaf_fp.csv.

Usage (env sv_bench):
  python bench/plot_hg002_lowaf.py --lowaf-dir results/mac_hg002_lowaf --truth <Tier1.vcf.gz> \
      --out-dir /groups/banfield/projects/multienv/findel/bench/figures/hg002_lowaf [--chrom 20] [--size-f 0.2]
"""
import argparse
import glob
import gzip
import json
import os
import re
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from plot_hg002 import BIN_LABEL, COLOR, LABEL, size_bin

CALLERS = ["findel", "sniffles2", "sniffles2_besteffort", "cutesv", "svim"]
MARKER = {"findel": "o", "sniffles2": "s", "sniffles2_besteffort": "^", "cutesv": "D", "svim": "v"}


def records(vcf_gz):
    out = []
    with gzip.open(vcf_gz, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            d = len(f[4]) - len(f[3])
            out.append({"pos": int(f[1]), "svtype": "INS" if d > 0 else "DEL", "size": abs(d)})
    return out


def truth_gt(truth, chrom):
    q = subprocess.run(["bcftools", "query", "-r", chrom, "-f", "%POS\t[%GT]\n", truth],
                       capture_output=True, text=True, check=True).stdout
    return {int(p): g for p, g in (l.split("\t") for l in q.splitlines())}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lowaf-dir", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--chrom", default="20")
    ap.add_argument("--size-f", type=float, default=0.2)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    gt = truth_gt(a.truth, a.chrom)

    per_rec, summ, fps = [], [], []
    for d in sorted(glob.glob(os.path.join(a.lowaf_dir, f"chr{a.chrom}_f*"))):
        f = float(re.search(r"_f([0-9.]+)$", d).group(1))
        for c in CALLERS:
            for pick, sub in (("single", c), ("multi", c + "_pickmulti")):
                tv = os.path.join(d, "truvari", sub)
                if not os.path.exists(os.path.join(tv, "summary.json")):
                    continue
                s = json.load(open(os.path.join(tv, "summary.json")))
                summ.append({"f": f, "caller": c, "pick": pick, "TP": s["TP-base"], "FN": s["FN"],
                             "FP": s["FP"], "recall": s["recall"], "precision": s["precision"],
                             "f1": s["f1"]})
                if pick != "multi":
                    continue
                for st, v in (("tp", "tp-base.vcf.gz"), ("fn", "fn.vcf.gz")):
                    for r in records(os.path.join(tv, v)):
                        g = gt.get(r["pos"], ".")
                        r.update(f=f, caller=c, status=st, gt=g,
                                 expected_af=f if g == "1/1" else (f / 2 if g in ("0/1", "1/0") else None))
                        per_rec.append(r)
                for r in records(os.path.join(tv, "fp.vcf.gz")):
                    r.update(f=f, caller=c)
                    fps.append(r)
    rec, summ, fps = pd.DataFrame(per_rec), pd.DataFrame(summ), pd.DataFrame(fps)
    rec["size_bin"] = rec["size"].map(size_bin)
    rec.to_csv(os.path.join(a.out_dir, "hg002_lowaf_source_data.csv"), index=False)
    summ.sort_values(["pick", "caller", "f"]).to_csv(os.path.join(a.out_dir, "hg002_lowaf_summary.csv"), index=False)
    fps.to_csv(os.path.join(a.out_dir, "hg002_lowaf_fp.csv"), index=False)

    plt.rcParams.update({"font.size": 7})
    fig, grid = plt.subplots(2, 3, figsize=(183 / 25.4, 110 / 25.4))
    axes = list(grid.flat)
    m = summ[summ.pick == "multi"]
    callers = [c for c in CALLERS if c in set(m.caller)]
    for ax, metric, title in zip(axes[:3], ("recall", "precision", "f1"), ("a  recall", "b  precision", "c  F1")):
        for c in callers:
            s = m[m.caller == c].sort_values("f")
            ax.plot(s.f, s[metric], marker=MARKER[c], ms=3, lw=1, color=COLOR[c], alpha=0.9)
        ax.set_xlabel("HG002 read fraction f", fontsize=7)
        ax.set_ylim(0, 1.05)
        ax.set_title(title, fontsize=7, loc="left")

    ax = axes[3]
    ok = rec[rec.expected_af.notna()]
    for c in callers:
        for g, ls in (("1/1", "-"), ("0/1", "--")):
            s = ok[(ok.caller == c) & (ok["gt"].isin([g, g[::-1]]))]
            y = s.groupby("expected_af").status.apply(lambda x: (x == "tp").mean())
            ax.plot(y.index, y.values, ls=ls, marker=MARKER[c], ms=2.5, lw=0.9, color=COLOR[c], alpha=0.9)
    ax.set_xscale("log")
    ax.set_xlabel("expected AF\n(solid 1/1: f, dashed 0/1: f/2)", fontsize=6)
    ax.set_ylim(0, 1.05)
    ax.set_title("d  recall by expected AF", fontsize=7, loc="left")

    ax = axes[4]
    sf = rec[(rec.f - a.size_f).abs() < 1e-9]
    for i, c in enumerate(callers):
        s = sf[sf.caller == c]
        y = [((s.size_bin == b) & (s.status == "tp")).sum() / max(1, (s.size_bin == b).sum()) for b in BIN_LABEL]
        dx = (i - (len(callers) - 1) / 2) * 0.06
        ax.plot([j + dx for j in range(len(BIN_LABEL))], y, marker=MARKER[c], ms=3, lw=1, color=COLOR[c], alpha=0.9)
    n_by = [((sf.caller == callers[0]) & (sf.size_bin == b)).sum() for b in BIN_LABEL] if len(sf) else [0] * 6
    ax.set_xticks(range(len(BIN_LABEL)))
    ax.set_xticklabels([f"{b} (n={n})" for b, n in zip(BIN_LABEL, n_by)], fontsize=5, rotation=35, ha="right")
    ax.set_xlabel("truth size (bp)", fontsize=7)
    ax.set_ylim(0, 1.05)
    ax.set_title(f"e  recall by size, f={a.size_f:g}", fontsize=7, loc="left")

    for ax in axes[:5]:
        ax.tick_params(labelsize=6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    from matplotlib.lines import Line2D
    for ax in axes[1:3]:
        ax.set_ylabel("")
    axes[0].set_ylabel("value", fontsize=7); axes[3].set_ylabel("recall", fontsize=7)
    axes[5].axis("off")
    axes[5].legend(handles=[Line2D([], [], color=COLOR[c], marker=MARKER[c], ms=3, lw=1,
                                   label=LABEL[c].replace("\n", " ")) for c in callers],
                   loc="center", fontsize=7, frameon=False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out_dir, f"hg002_lowaf.{ext}"), dpi=300)
    print(f"figure: {a.out_dir}/hg002_lowaf.pdf|.png")
    print(f"source data: {a.out_dir}/hg002_lowaf_source_data.csv (+ _summary.csv, _fp.csv)")
    print(m.pivot_table(index="f", columns="caller", values=["recall", "precision", "f1"]).round(3).to_string())


if __name__ == "__main__":
    main()
