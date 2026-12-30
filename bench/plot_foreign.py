#!/usr/bin/env python
"""Figure of the foreign-reads set (bench/summarize_foreign.py output): do other species' reads make false positives,
does assembling them remove those, what does an alternative contig of the host cost?

Usage: plot_foreign.py --root <outroot> [--out-dir /groups/banfield/projects/multienv/findel/bench/figures/foreign_reads]
Reads foreign_summary.tsv and foreign_records.tsv (written by summarize_foreign.py), writes foreign_reads.pdf / .png
and the source data beside them (one row per seed x regime, and one row per printed record)."""
from __future__ import annotations

import argparse
import os
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

OKABE = {"A": "#E69F00", "B": "#56B4E9", "C": "#009E73"}
REGIME = {"A": "A: host contig only", "B": "B: species assembled", "C": "C: B + alt contig"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--out-dir", default="/groups/banfield/projects/multienv/findel/bench/figures/foreign_reads")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    sm = pd.read_csv(os.path.join(a.root, "foreign_summary.tsv"), sep="\t")
    rec = pd.read_csv(os.path.join(a.root, "foreign_records.tsv"), sep="\t", dtype={"species_div": str}, keep_default_na=False)
    shutil.copy(os.path.join(a.root, "foreign_summary.tsv"), os.path.join(a.out_dir, "foreign_reads_source_data.csv"))
    rec.to_csv(os.path.join(a.out_dir, "foreign_reads_records_source_data.csv"), index=False)
    plt.rcParams.update({"font.size": 7, "axes.titlesize": 8, "legend.fontsize": 6})
    fig, axes = plt.subplots(1, 4, figsize=(183 / 25.4, 55 / 25.4))
    regs = ["A", "B", "C"]
    # (a) recall and precision per regime, one point per seed
    ax = axes[0]
    for k, m in enumerate(("recall", "precision")):
        for j, r in enumerate(regs):
            v = sm[sm.regime == r][m]
            x = k * 4 + j
            ax.bar(x, v.mean(), color=OKABE[r], width=0.8, label=REGIME[r] if k == 0 else None)
            ax.scatter([x] * len(v), v, color="black", s=6, zorder=3)
    ax.set_xticks([1, 5]); ax.set_xticklabels(["recall", "precision"]); ax.set_ylim(0, 1.02); ax.set_title("a  host truth events")
    ax.legend(frameon=False, loc="lower left")
    # (b) species-only records per regime, by divergence
    ax = axes[1]
    sp = rec[rec.read_class == "species_only"]
    divs = sorted({d for ds in sp.species_div for d in ds.split(",") if d}, key=float)
    w = 0.8 / max(len(regs), 1)
    for j, r in enumerate(regs):
        n = [sp[(sp.regime == r) & sp.species_div.str.contains(rf"(^|,){d}(,|$)")].shape[0] / max(sm.seed.nunique(), 1) for d in divs]
        ax.bar([i + j * w for i in range(len(divs))], n, width=w, color=OKABE[r], label=REGIME[r])
    ax.set_xticks([i + w for i in range(len(divs))]); ax.set_xticklabels([f"{float(d) * 100:g}%" for d in divs])
    ax.set_xlabel("species divergence"); ax.set_ylabel("records of species reads only (per seed)"); ax.set_title("b  false records from species reads")
    # (c) the alt-contig price: on_alt events recovered per regime
    ax = axes[2]
    for j, r in enumerate(regs):
        v = sm[sm.regime == r]
        frac = v.on_alt_TP / v.on_alt_events.replace(0, 1)
        ax.bar(j, frac.mean(), color=OKABE[r], width=0.8)
        ax.scatter([j] * len(frac), frac, color="black", s=6, zorder=3)
    ax.set_xticks(range(3)); ax.set_xticklabels(regs); ax.set_ylim(0, 1.02); ax.set_title("c  events carried by the alt contig: recall")
    # (d) reads of printed records whose primary sits on another contig
    ax = axes[3]
    for j, r in enumerate(("B", "C")):
        v = sm[sm.regime == r]
        ax.bar(j - 0.2, v.alt_primary_reads.mean(), width=0.4, color="#CC79A7", label="primary on host_alt" if j == 0 else None)
        ax.bar(j + 0.2, v.species_primary_reads.mean(), width=0.4, color="#0072B2", label="primary on a species" if j == 0 else None)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["B", "C"]); ax.set_ylabel("reads of printed records (per seed)")
    ax.set_title("d  what a whole-assembly placement test would remove"); ax.legend(frameon=False)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out_dir, f"foreign_reads.{ext}"), dpi=300)
    print(f"figure: {os.path.abspath(os.path.join(a.out_dir, 'foreign_reads.pdf'))} (+ .png)")
    print(f"source data: {os.path.abspath(os.path.join(a.out_dir, 'foreign_reads_source_data.csv'))}, "
          f"{os.path.abspath(os.path.join(a.out_dir, 'foreign_reads_records_source_data.csv'))}")
    print(sm.groupby("regime")[["recall", "precision", "species_only", "species_only_FP", "on_alt_events", "on_alt_TP",
                               "alt_primary_reads", "species_primary_reads"]].mean().round(3).to_string())


if __name__ == "__main__":
    main()
