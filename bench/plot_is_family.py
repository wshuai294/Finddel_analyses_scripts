#!/usr/bin/env python3
"""Figure for the IS-family case (bench/simulate_is_family.py): Finddel against sniffles2 (default and best-effort),
cuteSV and SVIM on the same BAMs, per regime (host whole or fragmented, foreign genomes absent or at 20x, depth
10x or 30x; three seeds each).

Usage (env sv_bench, which has matplotlib):
  python bench/plot_is_family.py --eval-dir /groups/.../sim/round13/isfam/new --out-dir /groups/banfield/projects/multienv/findel/bench/figures/is_family

Reads <eval-dir>/is_family_calls.tsv and is_family_matches.tsv (bench/evaluate.py, every caller). The regime of a
case is parsed from its name isfam_f<fragments>_fd<foreign_depth>_d<depth>_s<seed>.

a  recall of the true IS events (copies absent from the donor = DEL, present only in the donor = INS), by caller
b  false records per case (mean over seeds): sized records (DEL / REP / INV / DUP / INS with a size) solid, one-sided
   BNDs hatched
c  reference bases falsely reported deleted, replaced or inverted per case (sum over the false records), log scale

Source data: is_family_source_data.csv (one row per FALSE record: caller, case, regime, type, size, same_family,
filter) and is_family_truth_source_data.csv (one row per truth event x caller: status). Colours Okabe-Ito, fixed per
caller as in bench/plot_grid.py. No species names, no em dashes.
"""
from __future__ import annotations

import argparse
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import normalize_frame

MM = 1 / 25.4
CALLERS = ["Finddel", "sniffles2", "sniffles2_besteffort", "cuteSV", "SVIM"]
COLOR = {"Finddel": "#D55E00", "sniffles2": "#0072B2", "sniffles2_besteffort": "#E69F00", "cuteSV": "#009E73", "SVIM": "#CC79A7"}
plt.rcParams.update({"font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5, "legend.fontsize": 7,
                     "xtick.labelsize": 6.2, "ytick.labelsize": 7, "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False})


def regime(case: str) -> tuple[int, int, int, int]:
    m = re.match(r"isfam_f(\d+)_fd(\d+)_d(\d+)_s(\d+)", case)
    return tuple(int(x) for x in m.groups())


def regime_label(key: str) -> str:
    f, fd, d = (int(x[1:]) if x[0] == "f" and not x.startswith("fd") else int(x[2:]) if x.startswith("fd") else int(x[1:])
                for x in key.split())
    host = "whole host" if f == 1 else f"host in {f} fragments"
    return f"{host}\nforeign {fd}x\ndepth {d}x"


def load(eval_dir: str):
    c = normalize_frame(pd.read_csv(os.path.join(eval_dir, "is_family_calls.tsv"), sep="\t"))
    m = normalize_frame(pd.read_csv(os.path.join(eval_dir, "is_family_matches.tsv"), sep="\t"))
    for df in (c, m):
        reg = df["case"].map(regime)
        df["fragments"] = [r[0] for r in reg]; df["foreign_depth"] = [r[1] for r in reg]
        df["depth"] = [r[2] for r in reg]; df["seed"] = [r[3] for r in reg]
        df["regime"] = [f"f{r[0]} fd{r[1]} d{r[2]}" for r in reg]
    return c, m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eval-dir", required=True); ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    calls, matches = load(a.eval_dir)
    callers = [k for k in CALLERS if k in set(matches.caller)]
    false = calls[calls.status.isin(["FP", "mistyped", "duplicate"])].copy()
    if "same_family" in false.columns:
        false["same_family"] = false["same_family"].fillna("no")
    else:
        false["same_family"] = "no"
    regimes = sorted(calls["regime"].unique(), key=lambda s: regime("isfam_" + s.replace(" ", "_") + "_s1"))
    n_seeds = matches.groupby(["caller", "regime"])["case"].nunique().max()

    # ---- source data: raw rows
    cols = [c for c in ["caller", "case", "regime", "fragments", "foreign_depth", "depth", "seed", "contig", "pos", "end", "type",
                        "size", "filter", "status", "same_family", "in_repeat", "support", "id"] if c in false.columns]
    false[cols].to_csv(os.path.join(a.out_dir, "is_family_source_data.csv"), index=False)
    tcols = [c for c in ["caller", "case", "regime", "fragments", "foreign_depth", "depth", "seed", "contig", "type", "start", "end",
                         "size", "status", "call_id", "call_type", "call_size"] if c in matches.columns]
    matches[tcols].to_csv(os.path.join(a.out_dir, "is_family_truth_source_data.csv"), index=False)

    fig, axes = plt.subplots(3, 1, figsize=(183 * MM, 165 * MM))
    x = np.arange(len(regimes)); nk = len(callers); w = 0.8 / nk
    off = lambda j: x + (j - (nk - 1) / 2) * w
    # a: recall
    ax = axes[0]
    for j, k in enumerate(callers):
        sub = matches[matches.caller == k]
        rec = (sub.status == "TP").groupby(sub["regime"]).mean()
        ax.bar(off(j), [rec.get(r, 0) for r in regimes], w, color=COLOR[k], label=k)
    ax.set_ylim(0, 1.05); ax.set_ylabel("recall of the true IS events")
    ax.set_title("a  recall (copies absent from, or present only in, the donor)", loc="left")
    ax.legend(ncol=nk, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.12))
    # b: false records per case, sized (solid) + BND (hatched)
    ax = axes[1]
    false["cls"] = np.where(false.type == "BND", "bnd", "sized")
    for j, k in enumerate(callers):
        sub = false[false.caller == k]
        per = sub.groupby(["regime", "cls"]).size().unstack(fill_value=0) / n_seeds
        get = lambda col: np.array([per.loc[r, col] if r in per.index and col in per.columns else 0 for r in regimes])
        sized, bnd = get("sized"), get("bnd")
        ax.bar(off(j), sized, w, color=COLOR[k])
        ax.bar(off(j), bnd, w, bottom=sized, color=COLOR[k], alpha=0.35, hatch="////", edgecolor="white", lw=0.3)
    ax.set_ylabel("false records per case\n(mean over seeds)")
    ax.set_title("b  false records: sized (solid) and one-sided BND (hatched)", loc="left")
    ax.legend(handles=[Patch(facecolor="0.4", label="DEL / REP / INV / DUP / INS with a size"),
                       Patch(facecolor="0.4", alpha=0.35, hatch="////", edgecolor="white", label="one-sided BND")],
              frameon=False, loc="upper right")
    # c: false deleted / replaced / inverted bases per case
    ax = axes[2]
    for j, k in enumerate(callers):
        sub = false[(false.caller == k) & (false.type.isin(["DEL", "REP", "INV"]))]
        bp = sub.groupby("regime")["size"].sum() / n_seeds
        vals = np.array([bp.get(r, 0) for r in regimes], dtype=float)
        ax.bar(off(j), np.where(vals >= 1, vals, np.nan), w, color=COLOR[k])
        for xi, v in zip(off(j), vals):
            if v < 1:
                ax.text(xi, 1.25, "0", ha="center", va="bottom", fontsize=5.5, color=COLOR[k])
    ax.set_yscale("log"); ax.set_ylim(1, None)
    ax.set_ylabel("reference bases falsely reported\ndeleted / replaced / inverted per case")
    ax.set_title("c  length of the false deletions, replacements and inversions", loc="left")
    for ax in axes:
        ax.set_xticks(x); ax.set_xticklabels([regime_label(r) for r in regimes])
        ax.set_xlim(-0.6, len(regimes) - 0.4)
    fig.tight_layout(h_pad=1.6)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out_dir, f"is_family.{ext}"), dpi=300)

    # ---- numbers to the screen
    print(f"figure: {os.path.join(a.out_dir, 'is_family.pdf')} (+ .png); source data: is_family_source_data.csv, is_family_truth_source_data.csv")
    print(f"regimes: {regimes}; seeds per regime: {n_seeds}; callers: {callers}")
    for k in callers:
        m = matches[matches.caller == k]; f = false[false.caller == k]
        sized = f[f.type != "BND"]; big = f[(f.same_family == "yes") & (f["size"] >= 10000)]
        print(f"{k:<20} truth {len(m)}, TP {(m.status == 'TP').sum()}, partial {(m.status == 'partial').sum()}, "
              f"FN {(m.status == 'FN').sum()}, recall {(m.status == 'TP').mean():.3f}; false records {len(f)} "
              f"(sized {len(sized)}, BND {len(f) - len(sized)}), false DEL/REP/INV bp {int(f[f.type.isin(['DEL', 'REP', 'INV'])]['size'].sum())}, "
              f"same-family >= 10 kb {len(big)} in {big.case.nunique()} cases")
    per = false.groupby(["caller", "regime"]).size().unstack(fill_value=0).reindex(columns=regimes, fill_value=0)
    print("false records by caller x regime:\n" + per.to_string())


if __name__ == "__main__":
    main()
