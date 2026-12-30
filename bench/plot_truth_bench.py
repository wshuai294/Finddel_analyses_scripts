#!/usr/bin/env python
"""Figure of the curated susan truth benchmark (bench/score_truth.py output).

--build writes the source data next to the figure (one row per truth event x caller, one row per call); the plot
reads only those two CSVs. Run --build in env finddel (or any pandas), the plot in env sv_bench.
  a  precision and recall (truth tier 1 + 2) per caller
  b  recall by event size
  c  what each caller's complete INS / DEL calls are: TP, error (FALSE hypothesis, duplicate, wrong size /
     breakpoint), or not evaluable (the audit could not prove or refute the hypothesis)
"""
import argparse
import os

import pandas as pd
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import normalize_frame

CALLERS = ["Finddel", "sniffles2", "sniffles2_besteffort", "cuteSV", "SVIM"]
LABEL = {"Finddel": "Finddel", "sniffles2": "sniffles2", "sniffles2_besteffort": "sniffles2 best-effort", "cuteSV": "cuteSV", "SVIM": "SVIM"}
COLOR = {"Finddel": "#D55E00", "sniffles2": "#0072B2", "sniffles2_besteffort": "#E69F00", "cuteSV": "#009E73", "SVIM": "#CC79A7"}
BINS = [(50, 500, "50-500"), (500, 2000, "500-2k"), (2000, 10000, "2k-10k"), (10000, 100001, "10k-100k")]
OUTCOME = [("TP", "TP", "#4D4D4D"), ("error_false", "error: no read carries it", "#D55E00"),
           ("error_duplicate", "error: duplicate record", "#F0A070"), ("error_other", "error: wrong size / breakpoint", "#F8D5C0"),
           ("ignored", "not evaluable", "#DDDDDD")]


def size_bin(n):
    for lo, hi, lab in BINS:
        if lo <= n < hi:
            return lab
    return ">100k"


def build(score_dir, out):
    m = normalize_frame(pd.read_csv(os.path.join(score_dir, "truth_matches.tsv"), sep="\t"))
    c = normalize_frame(pd.read_csv(os.path.join(score_dir, "calls.tsv"), sep="\t"))
    m["contig"] = m.contig.str.replace("CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_", "", regex=False)
    c["contig"] = c.contig.str.replace("CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_", "", regex=False)
    m["size_bin"] = m["size"].map(size_bin)
    m[["caller", "contig", "type", "start", "end", "size", "size_bin", "tier", "status", "call_id", "call_size", "distance"]].to_csv(
        os.path.join(out, "truth_bench_events_source_data.csv"), index=False)
    c["outcome"] = ["TP" if s == "TP" else s if s in ("error_false", "error_duplicate") else "error_other" if s.startswith("error")
                    else "ignored" for s in c.status]
    c[["caller", "contig", "id", "type", "pos", "end", "size", "hyp", "verdict", "status", "outcome"]].to_csv(
        os.path.join(out, "truth_bench_calls_source_data.csv"), index=False)


def plot(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 7, "pdf.fonttype": 42})
    ev = normalize_frame(pd.read_csv(os.path.join(out, "truth_bench_events_source_data.csv")))
    ca = normalize_frame(pd.read_csv(os.path.join(out, "truth_bench_calls_source_data.csv")))
    fig, axes = plt.subplots(1, 3, figsize=(183 / 25.4, 72 / 25.4), gridspec_kw={"width_ratios": [1.1, 1.1, 0.9]})
    # a
    ax = axes[0]
    rows = []
    for k, cl in enumerate(CALLERS):
        e, c = ev[ev.caller == cl], ca[ca.caller == cl]
        tp_c = int((c.outcome == "TP").sum()); err = int(c.outcome.str.startswith("error").sum())
        prec = tp_c / (tp_c + err) if tp_c + err else float("nan")
        rec = (e.status == "TP").mean() if len(e) else float("nan")
        rows.append((cl, prec, rec, tp_c, err, int((e.status == "TP").sum()), len(e)))
        ax.bar(k - 0.19, prec, 0.36, color=COLOR[cl])
        ax.bar(k + 0.19, rec, 0.36, color=COLOR[cl], alpha=0.45, hatch="///", edgecolor="white", linewidth=0)
        ax.text(k - 0.21, prec + 0.01, f"{prec:.2f}", ha="center", va="bottom", fontsize=5, rotation=90)
        ax.text(k + 0.21, rec + 0.01, f"{rec:.2f}", ha="center", va="bottom", fontsize=5, rotation=90)
    ax.set_xticks(range(len(CALLERS)))
    ax.set_xticklabels([LABEL[c] for c in CALLERS], fontsize=6, rotation=35, ha="right")
    ax.set_ylim(0, 1.2)
    ax.set_ylabel("value")
    n_truth = len(ev[ev.caller == "Finddel"])
    ax.set_title(f"a  precision (solid), recall (hatched)\n{n_truth} curated events", fontsize=7, loc="left")
    # b
    ax = axes[1]
    labs = [b[2] for b in BINS if (ev[ev.caller == "Finddel"].size_bin == b[2]).any()]   # empty bins not drawn
    for cl in CALLERS:
        e = ev[ev.caller == cl]
        ys = [(e[e.size_bin == b].status == "TP").mean() if (e.size_bin == b).any() else float("nan") for b in labs]
        ax.plot(range(len(labs)), ys, "-o", color=COLOR[cl], ms=3, lw=1, label=LABEL[cl])
    n = [int((ev[ev.caller == "Finddel"].size_bin == b).sum()) for b in labs]
    ax.set_xticks(range(len(labs)))
    ax.set_xticklabels([f"{b}\n(n={k})" for b, k in zip(labs, n)], fontsize=6)
    ax.set_ylim(-0.03, 1.05)
    ax.set_ylabel("recall")
    ax.set_xlabel("event size (bp)")
    ax.set_title("b  recall by size", fontsize=7, loc="left")
    ax.legend(fontsize=5.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=2)
    # c
    ax = axes[2]
    for k, cl in enumerate(CALLERS):
        c = ca[ca.caller == cl]
        bottom = 0
        for key, lab, col in OUTCOME:
            v = int((c.outcome == key).sum())
            ax.bar(k, v, 0.7, bottom=bottom, color=col, label=lab if k == 0 else None, edgecolor="white", linewidth=0.3)
            bottom += v
        ax.text(k, bottom + 1, str(bottom), ha="center", va="bottom", fontsize=5.5)
    ax.set_xticks(range(len(CALLERS)))
    ax.set_xticklabels([LABEL[c] for c in CALLERS], fontsize=6, rotation=35, ha="right")
    ax.set_ylabel("complete INS / DEL calls")
    ax.set_title("c  every call, by audit outcome", fontsize=7, loc="left")
    ax.legend(fontsize=5.5, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, f"truth_bench.{ext}"), dpi=300)
    pd.DataFrame(rows, columns=["caller", "precision", "recall", "TP_calls", "error_calls", "TP_events", "n_events"]).to_csv(
        os.path.join(out, "truth_bench_summary.csv"), index=False)
    print(f"figure {os.path.join(out, 'truth_bench.pdf')}")
    print(f"source data {os.path.join(out, 'truth_bench_events_source_data.csv')}, {os.path.join(out, 'truth_bench_calls_source_data.csv')}")
    for r in rows:
        print(f"{r[0]}: precision {r[1]:.3f} ({r[3]} TP / {r[4]} errors), recall {r[2]:.3f} ({r[5]} / {r[6]})")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--score-dir", help="bench/score_truth.py output (with --build)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--build", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    if a.build:
        build(a.score_dir, a.out)
    else:
        plot(a.out)


if __name__ == "__main__":
    main()
