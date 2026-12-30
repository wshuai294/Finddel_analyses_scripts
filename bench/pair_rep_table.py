#!/usr/bin/env python
"""Replacements (REP) of the isolate-pair benchmark as a class of their own (shuai 2026-12-05: not in the main figure,
which counts INS and DEL only, but reported).

Input: the tables of bench/summarize_pairs.py run with --truth-root <truth_v2> (bench/pair_truth.py method 3: a
replacement = a break between two collinear assembly alignments; core when the asm5 and the asm10 pass give the same
break, tolerated when one does). Recall is counted on the core REP events (TP / all; `seen` adds imprecise, partial and
mistyped: a record is at the event but a breakpoint, the length or the type differs). Precision is counted on the REP
records (class TP or FALSE; zone = a breakpoint in a tolerance zone, below_bar = smaller than 500 bp, neither counted).
Callers without a REP type have no REP record; their INS / DEL records at a REP event show in the status columns.

Usage: python bench/pair_rep_table.py <eval dir> [--depth 30] [--min-af 0.1] [--out DIR]
Writes <out>/rep_recall.tsv, rep_precision.tsv and rep_summary.md (default out = the eval dir).
"""
from __future__ import annotations

import argparse
import os

import pandas as pd

STATUSES = ["TP", "imprecise", "partial", "mistyped", "FN"]
BINS = ["0.5-2kb", "2-10kb", "10-50kb", ">=50kb"]


def recall_table(e: pd.DataFrame, key: str | None) -> pd.DataFrame:
    rows = []
    groups = [("all", e)] if key is None else [(str(k), g) for k, g in e.groupby(key, sort=True, observed=True)]
    for lab, g in groups:
        for arm, h in g.groupby("arm", sort=True):
            n = len(h)
            c = {s: int((h.status == s).sum()) for s in STATUSES}
            rows.append(dict(stratum_kind=key or "overall", stratum=lab, arm=arm, n=n, events=h.event_id.nunique(),
                             cases=h.case.nunique(), **c, recall=round(c["TP"] / n, 4) if n else float("nan"),
                             seen=round((n - c["FN"]) / n, 4) if n else float("nan")))
    return pd.DataFrame(rows)


def precision_table(r: pd.DataFrame, key: str | None) -> pd.DataFrame:
    rows = []
    groups = [("all", r)] if key is None else [(str(k), g) for k, g in r.groupby(key, sort=True, observed=True)]
    for lab, g in groups:
        for arm, h in g.groupby("arm", sort=True):
            c = h["class"].value_counts()
            tp, fa = int(c.get("TP", 0)), int(c.get("FALSE", 0))
            rows.append(dict(stratum_kind=key or "overall", stratum=lab, arm=arm, records=len(h), TP=tp, FALSE=fa,
                             zone=int(c.get("zone", 0)), below_bar=int(c.get("below_bar", 0)),
                             incomplete=int(c.get("incomplete", 0)),
                             precision=round(tp / (tp + fa), 4) if tp + fa else float("nan")))
    return pd.DataFrame(rows)


def md(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    out += ["| " + " | ".join(str(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join(out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("eval_dir"); ap.add_argument("--depth", type=float, default=30.0)
    ap.add_argument("--min-af", type=float, default=0.1); ap.add_argument("--out", default=None)
    a = ap.parse_args()
    out = a.out or a.eval_dir
    os.makedirs(out, exist_ok=True)
    e = pd.read_csv(os.path.join(a.eval_dir, "events.tsv"), sep="\t", low_memory=False)
    r = pd.read_csv(os.path.join(a.eval_dir, "records.tsv"), sep="\t", low_memory=False)
    e = e[e.depth.eq(a.depth) & e.bg.eq(0) & (e.a >= a.min_af - 1e-9) & e.type.eq("REP")].copy()
    r = r[r.depth.eq(a.depth) & r.bg.eq(0) & (r.a >= a.min_af - 1e-9) & r.type.eq("REP")].copy()
    e["size_bin"] = pd.Categorical(e["size_bin"], BINS, ordered=True)
    rec = pd.concat([recall_table(e, None), recall_table(e, "size_bin"), recall_table(e, "a")], ignore_index=True)
    pre = pd.concat([precision_table(r, None), precision_table(r, "a")], ignore_index=True)
    rec.to_csv(os.path.join(out, "rep_recall.tsv"), sep="\t", index=False)
    pre.to_csv(os.path.join(out, "rep_precision.tsv"), sep="\t", index=False)
    text = (f"# Replacements of the isolate pairs (depth {a.depth:g}, no background, allele fraction >= {a.min_af:g})\n\n"
            f"Core REP events: {e.event_id.nunique()} in {e.case.nunique()} cases ({len(e) // max(e.arm.nunique(), 1)} event x case rows per arm).\n\n"
            f"## Recall on the core REP events\n\n{md(rec)}\n\n## Precision of the REP records\n\n{md(pre)}\n")
    with open(os.path.join(out, "rep_summary.md"), "w") as fh:
        fh.write(text)
    print(text)


if __name__ == "__main__":
    main()
