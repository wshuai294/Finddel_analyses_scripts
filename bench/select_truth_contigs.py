#!/usr/bin/env python
"""Choose the held-out susan contigs of the curated truth set (results/mac_truth_v1).

A contig is held out when its name never appears in the development record: docs/, CLAUDE*.md, the auto
memory, any audit records / audit table, the mac rerun list and the reliable / gold tables (names given on
the command line through --touched, one per line). From the rest, contigs at >= --min-depth are drawn at
random per stratum (depth band x CPR / other) with a fixed seed, so the list is written before any run and
can be reproduced.
"""
import argparse
import random

import pandas as pd

BANDS = [(10, 30, "10-30"), (30, 100, "30-100"), (100, float("inf"), ">100")]


def band(depth):
    for lo, hi, name in BANDS:
        if lo <= depth < hi:
            return name
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--per-contig", required=True, help="summary_per_contig.tsv (contig, length, depth_full, phylum)")
    ap.add_argument("--touched", required=True, help="contig names used in development, one per line")
    ap.add_argument("--quota", default="10-30:CPR=7,10-30:other=8,30-100:CPR=6,30-100:other=6,>100:CPR=9,>100:other=9",
                    help="stratum=count; a stratum with fewer contigs gives all it has")
    ap.add_argument("--min-depth", type=float, default=10)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    touched = {l.strip() for l in open(a.touched) if l.strip()}
    df = pd.read_csv(a.per_contig, sep="\t", dtype={"contig": str})
    df = df[~df.contig.isin(touched) & (df.depth_full >= a.min_depth)].copy()
    df["band"] = df.depth_full.map(band)
    df["group"] = df.phylum.fillna("").str.contains("Patescibacteriota").map({True: "CPR", False: "other"})
    df = df.sort_values("contig")  # input order must not change the draw

    rng = random.Random(a.seed)
    picks = []
    for item in a.quota.split(","):
        key, n = item.split("=")
        b, g = key.split(":")
        pool = df[(df.band == b) & (df.group == g)]
        idx = sorted(rng.sample(list(pool.index), min(int(n), len(pool))))
        picks.append(df.loc[idx].assign(stratum=key))
    out = pd.concat(picks)
    cols = ["contig", "stratum", "length", "depth_full", "phylum", "genus", "records"]
    out[cols].to_csv(a.out, sep="\t", index=False)
    print(out.groupby("stratum").agg(n=("contig", "size"), mb=("length", lambda x: x.sum() / 1e6)))
    print(f"{len(out)} contigs, {out.length.sum() / 1e6:.1f} Mb")


if __name__ == "__main__":
    main()
