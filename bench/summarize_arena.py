#!/usr/bin/env python3
"""Aggregate the repeat-arena cases: verdict counts per payload architecture and arm, and per stratum.

Writes three tables next to `--out-prefix`:
  <prefix>_sites.tsv     every site of every case, one row per arm (the source data behind any figure)
  <prefix>_by_arch.tsv   architecture x arm -> verdict counts, plus median length ratio and recovered fraction
  <prefix>_by_stratum.tsv  the same split by AF and by the number of relatives
"""
from __future__ import annotations

import argparse
import collections
import csv
import glob
import os
import re

VERDICTS = ["CLOSED_CORRECT", "CLOSED_COLLAPSED", "CLOSED_EXPANDED", "CLOSED_WRONG", "ALLELE_MISSED", "LOWER_BOUND", "NOTHING"]
ARMS = ["A", "B", "C"]
ARM_NAME = {"A": "pipeline (greedy)", "B": "greedy + backtracking", "C": "recruit + assemble"}


def median(v):
    v = sorted(x for x in v if x is not None)
    return round(v[len(v) // 2], 3) if v else ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args()

    rows = []
    for f in sorted(glob.glob(os.path.join(a.root, "*", "arena.tsv"))):
        case = os.path.basename(os.path.dirname(f))
        m = re.match(r"af([\d.]+)_rel(\d+)_s(\d+)", case)
        for r in csv.DictReader(open(f), delimiter="\t"):
            r["case"] = case
            r["af"], r["relatives"], r["seed"] = (m.group(1), m.group(2), m.group(3)) if m else ("", "", "")
            rows.append(r)
    if not rows:
        raise SystemExit(f"no arena.tsv under {a.root}")

    with open(a.out_prefix + "_sites.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)

    def table(keyfun, path, keyname):
        agg = collections.defaultdict(lambda: collections.Counter())
        ratios = collections.defaultdict(list); covs = collections.defaultdict(list)
        secs = collections.defaultdict(list)
        for r in rows:
            k = keyfun(r)
            agg[k][r["verdict"]] += 1
            try:
                ratios[k].append(float(r["len_ratio"]))
                covs[k].append(float(r["covered"]))
            except (ValueError, KeyError):
                pass
            try:
                secs[k].append(float(r["seconds"]))
            except (ValueError, KeyError, TypeError):
                pass
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(keyname + ["arm_name", "sites"] + VERDICTS +
                       ["median_len_ratio", "median_covered", "median_seconds"])
            for k in sorted(agg):
                c = agg[k]
                w.writerow(list(k) + [ARM_NAME.get(k[-1], k[-1]), sum(c.values())] +
                           [c[v] for v in VERDICTS] +
                           [median(ratios[k]), median(covs[k]), median(secs[k])])
        return agg

    by_arch = table(lambda r: (r["arch"], r["arm"]), a.out_prefix + "_by_arch.tsv", ["arch", "arm"])
    table(lambda r: (r["af"], r["relatives"], r["arch"], r["arm"]),
          a.out_prefix + "_by_stratum.tsv", ["af", "relatives", "arch", "arm"])

    archs = sorted({k[0] for k in by_arch})
    width = max(len(x) for x in archs)
    print(f"{'architecture':{width}s} " + "".join(f"{ARM_NAME[x]:>26s}" for x in ARMS))
    print(f"{'':{width}s} " + "".join(f"{'correct/collapsed/wrong/LB/-':>26s}" for _ in ARMS))
    for arch in archs:
        line = f"{arch:{width}s} "
        for arm in ARMS:
            c = by_arch.get((arch, arm))
            line += f"{'/'.join(str(c[v]) for v in VERDICTS) if c else '-':>26s}"
        print(line)
    print()
    tot = collections.defaultdict(collections.Counter)
    for r in rows:
        tot[r["arm"]][r["verdict"]] += 1
    for arm in ARMS:
        if tot[arm]:
            n = sum(tot[arm].values())
            print(f"arm {arm} {ARM_NAME[arm]:24s} n={n:4d}  " +
                  ", ".join(f"{v} {tot[arm][v]} ({100*tot[arm][v]/n:.0f} %)" for v in VERDICTS))


if __name__ == "__main__":
    main()
