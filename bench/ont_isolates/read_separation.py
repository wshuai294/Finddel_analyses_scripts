#!/usr/bin/env python
"""Which read statistic separates host reads from relative reads? (isolate-pair benchmark, ONT; run it on a case of the
arm `ont_open`, whose BAM was made with `finddel map --min-identity 0`, so no read was dropped by an identity cut).

For every PRIMARY alignment of a read >= 1 kb in <case>/sim.bam: role (host / rel, the read-name prefix), mean_q, id_finddel,
id_gapcomp, id_sub, aligned_frac. The values are those of bench/ont_isolates/reads_qc.py (its `read_row` and `mean_phred`
are imported, not re-implemented; the homopolymer columns need the reference and are not used here).
  id_finddel  finddel.signals.read_identity (the pipeline's own, event gaps >= 50 bp excluded)
  id_gapcomp  matches / (matches + mismatches + insertion events + deletion events)
  id_sub      matches / (matches + mismatches)
  mean_q      Phred value of the mean error probability

Writes <case>/read_separation.tsv.gz (one row per read) and <case>/read_separation_summary.tsv, one row per (statistic,
subset) with subset `all` or `q20` (reads with mean_q >= 20): n_host, n_rel, the quantiles 5 / 10 / 25 / 50 / 75 / 90 / 95 of
host and of relative reads, auc = P(host value > relative value) (ties count 1/2; 0.5 = no separation), and for p in 90 / 95 / 99
the cut that p % of host reads pass (the (100-p)th percentile of the host values; pass = value >= cut) and the fraction of
relative reads that pass it (rel_pass_h90 / 95 / 99). The statistic mean_q is summarised the same way.
NOT done: a restriction to relative reads from regions that differ from the host. A relative read from a region identical to the
host is indistinguishable from a host read by construction, so the all-reads numbers understate what a divergent read shows;
truth.tsv holds InDel events only (no SNP-level divergence), so the divergent-region subset cannot be defined from it without
inventing a rule, and it is left out.
Usage: read_separation.py <case dir> [<case dir> ...]
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd
import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from reads_qc import COLS, MIN_LEN, read_row  # noqa: E402

STATS = ["id_finddel", "id_gapcomp", "id_sub", "mean_q"]
QS = [5, 10, 25, 50, 75, 90, 95]


def read_table(bam: str) -> pd.DataFrame:
    rows = []
    with pysam.AlignmentFile(bam, "rb") as af:
        for r in af.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or not r.cigartuples:
                continue
            row = dict(zip(COLS, read_row(r, None)))
            if row["length"] < MIN_LEN:
                continue
            role = r.query_name.split("_", 1)[0]
            rows.append(dict(name=r.query_name, role=role, length=row["length"], mean_q=row["mean_q"],
                             aligned_frac=row["aligned_frac"], id_finddel=row["id_finddel"], id_gapcomp=row["id_gapcomp"],
                             id_sub=row["id_sub"]))
    return pd.DataFrame(rows)


def auc_host_gt_rel(h: np.ndarray, r: np.ndarray) -> float:
    """P(host > rel) + 0.5 P(tie), by ranks."""
    if len(h) == 0 or len(r) == 0:
        return float("nan")
    rk = pd.Series(np.concatenate([h, r])).rank().values
    return float((rk[:len(h)].sum() - len(h) * (len(h) + 1) / 2) / (len(h) * len(r)))


def summarise(d: pd.DataFrame) -> pd.DataFrame:
    out = []
    for subset, sub in (("all", d), ("q20", d[d.mean_q >= 20])):
        for st in STATS:
            x = sub.dropna(subset=[st])
            h, r = x[x.role == "host"][st].values, x[x.role == "rel"][st].values
            row = dict(stat=st, subset=subset, n_host=len(h), n_rel=len(r), auc=round(auc_host_gt_rel(h, r), 4))
            for q in QS:
                row[f"host_q{q:02d}"] = round(float(np.percentile(h, q)), 5) if len(h) else np.nan
            for q in QS:
                row[f"rel_q{q:02d}"] = round(float(np.percentile(r, q)), 5) if len(r) else np.nan
            for p in (90, 95, 99):
                cut = float(np.percentile(h, 100 - p)) if len(h) else np.nan
                row[f"cut_h{p}"] = round(cut, 5)
                row[f"rel_pass_h{p}"] = round(float((r >= cut).mean()), 4) if len(r) else np.nan
            out.append(row)
    return pd.DataFrame(out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cases", nargs="+")
    a = ap.parse_args()
    for cd in a.cases:
        d = read_table(os.path.join(cd, "sim.bam"))
        d.to_csv(os.path.join(cd, "read_separation.tsv.gz"), sep="\t", index=False, compression="gzip")
        s = summarise(d)
        s.to_csv(os.path.join(cd, "read_separation_summary.tsv"), sep="\t", index=False)
        print(f"{cd}: {len(d)} reads ({int((d.role == 'host').sum())} host, {int((d.role == 'rel').sum())} rel)", file=sys.stderr)
        print(s[["stat", "subset", "n_host", "n_rel", "auc", "rel_pass_h90", "rel_pass_h95", "rel_pass_h99"]].to_string(index=False))


if __name__ == "__main__":
    main()
