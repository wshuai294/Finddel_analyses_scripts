#!/usr/bin/env python
"""Measured depth and read gates of the Nanopore isolates (isolate-pair benchmark, ONT layout).

For every isolate with <iso>/reads_qc.done (bench/ont_isolates/reads_qc.py step 4) writes
<ont_isolates>/qc_isolates.tsv, one row per isolate:
  isolate, species (isolates_public.tsv), runs (accepted runs named in reads_qc.done), qc_reads / qc_bases (the QC fastq
  <iso>.ont.qc.fq.gz, reads >= 1 kb), n50 (read N50 of the QC file), map_read_count / raw_read_count / ratio
  (<iso>.align.count.csv), chrom / chrom_len (isolates_public.tsv), chrom_depth = reference span of the PRIMARY
  alignments of the QC reads on the chromosome contig / chrom_len (<iso>.align.bam; not secondary, not supplementary),
  host_ok = chrom_depth >= HOST_DEPTH and ratio >= min_ratio, rel_ok = chrom_depth >= REL_DEPTH and ratio >= min_ratio.
HOST_DEPTH, REL_DEPTH and CAND["min_ratio"] are imported from bench/select_isolate_pairs.py (the PacBio benchmark's bars).
This table, not the ENA-based estimate of pairs_candidates.tsv (host_depth / rel_depth), is the depth that
bench/build_pair_case.py uses in the ont layout.
Usage: qc_table.py [--root DIR] [--threads 12] [-o qc_isolates.tsv]
"""
from __future__ import annotations

import argparse
import glob
import gzip
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from select_isolate_pairs import CAND, HOST_DEPTH, REL_DEPTH  # noqa: E402

FINDDEL = "/groups/banfield/projects/multienv/findel"
OROOT = f"{FINDDEL}/ont_isolates"
COLS = ["isolate", "species", "runs", "qc_reads", "qc_bases", "n50", "map_read_count", "raw_read_count", "ratio", "chrom",
        "chrom_len", "chrom_depth", "host_ok", "rel_ok"]


def n50(x) -> int:
    x = np.sort(np.asarray(x))[::-1]
    return int(x[np.searchsorted(np.cumsum(x), x.sum() / 2)]) if len(x) else 0


def fastq_lengths(fq: str) -> list[int]:
    out = []
    with gzip.open(fq, "rt") as fh:
        for i, ln in enumerate(fh):
            if i % 4 == 1:
                out.append(len(ln.rstrip("\n")))
    return out


def chrom_span(bam: str, chrom: str) -> int:
    span = 0
    with pysam.AlignmentFile(bam, "rb") as af:
        for r in af.fetch(chrom):
            if r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            span += r.reference_end - r.reference_start
    return span


def one(args) -> dict:
    iso, root, species, chrom, chrom_len = args
    d = os.path.join(root, iso)
    lens = fastq_lengths(os.path.join(d, f"{iso}.ont.qc.fq.gz"))
    cnt = pd.read_csv(os.path.join(d, f"{iso}.align.count.csv")).iloc[0]
    runs = open(os.path.join(d, "reads_qc.done")).read().split()[1]
    depth = chrom_span(os.path.join(d, f"{iso}.align.bam"), chrom) / chrom_len
    ratio = float(cnt["ratio"])
    return dict(isolate=iso, species=species, runs=runs, qc_reads=len(lens), qc_bases=sum(lens), n50=n50(lens),
                map_read_count=int(cnt["map_read_count"]), raw_read_count=int(cnt["raw_read_count"]), ratio=round(ratio, 5),
                chrom=chrom, chrom_len=chrom_len, chrom_depth=round(depth, 2),
                host_ok=bool(depth >= HOST_DEPTH and ratio >= CAND["min_ratio"]),
                rel_ok=bool(depth >= REL_DEPTH and ratio >= CAND["min_ratio"]))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--root", default=f"{OROOT}/iso")
    ap.add_argument("--table", default=f"{OROOT}/isolates_public.tsv")
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("-o", default=f"{OROOT}/qc_isolates.tsv")
    a = ap.parse_args()
    tab = pd.read_csv(a.table, sep="\t").set_index("isolate")
    isos = sorted(os.path.basename(os.path.dirname(f)) for f in glob.glob(os.path.join(a.root, "*", "reads_qc.done")))
    tasks = [(i, a.root, tab.loc[i, "species"], tab.loc[i, "chrom"], int(tab.loc[i, "chrom_len"])) for i in isos]
    with ProcessPoolExecutor(a.threads) as ex:
        rows = list(ex.map(one, tasks))
    d = pd.DataFrame(rows, columns=COLS)
    d.to_csv(a.o + ".tmp", sep="\t", index=False)
    os.replace(a.o + ".tmp", a.o)
    print(f"{len(d)} isolates with reads_qc.done -> {a.o}; host_ok {int(d.host_ok.sum())}, rel_ok {int(d.rel_ok.sum())}; "
          f"ratio < {CAND['min_ratio']}: {int((d.ratio < CAND['min_ratio']).sum())}; "
          f"depth < {HOST_DEPTH:g}: {int((d.chrom_depth < HOST_DEPTH).sum())}; < {REL_DEPTH:g}: {int((d.chrom_depth < REL_DEPTH).sum())}")


if __name__ == "__main__":
    main()
