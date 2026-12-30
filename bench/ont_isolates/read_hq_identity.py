#!/usr/bin/env python
"""Does an identity counted only over a read's confident bases estimate the molecule's identity better than the whole-read
identity plus the mean predicted error? (isolate-pair benchmark, ONT R10.4.1; run it on cases of the arm `ont_open`, whose BAM
holds every read: `finddel map --min-identity 0`.)

The error credit (finddel/signals.py `error_credit`) adds the read's MEAN predicted error to its observed identity; the
prediction's own spread is about half of itself, so a read of 3 % predicted error cannot be shown to be >= 0.995 identical.
This script measures a second statistic on the same alignments: the identity over the aligned bases whose Phred quality is
>= T ("confident bases"), for T in THRESHOLDS:
  errors      mismatches at confident bases
              + small insertion events (< 50 bases) whose inserted bases and two flanking bases are all confident
              + small deletion events (< 50 bases) whose two flanking bases are confident
  columns     confident aligned bases + the counted indel events
  id_hqT      1 - errors / columns
  pred_hqT    mean 10^(-Q/10) over the confident aligned bases (what the basecaller still predicts there)
  frac_hqT    confident aligned bases / aligned bases
and beside them the pipeline's values: obs (signals.read_identity), pred (mean predicted error of the aligned bases), indel
(small indel bases - events, per column), from which ev_half = obs + pred / 2 + indel and ev_whole = obs + pred + indel.

Two read sets per case:
  sample    every primary alignment of a read >= 1 kb whose name hash falls in 1 of --every (host and relative reads)
  carrier   every relative read with an alignment over a breakpoint of a core truth event (truth.tsv of the case; +-100 bp),
            one row per (event, read): the longest alignment of the read at that event

Writes <out>/reads.tsv.gz (sample), <out>/carriers.tsv.gz, <out>/summary.tsv (per statistic: host and relative quantiles,
auc = P(host > relative), the share of host and of relative reads at >= 0.98 and >= 0.995) and <out>/calibration.tsv (host
reads only, by T: observed error at confident bases against the predicted one, pooled).
Usage: read_hq_identity.py --out <dir> <case dir> [<case dir> ...]
"""
from __future__ import annotations

import argparse
import os
import sys
import zlib

import numpy as np
import pandas as pd
import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from finddel.signals import read_identity  # noqa: E402

THRESHOLDS = (10, 15, 20, 25, 30)
GAP_MIN = 50
MIN_LEN = 1000
PHRED_ERR = 10.0 ** (-np.arange(256) / 10.0)


def hq_row(aln: pysam.AlignedSegment, fa: pysam.FastaFile) -> dict | None:
    q = aln.query_qualities
    if q is None or not aln.cigartuples or aln.query_sequence is None:
        return None
    Q = np.asarray(q, dtype=np.uint8)
    S = np.frombuffer(aln.query_sequence.upper().encode(), dtype=np.uint8)
    R = np.frombuffer(fa.fetch(aln.reference_name, aln.reference_start, aln.reference_end).upper().encode(), dtype=np.uint8)
    qp = rp = 0
    mq, mm, evq = [], [], []                     # qualities of aligned bases, their mismatch flags, the quality of each event
    small = events = 0
    for op, n in aln.cigartuples:
        if op in (0, 7, 8):
            mq.append(Q[qp:qp + n])
            mm.append(S[qp:qp + n] != R[rp:rp + n])
            qp += n
            rp += n
        elif op == 1:
            if n < GAP_MIN:
                lo, hi = max(0, qp - 1), min(len(Q), qp + n + 1)
                evq.append(int(Q[lo:hi].min()))
                small += n
                events += 1
            qp += n
        elif op == 2:
            if n < GAP_MIN:
                lo, hi = max(0, qp - 1), min(len(Q), qp + 1)
                evq.append(int(Q[lo:hi].min()) if hi > lo else 0)
                small += n
                events += 1
            rp += n
        elif op == 3:
            rp += n
        elif op == 4:
            qp += n
    if not mq:
        return None
    mq = np.concatenate(mq)
    mm = np.concatenate(mm)
    evq = np.asarray(evq, dtype=np.int64)
    n_al = len(mq)
    row = dict(aligned=n_al, mean_pred=float(PHRED_ERR[mq].mean()), obs=read_identity(aln),
               indel=(small - events) / (n_al + small) if n_al + small else 0.0,
               mismatches=int(mm.sum()), indel_events=int(events))
    for t in THRESHOLDS:
        keep = mq >= t
        nb = int(keep.sum())
        err = int((mm & keep).sum()) + int((evq >= t).sum())
        cols = nb + int((evq >= t).sum())
        row[f"n_hq{t}"] = nb
        row[f"err_hq{t}"] = err
        row[f"id_hq{t}"] = 1.0 - err / cols if cols else np.nan
        row[f"pred_hq{t}"] = float(PHRED_ERR[mq[keep]].mean()) if nb else np.nan
        row[f"frac_hq{t}"] = nb / n_al
    return row


def role_of(name: str) -> str:
    return name.split("_", 1)[0]


def sample_reads(case: str, every: int) -> list[dict]:
    rows = []
    fa = pysam.FastaFile(os.path.join(case, "ref.fa"))
    with pysam.AlignmentFile(os.path.join(case, "sim.bam"), "rb") as af:
        for r in af.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            if (r.query_length or 0) < MIN_LEN or zlib.crc32(r.query_name.encode()) % every:
                continue
            row = hq_row(r, fa)
            if row is not None:
                rows.append(dict(case=case, name=r.query_name, role=role_of(r.query_name), **row))
    return rows


def carrier_reads(case: str) -> list[dict]:
    truth = pd.read_csv(os.path.join(case, "truth.tsv"), sep="\t")
    if "core" in truth.columns:
        truth = truth[truth["core"].astype(str).isin(["True", "1", "true"])]
    rows = []
    fa = pysam.FastaFile(os.path.join(case, "ref.fa"))
    with pysam.AlignmentFile(os.path.join(case, "sim.bam"), "rb") as af:
        for ev in truth.itertuples():
            if ev.contig not in af.references:       # a truth event on a contig that is not part of the case's reference
                continue
            best = {}
            for p in {int(ev.start), int(ev.end)}:
                for r in af.fetch(ev.contig, max(0, p - 100), p + 100):
                    if r.is_secondary or role_of(r.query_name) != "rel":
                        continue
                    if r.query_name not in best or r.query_alignment_length > best[r.query_name].query_alignment_length:
                        best[r.query_name] = r
            for name, r in best.items():
                row = hq_row(r, fa)
                if row is not None:
                    rows.append(dict(case=case, event_id=getattr(ev, "event_id", getattr(ev, "id", "")), contig=ev.contig,
                                     start=int(ev.start), end=int(ev.end), type=ev.type, name=name,
                                     supplementary=int(r.is_supplementary), mapq=r.mapping_quality, **row))
    return rows


def add_derived(d: pd.DataFrame) -> pd.DataFrame:
    d["ev_half"] = (d.obs + 0.5 * d.mean_pred + d.indel).clip(upper=1.0)
    d["ev_whole"] = (d.obs + d.mean_pred + d.indel).clip(upper=1.0)
    for t in THRESHOLDS:
        d[f"idc_hq{t}"] = (d[f"id_hq{t}"] + d[f"pred_hq{t}"]).clip(upper=1.0)     # + what is still predicted there
    return d


def auc(h: np.ndarray, r: np.ndarray) -> float:
    if not len(h) or not len(r):
        return float("nan")
    ranks = pd.Series(np.concatenate([h, r])).rank().to_numpy()
    return float((ranks[:len(h)].sum() - len(h) * (len(h) + 1) / 2) / (len(h) * len(r)))


def summarise(d: pd.DataFrame) -> pd.DataFrame:
    stats = ["obs", "ev_half", "ev_whole"] + [f"id_hq{t}" for t in THRESHOLDS] + [f"idc_hq{t}" for t in THRESHOLDS]
    out = []
    for s in stats:
        h = d.loc[d.role == "host", s].dropna().to_numpy()
        r = d.loc[d.role == "rel", s].dropna().to_numpy()
        row = dict(stat=s, n_host=len(h), n_rel=len(r), auc=round(auc(h, r), 4))
        for lab, v in (("host", h), ("rel", r)):
            for qv in (5, 25, 50):
                row[f"{lab}_q{qv}"] = round(float(np.percentile(v, qv)), 5) if len(v) else np.nan
            for cut in (0.98, 0.995):
                row[f"{lab}_ge{cut}"] = round(float((v >= cut).mean()), 4) if len(v) else np.nan
        out.append(row)
    return pd.DataFrame(out)


def calibration(d: pd.DataFrame) -> pd.DataFrame:
    h = d[d.role == "host"]
    out = []
    for t in THRESHOLDS:
        nb = h[f"n_hq{t}"].sum()
        out.append(dict(T=t, frac_bases=round(nb / h.aligned.sum(), 4), observed_error=round(h[f"err_hq{t}"].sum() / nb, 6),
                        predicted_error=round(float((h[f"pred_hq{t}"] * h[f"n_hq{t}"]).sum() / nb), 6)))
    return pd.DataFrame(out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cases", nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--every", type=int, default=20, help="sample 1 read in this many (by name hash)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    reads, carriers = [], []
    for case in a.cases:
        reads += sample_reads(case, a.every)
        carriers += carrier_reads(case)
        print(case, len(reads), len(carriers), flush=True)
    reads = add_derived(pd.DataFrame(reads))
    carriers = add_derived(pd.DataFrame(carriers))
    reads.to_csv(os.path.join(a.out, "reads.tsv.gz"), sep="\t", index=False)
    carriers.to_csv(os.path.join(a.out, "carriers.tsv.gz"), sep="\t", index=False)
    summarise(reads).to_csv(os.path.join(a.out, "summary.tsv"), sep="\t", index=False)
    calibration(reads).to_csv(os.path.join(a.out, "calibration.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    main()
