#!/usr/bin/env python
"""Do the reads that carry an InDel come from the genome's own strain or from a diverged strain? Substitution density of the
supporting reads in the FLANKS of the event (shuai 2026-11-13).

Why not read_identity_median of the release table: it is the identity of the whole alignment with only the I / D operations
>= 50 bp taken out (finddel/signals.read_identity). A replaced segment that the aligner lays down partly as mismatches or small
indels lowers it by itself, so for REP it measures the event, not the strain.

Per record (FILTER PASS; dataset human, or the datasets of the second argument, `all` = every dataset but phage): the supporting
reads named in the VCF (READS, up to five) are taken from the genome's one-genome BAM (<genome>.nc.bam beside the genome FASTA,
every alignment segment of the read on the contig). Compared
columns = aligned (M / = / X) columns whose reference position is more than MARGIN bp away from every record of the genome's VCF
(this record and all others, any type; POS - MARGIN .. END + MARGIN) and more than 30 bp from an alignment end. Substitutions are
counted against the genome FASTA; indels are not counted (HiFi homopolymer errors).
  flank_sub_rate   substitutions / compared columns, summed over the record's supporting reads (>= MIN_COLS columns, else blank)
  baseline         the same for up to 30 other primary reads over the locus that are not supporting reads of any record there
                   (reads of the reference allele, whatever strain)
  sub_rate_0.5-2kb / 2-5kb / gt5kb   the supporting reads' rate by distance from the record's interval (>= 1,000 columns): a
                   rate that stays up beyond 5 kb is a diverged strain, one that falls to zero is a local tract
Output: <out dir>/flank_divergence.tsv, one row per record.
usage: python bench/infant_indel_flank_divergence.py <out dir> [human | all | <dataset>,<dataset>..]     (env finddel)
"""
import collections
import csv
import glob
import os
import sys

import numpy as np
import pysam

OUT = sys.argv[1]
DATASETS = sys.argv[2] if len(sys.argv) > 2 else "human"
ROOT = "/groups/banfield/projects/multienv/findel"
REL = f"{ROOT}/release/complete_indels_2026-11-11"
MARGIN, EDGE, MIN_COLS, REACH = 500, 30, 2000, 25000
csv.field_size_limit(10 ** 9)


BINS = ((MARGIN, 2000, "0.5-2kb"), (2000, 5000, "2-5kb"), (5000, 10 ** 9, "gt5kb"))


def subs(aln, G, masked, s=None, e=None):
    """(compared columns, substitutions) of one alignment segment outside the masked reference positions; with s, e (the
    record's interval, 1-based) also [(columns, substitutions)] per distance bin from the interval (BINS)"""
    by = np.zeros((len(BINS), 2), int)
    seq = aln.query_sequence
    if seq is None:
        return 0, 0
    q = np.frombuffer(seq.upper().encode(), dtype=np.uint8)
    lo, hi = aln.reference_start + EDGE, aln.reference_end - EDGE
    qp, rp, cols, mm = 0, aln.reference_start, 0, 0
    for op, n in aln.cigartuples:
        if op in (0, 7, 8):
            a, b = max(rp, lo), min(rp + n, hi)
            if b > a:
                keep = ~masked[a:b]
                x = q[qp + a - rp:qp + b - rp][keep]
                y = G[a:b][keep]
                cols += int(keep.sum())
                mm += int((x != y).sum())
                if s is not None:
                    pos = np.arange(a, b)[keep] + 1
                    dist = np.maximum(np.maximum(s - pos, pos - e), 0)
                    for i, (d0, d1, _) in enumerate(BINS):
                        k = (dist >= d0) & (dist < d1)
                        by[i] += int(k.sum()), int((x[k] != y[k]).sum())
            qp += n
            rp += n
        elif op in (1, 4):
            qp += n
        elif op in (2, 3):
            rp += n
    return (cols, mm) if s is None else (cols, mm, by)


recs = [r for r in csv.DictReader(open(f"{REL}/complete_indels_ge500bp.tsv"), delimiter="\t")
        if r["filter"] == "PASS" and (r["dataset"] != "phage" if DATASETS == "all" else r["dataset"] in DATASETS.split(","))]
GEN = {r["genome_id"]: r for r in csv.DictReader(open(f"{REL}/genomes.tsv"), delimiter="\t")}
by_g = collections.defaultdict(list)
for r in recs:
    by_g[r["genome_id"]].append(r)
rows = []
for g, rs in by_g.items():
    G = np.frombuffer("".join(l.strip() for l in open(rs[0]["genome_fasta"]) if l[0] != ">").upper().encode(), dtype=np.uint8)
    masked = np.zeros(len(G), bool)
    reads_of, support = {}, set()
    for l in open(f"{REL}/{GEN[g]['vcf']}"):
        if l[0] == "#":
            continue
        f = l.split("\t")
        d = dict(x.split("=", 1) if "=" in x else (x, "1") for x in f[7].split(";"))
        pos, end = int(f[1]), int(d.get("END", f[1]))
        masked[max(pos - MARGIN, 0):end + MARGIN] = True
        names = [x for x in d.get("READS", "").split("|") if x and x != "0"]
        reads_of[f"{g}|{f[2]}"] = names
        support.update(names)
    bam = pysam.AlignmentFile(rs[0]["genome_fasta"][:-3] + ".nc.bam")
    for r in rs:
        s, e = int(r["start"]), int(r["end"])
        names = set(reads_of.get(r["record_uid"], []))
        c_sup = m_sup = c_ref = m_ref = n_ref = 0
        by = np.zeros((len(BINS), 2), int)
        found = set()
        for aln in bam.fetch(r["contig"], max(s - REACH, 0), min(e + REACH, len(G))):
            if aln.is_unmapped or aln.is_secondary:
                continue
            if aln.query_name in names:
                c, m, b_ = subs(aln, G, masked, s, e)
                c_sup += c
                m_sup += m
                by += b_
                found.add(aln.query_name)
            elif aln.query_name not in support and not aln.is_supplementary and n_ref < 30 and aln.reference_start < s - 200 and aln.reference_end > e + 200:
                c, m = subs(aln, G, masked)
                if c >= 500:
                    c_ref += c
                    m_ref += m
                    n_ref += 1
        rows.append(dict(record_uid=r["record_uid"], reads_named=len(names), reads_found=len(found), flank_columns=c_sup, flank_substitutions=m_sup,
                         flank_sub_rate=f"{m_sup / c_sup:.6f}" if c_sup >= MIN_COLS else "", baseline_reads=n_ref, baseline_columns=c_ref,
                         baseline_sub_rate=f"{m_ref / c_ref:.6f}" if c_ref >= MIN_COLS else "",
                         **{f"columns_{lab}": int(by[i, 0]) for i, (_, _, lab) in enumerate(BINS)},
                         **{f"sub_rate_{lab}": f"{by[i, 1] / by[i, 0]:.6f}" if by[i, 0] >= 1000 else "" for i, (_, _, lab) in enumerate(BINS)}))
    bam.close()
with open(f"{OUT}/flank_divergence.tsv", "w") as fo:
    w = csv.DictWriter(fo, list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
print("records", len(rows), "with a flank rate", sum(r["flank_sub_rate"] != "" for r in rows), "with a baseline", sum(r["baseline_sub_rate"] != "" for r in rows))
