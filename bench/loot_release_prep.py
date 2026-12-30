#!/usr/bin/env python
"""LOOT RNA on the current release, step 1: the genomes of a release of bench/release_complete_indels.py
(genomes.tsv, one circular contig per genome) joined into search chunks for cmsearch (RF03000).
chunk_0.fna = the CPR genomes, chunk_1 .. chunk_<n-1> = every other genome, balanced by size; the sequence name is the
genome_id. Writes <out>/chunks/chunk_<i>.fna and <out>/genomes_scanned.tsv (genome_id, host_group, dataset, length, chunk).
usage (env finddel): python bench/loot_release_prep.py <release dir> <out dir> [n_chunks=10]
"""
import csv
import os
import sys

import pysam

REL, OUT = sys.argv[1], sys.argv[2]
N = int(sys.argv[3]) if len(sys.argv) > 3 else 10
os.makedirs(f"{OUT}/chunks", exist_ok=True)
rows = list(csv.DictReader(open(f"{REL}/genomes.tsv"), delimiter="\t"))
load = [0] * N
fh = [open(f"{OUT}/chunks/chunk_{i}.fna", "w") for i in range(N)]
with open(f"{OUT}/genomes_scanned.tsv", "w") as tab:
    tab.write("genome_id\thost_group\tdataset\tgenome_length\tchunk\n")
    for r in sorted(rows, key=lambda r: -int(r["genome_length"])):
        i = 0 if r["host_group"] == "CPR" else min(range(1, N), key=lambda k: load[k])
        fa = pysam.FastaFile(r["genome_fasta"])
        assert len(fa.references) == 1, r["genome_id"]
        s = fa.fetch(fa.references[0])
        fh[i].write(f">{r['genome_id']}\n{s}\n")
        load[i] += len(s)
        tab.write(f"{r['genome_id']}\t{r['host_group']}\t{r['dataset']}\t{len(s)}\t{i}\n")
print("chunks (Mb):", [round(x / 1e6, 1) for x in load])
