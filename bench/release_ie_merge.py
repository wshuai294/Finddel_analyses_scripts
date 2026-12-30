#!/usr/bin/env python
"""Join the element-context folder of a base release and of a delta release (shuai 2026-11-16: "新的计算只集中在新的
genome 上，已有的 genome 不要重复计算").

A context folder is what bench/release_ie_context.py, the hmmsearch runs and bench/release_ie_trna.py write for one
release (bench/indel_mobility_gene_data.py, the COMMAND.txt of Figures 2 and 3). All of it is per record, so the folder
of a release that grew is the base folder + the folder made on the new genomes alone (the delta, made with
REC_OFFSET = the number of records of the base so that the ids R<n> continue). This script only concatenates: every
table and FASTA of the base is copied as it is, the delta's rows follow. What is computed on ALL records together
(the sequence clusters of cpr_elements/cluster_elements.py, the tables of release_ie_classify.py, mobility_gene.tsv)
is NOT joined here: it is run on the joined folder afterwards.

usage: python bench/release_ie_merge.py <base folder> <delta folder> <out folder>
"""
import os
import shutil
import sys

BASE, DELTA, OUT = sys.argv[1:4]
TABLES = ["context_meta.tsv", "context_genes.tsv", "empty_genes.tsv", "empty_trna.tsv", "work/records_all.tsv"]
PLAIN = ["context.fna", "context_proteins.faa", "empty_windows_B.fna", "empty_windows_A.fna", "work/seq_primary.fna",
         "mob.domtbl", "promge.domtbl", "carrier.domtbl"]
STATIC = ["work/mob.hmm", "work/carrier.hmm", "work/carrier_names.tsv", "work/carrier_acc.tsv"]
os.makedirs(f"{OUT}/work", exist_ok=True)


def recs(folder):
    with open(f"{folder}/context_meta.tsv") as fh:
        next(fh)
        return [line.split("\t", 2)[:2] for line in fh]


b, d = recs(BASE), recs(DELTA)
assert not {r for r, _ in b} & {r for r, _ in d}, "base and delta share record ids (REC_OFFSET of the delta?)"
assert not {u for _, u in b} & {u for _, u in d}, "base and delta share a record_uid"
for fn in TABLES + PLAIN:
    present = [os.path.exists(f"{x}/{fn}") for x in (BASE, DELTA)]
    if not any(present):
        continue
    assert all(present), f"{fn}: in one folder only"
    with open(f"{OUT}/{fn}", "w") as fo:
        with open(f"{BASE}/{fn}") as fh:
            shutil.copyfileobj(fh, fo)
        with open(f"{DELTA}/{fn}") as fh:
            if fn in TABLES:
                assert fh.readline() == open(f"{BASE}/{fn}").readline(), f"{fn}: columns differ"
            shutil.copyfileobj(fh, fo)
    print(f"{fn}: joined")
for fn in STATIC:
    if os.path.exists(f"{BASE}/{fn}"):
        shutil.copy(f"{BASE}/{fn}", f"{OUT}/{fn}")
print(f"{len(b):,} + {len(d):,} = {len(b) + len(d):,} records -> {OUT}")
