#!/usr/bin/env python
"""Restrict an element-context folder to the genomes of a (smaller) release, KEEPING the record ids (shuai 2026-11-20:
the asthma cohort is excluded from every analysis; the counterpart of bench/release_ie_merge.py, which grows a folder).

Why the ids are kept: the ids R00001 ... of a context folder are cited all over the project's reports and tables, so the
folder of a release without a cohort is the base folder FILTERED, not rebuilt by bench/release_ie_context.py (that would
renumber every record). Everything in a context folder is per record (genes, proteins, HMM hits, empty-site windows,
tRNAs), so a filtered row / sequence is exactly what a rebuild would have produced for that record, with two exceptions
that stay as they were drawn: null_mean / null_max of context_meta.tsv (the direct-repeat null is drawn among the records
of the folder).

Written to S_NEW: the per-record INPUT files of S_BASE for the records whose genome is in REL_NEW/genomes.tsv, in the
order of the base: context_meta.tsv, context.fna, context_genes.tsv, context_proteins.faa, mob.domtbl, promge.domtbl,
carrier.domtbl (hmmer domtblout: data lines filtered by target protein, comment lines kept), empty_genes.tsv,
empty_trna.tsv, empty_windows_A.fna, empty_windows_B.fna, work/records_all.tsv + work/seq_primary.fna (written by
release_ie_context.py per record; they are the INPUT of bench/cpr_elements/cluster_elements.py), and work/mob.hmm,
carrier.hmm, carrier_names.tsv, carrier_acc.tsv (copied). NOT copied: what joint steps compute on all records together
(mobility_gene.tsv, records.tsv, elements.tsv, summary_*, work/allvsall.paf, pairs.tsv, clusters_*.tsv, classify.log);
run bench/indel_mobility_gene_data.py and bench/release_ie_classify.py on REL_NEW + S_NEW to recompute them.

usage: python bench/release_ie_subset.py <S_BASE> <REL_NEW> <S_NEW>
"""
import csv
import os
import shutil
import sys

SB, REL, SN = sys.argv[1:4]
assert not os.path.exists(SN), f"{SN} exists"
os.makedirs(f"{SN}/work")


def tsv(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


genomes = {g["genome_id"] for g in tsv(f"{REL}/genomes.tsv")}
new_uids = {r["record_uid"] for r in tsv(f"{REL}/complete_indels_ge500bp.tsv")}
meta = tsv(f"{SB}/context_meta.tsv")
keep = {m["rec"] for m in meta if m["record_uid"].split("|", 1)[0] in genomes}
keep_uids = {m["record_uid"] for m in meta if m["rec"] in keep}
base_uids = {m["record_uid"] for m in meta}
assert keep_uids == new_uids & base_uids, "records kept differ from the release records the base folder holds"
print(f"base folder {len(meta):,} (record, side) rows / {len(base_uids):,} records; release {REL}: {len(new_uids):,} "
      f"records, {len(new_uids - base_uids):,} of them not in the base folder; kept {len(keep):,} rows / "
      f"{len(keep_uids):,} records, dropped {len(meta) - len(keep):,} rows", flush=True)


def line_filter(fn, rec_of):
    """copy the lines of fn whose rec_of(line) is in keep (or None = keep); returns (lines in, lines out)"""
    n_in = n_out = 0
    with open(f"{SB}/{fn}", "rb") as fi, open(f"{SN}/{fn}", "wb") as fo:
        for i, l in enumerate(fi):
            r = rec_of(l, i)
            n_in += r is not None
            if r is None or r in keep:
                fo.write(l); n_out += r is not None
    return n_in, n_out


def fasta_filter(fn, rec_of):
    n_in = n_out = 0
    with open(f"{SB}/{fn}", "rb") as fi, open(f"{SN}/{fn}", "wb") as fo:
        on = False
        for l in fi:
            if l[:1] == b">":
                n_in += 1
                on = rec_of(l[1:].decode().strip()) in keep
                n_out += on
            if on:
                fo.write(l)
    return n_in, n_out


tab_first = lambda l, i: None if i == 0 else l.split(b"\t", 1)[0].decode()                     # header kept
dom_first = lambda l, i: None if l[:1] == b"#" else l.split(None, 1)[0].decode().rsplit("_", 1)[0]  # comments kept
res = {}
for fn in ("context_meta.tsv", "context_genes.tsv", "empty_genes.tsv", "empty_trna.tsv"):
    res[fn] = line_filter(fn, tab_first)
res["work/records_all.tsv"] = line_filter("work/records_all.tsv", lambda l, i: None if i == 0 else l.split(b"\t")[3].decode().strip())
for fn in ("mob.domtbl", "promge.domtbl", "carrier.domtbl"):
    res[fn] = line_filter(fn, dom_first)
for fn in ("context.fna", "empty_windows_A.fna", "empty_windows_B.fna"):
    res[fn] = fasta_filter(fn, lambda h: h)
res["context_proteins.faa"] = fasta_filter("context_proteins.faa", lambda h: h.rsplit("_", 1)[0])
res["work/seq_primary.fna"] = fasta_filter("work/seq_primary.fna", lambda h: h.split("|")[-1])
for fn in ("work/mob.hmm", "work/carrier.hmm", "work/carrier_names.tsv", "work/carrier_acc.tsv"):
    shutil.copy(f"{SB}/{fn}", f"{SN}/{fn}")
for fn, (a, b) in res.items():
    print(f"{fn}: {a:,} -> {b:,} (lost {a - b:,})")
assert res["context_meta.tsv"][1] == len(keep) == res["work/records_all.tsv"][1] == res["work/seq_primary.fna"][1] \
    == res["context.fna"][1], "record counts differ between files"
print(f"-> {SN}")
