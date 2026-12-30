#!/usr/bin/env python
"""Inputs of the mosaic scan of the CPR InDels (2026-12-14): is an InDel element a mosaic of a homologous copy?

The question (shuai 2026-12-14): the 9.6 kb LSR element shared by a Nomurabacteria genome and Syntrophorhabdus is
identical at both ends and 92 % in the middle (its type III R-M module), a recombination inside the element. Are
there more such cases among the CPR InDels?

Reference of the alignment = the context (left flank + element + right flank) of every CPR record of a release;
queries = every genome of the release, every InDel sequence of the release (an inserted allele is in no genome) and
the genomes of the CPR / host pairs that are not release genomes (linear contigs).

Writes into OUT/input:
  cpr_contexts.fa    the contexts (id = rec)
  cpr_contexts.tsv   rec, record_uid, genome_id, type, side, start, end (genome, 1-based closed), left_flank,
                     element_len, right_flank, class_in_element, cluster, is_representative, taxonomy
  queries.fa         id = genome_id for a release genome, `indel|<fna header>` for an InDel sequence,
                     `extra|<name>` for a pair genome outside the release
  queries.tsv        qname, kind (genome / indel / extra), genome_id, length, host_group, habitat, sample, taxonomy

usage (env finddel): python bench/cpr_indel_mosaic_inputs.py <sides dir> <release dir> <pairs share dir> <out dir>
"""
import csv
import os
import sys

SIDES, REL, PAIRS, OUT = sys.argv[1:5]
INP = f"{OUT}/input"
os.makedirs(INP, exist_ok=True)


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def fasta_iter(path):
    name, desc, seq = None, "", []
    for line in open(path):
        if line[0] == ">":
            if name is not None:
                yield name, desc, "".join(seq)
            parts = line[1:].rstrip("\n").split(None, 1)
            name, desc, seq = parts[0], (parts[1] if len(parts) > 1 else ""), []
        else:
            seq.append(line.strip())
    if name is not None:
        yield name, desc, "".join(seq)


def wrap(fh, name, seq):
    fh.write(f">{name}\n")
    for i in range(0, len(seq), 80):
        fh.write(seq[i:i + 80] + "\n")


def write(path, rows, hdr):
    with open(path, "w") as fh:
        w = csv.DictWriter(fh, hdr, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


# ---- the reference: contexts of the CPR records
recs = {r["rec"]: r for r in tsv(f"{SIDES}/records.tsv") if r["host_group"] == "CPR"}
meta = {m["rec"]: m for m in tsv(f"{SIDES}/context_meta.tsv") if m["rec"] in recs}
rel = {r["record_uid"]: r for r in tsv(f"{REL}/complete_indels_ge500bp.tsv")}
assert set(meta) == set(recs), "context_meta lacks CPR records"
rows, n = [], 0
with open(f"{INP}/cpr_contexts.fa", "w") as fh:
    for name, _, seq in fasta_iter(f"{SIDES}/context.fna"):
        if name not in recs:
            continue
        r, m, g = recs[name], meta[name], rel[recs[name]["record_uid"]]
        lf, el, rf = int(m["left_flank"]), int(m["element_len"]), int(m["right_flank"])
        assert len(seq) == lf + el + rf, name
        wrap(fh, name, seq.upper())
        n += 1
        rows.append(dict(rec=name, record_uid=r["record_uid"], genome_id=r["genome_id"], type=r["type"],
                         side=r["side"], start=g["start"], end=g["end"], left_flank=lf, element_len=el,
                         right_flank=rf, class_in_element=r["class_in_element"], cluster=r["cluster"],
                         is_representative=r["is_representative"], habitat=r["habitat"], sample=g["sample"],
                         taxonomy=g["taxonomy"]))
assert n == len(recs), "context.fna lacks CPR records"
write(f"{INP}/cpr_contexts.tsv", rows, list(rows[0]))

# ---- the queries
genomes = tsv(f"{REL}/genomes.tsv")
qrows = []
with open(f"{INP}/queries.fa", "w") as fh:
    for g in genomes:
        seqs = list(fasta_iter(g["genome_fasta"]))
        assert len(seqs) == 1, g["genome_fasta"]
        wrap(fh, g["genome_id"], seqs[0][2].upper())
        qrows.append(dict(qname=g["genome_id"], kind="genome", genome_id=g["genome_id"], length=len(seqs[0][2]),
                          host_group=g["host_group"], habitat=g["habitat"], sample=g["sample"],
                          taxonomy=g["taxonomy"]))
    by_genome = {g["genome_id"]: g for g in genomes}
    for name, _, seq in fasta_iter(f"{REL}/complete_indels_ge500bp.fna"):
        uid = name.split("|removed")[0].split("|inserted")[0]
        g = by_genome[rel[uid]["genome_id"]]
        wrap(fh, f"indel|{name}", seq.upper())
        qrows.append(dict(qname=f"indel|{name}", kind="indel", genome_id=g["genome_id"], length=len(seq),
                          host_group=g["host_group"], habitat=g["habitat"], sample=g["sample"],
                          taxonomy=g["taxonomy"]))
    for f in ("cpr_genomes.fasta", "host_genomes.fasta"):
        for name, desc, seq in fasta_iter(f"{PAIRS}/{f}"):
            if name in by_genome:
                continue
            d = dict(x.split("=", 1) for x in desc.split(" ") if "=" in x)
            tax = desc.split("taxonomy=", 1)[1] if "taxonomy=" in desc else ""
            wrap(fh, f"extra|{name}", seq.upper())
            qrows.append(dict(qname=f"extra|{name}", kind="extra", genome_id=name, length=len(seq),
                              host_group="CPR" if d.get("role") == "CPR" else "pair host (not in release)",
                              habitat="", sample=d.get("sample", ""), taxonomy=tax))
write(f"{INP}/queries.tsv", qrows, list(qrows[0]))
kinds = {}
for q in qrows:
    kinds[q["kind"]] = kinds.get(q["kind"], 0) + 1
print(f"{n} CPR contexts, {sum(len(r) for r in rows)} columns; queries {kinds}; "
      f"{sum(int(q['length']) for q in qrows) / 1e9:.2f} Gb")
