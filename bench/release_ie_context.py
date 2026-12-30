#!/usr/bin/env python
"""Recombinase class and integration site of the release InDels, step 1: contexts.

The CPR element pattern analysis (bench/cpr_elements/pattern_context.py + pattern_sites.py) applied to every record
>= MINLEN of a release table of bench/release_complete_indels.py (all host groups, not only CPR), with the same
placement rules:
  INS:       left flank = genome[vcf_pos-F+1 .. vcf_pos], element = inserted sequence, right flank = genome[vcf_pos+1 ..]
  DEL / REP: left flank = genome[vcf_pos-F+1 .. vcf_pos], element = removed sequence (REP: the longer side; with
             env REP_SIDES=both every side >= MINLEN, one element each), right flank = genome[end+1 .. end+F]
Positions are the release table's 1-based closed coordinates (vcf_pos = the base before the event).

Writes into OUT:
  context_meta.tsv       one row per record: placement, flank lengths, direct repeat (k_end, k_start, null)
  context.fna            left flank + element + right flank
  context_genes.tsv      pyrodigal (meta) genes: in_element (>= 50 % inside), flank_edge (<= 1 kb outside), flank
  context_proteins.faa   proteins of the in_element and flank_edge genes (hmmsearch input)
  empty_windows_B.fna / empty_windows_A.fna   +-300 bp around the empty-site junction (tRNAscan-SE -B / -A input)
  empty_genes.tsv        whether a gene of the empty site (left + right flank) covers the junction
  work/seq_primary.fna + work/records_all.tsv   input of bench/cpr_elements/cluster_elements.py (dedup by sequence)

usage (env finddel): python release_ie_context.py <release dir> <out dir> [minlen=1000] [threads=8] [host group]
"""
import csv
import os
import random
import sys
from multiprocessing.pool import ThreadPool

import pyrodigal
import pysam

REL, OUT = sys.argv[1], sys.argv[2]
MINLEN = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
THREADS = int(sys.argv[4]) if len(sys.argv) > 4 else 8
FL, EDGE, W = 5000, 1000, 300
ARCHAEA = {"archaea (other)", "DPANN"}
# REP_SIDES=both (env; shuai 2026-11-13: "a REP is not an event, separate it as an INS and a DEL"): a REP gives one
# element per side >= MINLEN (inserted: left flank + inserted + right flank; removed: the reference), so (record_uid,
# side) is the key of context_meta.tsv. Default "longer": one element per REP, its longer side (the earlier runs).
REP_SIDES = os.environ.get("REP_SIDES", "longer")
assert REP_SIDES in ("longer", "both")
# REC_OFFSET=<n> (env; the incremental release of 2026-11-16): the ids start at R<n+1>, so the folder of a delta release
# (the new genomes only) can be joined to the folder of the base release by bench/release_ie_merge.py. The null of
# the direct repeat (null_mean, null_max) is then drawn among the delta's own records.
REC_OFFSET = int(os.environ.get("REC_OFFSET", "0"))
os.makedirs(f"{OUT}/work", exist_ok=True)

seqs, name = {}, None
for line in open(f"{REL}/complete_indels_ge500bp.fna"):
    if line[0] == ">":
        name = line[1:].strip()
        seqs[name] = []
    else:
        seqs[name].append(line.strip())
seqs = {k: "".join(v).upper() for k, v in seqs.items()}

HOST = sys.argv[5] if len(sys.argv) > 5 else ""              # optional: only the records of one host group (e.g. CPR)
rows = [r for r in csv.DictReader(open(f"{REL}/complete_indels_ge500bp.tsv"), delimiter="\t")
        if int(r["event_bp"]) >= MINLEN and (not HOST or r["host_group"] == HOST)]
fas = {}
recs = []
n_del_checked = n_del_equal = 0
for r in rows:
    uid = r["record_uid"]
    if r["type"] == "REP":
        rem, ins = seqs.get(uid + "|removed", ""), seqs.get(uid + "|inserted", "")
        if REP_SIDES == "both":           # a REP = an insertion + a deletion: every side >= MINLEN is its own element
            sides = [(x, k) for x, k in ((ins, "inserted"), (rem, "removed")) if len(x) >= MINLEN]
        else:
            sides = [(rem, "removed") if len(rem) >= len(ins) else (ins, "inserted")]
    else:
        sides = [(seqs[uid], "inserted" if r["type"] == "INS" else "removed")]
    fa = fas.get(r["genome_fasta"]) or fas.setdefault(r["genome_fasta"], pysam.FastaFile(r["genome_fasta"]))
    pos, end = int(r["vcf_pos"]), int(r["end"])
    clen = fa.get_reference_length(r["contig"])
    left = fa.fetch(r["contig"], max(0, pos - FL), pos).upper()
    rs = pos if r["type"] == "INS" else end
    right = fa.fetch(r["contig"], rs, min(clen, rs + FL)).upper()
    for s, side in sides:
        if not s:
            continue
        if r["type"] == "DEL":
            n_del_checked += 1
            n_del_equal += fa.fetch(r["contig"], pos, end).upper() == s
        recs.append(dict(r=r, uid=uid, s=s, side=side, left=left, right=right))
print(f"records >= {MINLEN} bp: {len(rows)}, with a sequence: {len(recs)}; DEL sequence == reference interval: {n_del_equal} / {n_del_checked}")


def kend(L, E):
    k = 0
    while k < min(len(L), len(E)) and L[-1 - k] == E[-1 - k]:
        k += 1
    return k


def kstart(E, R):
    k = 0
    while k < min(len(R), len(E)) and E[k] == R[k]:
        k += 1
    return k


gf = pyrodigal.GeneFinder(meta=True)


def genes_of(x):
    full = x["left"] + x["s"] + x["right"]
    a, b = len(x["left"]), len(x["left"]) + len(x["s"])
    out = []
    for i, g in enumerate(gf.find_genes(full.encode()), 1):
        gs, ge = g.begin, g.end                    # 1-based closed
        inside = max(0, min(ge, b) - max(gs - 1, a))
        if inside / (ge - gs + 1) >= 0.5:
            cl, d = "in_element", 0
        else:
            d = max((a - ge) if ge <= a else (gs - 1 - b), 0)
            cl = "flank_edge" if d <= EDGE else "flank"
        part = "cross_left" if (gs - 1 < a < ge) else ("cross_right" if (gs - 1 < b < ge) else "")
        out.append((i, gs - a, ge - a, "+" if g.strand == 1 else "-", part, cl, d,
                    int(g.partial_begin) + int(g.partial_end), g.translate().rstrip("*")))
    empty = x["left"] + x["right"]
    j = len(x["left"])
    cover = ""
    for g in gf.find_genes(empty.encode()):
        if g.begin - 1 < j < g.end:
            from_start = (j - g.begin + 1) if g.strand == 1 else (g.end - j)
            glen = g.end - g.begin + 1
            zone = "start_codon_end(first_60nt)" if from_start <= 60 else ("stop_end(last_60nt)" if glen - from_start <= 60 else "internal")
            cover = f"{'+' if g.strand == 1 else '-'},{glen // 3 - 1}aa,{from_start}nt_from_start_codon,{zone}"
            break
    return out, cover


with ThreadPool(THREADS) as pool:
    called = pool.map(genes_of, recs, chunksize=50)

random.seed(1)
fo = open(f"{OUT}/context.fna", "w")
fp = open(f"{OUT}/context_proteins.faa", "w")
fc = open(f"{OUT}/context_genes.tsv", "w")
fm = open(f"{OUT}/context_meta.tsv", "w")
fe = open(f"{OUT}/empty_genes.tsv", "w")
fw = {"B": open(f"{OUT}/empty_windows_B.fna", "w"), "A": open(f"{OUT}/empty_windows_A.fna", "w")}
fs = open(f"{OUT}/work/seq_primary.fna", "w")
fr = open(f"{OUT}/work/records_all.tsv", "w")
fc.write("rec\tprotein\tstart\tend\tstrand\tpart\tclass\tdist_to_boundary\tpartial\taa_len\n")
fm.write("rec\trecord_uid\ttype\tside\tleft_flank\tright_flank\telement_len\ttrna_mode\tk_end\tk_start\tatt_core\tnull_mean\tnull_max\n")
fe.write("rec\tgene_covering_junction\n")
fr.write("source\tgenome_id\tsample\tid\tfilter\n")
for n, (x, (genes, cover)) in enumerate(zip(recs, called), 1 + REC_OFFSET):
    r = x["r"]
    rid = f"R{n:05d}"
    mode = "A" if r["host_group"] in ARCHAEA else "B"
    ke, ks = kend(x["left"], x["s"]), kstart(x["s"], x["right"])
    nulls = []
    for _ in range(20):
        o = random.choice(recs)
        while o is x:
            o = random.choice(recs)
        nulls.append(kend(o["left"], x["s"]) + kstart(x["s"], o["right"]))
    fm.write(f"{rid}\t{x['uid']}\t{r['type']}\t{x['side']}\t{len(x['left'])}\t{len(x['right'])}\t{len(x['s'])}\t{mode}\t{ke}\t{ks}\t{ke + ks}\t{sum(nulls) / 20:.2f}\t{max(nulls)}\n")
    fo.write(f">{rid}\n{x['left']}{x['s']}{x['right']}\n")
    fw[mode].write(f">{rid}\n{x['left'][-W:]}{x['right'][:W]}\n")
    fe.write(f"{rid}\t{cover}\n")
    fs.write(f">rel|{r['genome_id']}|{r['sample']}|{rid}\n{x['s']}\n")
    fr.write(f"rel\t{r['genome_id']}\t{r['sample']}\t{rid}\t{r['filter']}\n")
    for i, gs, ge, strand, part, cl, d, pa, prot in genes:
        pid = f"{rid}_{i:03d}"
        fc.write(f"{rid}\t{pid}\t{gs}\t{ge}\t{strand}\t{part}\t{cl}\t{d}\t{pa}\t{len(prot)}\n")
        if cl != "flank":
            fp.write(f">{pid}\n{prot}\n")
print("contexts written:", len(recs))
