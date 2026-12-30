#!/usr/bin/env python
"""Data step for the DEL_87 element figure (susan2_1096_C). Writes source_data/*.csv. 1-based closed coordinates.
Run: /home/shuaiw/miniconda3/envs/finddel/bin/python bench/omnitrophota_giant_element_del87_data.py
VCF POS 1005521 = the base before the removed segment, so the deletion is 1,005,522-1,091,961 (86,440 bp)."""
import csv, os, subprocess, re, collections
import pysam, pyhmmer
from pyhmmer.easel import Alphabet, SequenceFile, TextSequence, DigitalSequenceBlock
from pyhmmer.plan7 import HMMFile
R = "/groups/banfield/projects/multienv/findel"
OUT = R + "/bench/figures/omnitrophota_giant_element_del87"
SD = OUT + "/source_data"
os.makedirs(SD, exist_ok=True)
FA = R + "/batch/mine/genomes/susan2_1096_C/susan2_1096_C.fa"
GT = R + "/omnitrophota_giant/2026-11-20/genes_susan2_1096_C.tsv"
ANN = R + "/batch/runs/2026-11-10_bcb4dd0/mine/susan2_1096_C/annot/sv_genes.tsv"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
PRO = R + "/db/promge/hmm/subfamilies_all.hmm"
CONTIG = "CoronaMine_BoilerAditFilter_2500nm_15_12_2024_PB_1096_C"
DS, DE, FL = 1005522, 1091961, 10000
fa = pysam.FastaFile(FA)
L = fa.get_reference_length(CONTIG)
W0, W1 = DS - FL, DE + FL
def rc(s): return s[::-1].translate(str.maketrans("ACGTacgtN", "TGCAtgcaN"))
CODON = {}
b = "TCAG"; aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, c in enumerate([x+y+z for x in b for y in b for z in b]): CODON[c] = aas[i]
def tr(s): return "".join(CODON.get(s[i:i+3], "X") for i in range(0, len(s)-2, 3))
# genes in window
genes = []
for r in csv.DictReader(open(GT), delimiter="\t"):
    s, e = int(r["start"]), int(r["end"])
    if e >= W0 and s <= W1:
        seq = fa.fetch(CONTIG, s-1, e).upper()
        if r["strand"] == "-1": seq = rc(seq)
        genes.append(dict(gid=r["gid"], start=s, end=e, strand="+" if r["strand"] == "1" else "-", aa=int(r["aa"]), prot=tr(seq).rstrip("*")))
# Pfam GA + proMGE
al = Alphabet.amino()
def hits(hmmf, cut):
    seqs = [TextSequence(name=g["gid"].encode(), sequence=g["prot"]).digitize(al) for g in genes]
    blk = DigitalSequenceBlock(al, seqs); out = collections.defaultdict(list)
    with HMMFile(hmmf) as h:
        for th in pyhmmer.hmmsearch(h, blk, cpus=8, bit_cutoffs=cut):
            for hit in th:
                if hit.included:
                    d = hit.best_domain
                    out[hit.name].append((th.query.name if isinstance(th.query.name,str) else th.query.name.decode(), hit.score, d.env_from, d.env_to))
    return out
pf = hits(PFAM, "gathering"); pm = hits(PRO, "gathering")
rows = []
for g in genes:
    g["pfam"] = ";".join(sorted({h[0] for h in pf.get(g["gid"], [])}))
    g["promge"] = ";".join(f"{h[0]}({h[1]:.0f})" for h in sorted(pm.get(g["gid"], []), key=lambda x: -x[1])[:2])
    g["inside"] = int(g["start"] >= DS and g["end"] <= DE)
    g["elem_start"] = g["start"] - DS + 1; g["elem_end"] = g["end"] - DS + 1
    rows.append(g)
with open(SD+"/genes.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["gid","start","end","strand","aa","inside_element","pfam_ga","promge_ga","elem_start","elem_end"])
    for g in rows: w.writerow([g["gid"],g["start"],g["end"],g["strand"],g["aa"],g["inside"],g["pfam"],g["promge"],g["elem_start"],g["elem_end"]])
with open(SD+"/proteins.faa", "w") as f:
    for g in rows: f.write(f">{g['gid']}\n{g['prot']}\n")
# finddel annotate (bakta) products for cross-reference (element coordinates = start-1+... local)
with open(SD+"/findel_annotate_genes.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["gene_index","elem_start","elem_end","strand","product","pfam","markers","tags"])
    for r in csv.DictReader(open(ANN), delimiter="\t"):
        if r["sv_id"] == "findel_DEL_87": w.writerow([r["gene_index"],r["start"],r["end"],r["strand"],r["product"],r["pfam"],r["markers"],r["tags"]])
# breakpoint repeat: longest exact common substring of 60 bp windows at the two breakpoints, via k-mer scan
lw = fa.fetch(CONTIG, DS-1-100, DS-1+100).upper()   # around left breakpoint (100 before .. 100 inside)
rw = fa.fetch(CONTIG, DE-100, DE+100).upper()       # 100 inside .. 100 after right end
# alt allele: left flank ..DS-1 + DE+1.. ; direct repeat = bases identical at DS.. and DE+1.. (microhomology) and at DS-1.. vs DE..
def mh():
    # shift: largest k with seq[DS-1-k+1..DS-1] == seq[DE-k+1..DE] (left-aligned) ; count to the right: seq[DS..DS+k-1]==seq[DE+1..DE+k]
    left = 0
    while fa.fetch(CONTIG, DS-2-left, DS-1-left).upper() == fa.fetch(CONTIG, DE-1-left, DE-left).upper(): left += 1
    right = 0
    while fa.fetch(CONTIG, DS-1+right, DS+right).upper() == fa.fetch(CONTIG, DE+right, DE+right+1).upper(): right += 1
    return left, right
left, right = mh()
# longer direct repeat search: 20-mers shared between 300 bp windows either side of each end (any position)
def kmers(s, k): return {s[i:i+k]: i for i in range(len(s)-k+1)}
A = fa.fetch(CONTIG, DS-1-300, DS-1+300).upper(); B = fa.fetch(CONTIG, DE-300, DE+300).upper()
sh = []
for k in (12, 15, 20):
    ka = kmers(A, k); kb = kmers(B, k)
    for km, i in ka.items():
        if km in kb: sh.append((k, DS-300+i, DE-299+kb[km], km))
    sh_rc = [km for km in ka if rc(km) in kb]
with open(SD+"/breakpoint_repeats.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["k","left_pos_1based","right_pos_1based","kmer"]); [w.writerow(x) for x in sh]
    w.writerow(["microhomology_bases_left_of_junction", left, "", ""]); w.writerow(["microhomology_bases_right_of_junction", right, "", ""])
    w.writerow(["n_rc_12mers_shared", len([1 for km in kmers(A,12) if rc(km) in kmers(B,12)]), "", ""])
print("kmer shared:", len(sh), "mh", left, right)
# windows for tRNA scan
with open(SD+"/ends_seq.fa", "w") as f:
    f.write(">left_%d_%d\n%s\n" % (DS-3000, DS+3000, fa.fetch(CONTIG, DS-3001, DS+3000)))
    f.write(">right_%d_%d\n%s\n" % (DE-3000, DE+3000, fa.fetch(CONTIG, DE-3001, DE+3000)))
for n in ("left", "right"):
    pass
print("genes", len(rows))
for g in rows:
    if g["pfam"] or g["promge"] or g["aa"] > 1000: print(g["gid"], g["start"], g["end"], g["strand"], g["aa"], g["inside"], g["pfam"], g["promge"])
