#!/usr/bin/env python
"""Source data of the LOOT RNA slide (shuai 2026-11-11): co-occurrence with the recombinase, orientation of the flanking
genes, and the consensus structure with the covariation seen in our sequences. Nothing is searched again: every input
is a table of the 2026-11-07 / 2026-11-10 LOOT work in
/groups/banfield/projects/multienv/findel/curated_cpr/summary/2026-11-06_50c1fe7/loot/ (64 batch CPR genomes):
  seam/batch_strand_switch.tsv      every RF03000 hit >= 46.4 bits, the nearest ORF on each side, the arrangement
  cooccurrence/all.faa              the ORFs of the 64 genomes (genome|index|begin-end|strand)
  cooccurrence/all.pfam.domtbl      Pfam 36 --cut_ga on them
  loot_hits.stk                     cmalign of the 39 distinct LOOT sequences to RF03000
and bench/figures/loot_structure/loot_consensus_structure.ps (RNAplot layout of the Rfam consensus).

Writes into <out>:
  loot_slide_loci_source_data.csv        one row per distinct LOOT locus (30): distance to the nearest large serine
                                         recombinase (LSR, rule of bench/cpr_elements/pattern_common.classify_protein),
                                         LSR strand relative to the LOOT, the flanking genes and the arrangement
  loot_slide_null_source_data.csv        the nulls: genome windows holding an LSR (1 kb step, +-5 / 10 / 15 kb), the
                                         adjacent gene pairs of the same genomes by arrangement (all, gap >= 150 bp)
  loot_slide_structure_source_data.csv   one row per consensus position: nucleotide, RNAplot x / y, pairing partner,
                                         conservation and base-pair statistics over the 39 sequences
usage (env finddel): python bench/loot_slide_data.py <out dir>
"""
import collections
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + "/cpr_elements")
from pattern_common import classify_protein  # noqa: E402

OUT = sys.argv[1]
F = "/groups/banfield/projects/multienv/findel"
L = f"{F}/curated_cpr/summary/2026-11-06_50c1fe7/loot"
PS = f"{F}/bench/figures/loot_structure/loot_consensus_structure.ps"
os.makedirs(OUT, exist_ok=True)

# ---- genes, LSR genes, genome lengths
genes = collections.defaultdict(list)
for line in open(f"{L}/cooccurrence/all.faa"):
    if line[0] == ">":
        n = line[1:].strip()
        g, i, co, st = n.split("|")
        b, e = map(int, co.split("-"))
        genes[g].append((b, e, st, n))
for g in genes:
    genes[g].sort()
pf = collections.defaultdict(set)
for line in open(f"{L}/cooccurrence/all.pfam.domtbl"):
    if line[0] != "#":
        f = line.split()
        pf[f[0]].add(f[3])
lsr = collections.defaultdict(list)
for g, gl in genes.items():
    for b, e, st, n in gl:
        s_, _, _ = classify_protein(sorted(pf.get(n, ())), (e - b + 1) // 3 - 1)
        if s_ in ("LSR", "LSR_fragment"):
            lsr[g].append((b, e, st, n))
glen = {}
for r in csv.DictReader(open(f"{F}/batch/CPR/manifest.tsv"), delimiter="\t"):
    if r["genome_id"] in genes:
        glen[r["genome_id"]] = int(r["length"])            # the genome = one circular contig of the assembly
assert len(glen) == len(genes)
print(f"genomes {len(genes)}, ORFs {sum(len(v) for v in genes.values())}, LSR genes {sum(len(v) for v in lsr.values())}, total {sum(glen.values()) / 1e6:.1f} Mb")

# ---- loci
rows = list(csv.DictReader(open(f"{L}/seam/batch_strand_switch.tsv"), delimiter="\t"))
loci = [r for r in rows if not r["duplicate_of"]]
out = []
for r in loci:
    g, b, e, st = r["genome"], int(r["loot_b"]), int(r["loot_e"]), r["loot_strand"]
    best = None
    for gb, ge, gs, n in lsr[g]:
        d = 0 if (gb <= e and ge >= b) else min(abs(gb - e), abs(b - ge))
        if best is None or d < best[0]:
            best = (d, gs, n, gb, ge)
    out.append(dict(genome=g, contig=r["contig"], loot_begin=b, loot_end=e, loot_strand=st, bits=r["bits"],
                    nearest_LSR=best[2] if best else "", nearest_LSR_distance_bp=best[0] if best else "",
                    LSR_strand_relative_to_LOOT=("same" if best[1] == st else "opposite") if best else "",
                    upstream_gene_strand_relative_to_LOOT=r["up_strand"], upstream_gene_aa=r["up_aa"], upstream_gap_bp=r["up_gap"],
                    downstream_gene_strand_relative_to_LOOT=r["dn_strand"], downstream_gene_aa=r["dn_aa"], downstream_gap_bp=r["dn_gap"],
                    arrangement=r["arrangement"]))
with open(f"{OUT}/loot_slide_loci_source_data.csv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)
print("distinct LOOT loci", len(out), "of", len(rows), "hits;", collections.Counter(r["arrangement"] for r in out))

# ---- nulls
nul = []
for win in (5000, 10000, 15000):
    tot = hit = 0
    for g, n in glen.items():
        iv = sorted((b, e) for b, e, _, _ in lsr[g])
        for s in range(1, max(2, n - 2 * win - 120), 1000):        # a window as wide as LOOT +- win
            lo, hi = s, s + 2 * win + 120
            tot += 1
            hit += any(b <= hi and e >= lo for b, e in iv)
    k = sum(1 for r in out if r["nearest_LSR_distance_bp"] != "" and int(r["nearest_LSR_distance_bp"]) <= win)
    nul.append(dict(test="LSR_within", parameter=f"{win} bp", observed_k=k, observed_n=len(out), null_k=hit, null_n=tot,
                    null_definition="genome windows (1 kb step) of the 64 CPR genomes as wide as LOOT +- the distance, holding an LSR gene"))
pair = collections.Counter()
pair150 = collections.Counter()
for g, gl in genes.items():
    for a, b in zip(gl, gl[1:]):
        k = "divergent" if (a[2], b[2]) == ("-", "+") else "convergent" if (a[2], b[2]) == ("+", "-") else "codirectional"
        pair[k] += 1
        if b[0] - a[1] - 1 >= 150:
            pair150[k] += 1
kdiv = sum(1 for r in out if r["arrangement"] == "divergent")
for name, c in (("all adjacent gene pairs", pair), ("adjacent gene pairs with an intergenic gap >= 150 bp", pair150)):
    nul.append(dict(test="flanking_genes_divergent", parameter=name, observed_k=kdiv, observed_n=len(out), null_k=c["divergent"],
                    null_n=sum(c.values()), null_definition="adjacent gene pairs of the same genomes, left gene on the minus and right gene on the plus strand"))
with open(f"{OUT}/loot_slide_null_source_data.csv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(nul[0]))
    w.writeheader()
    w.writerows(nul)
for r in nul:
    print(r["test"], r["parameter"], f"{r['observed_k']} / {r['observed_n']}", f"null {r['null_k']} / {r['null_n']} = {r['null_k'] / r['null_n']:.4f}")

# ---- structure: RNAplot coordinates of the consensus + statistics of the 39 aligned sequences
txt = open(PS).read()
seq = re.search(r"/sequence \{ \(\\\n(.*?)\\\n\) \} def", txt, re.S).group(1).replace("\\\n", "").strip()
coor = [tuple(map(float, m)) for m in re.findall(r"\[(-?[\d.]+) (-?[\d.]+)\]", txt[txt.index("/coor ["):txt.index("] def", txt.index("/coor ["))])]
pairs = [tuple(map(int, m)) for m in re.findall(r"\[(\d+) (\d+)\]", txt[txt.index("/pairs ["):txt.index("] def", txt.index("/pairs ["))])]
assert len(seq) == len(coor), (len(seq), len(coor))
aln, rf, ss = {}, "", ""
for line in open(f"{L}/loot_hits.stk"):
    if line.startswith("#=GC RF"):
        rf += line.split(None, 2)[2].rstrip("\n")
    elif line.startswith("#=GC SS_cons"):
        ss += line.split(None, 2)[2].rstrip("\n")
    elif line.strip() and line[0] != "#" and not line.startswith("//"):
        n, s = line.split()
        aln[n] = aln.get(n, "") + s
cols = [i for i, c in enumerate(rf) if c not in ".~"]                 # consensus (match) columns
assert len(cols) == len(seq), (len(cols), len(seq))
partner = {}
for i, j in pairs:
    partner[i] = j
    partner[j] = i
WC = {"AU", "UA", "GC", "CG"}
CAN = WC | {"GU", "UG"}
srows = []
for k, col in enumerate(cols, 1):
    nts = [s[col].upper() for s in aln.values() if s[col] not in "-.~"]
    top = collections.Counter(nts).most_common(1)[0] if nts else ("", 0)
    row = dict(position=k, consensus_nt=seq[k - 1], x=coor[k - 1][0], y=coor[k - 1][1], partner=partner.get(k, ""),
               n_sequences_with_nt=len(nts), most_common_nt=top[0], most_common_nt_frac=round(top[1] / len(nts), 3) if nts else "",
               pair_n="", pair_canonical_frac="", pair_wc_types="", pair_class="unpaired")
    if k in partner:
        c2 = cols[partner[k] - 1]
        pr = [(s[col] + s[c2]).upper() for s in aln.values() if s[col] not in "-.~" and s[c2] not in "-.~"]
        can = sum(p in CAN for p in pr) / len(pr) if pr else 0
        types = sorted({p if k < partner[k] else p[::-1] for p in pr if p in WC})
        row.update(pair_n=len(pr), pair_canonical_frac=round(can, 3), pair_wc_types=";".join(types),
                   pair_class=("covarying" if (len(pr) >= 20 and can >= 0.9 and len(types) >= 2) else
                               "conserved_pair" if (len(pr) >= 20 and can >= 0.9) else "other_pair"))
    srows.append(row)
with open(f"{OUT}/loot_slide_structure_source_data.csv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(srows[0]))
    w.writeheader()
    w.writerows(srows)
pc = collections.Counter(r["pair_class"] for r in srows if r["partner"] != "" and r["position"] < r["partner"])
print(f"consensus {len(seq)} nt, {len(pairs)} base pairs, sequences {len(aln)}; pairs by class {dict(pc)}")
