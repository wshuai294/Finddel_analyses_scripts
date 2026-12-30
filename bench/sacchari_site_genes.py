#!/usr/bin/env python
"""Genes of the inserted and the removed sequence of every InDel site of the curated Saccharibacteria genomes, by the
rule of the release (shuai 2026-11-27, for the showcase figure restricted to elements with >= 3 genes).

The sites table of panel a of the showcase figure (bench/figures/paper_final_v2/fig2_indel_landscape/rice_sacchari_indels/
rice_sacchari_indels_population30_source_data.csv) has no gene count, and the curated genomes are not in the release.
Here the gene count is made as bench/release_ie_context.py + bench/indel_mobility_gene_data.py make n_genes_in:
  context = 5 kb left flank + element + 5 kb right flank (INS: right flank from POS; DEL / REP: from END), pyrodigal
  (meta), the genes at least 50 % inside the element are the genes of the element ("n_genes_in").
  removed side = genome[pos:end] (DEL, REP), inserted side = the ALT sequence of the site's record in the round's
  annot_all_xs/input.vcf (INS, REP; the record of the same contig, POS and type, the same element id in members.tsv,
  the closest inserted length). Only a side >= 500 bp is an element of the release (--min-side); a shorter side has no
  gene count (empty).
Output: <out>: the input table's key columns + side lengths + n_genes_inserted / n_genes_removed + n_genes_site (the larger
of the two sides >= 500 bp; a site stays in the >= 3 genes figure when this is >= 3).
Usage (env finddel):
  python bench/sacchari_site_genes.py --out <fig-dir>/sacchari_site_genes_ge3genes.csv
"""
import argparse
import csv
import collections
import os
import sys

import pyrodigal
import pysam

C = "/groups/banfield/projects/multienv/findel/curated_cpr"
HERE = os.path.dirname(os.path.abspath(__file__))
FL = 5000


def read_vcf(path):
    recs = collections.defaultdict(list)
    for line in open(path):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
        typ = info["SVTYPE"]
        recs[(f[0], int(f[1]), typ)].append(dict(sv_id=f[2], ref=f[3], alt=f[4], end=int(info.get("END", f[1]))))
    return recs


def n_genes(gf, left, s, right):
    full = left + s + right
    a, b = len(left), len(left) + len(s)
    n = 0
    for g in gf.find_genes(full.encode()):
        inside = max(0, min(g.end, b) - max(g.begin - 1, a))
        n += inside / (g.end - g.begin + 1) >= 0.5
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sites", default=f"{HERE}/figures/paper_final_v2/fig2_indel_landscape/rice_sacchari_indels/rice_sacchari_indels_population30_source_data.csv")
    ap.add_argument("--genomes", default="Sacchari_8,Sacchari_B")
    ap.add_argument("--annot", default=f"{C}/summary/2026-11-06_50c1fe7/annot_all_xs")
    ap.add_argument("--min-side", type=int, default=500)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    vcf = read_vcf(f"{a.annot}/input.vcf")
    elem = {r["record"]: r["element"] for r in csv.DictReader(open(f"{a.annot}/members.tsv"), delimiter="\t")}
    fa = {g["genome_id"]: g for g in csv.DictReader(open(f"{C}/genomes.tsv"), delimiter="\t")}
    gf = pyrodigal.GeneFinder(meta=True)
    out = []
    for r in csv.DictReader(open(a.sites)):
        if r["genome_name"] not in a.genomes.split(","):
            continue
        g = fa[r["genome_id"]]
        ref = pysam.FastaFile(g["fasta"])
        typ, pos, end = r["type"], int(r["pos"]), int(r["end"])
        ins_bp, rem_bp = int(r["inserted_bp"]), int(r["removed_bp"])
        left = ref.fetch(g["contig"], max(0, pos - FL), pos).upper()
        rs = pos if typ == "INS" else end
        right = ref.fetch(g["contig"], rs, min(int(g["length"]), rs + FL)).upper()
        n_ins = n_rem = ""
        ins_src = ""
        if typ in ("INS", "REP"):
            cand = [c for c in vcf[(g["contig"], pos, typ)] if not r["element"] or elem.get(c["sv_id"]) == r["element"]]
            assert cand, ("no input.vcf record", r["record_id"])
            c = min(cand, key=lambda c: (abs(len(c["alt"]) - 1 - ins_bp), abs(c["end"] - end)))
            s = c["alt"][1:]
            ins_src = c["sv_id"]
            assert abs(len(s) - ins_bp) <= 2, (r["record_id"], len(s), ins_bp)
            if len(s) >= a.min_side:
                n_ins = n_genes(gf, left, s.upper(), right)
        if typ in ("DEL", "REP"):
            s = ref.fetch(g["contig"], pos, end).upper()
            assert len(s) == rem_bp or typ == "REP", (r["record_id"], len(s), rem_bp)
            if len(s) >= a.min_side:
                n_rem = n_genes(gf, left, s, right)
        sides = [x for x in (n_ins, n_rem) if x != ""]
        out.append(dict(genome_name=r["genome_name"], record_id=r["record_id"], type=typ, pos=pos, end=end,
                        removed_bp=rem_bp, inserted_bp=ins_bp, element=r["element"], inserted_sequence_record=ins_src,
                        n_genes_inserted=n_ins, n_genes_removed=n_rem, n_genes_site=max(sides) if sides else 0))
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    for gname in a.genomes.split(","):
        x = [o for o in out if o["genome_name"] == gname]
        print(gname, "sites", len(x), "with >= 3 genes", sum(o["n_genes_site"] >= 3 for o in x))
    print("written:", a.out)


if __name__ == "__main__":
    sys.exit(main())
