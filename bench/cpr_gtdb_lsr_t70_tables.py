#!/usr/bin/env python
"""Inputs of bench/cpr_all_lsr_clusters.py for the 70 % tip set of the CPR + GTDB LSR tree (shuai 2026-11-17).

Usage (env finddel): python bench/cpr_gtdb_lsr_t70_tables.py [--w2 W2] [--keep-existing]
  W2 = /groups/banfield/projects/multienv/findel/cpr_all_lsr/2026-11-17_gtdb ; works in W2/t70/ and needs there
  members70.tsv (tip, rep70) and align.trim.aln (bench/cpr_gtdb_lsr_tree.py derep70 / align70).
Writes in W2/t70/:
  genes.tsv            copy of W2/genes.tsv (every gene keeps its metadata)
  refs.faa             copy of W2/refs.faa
  members.tsv          gene -> rep (95 % representative, W2/members.tsv) -> rep70 (members70.tsv); a 95 %
                       representative that is not in members70.tsv (shorter than 350 aa or dropped from the alignment,
                       so it is no tree tip) maps to itself, exactly as in the 2026-11-16 tables, where such genes stay
                       attached to their own representative with in_tree = 0
  tips.tsv             cpr_all_lsr_set.step_tips on the files above (in_tree = tip of t70/align.trim.aln)
  reps_allvsall.m8     rows of W2/reps_allvsall.m8 (4.8 GB, streamed with awk) whose query AND target are tips of
                       t70/align.trim.aln
"""
import argparse, csv, os, shutil, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import cpr_all_lsr_set as S

ap = argparse.ArgumentParser()
ap.add_argument("--w2", default=f"{S.F}/cpr_all_lsr/2026-11-17_gtdb")
a = ap.parse_args()
W2 = a.w2.rstrip("/"); T = W2 + "/t70"
shutil.copy(W2 + "/genes.tsv", T + "/genes.tsv"); shutil.copy(W2 + "/refs.faa", T + "/refs.faa")
m70 = {r["tip"]: r["rep70"] for r in csv.DictReader(open(T + "/members70.tsv"), delimiter="\t")}
n_self = 0
with open(T + "/members.tsv", "w") as o:
    o.write("gene\trep\n")
    for r in csv.DictReader(open(W2 + "/members.tsv"), delimiter="\t"):
        rep = m70.get(r["rep"])
        if rep is None: rep = r["rep"]; n_self += 1
        o.write(f"{r['gene']}\t{rep}\n")
print(f"members.tsv: {n_self} genes keep a 95 % representative that is no tip of the t70 alignment")
S.step_tips(T, 1)
tips = set(S.fasta(T + "/align.trim.aln"))
with open(T + "/tips_in_alignment.txt", "w") as o:
    o.write("\n".join(sorted(tips)) + "\n")
subprocess.run(["awk", "-F\t", "NR==FNR{k[$1]=1;next} ($1 in k)&&($2 in k)", T + "/tips_in_alignment.txt",
                W2 + "/reps_allvsall.m8"], stdout=open(T + "/reps_allvsall.m8", "w"), check=True)
os.remove(T + "/tips_in_alignment.txt")
print("reps_allvsall.m8 rows:", sum(1 for _ in open(T + "/reps_allvsall.m8")), "tips", len(tips))
