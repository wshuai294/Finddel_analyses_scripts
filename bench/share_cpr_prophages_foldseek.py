#!/usr/bin/env python
"""Table of the foldseek hits of the CPR prophage proteins (shuai 2026-11-23: "run foldseek on the prophages and put
them in the same folder"); the search is scripts/run_prophage_foldseek_slurm.sh on <share dir>/foldseek/proteins.faa
(the bakta proteins of every element folder of bench/share_cpr_prophages.py, ids <element folder>|<locus tag>).

Per protein and database (AlphaFold Swiss-Prot, BFVD = viral proteins, PDB): best = the hit of highest bit score;
accepted = e-value <= 1e-5 and >= 0.6 of both query and target aligned (the rule of release/indel_foldseek_2026-11-20).
Writes <share dir>/foldseek/prophage_foldseek_hits.tsv (one row per protein) and foldseek/summary.tsv (per element).
usage (env finddel): python bench/share_cpr_prophages_foldseek.py <share dir>
"""
import collections
import csv
import sys

OUT = sys.argv[1]
W = f"{OUT}/foldseek"
DBS = ("alphafold_swissprot", "bfvd", "pdb")
prot, order = {}, []
seq = collections.defaultdict(str)
for line in open(f"{W}/proteins.faa"):
    if line[0] == ">":
        k, _, p = line[1:].rstrip("\n").partition(" ")
        prot[k] = p
        order.append(k)
        cur = k
    else:
        seq[cur] += line.strip()
best = {db: {} for db in DBS}
acc = {db: {} for db in DBS}
for db in DBS:
    for line in open(f"{W}/foldseek_{db}.m8"):
        f = line.rstrip("\n").split("\t")
        q, ev, bits, qc, tc = f[0], float(f[10]), float(f[11]), float(f[12]), float(f[13])
        h = dict(target=f[1], fident=f[2], evalue=f[10], bits=f[11], qcov=f[12], tcov=f[13], header=f[14])
        if q not in best[db] or bits > float(best[db][q]["bits"]):
            best[db][q] = h
        if ev <= 1e-5 and qc >= 0.6 and tc >= 0.6 and (q not in acc[db] or bits > float(acc[db][q]["bits"])):
            acc[db][q] = h
cols = ["element", "locus_tag", "aa", "bakta_product"]
for db in DBS:
    cols += [f"{db}_accepted", f"{db}_best_target", f"{db}_best_description", f"{db}_best_evalue", f"{db}_best_bits",
             f"{db}_best_fident", f"{db}_best_qcov", f"{db}_best_tcov"]
rows = []
for k in order:
    el, tag = k.split("|", 1)
    r = dict(element=el, locus_tag=tag, aa=len(seq[k].rstrip("*")), bakta_product=prot[k])
    for db in DBS:
        b = best[db].get(k)
        r[f"{db}_accepted"] = "yes" if k in acc[db] else ("no" if b else "")
        for x in ("target", "evalue", "bits", "fident", "qcov", "tcov"):
            r[f"{db}_best_{x}"] = b[x] if b else ""
        r[f"{db}_best_description"] = b["header"] if b else ""
    rows.append(r)
with open(f"{W}/prophage_foldseek_hits.tsv", "w") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t")
    w.writeheader()
    w.writerows(rows)
summ = []
for el in dict.fromkeys(r["element"] for r in rows):
    rs = [r for r in rows if r["element"] == el]
    hyp = [r for r in rs if "hypothetical" in r["bakta_product"].lower()]
    s = dict(element=el, proteins=len(rs), bakta_hypothetical=len(hyp))
    for db in DBS:
        s[f"{db}_any_hit"] = sum(1 for r in rs if r[f"{db}_accepted"])
        s[f"{db}_accepted"] = sum(1 for r in rs if r[f"{db}_accepted"] == "yes")
    s["hypothetical_with_accepted_hit_any_db"] = sum(1 for r in hyp if any(r[f"{db}_accepted"] == "yes" for db in DBS))
    summ.append(s)
with open(f"{W}/summary.tsv", "w") as fo:
    w = csv.DictWriter(fo, fieldnames=list(summ[0]), delimiter="\t")
    w.writeheader()
    w.writerows(summ)
for s in summ:
    print("\t".join(str(v) for v in s.values()))
