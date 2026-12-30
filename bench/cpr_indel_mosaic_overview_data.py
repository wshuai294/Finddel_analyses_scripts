#!/usr/bin/env python
"""Source data of the CPR mosaic-element overview figure (one row per LSR element cluster with a class A locus).

usage: python bench/cpr_indel_mosaic_overview_data.py <scan dir> <S gene dir> <out dir> [--max-rows 40]

Selects the clusters of clusters.tsv with class_in_element == LSR and >= 1 class A record, the best class A locus of each
cluster (largest neglog10_p, ties larger diverged_bp), the top --max-rows by neglog10_p. Writes to <out dir>:
  overview_rows.csv     one row per drawn cluster (record, partner, element length, zone sizes, identity, p, labels)
  overview_genes.csv    genes of the record in ELEMENT coordinates (class lsr / other_mobility / other)
  overview_windows.csv  100 bp windows over the element: aligned columns, mismatches, identity, state
  overview_not_drawn.csv the LSR class A clusters beyond --max-rows
"""
import argparse
import collections
import csv
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "cpr_elements"))
from pattern_common import classify_protein  # noqa: E402

MIN_WINDOW_ALIGNED = 50       # a 100 bp window with fewer aligned columns is "not aligned"


def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("scan")
    ap.add_argument("S")
    ap.add_argument("out")
    ap.add_argument("--max-rows", type=int, default=40)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cl = [r for r in tsv(f"{a.scan}/clusters.tsv") if r["class_in_element"] == "LSR" and int(r["n_records_A"]) > 0]
    loci = [r for r in tsv(f"{a.scan}/loci.tsv") if r["call_A"] == "1"]
    by_cl = collections.defaultdict(list)
    for r in loci:
        by_cl[r["cluster"]].append(r)
    best = {}
    for c in cl:
        rows = by_cl[c["cluster"]]
        best[c["cluster"]] = max(rows, key=lambda r: (float(r["neglog10_p"]), int(r["diverged_bp"])))
    order = sorted(best.values(), key=lambda r: -float(r["neglog10_p"]))
    drawn, skipped = order[:a.max_rows], order[a.max_rows:]
    print(f"LSR clusters with class A: {len(order)}; drawn {len(drawn)}; not drawn {len(skipped)}")
    need = {r["rec"] for r in drawn}
    mob = collections.defaultdict(set)
    for line in open(f"{a.S}/mob.domtbl"):
        if line[0] != "#":
            f = line.split(None, 4)
            if f[0].split("_")[0] in need:
                mob[f[0]].add(f[3])
    genes = collections.defaultdict(list)
    for g in tsv(f"{a.S}/context_genes.tsv"):
        if g["rec"] in need and g["class"] != "flank":
            genes[g["rec"]].append(g)
    wins = collections.defaultdict(list)
    for w in tsv(f"{a.scan}/windows.tsv"):
        if w["rec"] in need:
            wins[(w["rec"], w["qname"], w["strand"], w["q_start"])].append(w)
    pf = lambda f: f
    with open(f"{a.out}/overview_rows.csv", "w", newline="") as fr, open(f"{a.out}/overview_genes.csv", "w", newline="") as fg, \
            open(f"{a.out}/overview_windows.csv", "w", newline="") as fw:
        wr = csv.writer(fr)
        wr.writerow(["row", "cluster", "rec", "record_uid", "genome_id", "rec_class", "rec_genus", "partner", "q_genome",
                     "q_host_group", "q_class", "q_genus", "strand", "element_len", "identical_bp", "diverged_bp",
                     "diverged_identity", "neglog10_p", "pattern_A", "same_genome", "same_site", "same_site_allele",
                     "cross_group", "diverged_pos3_share"])
        wg = csv.writer(fg)
        wg.writerow(["row", "rec", "protein", "el_start", "el_end", "strand", "gene_class"])
        ww = csv.writer(fw)
        ww.writerow(["row", "rec", "partner", "el_window_start", "aligned", "mismatches", "identity", "state"])
        for i, r in enumerate(drawn, 1):
            wr.writerow([i, r["cluster"], r["rec"], r["record_uid"], r["genome_id"], r["rec_class"], r["rec_genus"],
                         r["qname"], r["q_genome"], r["q_host_group"], r["q_class"], r["q_genus"], r["strand"],
                         r["element_len"], r["identical_bp"], r["diverged_bp"], r["diverged_identity"], r["neglog10_p"],
                         r["pattern_A"], r["same_genome"], r["same_site"], r["same_site_allele"], r["cross_group"],
                         r["diverged_pos3_share"]])
            for g in genes[r["rec"]]:
                ssr, tyr, isf = classify_protein(sorted(mob.get(g["protein"], ())), int(g["aa_len"]))
                if ssr in ("LSR", "LSR_fragment"):
                    k = "lsr"
                elif ssr or tyr or isf:
                    k = "other_mobility"
                else:
                    k = "other"
                wg.writerow([i, r["rec"], g["protein"], g["start"], g["end"], g["strand"], k])
            for w in wins[(r["rec"], r["qname"], r["strand"], r["q_start"])]:
                al, mm = int(w["aligned"]), int(w["mismatches"])
                if al < MIN_WINDOW_ALIGNED:
                    state, idn = "not_aligned", ""
                else:
                    idn = f"{1 - mm / al:.5f}"
                    state = "identical" if mm == 0 else "diverged"
                ww.writerow([i, r["rec"], r["qname"], w["el_window_start"], al, mm, idn, state])
    with open(f"{a.out}/overview_not_drawn.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["cluster", "rec", "record_uid", "partner", "neglog10_p", "diverged_bp", "diverged_identity"])
        for r in skipped:
            wr.writerow([r["cluster"], r["rec"], r["record_uid"], r["qname"], r["neglog10_p"], r["diverged_bp"],
                         r["diverged_identity"]])


if __name__ == "__main__":
    main()
