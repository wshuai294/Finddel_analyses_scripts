#!/usr/bin/env python
"""Data for the supplementary figure: distance from each LOOT locus to the nearest LSR gene, against random genome positions.

Observed: the 83 loci of fig_loot/source_data/supp_loot_bc_loci.csv (distance rule of bench/loot_release_stats.py: 0 if the LSR gene
overlaps the LOOT interval, else the smaller gap; linear coordinates). Null: a 120 nt window at every 1,000 bp step (start 1, 1001, ...,
window fully inside the genome) of the 177 representative CPR genomes, same LSR genes (classify_protein "LSR" / "LSR_fragment" on the
Pfam names of orfs.mob.domtbl), same distance rule. Bins are lower-inclusive: 0 <= d < 1000, ..., 14000 <= d < 15000; d >= 15000 is
"> 15 kb"; a genome without an LSR gene is "no LSR gene".
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/supp_loot_lsr_distance_data.py [--loot DIR] [--release DIR] [--tables DIR] [--out DIR] [--big DIR]
"""
import collections, csv, gzip, os, sys
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + "/cpr_elements")
from pattern_common import classify_protein  # noqa: E402

import argparse
F = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()       # 2026-12-22: the paths can be given (a new release no longer needs an edit); defaults = the run on release 2026-12-13
ap.add_argument("--loot", default=f"{F}/loot_release/2026-12-13", help="LOOT scan folder: orfs.faa, orfs.mob.domtbl, cpr_genome_clusters.tsv")
ap.add_argument("--release", default=f"{F}/release/complete_indels_2026-12-13", help="release folder holding genomes.tsv")
ap.add_argument("--tables", default=f"{HERE}/figures/paper_final_v2/fig_loot/source_data", help="folder with supp_loot_bc_loci.csv, supp_loot_bc_tests.csv")
ap.add_argument("--out", default=f"{HERE}/figures/paper_final_v2/fig_loot/source_data_lsr_distance")
ap.add_argument("--big", default=f"{F}/bench/figures/supp_loot_lsr_distance_2026-12-22", help="folder for null_windows.tsv.gz")
A = ap.parse_args()
LR, REL, FIG_TABLES, OUT, BIG = A.loot, A.release, A.tables, A.out, A.big
os.makedirs(OUT, exist_ok=True); os.makedirs(BIG, exist_ok=True)
WIN, STEP, EDGES = 120, 1000, list(range(0, 16000, 1000))
LAB = [f"{a // 1000}-{(a + 1000) // 1000} kb" for a in EDGES[:-1]] + ["> 15 kb", "no LSR gene"]


def cls(d):
    if d is None or d != d:
        return "no LSR gene"
    return "> 15 kb" if d >= 15000 else LAB[int(d // 1000)]


genes = collections.defaultdict(list)
for line in open(f"{LR}/orfs.faa"):
    if line[0] == ">":
        n = line[1:].strip()
        g, i, co, st = n.rsplit("|", 3)
        b, e = map(int, co.split("-"))
        genes[g].append((b, e, st, n))
pf = collections.defaultdict(set)
for line in open(f"{LR}/orfs.mob.domtbl"):
    if line[0] != "#":
        f = line.split(); pf[f[0]].add(f[3])
lsr = collections.defaultdict(list)
for g, gl in genes.items():
    for b, e, st, n in gl:
        if classify_protein(sorted(pf.get(n, ())), (e - b + 1) // 3 - 1)[0] in ("LSR", "LSR_fragment"):
            lsr[g].append((b, e))
cl = pd.read_csv(f"{LR}/cpr_genome_clusters.tsv", sep="\t")
reps = sorted(set(cl.representative))
gl_ = pd.read_csv(f"{REL}/genomes.tsv", sep="\t").set_index("genome_id").genome_length.to_dict()

rows = []
for g in reps:
    n = int(gl_[g]); iv = np.array(lsr[g]).reshape(-1, 2)
    for s in range(1, n - WIN + 2, STEP):
        e = s + WIN - 1
        if len(iv) == 0:
            d = np.nan
        else:
            d = np.where((iv[:, 0] <= e) & (iv[:, 1] >= s), 0, np.minimum(np.abs(iv[:, 0] - e), np.abs(s - iv[:, 1]))).min()
        rows.append((g, s, d))
nw = pd.DataFrame(rows, columns=["genome", "position", "distance_bp"])
nw.to_csv(f"{BIG}/null_windows.tsv.gz", sep="\t", index=False, float_format="%.0f")
nw["bin"] = [cls(d) for d in nw.distance_bp]

lo = pd.read_csv(f"{FIG_TABLES}/supp_loot_bc_loci.csv")
lo["distance_class"] = [cls(d) for d in lo.nearest_LSR_distance_bp]
lo.to_csv(f"{OUT}/FigS_loot_lsr_distance_source_data_loci.csv", index=False)

N = len(lo); tot = len(nw)
oc, nc = lo.distance_class.value_counts(), nw.bin.value_counts()
b = []
for k, lab in enumerate(LAB):
    lob, hib = (EDGES[k], EDGES[k] + 1000) if k < 15 else ((15000, "") if k == 15 else ("", ""))
    sh = nc.get(lab, 0) / tot
    b.append(dict(bin=lab, bin_lo_bp=lob, bin_hi_bp=hib, observed_loci=int(oc.get(lab, 0)), null_windows=int(nc.get(lab, 0)), null_share=sh, expected_loci=N * sh))
pd.DataFrame(b).to_csv(f"{OUT}/FigS_loot_lsr_distance_source_data_null_bins.csv", index=False)

d = lo.nearest_LSR_distance_bp
print("observed per bin:", {r["bin"]: r["observed_loci"] for r in b}, "| loci", N, "with distance", int(d.notna().sum()))
for w in (5000, 10000, 15000):
    print(f"within {w} bp (<=): observed {(d <= w).sum()}, null share {(nw.distance_bp <= w).mean():.4f} ({(nw.distance_bp <= w).sum()} of {tot} windows)")
print("null windows", tot, "genomes", len(reps), "genomes without LSR", sum(1 for g in reps if not lsr[g]), "| share windows without LSR gene", f"{nw.distance_bp.isna().mean():.4f}")
print("older window null (supp_loot_bc_tests.csv):"); print(pd.read_csv(f"{FIG_TABLES}/supp_loot_bc_tests.csv").to_string())
dd = d.fillna(1e12)
print("median observed distance (no-LSR counted as larger than all):", float(np.median(dd)))
nd = nw.distance_bp.fillna(1e12)
u = stats.mannwhitneyu(dd, nd, alternative="less")
print("Mann-Whitney U one-sided (observed smaller):", u.statistic, "P", u.pvalue, "| null median", float(np.median(nd)))
k = int((d <= 5000).sum()); p0 = float((nw.distance_bp <= 5000).mean())
print(f"binomial one-sided, within 5 kb: k {k} of {N}, null p {p0:.4f}, expected {N * p0:.1f}, P", stats.binomtest(k, N, p0, alternative="greater").pvalue)
print("loci with d<=300:", int((d <= 300).sum()), "d values 100-200:", sorted(d[(d >= 100) & (d <= 200)].tolist()))
print("exactly on an edge (d%1000==0):", int(((d % 1000 == 0) & d.notna()).sum()), "| d==15000:", int((d == 15000).sum()))
print("data:", OUT, BIG)
