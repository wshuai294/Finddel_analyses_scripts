#!/usr/bin/env python
"""Correspondence of the 2026-11-16 CPR LSR clusters with the clusters of a new tip set (shuai 2026-11-17).

Usage (env finddel): python bench/cpr_gtdb_lsr_old_vs_new.py <new cluster dir> <members70.tsv> <old tip_clusters.tsv> <out dir>
  new cluster dir = output of bench/cpr_all_lsr_clusters.py on the new tree (tip_clusters.tsv, cluster_summary_*.tsv)
  members70.tsv   = tip, rep70 of the new tree set (several earlier tips can share one rep70)
Writes <out dir>/old_vs_new.tsv: one row per (earlier coarse, earlier fine, new coarse, new fine) with the number of
earlier tips, and <out dir>/old_vs_new_summary.txt: for each earlier cluster the new clusters it falls into, the new
clusters without any earlier tip (size, host classes) and the CPR-containing clusters that hold reference tips.
"""
import collections, sys
import pandas as pd
new_dir, m70f, oldf, out = sys.argv[1:5]
new = pd.read_csv(new_dir + "/tip_clusters.tsv", sep="\t", keep_default_na=False).set_index("tip")
old = pd.read_csv(oldf, sep="\t", keep_default_na=False)
old = old[(old.reference == 0) & (old.in_tree == 1)]
m = pd.read_csv(m70f, sep="\t").set_index("tip").rep70
old["rep70"] = old.tip.map(m)
old = old[old.rep70.isin(new.index)].copy()
for lv in ("coarse", "fine"):
    old["new_" + lv] = old.rep70.map(new[lv + "_cluster"])
old = old.rename(columns={"coarse_cluster": "old_coarse", "fine_cluster": "old_fine"})
ct = old.groupby(["old_coarse", "old_fine", "new_coarse", "new_fine"]).agg(
    n_old_tips=("tip", "size"), n_rep70_tips=("rep70", "nunique")).reset_index()
ct.to_csv(out + "/old_vs_new.tsv", sep="\t", index=False)
L = []
def corr(level):
    for oc, d in old.groupby("old_" + level):
        n = len(d)
        if n < 5: continue          # the table keeps every earlier cluster; the text only those with >= 5 tips
        vc = d["new_" + level].value_counts()
        L.append(f"{level} {oc}: {n} earlier tips -> " + "; ".join(f"{k} {v} ({100*v/n:.0f}%)" for k, v in vc.items()))
        for k in vc.index[:1]:
            tot = (new[level + "_cluster"] == k).sum()
            L.append(f"    {k} has {tot} tips, {vc[k]} earlier; {oc} covers {100*vc[k]/tot:.1f}% of it")
corr("coarse"); corr("fine")
tips = new[(new.reference == 0) & (new.in_tree == 1)]
for lv in ("coarse", "fine"):
    has_old = set(old["new_" + lv])
    cs = pd.read_csv(f"{new_dir}/cluster_summary_{lv}.tsv", sep="\t", keep_default_na=False)
    noold = cs[~cs.cluster.isin(has_old) & (cs.n_cpr_tips > 0)]
    L.append(f"{lv}: {len(cs)} clusters, {len(noold)} with CPR tips but no earlier tip, sizes (CPR tips) "
             f"{sorted(noold.n_cpr_tips.tolist(), reverse=True)[:25]}; total tips {int(noold.n_cpr_tips.sum())}")
    for _, r in noold.sort_values("n_cpr_tips", ascending=False).head(15).iterrows():
        L.append(f"    {r.cluster}: {r.n_cpr_tips} tips, {r.n_ref_tips} refs, classes {r.host_class_counts}")
    wr = cs[(cs.n_ref_tips > 0) & (cs.n_cpr_tips > 0)]
    L.append(f"{lv}: CPR-containing clusters with reference tips: {len(wr)}")
    for _, r in wr.iterrows():
        L.append(f"    {r.cluster}: {r.n_cpr_tips} CPR + {r.n_ref_tips} refs ({r.references}), earlier tips {'yes' if r.cluster in has_old else 'no'}")
open(out + "/old_vs_new_summary.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
