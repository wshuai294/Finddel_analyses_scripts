#!/usr/bin/env python
"""Do the clusters of the 2026-11-16 CPR LSR tree (clusters_iqtree/tip_clusters.tsv, coarse and fine) hold in the tree
that adds the GTDB r226 Patescibacteria LSRs (bench/cpr_gtdb_lsr_tree.py)? For every earlier cluster with >= 5 tips:
the clade of the new tree that fits it best (Jaccard on the tips that carry an earlier label: cluster tips inside /
(all cluster tips + tips of other earlier clusters inside)), its stem support, and what else it holds (GTDB-only
tips, reference tips). Then where the GTDB-only tips are: inside one of these clades or outside all of them.

Usage (env sv_bench): python bench/cpr_gtdb_lsr_old_clusters.py NEW_TREE OLD_TIP_CLUSTERS NEW_TIPS_TSV OUT_TSV
"""
import collections
import csv
import sys
from Bio import Phylo

tree, oldc, tipsf, out = sys.argv[1:5]
old = {r["tip"]: r for r in csv.DictReader(open(oldc), delimiter="\t")}
tips = {r["tip"]: r for r in csv.DictReader(open(tipsf), delimiter="\t")}
t = Phylo.read(tree, "newick")
leaves = [c.name for c in t.get_terminals()]
ref = {n for n in leaves if n.startswith(("CLS_", "DUR_"))}
print(f"new tree: {len(leaves)} tips = {len(ref)} references, {sum(n in old for n in leaves) - len(ref & set(old))} "
      f"CPR tips of the 2026-11-16 tree, {sum(n not in old and n not in ref for n in leaves)} new")
sets = {}
for c in t.find_clades(order="postorder"):
    sets[c] = frozenset([c.name]) if c.is_terminal() else frozenset().union(*(sets[k] for k in c.clades))
rows, best = [], {}
for level in ("coarse_cluster", "fine_cluster"):
    lab = {n: old[n][level] for n in leaves if n in old and n not in ref}
    size = collections.Counter(lab.values())
    for cl, n in sorted(size.items(), key=lambda x: -x[1]):
        if n < 5 or cl in ("not in tree", ""):
            continue
        top = (-1, None)
        for c, s in sets.items():
            inside = sum(1 for x in s if lab.get(x) == cl)
            if not inside:
                continue
            other = sum(1 for x in s if x in lab and lab[x] != cl)
            j = inside / (n + other)
            if j > top[0]:
                top = (j, c, inside, other)
        j, c, inside, other = top
        s = sets[c]
        new = [x for x in s if x not in old and x not in ref]
        cls = collections.Counter(tips[x]["classes"].rsplit(" ", 1)[0] for x in new)
        rows.append(dict(level=level.split("_")[0], cluster=cl, old_tips=n, old_tips_in_clade=inside,
                         other_old_tips_in_clade=other, jaccard=round(j, 3), clade_tips=len(s), new_gtdb_tips=len(new),
                         reference_tips=len(s & ref), stem_support=c.confidence if c.confidence is not None else "",
                         new_tip_classes="; ".join(f"{k} {v}" for k, v in cls.most_common(4))))
        if level == "coarse_cluster":
            best[cl] = s
w = csv.DictWriter(open(out, "w", newline=""), list(rows[0]), delimiter="\t")
w.writeheader(); w.writerows(rows)
for r in rows:
    print("\t".join(str(v) for v in r.values()))
newt = [x for x in leaves if x not in old and x not in ref]
inany = set().union(*best.values())
print(f"new GTDB tips inside a clade of an earlier coarse cluster (>= 5 tips): {sum(x in inany for x in newt)} of {len(newt)}; "
      f"reference tips inside one: {len(ref & inany)} of {len(ref)}")
