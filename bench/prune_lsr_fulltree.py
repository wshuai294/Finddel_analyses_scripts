#!/usr/bin/env python
"""Prune tips from the labeled full-length LSR tree (Figure 3, Supplement 4) instead of inferring it again.

What: reads the unrooted IQ-TREE tree of bench/all_genome_lsr_fulltree.py (iqtree.labeled.treefile: tips t0001.., internal
node names "SH-aLRT/UFBoot"; names.tsv maps a tip id to its protein id) and removes every leaf whose protein id is not in
the column `tip` of --keep (lsr_tree_tips.csv of bench/fig3_lsr_tree.py).
Why: the study only looks at indels with >= 3 genes (shuai, 2026-12-28; bench/element_filter.py), so the LSRs of the elements
without such an event leave the set. A new inference costs about 131 CPU hours; the main window decided (2026-12-28) to keep
the 2026-12-22 tree and prune it. Topology, branch lengths and support labels of what remains are those of that inference.
When a removal leaves a node with one child, the two branches become one: the lengths add, and the label is the higher value
of the two labels, per measure (SH-aLRT, UFBoot). Reason: both old branches are the same split once the pruned tip is gone,
and every bootstrap tree that holds either old split holds that split of the kept tips, so its frequency is at least the
higher of the two (a lower bound, the exact value would need the bootstrap trees; SH-aLRT is treated alike). Both labels
of every such merge go to merged_branches.tsv (written beside --out), the pruned tips to pruned_tips.tsv. Checked here: the
splits of the kept tips equal the old splits restricted to them, the tip count, every label is the per-measure maximum over
the old branches of the same split, and the patristic distances of random pairs of kept tips are unchanged.

usage: python bench/prune_lsr_fulltree.py --tree OLD/full/iqtree.labeled.treefile --names OLD/full/names.tsv
         --keep TREEDIR/lsr_tree_tips.csv --out NEW/full/iqtree.labeled.treefile      (env sv_bench: Bio.Phylo)
"""
import argparse
import csv
import os
import random
import sys

from Bio import Phylo

PAIRS, TOL, SEED = 200, 1e-9, 1


def best_label(labels):
    """Per-measure maximum of the "SH-aLRT/UFBoot" labels of the old branches that are one split of the kept tips."""
    labels = [x for x in labels if x]
    if not labels:
        return None
    vals = [x.split("/") for x in labels]
    assert all(len(v) == len(vals[0]) for v in vals), f"labels of different forms: {labels}"
    return "/".join(max((v[i] for v in vals), key=float) for i in range(len(vals[0])))


def split_labels(tree, kept):
    """{split of the kept tips (the smaller side; >= 2 tips on both sides): [(label, length) of every branch that makes it]}."""
    out, memo = {}, {}
    for c in tree.find_clades(order="postorder"):
        memo[id(c)] = (frozenset([c.name]) & kept) if c.is_terminal() else frozenset().union(*(memo[id(x)] for x in c.clades))
        s = memo[id(c)]
        if c is not tree.root and not c.is_terminal() and 1 < len(s) < len(kept) - 1:
            out.setdefault(min(s, kept - s, key=lambda z: (len(z), sorted(z))), []).append((c.name or "", c.branch_length))
    return out


def paths(tree):
    """{tip name: {id of a branch on the way from the root: its length}}."""
    out = {}

    def walk(c, path):
        if c is not tree.root:
            path = {**path, id(c): c.branch_length}
        if c.is_terminal():
            out[c.name] = path
        for x in c.clades:
            walk(x, path)
    walk(tree.root, {})
    return out


def distance(p, a, b):
    return sum(p[a][k] for k in p[a].keys() - p[b].keys()) + sum(p[b][k] for k in p[b].keys() - p[a].keys())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", required=True)
    ap.add_argument("--names", required=True)
    ap.add_argument("--keep", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    sys.setrecursionlimit(100000)
    assert os.path.abspath(a.out) != os.path.abspath(a.tree), "--out must not overwrite --tree"
    names = {r["id"]: r["tip"] for r in csv.DictReader(open(a.names), delimiter="\t")}
    wanted = {r["tip"] for r in csv.DictReader(open(a.keep))}
    old = Phylo.read(a.tree, "newick")
    leaves = [c.name for c in old.get_terminals()]
    assert len(set(leaves)) == len(leaves)
    drop = {t for t in leaves if names[t] not in wanted}
    kept = frozenset(leaves) - drop
    assert len(kept) > 3

    tree = Phylo.read(a.tree, "newick")          # the copy that is pruned
    merges = []

    def tips_of(c):
        return sorted(names[x.name] for x in c.get_terminals())

    def record(where, gone, stays, length_gone, length_stays):
        t = tips_of(stays)
        merges.append(dict(where=where, removed_node_label=gone.name or "" if gone is not None else "",
                           kept_node_label="" if stays.is_terminal() else stays.name or "",
                           kept_node_is_tip=int(stays.is_terminal()), length_removed=f"{length_gone:.10f}",
                           length_kept=f"{length_stays:.10f}", length_merged=f"{length_gone + length_stays:.10f}",
                           n_tips_below=len(t), tips_below=";".join(t[:10]) + (";..." if len(t) > 10 else "")))

    def prune(c, is_root=False):
        if c.is_terminal():
            return None if c.name in drop else c
        c.clades = [x for x in (prune(y) for y in c.clades) if x is not None]
        if not c.clades:
            return None
        if len(c.clades) == 1 and not is_root:
            child = c.clades[0]
            record("internal", c, child, c.branch_length, child.branch_length)
            child.branch_length += c.branch_length
            if not child.is_terminal():
                child.name = best_label([c.name, child.name])
            return child
        return c

    root = prune(tree.root, is_root=True)
    assert root is tree.root
    while len(root.clades) == 1:                  # a root with one child left: that child is the root
        only = root.clades[0]
        root.clades = only.clades
    if len(root.clades) == 2:                     # unrooted form: the two root branches are one branch
        # the child that is dissolved into the root: an internal one, one without a label if there is such
        gone, stays = sorted(root.clades, key=lambda x: (x.is_terminal(), bool(x.name)))
        record("root", gone, stays, gone.branch_length, stays.branch_length)
        stays.branch_length += gone.branch_length
        if not stays.is_terminal() and not gone.is_terminal():
            stays.name = best_label([gone.name, stays.name])
        root.clades = [stays] + gone.clades
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    Phylo.write(tree, a.out, "newick", format_branch_length="%.10f")

    new = Phylo.read(a.out, "newick")
    got = [c.name for c in new.get_terminals()]
    assert len(got) == len(kept) == len(leaves) - len(drop) and set(got) == kept, "tips of the pruned tree"
    s_old, s_new = split_labels(old, kept), split_labels(new, kept)
    assert set(s_old) == set(s_new), f"splits differ: {len(set(s_old) - set(s_new))} lost, {len(set(s_new) - set(s_old))} new"
    for s, v in s_new.items():
        assert len(v) == 1, "two branches of the pruned tree make one split"
        assert (v[0][0] or None) == best_label([x[0] for x in s_old[s]]), "a label that is not the maximum of the old branches of this split"
    p_old, p_new = paths(old), paths(new)
    rng = random.Random(SEED)
    order, worst = sorted(kept), 0.0
    for _ in range(PAIRS):
        x, y = rng.sample(order, 2)
        d = abs(distance(p_old, x, y) - distance(p_new, x, y))
        worst = max(worst, d)
        assert d <= TOL, f"patristic distance {names[x]} - {names[y]} changed by {d}"

    D = os.path.dirname(os.path.abspath(a.out))
    cols = ["where", "removed_node_label", "kept_node_label", "kept_node_is_tip", "length_removed", "length_kept",
            "length_merged", "n_tips_below", "tips_below"]
    for fn, header, rows in ((f"{D}/merged_branches.tsv", cols, merges),
                             (f"{D}/pruned_tips.tsv", ["id", "tip"], [dict(id=t, tip=names[t]) for t in sorted(drop)])):
        with open(fn, "w", newline="") as fo:
            w = csv.DictWriter(fo, fieldnames=header, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    merged_splits = sum(len(v) > 1 for v in s_old.values())
    print(f"pruned {len(drop)} of {len(leaves)} tips -> {len(kept)}: {a.out}")
    print(f"checks: {len(s_new)} splits equal the restricted old ones ({merged_splits} of them made by 2 or more old branches); "
          f"{PAIRS} random patristic distances equal (largest difference {worst:.2e})")
    print(f"{len(merges)} merged branches (merged_branches.tsv); kept tips of --keep not in the tree: {len(wanted - {names[t] for t in kept})}")


if __name__ == "__main__":
    main()
