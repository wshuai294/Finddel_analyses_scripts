#!/usr/bin/env python
"""Full-length alignment and IQ-TREE inputs of the all-genome LSR set (bench/all_genome_lsr_tree.py; shuai 2026-11-21).

The tree of bench/all_genome_lsr_tree.py reads the catalytic domain only (hmmalign to Pfam Resolvase, 146 columns,
FastTree): its deep nodes are poorly supported. This is the same set of representatives (W/reps.faa, clusters at 95 %
identity of every LSR gene of the 2,469 genomes of release complete_indels_2026-11-20 plus the LSRs carried only by an
InDel) aligned over the whole protein, the rule of bench/cpr_all_lsr_set.py (step align) and
scripts/run_cpr_all_lsr_tree_slurm.sh:

  input   representatives >= --min-aa (350) -> W/full/align.faa. The sequences get the names t0001.. (tip ids hold
          `|` and `+`, which IQ-TREE rewrites); W/full/names.tsv maps them back; the shorter ones are listed in
          W/full/short_not_aligned.tsv (they stay in the catalytic-domain tree only).
  (mafft) L-INS-i de novo (--localpair --maxiterate 1000), run by scripts/run_all_genome_lsr_fulltree_slurm.sh.
          De novo, not `mafft --add` onto the 609-sequence backbone of cpr_all_lsr/2026-11-16: that backbone is 533
          CPR + 76 reference LSRs, and the question of this tree is how CPR and other LSRs relate at depth.
  trim    trimAl -gt 0.5 of W/full/align.raw.aln; sequences filling < 50 % of the kept columns are dropped (listed in
          align_dropped.txt) and the alignment is trimmed again without them -> W/full/align.trim.aln.
  root    <treefile> <out.nwk>: tip names back from names.tsv, midpoint root (Bio.Phylo; env sv_bench).
  stats   <rooted.nwk> <out dir>: the host statistics of bench/all_genome_lsr_tree.py (host_stats: Fitch changes CPR
          vs not CPR against 10,000 label shuffles, the maximal clades >= 10 tips with >= 85 % of one state, the
          minority tips nested in them) on this tree -> <out dir>/host_stats.tsv, clades.tsv, nested_tips.tsv, plus
          lsr_tree.rooted.nwk (one support value per node, 0..1: an IQ-TREE label SH-aLRT/UFBoot becomes UFBoot / 100)
          and lsr_tree_tips.tsv (in_tree = in this tree), so <out dir> is a tree dir of plot_all_genome_lsr_tree.py; and
          <out dir>/clades_vs_catalytic.tsv: every such clade of the catalytic-domain tree (W/lsr_tree.rooted.nwk),
          cut to the tips both trees hold, against the node of this tree with the highest Jaccard index.
          --tips <csv>: the tip table is a fig3_lsr_tree_tips.csv of the InDel LSR tree (bench/plot_fig3_cpr.py; status
          InDel, phyla = phylum, n_genes = events, in_tree = tip is in the given tree) instead of W/lsr_tree_tips.tsv;
          --catalytic-tree <nwk>: the tree of clades_vs_catalytic.tsv (default W/lsr_tree.rooted.nwk). Giving a
          tree whose labels are single 0..1 supports (FastTree) as <rooted.nwk> runs the same statistics on it.

usage: python bench/all_genome_lsr_fulltree.py input|trim|root|stats [...] [--work W] [--min-aa 350]
"""
import argparse
import csv
import os
import subprocess

F = "/groups/banfield/projects/multienv/findel"
W_DEFAULT = f"{F}/all_genome_lsr_tree/2026-11-21"
TRIMAL = "/shared/software/bin/trimal"


def fasta(fn):
    out, name = {}, None
    for line in open(fn):
        if line[0] == ">":
            name = line[1:].split()[0]
            out[name] = []
        elif name is not None:
            out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


def write_fa(fn, seqs):
    with open(fn, "w") as fo:
        for k, v in seqs.items():
            fo.write(f">{k}\n{v}\n")


def step_input(W, min_aa):
    D = f"{W}/full"
    os.makedirs(D, exist_ok=True)
    reps = fasta(f"{W}/reps.faa")
    keep = {k: v.rstrip("*") for k, v in sorted(reps.items()) if len(v.rstrip("*")) >= min_aa}
    short = {k: v for k, v in sorted(reps.items()) if k not in keep}
    ids = {k: f"t{i:04d}" for i, k in enumerate(keep, 1)}
    with open(f"{D}/names.tsv", "w", newline="") as fo:
        w = csv.writer(fo, delimiter="\t")
        w.writerow(["id", "tip", "aa"])
        w.writerows([ids[k], k, len(v)] for k, v in keep.items())
    with open(f"{D}/short_not_aligned.tsv", "w", newline="") as fo:
        w = csv.writer(fo, delimiter="\t")
        w.writerow(["tip", "aa"])
        w.writerows([k, len(v)] for k, v in short.items())
    write_fa(f"{D}/align.faa", {ids[k]: v for k, v in keep.items()})
    print(f"input: {len(reps)} representatives, {len(keep)} >= {min_aa} aa -> {D}/align.faa; {len(short)} shorter "
          f"(short_not_aligned.tsv)")


def filled(seqs):
    ncol = len(next(iter(seqs.values())))
    return ncol, [k for k, s in seqs.items() if sum(c != "-" for c in s) < 0.5 * ncol]


def step_trim(W):
    D = f"{W}/full"
    subprocess.run([TRIMAL, "-in", f"{D}/align.raw.aln", "-out", f"{D}/align.trim0.aln", "-gt", "0.5"], check=True)
    a = fasta(f"{D}/align.trim0.aln")
    ncol, drop = filled(a)
    names = {r["id"]: r["tip"] for r in csv.DictReader(open(f"{D}/names.tsv"), delimiter="\t")}
    open(f"{D}/align_dropped.txt", "w").write("".join(f"{k}\t{names[k]}\n" for k in drop))
    raw = fasta(f"{D}/align.raw.aln")
    assert set(raw) == set(a) == set(names), "alignment rows differ from names.tsv"
    write_fa(f"{D}/align.raw2.aln", {k: v for k, v in raw.items() if k not in drop})
    subprocess.run([TRIMAL, "-in", f"{D}/align.raw2.aln", "-out", f"{D}/align.trim.aln", "-gt", "0.5"], check=True)
    b = fasta(f"{D}/align.trim.aln")
    nc, low = filled(b)
    print(f"trimAl -gt 0.5: {len(a)} sequences x {ncol} columns; dropped {len(drop)} (< 50 % of the columns); "
          f"trimmed again without them: {len(b)} sequences x {nc} columns; {len(low)} of them still < 50 %")


def step_root(W, treefile, out):
    from Bio import Phylo
    names = {r["id"]: r["tip"] for r in csv.DictReader(open(f"{W}/full/names.tsv"), delimiter="\t")}
    t = Phylo.read(treefile, "newick")
    for c in t.get_terminals():
        c.name = names[c.name]
    # A support label belongs to a branch, that is to a split of the tips. Bio.Phylo reads an IQ-TREE label
    # "SH-aLRT/UFBoot" as the NAME of the node below the branch, and its rerooting moves branch lengths and numeric
    # confidences along the path from the old root to the new one, but not names: until 2026-12-22 every node on that
    # path carried the label of its neighbour (23 of the 889 nodes of the 2026-12-04 tree, the stem of the CPR clade
    # among them). The labels are therefore taken per split before the rerooting and written back per split after it;
    # the two children of the new root are the two sides of one branch and both get its label.
    alltips = frozenset(c.name for c in t.get_terminals())

    def split(tips):
        return min(tips, alltips - tips, key=lambda z: (len(z), min(z)))
    labels = {}
    for c, tips in node_sets(t):
        if c is not t.root and 1 < len(tips) < len(alltips) - 1:
            assert split(tips) not in labels, "two nodes of the unrooted tree define one split"
            labels[split(tips)] = (c.name, c.confidence)
    t.root_at_midpoint()
    moved = 0
    for c, tips in node_sets(t):
        if c is t.root or not 1 < len(tips) < len(alltips) - 1:
            continue
        name, conf = labels[split(tips)]
        moved += (c.name, c.confidence) != (name, conf)
        c.name, c.confidence = name, conf
    Phylo.write(t, out, "newick")
    print(f"rooted (midpoint): {out}, {len(t.get_terminals())} tips; support labels set per split "
          f"({moved} nodes differed after the rerooting)")


def node_sets(tree):
    """[(clade, frozenset of tip names)] of every internal node, post-order."""
    out, memo = [], {}
    for c in tree.find_clades(order="postorder"):
        memo[id(c)] = frozenset([c.name]) if c.is_terminal() else frozenset().union(*(memo[id(x)] for x in c.clades))
        if not c.is_terminal():
            out.append((c, memo[id(c)]))
    return out


def host_clades(nodes, cpr):
    """The maximal clades >= 10 tips with >= 85 % of one state (the rule of all_genome_lsr_tree.host_stats; a tip of
    mixed host groups counts as not CPR), largest first: [(state, tips, clade)]."""
    qual = []
    for c, tips in nodes:
        if len(tips) < 10:
            continue
        n = len(tips & cpr)
        for state, k in (("CPR", n), ("not CPR", len(tips) - n)):
            if k >= 0.85 * len(tips):
                qual.append((state, tips, c))
    maxi = [q for q in qual if not any(q[0] == o[0] and q[1] < o[1] for o in qual)]
    return sorted(maxi, key=lambda q: -len(q[1]))


def indel_tips(fn):
    """Rows of a fig3_lsr_tree_tips.csv (bench/plot_fig3_cpr.py) in the form host_stats reads: status = InDel,
    phyla = phylum, n_genes = events, in_current_tree = 1."""
    rows = list(csv.DictReader(open(fn)))
    for r in rows:
        r.update(status="InDel", phyla=r["phylum"], n_genes=r["events"], in_current_tree=1)
    return rows


def step_stats(W, treefile, out, tips_csv=None, catalytic_tree=None):
    import sys
    from Bio import Phylo
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import all_genome_lsr_tree as base
    sys.setrecursionlimit(100000)
    os.makedirs(out, exist_ok=True)
    tree = Phylo.read(treefile, "newick")
    here = {c.name for c in tree.get_terminals()}
    if tips_csv:
        tips = indel_tips(tips_csv)
    else:
        tips = list(csv.DictReader(open(f"{W}/lsr_tree_tips.tsv"), delimiter="\t"))
    for t in tips:
        t["in_tree"] = int(t["tip"] in here)
        t["in_current_tree"] = int(t["in_current_tree"])
        t["n_genes"] = int(t["n_genes"])
    # one support value per node, 0..1, as FastTree writes it: an IQ-TREE label "SH-aLRT/UFBoot" becomes UFBoot / 100
    # (both values stay in the input tree); <out dir> is then a tree dir of bench/plot_all_genome_lsr_tree.py
    for c in tree.get_nonterminals():
        if c.name and "/" in c.name:
            c.confidence = round(float(c.name.split("/")[1]) / 100, 3)
            c.name = None
    link = f"{out}/lsr_tree.rooted.nwk"
    if os.path.lexists(link):
        os.remove(link)
    Phylo.write(tree, link, "newick")
    with open(f"{out}/lsr_tree_tips.tsv", "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=list(tips[0]), delimiter="\t")
        w.writeheader()
        w.writerows(tips)
    base.host_stats(out, tips)

    cpr = {t["tip"] for t in tips if t["host_group"] == "CPR"}
    cat = Phylo.read(catalytic_tree or f"{W}/lsr_tree.rooted.nwk", "newick")
    cat_tips = {c.name for c in cat.get_terminals()}
    both = here & cat_tips
    nodes = node_sets(tree)
    rows = []
    for k, (state, ctips, _) in enumerate(host_clades(node_sets(cat), cpr), 1):
        s = ctips & both
        best, bj = None, -1.0
        for c, nt in nodes:
            nt = nt & both
            j = len(s & nt) / len(s | nt) if s | nt else 0.0
            if j > bj:
                best, bj, bt = c, j, nt
        rows.append(dict(catalytic_clade=f"clade{k}", majority=state, n_tips_catalytic=len(ctips), n_in_both=len(s),
                         best_node_tips=len(bt), shared=len(s & bt), catalytic_only=len(s - bt),
                         node_only=len(bt - s), jaccard=round(bj, 3), node_support=best.confidence,
                         node_CPR=len(bt & cpr), node_frac_CPR=round(len(bt & cpr) / len(bt), 3)))
    with open(f"{out}/clades_vs_catalytic.tsv", "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"\n== clades of the catalytic-domain tree in this tree ({len(here)} tips here, {len(cat_tips)} catalytic, "
          f"{len(both)} in both; here only {len(here - cat_tips)}, catalytic only {len(cat_tips - here)})")
    for r in rows:
        print(r)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["input", "trim", "root", "stats"])
    ap.add_argument("files", nargs="*")
    ap.add_argument("--work", default=W_DEFAULT)
    ap.add_argument("--min-aa", type=int, default=350)
    ap.add_argument("--tips", default=None, help="stats: a fig3_lsr_tree_tips.csv instead of W/lsr_tree_tips.tsv")
    ap.add_argument("--catalytic-tree", default=None, help="stats: the tree to compare with (default W/lsr_tree.rooted.nwk)")
    a = ap.parse_args()
    if a.step == "input":
        step_input(a.work, a.min_aa)
    elif a.step == "trim":
        step_trim(a.work)
    elif a.step == "root":
        step_root(a.work, *a.files)
    else:
        step_stats(a.work, *a.files, tips_csv=a.tips, catalytic_tree=a.catalytic_tree)


if __name__ == "__main__":
    main()
