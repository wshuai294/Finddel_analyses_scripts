#!/usr/bin/env python
"""Tree of the Micrarchaeales integrase family among archaeal and bacterial tyrosine recombinases.

Question: is the ~270 aa integrase of the four small tRNA elements found in Micrarchaeales genomes (Finddel InDels,
bench/plot_micrarchaeales_integrase_elements.py) a lineage-specific family?

Sequences (all in ladder/reports/dpann_indels_2026-11-20/, report ladder/reports/dpann_indels_2026-11-20.md):
  mic5.faa            the four element integrases + the reference allele at tRNA-Val            ("this study")
  gtdb_all_hits.faa   every protein of the 6,968 GTDB R226 archaeal representative genomes that hits the family
                      HMM (mic5.hmm, hmmsearch E <= 1e-10; mic_gtdb_hits.tsv holds score and taxonomy), >= 200 aa
  tree_in.faa         tyrosine recombinases (Pfam Phage_integrase) inside / at the edge of the release's InDel
                      elements: all archaeal + DPANN ones >= 250 aa and the representatives of the 40 largest
                      bacterial 30 % clusters (tyr_proteins.tsv holds host and taxonomy); the release copies of the
                      mic5 proteins are dropped

Two steps, one script:
  --build   mafft --auto, trimal -gt 0.5, FastTree -lg; midpoint root; write the Newick tree and the source data CSV
            (one row per leaf, in drawing order)
  (plot)    read ONLY the source data CSV and the Newick file beside it

Usage (env sv_bench; --build needs mafft / trimal / FastTree in /shared/software/bin):
  python bench/plot_micrarchaeales_integrase_tree.py --build
  python bench/plot_micrarchaeales_integrase_tree.py
"""
import argparse
import csv
import os
import shutil
import subprocess

NAME = "micrarchaeales_integrase_tree"
REP = "/groups/banfield/projects/multienv/findel/ladder/reports/dpann_indels_2026-11-20"
GENOMES = "/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-16/genomes.tsv"
OUT_REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures", NAME)
OUT_DATA = f"/groups/banfield/projects/multienv/findel/bench/figures/{NAME}"
BIN = "/shared/software/bin"
MIN_AA = 200                 # GTDB hits shorter than this (partial genes at contig ends) are left out
DPANN = {"Micrarchaeota", "Nanobdellota", "Nanoarchaeota", "Iainarchaeota", "Aenigmatarchaeota", "Altiarchaeota",
         "Nanohalarchaeota", "Undinarchaeota", "Huberarchaeota", "B1Sed10-29", "EX4484-52"}
GROUPS = ["this study", "Micrarchaeales", "other Micrarchaeota", "other DPANN", "other archaea", "bacteria"]
COL = {"this study": "#000000", "Micrarchaeales": "#D55E00", "other Micrarchaeota": "#E69F00",
       "other DPANN": "#0072B2", "other archaea": "#56B4E9", "bacteria": "#999999"}          # Okabe-Ito
OWN = {"IntAla_JAGWGW01": "tRNA-Ala element", "IntArg_JAGWGW01": "tRNA-Arg element",
       "IntVal_ins_JAGWGW01": "tRNA-Val, alternative allele", "IntVal_ref_JAGWGW01": "tRNA-Val, reference allele",
       "IntAsp_JAMCYW01": "tRNA-Asp element"}
FIELDS = ["order", "leaf", "group", "source", "phylum", "tax_order", "genus", "family_hmm_score", "aa_len",
          "in_family_clade", "family_clade_support"]


def tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fasta(path):
    name, seqs = None, {}
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = ""
        elif name:
            seqs[name] += line.strip()
    return seqs


def group_of(phylum, order):
    phylum, order = phylum.replace("p__", ""), order.replace("o__", "")
    if order == "Micrarchaeales":
        return "Micrarchaeales"
    if phylum == "Micrarchaeota":
        return "other Micrarchaeota"
    return "other DPANN" if phylum in DPANN else "other archaea"


def build():
    from Bio import Phylo
    work = f"{OUT_DATA}/work"
    os.makedirs(work, exist_ok=True)
    os.makedirs(OUT_REPO, exist_ok=True)
    info, seqs = {}, {}
    for n, s in fasta(f"{REP}/mic5.faa").items():
        seqs[n] = s
        info[n] = dict(group="this study", source="Finddel InDel element", phylum="Micrarchaeota",
                       tax_order="Micrarchaeales", genus=n.split("_")[-1], family_hmm_score="")
    hits = {r["prot"]: r for r in tsv(f"{REP}/mic_gtdb_hits.tsv")}
    for n, s in fasta(f"{REP}/gtdb_all_hits.faa").items():
        h = hits[n]
        if len(s.rstrip("*")) < MIN_AA:                       # partial proteins at contig ends
            continue
        seqs[n] = s.rstrip("*")
        info[n] = dict(group=group_of(h["phylum"], h["order"]), source="GTDB R226 archaeal representative",
                       phylum=h["phylum"].replace("p__", ""), tax_order=h["order"].replace("o__", ""),
                       genus=h["genus"].replace("g__", ""), family_hmm_score=h["score"])
    gen = {r["genome_id"]: r for r in tsv(GENOMES)}
    prot = {r["protein"]: r for r in tsv(f"{REP}/tyr_proteins.tsv")}
    own_cluster = {m for rep, m in (l.rstrip("\n").split("\t") for l in open(f"{REP}/tyr_c30_cluster.tsv"))
                   if rep == "R14854_005"}
    for n, s in fasta(f"{REP}/tree_in.faa").items():
        if n in own_cluster:
            continue
        p = prot[n]
        g = gen[p["genome_id"]]
        grp = "bacteria" if p["host_group"].startswith("bacteria") else group_of(g["tax_phylum"], g["tax_order"])
        seqs[n] = s.rstrip("*")
        info[n] = dict(group=grp, source="release InDel element", phylum=g["tax_phylum"], tax_order=g["tax_order"],
                       genus=g["tax_genus"], family_hmm_score="")
    with open(f"{work}/in.faa", "w") as o:
        for n, s in seqs.items():
            o.write(f">{n}\n{s}\n")
    with open(f"{work}/in.aln", "w") as o:
        subprocess.run([f"{BIN}/mafft", "--auto", "--thread", "8", "--quiet", f"{work}/in.faa"], stdout=o, check=True)
    subprocess.run([f"{BIN}/trimal", "-in", f"{work}/in.aln", "-out", f"{work}/in.trim.aln", "-gt", "0.5"], check=True)
    with open(f"{work}/raw.nwk", "w") as o:
        subprocess.run([f"{BIN}/FastTree", "-lg", "-quiet", f"{work}/in.trim.aln"], stdout=o, check=True)
    tree = Phylo.read(f"{work}/raw.nwk", "newick")
    tree.root_at_midpoint()
    tree.ladderize()
    # the family clade: the smallest clade holding the five proteins of this study (they span the family)
    clade = tree.common_ancestor([n for n, d in info.items() if d["group"] == "this study"])
    inside = {t.name for t in clade.get_terminals()}
    for d in (OUT_DATA, OUT_REPO):
        Phylo.write(tree, f"{d}/{NAME}.nwk", "newick")
        with open(f"{d}/{NAME}_source_data.csv", "w", newline="") as o:
            w = csv.DictWriter(o, fieldnames=FIELDS)
            w.writeheader()
            for i, t in enumerate(tree.get_terminals(), 1):
                w.writerow(dict(info[t.name], order=i, leaf=t.name, aa_len=len(seqs[t.name]),
                                in_family_clade=int(t.name in inside),
                                family_clade_support=clade.confidence))
    ncol = len(next(iter(fasta(f"{work}/in.trim.aln").values())))
    print(f"tree: {len(seqs)} sequences, {ncol} trimmed columns; family clade support {clade.confidence}")
    shutil.copy(f"{work}/in.trim.aln", f"{OUT_DATA}/{NAME}.trim.aln")


def plot():
    import collections
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    from Bio import Phylo

    plt.rcParams.update({"font.size": 6.5, "font.family": "DejaVu Sans", "pdf.fonttype": 42})
    with open(f"{OUT_REPO}/{NAME}_source_data.csv") as fh:
        leaves = {r["leaf"]: r for r in csv.DictReader(fh)}
    tree = Phylo.read(f"{OUT_REPO}/{NAME}.nwk", "newick")
    n = len(leaves)
    ypos = {name: n - int(r["order"]) for name, r in leaves.items()}
    depth = tree.depths()
    xmax = max(depth.values())
    fig, ax = plt.subplots(figsize=(120 / 25.4, 170 / 25.4))

    def draw(clade):
        """Return (y, set of groups below); draw the clade's subtree."""
        if clade.is_terminal():
            g = leaves[clade.name]["group"]
            y, groups = ypos[clade.name], {g}
        else:
            res = [draw(c) for c in clade.clades]
            ys = [r[0] for r in res]
            groups = set().union(*[r[1] for r in res])
            y = sum(ys) / len(ys)
            col = COL[next(iter(groups))] if len(groups) == 1 else "#444444"
            ax.plot([depth[clade], depth[clade]], [min(ys), max(ys)], color=col, linewidth=0.35, solid_capstyle="butt")
        col = COL[next(iter(groups))] if len(groups) == 1 else "#444444"
        x0 = depth[clade] - (clade.branch_length or 0)
        ax.plot([x0, depth[clade]], [y, y], color=col, linewidth=0.35, solid_capstyle="butt")
        return y, groups

    draw(tree.root)
    xs = xmax * 1.02
    for name, r in leaves.items():
        ax.add_patch(Rectangle((xs, ypos[name] - 0.5), xmax * 0.035, 1.0, facecolor=COL[r["group"]], edgecolor="none"))
        if r["group"] == "this study":
            ax.plot([depth[tree.find_any(name=name)]], [ypos[name]], marker="*", markersize=5, color="black", zorder=5,
                    markeredgewidth=0)
    own = sorted((ypos[nm], nm) for nm, r in leaves.items() if r["group"] == "this study")
    ymid = sum(y for y, _ in own) / len(own)
    for k, (y, nm) in enumerate(own):                         # labels spread around the stars, joined by thin lines
        yl = ymid + (k - (len(own) - 1) / 2) * n * 0.026
        ax.plot([xs + xmax * 0.035, xmax * 1.12], [y, yl], color="black", linewidth=0.3)
        ax.text(xmax * 1.125, yl, OWN[nm], ha="left", va="center", fontsize=5.5)
    # the family clade bracket
    fam = [r for r in leaves.values() if r["in_family_clade"] == "1"]
    ys = [ypos[r["leaf"]] for r in fam]
    cnt = collections.Counter(r["group"] for r in fam)
    xb = xmax * 1.72
    ax.plot([xb, xb], [min(ys) - 0.5, max(ys) + 0.5], color="black", linewidth=0.8)
    sup = fam[0]["family_clade_support"]
    txt = (f"Micrarchaeales\nintegrase family\n(support {sup})\n"
           + "\n".join(f"{cnt[g]} {g}" for g in GROUPS if cnt[g]))
    ax.text(xb + xmax * 0.02, min(ys) + (max(ys) - min(ys)) * 0.5, txt, ha="left", va="center", fontsize=6)
    # legend, scale
    tot = collections.Counter(r["group"] for r in leaves.values())
    for k, g in enumerate(GROUPS):
        yy = n * (0.97 - 0.035 * k)
        ax.add_patch(Rectangle((xmax * 1.76, yy - n * 0.009), xmax * 0.04, n * 0.018, facecolor=COL[g], edgecolor="none"))
        ax.text(xmax * 1.82, yy, f"{g} ({tot[g]})", ha="left", va="center", fontsize=6)
    ax.plot([0, 0.5], [-n * 0.02, -n * 0.02], color="black", linewidth=0.8)
    ax.text(0, -n * 0.028, "0.5 substitutions per site", ha="left", va="top", fontsize=5.5)
    ax.set_xlim(-xmax * 0.01, xmax * 2.45)
    ax.set_ylim(-n * 0.06, n + 1)
    ax.axis("off")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.995, bottom=0.005)
    for d in (OUT_REPO, OUT_DATA):
        os.makedirs(d, exist_ok=True)
        fig.savefig(f"{d}/{NAME}.pdf")
        fig.savefig(f"{d}/{NAME}.png", dpi=300)
    print(f"figure:      {OUT_REPO}/{NAME}.pdf / .png (copy in {OUT_DATA})")
    print(f"source data: {OUT_REPO}/{NAME}_source_data.csv + {NAME}.nwk")
    print(f"leaves: {n} = " + ", ".join(f"{tot[g]} {g}" for g in GROUPS))
    print(f"family clade (MRCA of this study's five, support {sup}): {len(fam)} leaves = "
          + ", ".join(f"{cnt[g]} {g}" for g in GROUPS if cnt[g]))
    for g in GROUPS[1:]:
        print(f"  {g}: {cnt[g]} of {tot[g]} leaves inside the family clade")
    out = [r for r in fam if r["group"] not in ("this study", "Micrarchaeales")]
    for r in out:
        print(f"  non-Micrarchaeales member: {r['leaf']} {r['phylum']} / {r['tax_order']} / {r['genus']} "
              f"(score {r['family_hmm_score']}, {r['source']})")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build", action="store_true", help="rebuild alignment, tree and source data before plotting")
    a = ap.parse_args()
    if a.build:
        build()
    plot()
