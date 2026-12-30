#!/usr/bin/env python
"""Tree of the large serine recombinases (LSR) of the 274 non-redundant CPR LSR elements, tips marked by the
inverted-repeat (IR) layout of their element (fan tree + strips: IR state, taxonomic class; on the existing tree IR state, host group, tRNA amino acid).

Inputs (R = /groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16, read-only):
  R/input/elements.tsv (element_rep == 1: the chosen record of every element), R/input/lsr_genes.tsv, R/inverted_junction/element_proteins.faa
  (fallback release/indel_mobility_gene_2026-11-16_sides/context_proteins.faa), R/inverted_junction/arch_elements.tsv.
Tip = the LSR gene of a representative element; elements without an LSR gene row get no tip. Checked 2026-11-20: the
254 tips are all among the 271 CPR LSR elements of Figure 3 (the survey set); the three other records of the 274
(R22639 to R22641, a genome outside the survey) have no LSR gene row, and neither have 17 elements of the 271, which
hold only fragments of the LSR gene (bench/fig3_cpr_data.py --only-tree-set writes the list). lsr_genes.tsv holds ONE
LSR gene per element (bench/lsr_element_set.py takes the gene of release/fig3_lsr_tree_2026-11-16/lsr_events.tsv): when
an element holds several LSR genes (8 of the 254 tips: nested or tandem modules), bench/fig3_lsr_tree.py kept the one
nearest to an end of the element, the gene that integrates the element as a whole; the other LSR gene has no tip.
State: with IR = strict_call != none, plus R00056, R21301, R25773 (end-based call missed them, verified by hand);
  both the strict call and the corrected state are in tips.csv. Checked against bench/figures/lsr_cargo_exchange.
Method (--build): mafft --auto full-length alignment, columns with > 50 % gaps removed (trimal -gt 0.5), FastTree -lg
  -gamma (local SH-like support), midpoint root (Bio.Phylo), no outgroup.
  --build --iqtree-work W (2026-12-22): the tree is not built here but read from the work folder W of
  scripts/run_all_genome_lsr_fulltree_slurm.sh run on the same tips (W/reps.faa = tips.faa): mafft L-INS-i, trimAl -gt
  0.5, IQ-TREE (ModelFinder, 1,000 ultrafast bootstraps and 1,000 SH-aLRT replicates), the method of the full-length
  tree of every habitat (Figure 3 supplement 4), so that the two trees of the paper have one method. Midpoint root by
  all_genome_lsr_fulltree.step_root (the support labels stay with their branch); a node label is "SH-aLRT/UFBoot".
Test: Fitch parsimony steps of the IR state on the rooted tree vs 2,000 random permutations of the tip states (same test
  as bench/lsr_inverted_junction.py cmd_distrib; P = (1 + #null <= observed) / 2001); maximal clades (>= 2 tips) with
  every tip IR ("pure"), and the IR tips outside them.
usage (env sv_bench):
  python bench/plot_lsr_ir_tree.py --build [--threads 8]   # source data
  python bench/plot_lsr_ir_tree.py                         # plot from source data only
"""
import argparse, collections, math, os, random, shutil, subprocess, sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Arc, Wedge, Patch
from matplotlib.lines import Line2D
from Bio import Phylo, SeqIO

R = "/groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16"
ALT = "/groups/banfield/projects/multienv/findel/release/indel_mobility_gene_2026-11-16_sides/context_proteins.faa"
OUT = "/groups/banfield/projects/multienv/findel/bench/figures/lsr_ir_tree_2026-11-19"
# both folders are in the backup since 2026-12-04 (backup/bench_figures_2026-12-04/figures/): no repo copy and no cargo
# consistency print unless a path is given (the paper_final_v2 commands always passed --cargo "" --repo-copy "")
REPO = ""
CARGO = ""
MAFFT = "/home/shuaiw/miniconda3/envs/sv_bench/bin/mafft"
TRIMAL = "/shared/software/bin/trimal"
FASTTREE = "/home/shuaiw/miniconda3/envs/dgr/bin/FastTreeMP"
IQTREE_WORK = ""                                    # --iqtree-work: the tree comes from this folder (see the docstring)
HAND = {"R00056", "R21301", "R25773"}
AAS = ["Ser", "Asn", "Leu", "Ala", "Gln", "Pro", "Glu", "Lys", "Gly", "Thr", "Arg"]
AACOL = dict(zip(AAS + ["other", "none"], ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7",
         "#8C510A", "#7B3294", "#35978F", "#B2182B", "#777777", "#ffffff"]))
# Lineage of a tip (shuai 2026-12-18, "全都换成ggkbase name"): the ggKbase group of its genome is the paper's CPR lineage name, read ONLY through
# bench/cpr_names.py (names, the shown groups and their colours). The five GTDB classes and their colours that stood here are gone: a GTDB class is not
# a group under another name (Gracilibacteria class = three groups, Minisyncoccia = 16 groups).
import cpr_names


def lineage_columns(df):
    """adds ggkbase_broad_group (the genome's real group), ggkbase_subgroup and lineage_drawn (the group when it is one of cpr_names.SHOWN, else
    'other CPR') from genome_id; cpr_names.group raises KeyError for a CPR genome without a name, there is no GTDB fallback. tax_class stays (GTDB)."""
    df = df.drop(columns=[c for c in ("class_group", "ggkbase_broad_group", "ggkbase_subgroup", "lineage_drawn") if c in df.columns])
    df["ggkbase_broad_group"] = df.genome_id.map(cpr_names.group)
    df["ggkbase_subgroup"] = df.genome_id.map(cpr_names.subgroup)
    df["lineage_drawn"] = df.genome_id.map(cpr_names.shown)
    return df
IRCOL, NOIR = "#0072B2", "#dcdcdc"
SEED = 20261119
# T4SS genes: the profiles and the role rule of bench/cpr_t4ss_lsr.py (125 CONJScan profiles, own gathering score and
# profile coverage >= 0.5; 70 Pfam 36 conjugation families, --cut_ga)
T4 = "/groups/banfield/projects/multienv/findel/cpr_t4ss_lsr/2026-11-11/work"
BAK = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
PF_T4CP = {"T4SS-DNA_transf", "TrwB_AAD_bind"}
PF_RELAX = {"Relaxase", "MobA_MobL", "Mob_Pre", "TrwC", "TraI_2", "MobL", "T4SS_TraI"}
PF_NOT = {"T2SSE", "FtsK_SpoIIIE", "AAA_10", "P-loop_TraG", "TraG-D_C", "SLT", "T4SS_pilin", "Replic_Relax", "TraD_N",
          "TraG_N", "MobC", "Relaxase_C", "Relaxase_M", "TraI_2_C", "TraI_2B", "TraI_C", "ssDNA_TraI_N",
          "Mobilization_B"} | PF_T4CP | PF_RELAX
CJ_NOT = {"T_virB11", "tcpA"}
T4COL = {"VirB4 + T4CP": "#000000", "T4CP": "#6E6E6E", "VirB4": "#6E6E6E", "other T4SS gene": "#ABABAB", "none": "#F0F0F0"}
LOOTCOL = {1: "#B2182B", 0: "#F0F0F0"}


def run(cmd):
    print("run:", cmd, flush=True)
    subprocess.run(cmd, shell=True, check=True)


def aa_group(t):
    if not t:
        return "none"
    a = t.split("-")[1].split("(")[0] if "-" in t else t
    return a if a in AAS else "other"


def fitch(root, state):
    steps = 0
    def rec(v):
        nonlocal steps
        if v.is_terminal():
            return {state[v.name]}
        sets = [rec(c) for c in v.clades]
        inter = set.intersection(*sets)
        if inter:
            return inter
        steps += 1
        return set.union(*sets)
    rec(root)
    return steps


def tree_from_iqtree(S, W, tips):
    """The tree of the tips from the work folder W of scripts/run_all_genome_lsr_fulltree_slurm.sh (bench/all_genome_lsr_fulltree.py:
    W/reps.faa -> W/full/align.faa under the names t0001.., mafft L-INS-i, trimAl -gt 0.5, IQ-TREE) -> the files a FastTree build
    leaves in S: lsr_tips.aln, lsr_tips.trim.aln, lsr_tree.unrooted.nwk (tip names back, labels as IQ-TREE wrote them),
    lsr_tree.rooted.nwk, plus IQ-TREE's report and log. tips: {protein: sequence} of tips.faa; W must hold exactly these sequences
    and none may have been dropped by the trimming. Returns the method line of tests.csv."""
    import csv, re
    import all_genome_lsr_fulltree as ft
    D = W + "/full"
    names = {r["id"]: r["tip"] for r in csv.DictReader(open(D + "/names.tsv"), delimiter="\t")}
    given = {names[s.id]: str(s.seq).rstrip("*") for s in SeqIO.parse(D + "/align.faa", "fasta")}
    assert given == tips, "the sequences of the IQ-TREE work folder are not the tips of this build"
    assert not open(D + "/align_dropped.txt").read().split(), "the trimming of the IQ-TREE work folder dropped tips"
    for src, dst in (("align.raw.aln", "lsr_tips.aln"), ("align.trim.aln", "lsr_tips.trim.aln")):
        with open(f"{S}/{dst}", "w") as o:
            for s in SeqIO.parse(f"{D}/{src}", "fasta"):
                o.write(f">{names[s.id]}\n{s.seq}\n")
    nwk = open(D + "/iqtree.treefile").read()
    back, n = re.subn(r"(?<=[(,])(t\d+)(?=:)", lambda m: names[m.group(1)], nwk)
    assert n == len(tips), (n, len(tips))
    open(S + "/lsr_tree.unrooted.nwk", "w").write(back)
    ft.step_root(W, D + "/iqtree.treefile", S + "/lsr_tree.rooted.nwk")
    for f in ("iqtree.iqtree", "iqtree.log"):
        shutil.copy(f"{D}/{f}", f"{S}/lsr_tree.{f}")
    rpt = open(D + "/iqtree.iqtree").read()
    model = re.search(r"Best-fit model according to BIC: (\S+)", rpt).group(1)
    ver = re.search(r"IQ-TREE (?:multicore )?version (\S+)", open(D + "/iqtree.log").read()).group(1)
    return (f"mafft L-INS-i (--localpair --maxiterate 1000); trimAl -gt 0.5; IQ-TREE {ver}, ModelFinder (-m MFP -mset LG,WAG,JTT,Q.pfam,VT), "
            f"best-fit model by BIC {model}, 1,000 ultrafast bootstraps (-B 1000 -bnni) and 1,000 SH-aLRT replicates; midpoint root")


def node_support(c):
    """The support of the branch above node c, as columns of a table: FastTree's SH-like local support (Bio.Phylo reads it as the
    node's confidence) or IQ-TREE's label "SH-aLRT/UFBoot" (read as the node's NAME)."""
    if c.confidence is not None:
        return dict(node_support_fasttree_sh_like=c.confidence)
    if c.name and "/" in c.name:
        a, b = c.name.split("/")
        return dict(node_support_sh_alrt=float(a), node_support_ufboot=float(b))
    return dict(node_support_fasttree_sh_like="")


def build(threads):
    os.makedirs(OUT + "/source_data", exist_ok=True)
    S = OUT + "/source_data"
    el = pd.read_csv(R + "/input/elements.tsv", sep="\t", keep_default_na=False)
    el = el[el.element_rep == 1]
    lg = pd.read_csv(R + "/input/lsr_genes.tsv", sep="\t").drop(columns=["element", "element_rep"])
    lg = lg[lg.place == "in_element"].sort_values(["rec", "aa_len"], ascending=[True, False]).drop_duplicates("rec")
    ar = pd.read_csv(R + "/inverted_junction/arch_elements.tsv", sep="\t", keep_default_na=False)[["rec", "strict_call"]]
    df = el.merge(lg[["rec", "protein", "aa_len"]], on="rec", how="inner").merge(ar, on="rec", how="left")
    print("elements", len(el), "with an LSR tip", len(df), "without", len(el) - len(df))
    df["strict_call"] = df.strict_call.replace("", "none")
    df["with_inverted_repeat"] = ((df.strict_call != "none") | df.rec.isin(HAND)).astype(int)
    df["hand_corrected"] = df.rec.isin(HAND).astype(int)
    df["aa_group"] = df.tRNA.map(aa_group)
    df = lineage_columns(df)
    if CARGO:                                       # --cargo "" skips it: the table of lsr_cargo_exchange is keyed by the records of one release
        cg = pd.read_csv(CARGO).set_index("rec").group
        m = df.rec.map(cg).dropna()
        mism = [(r, g) for r, g in m.items() if (g == "with") != bool(df.set_index("rec").with_inverted_repeat.loc[r])]
        print("consistency with lsr_cargo_exchange:", len(m), "compared,", len(mism), "mismatches", mism)
    seqs = {}
    for f in (R + "/inverted_junction/element_proteins.faa", ALT):
        for s in SeqIO.parse(f, "fasta"):
            seqs.setdefault(s.id, str(s.seq).rstrip("*"))
    miss = [p for p in df.protein if p not in seqs]
    assert not miss, miss
    with open(S + "/tips.faa", "w") as o:
        for p in df.protein:
            o.write(f">{p}\n{seqs[p]}\n")
    if IQTREE_WORK:
        method = tree_from_iqtree(S, IQTREE_WORK, {p: seqs[p] for p in df.protein})
    else:
        run(f"{MAFFT} --auto --thread {threads} {S}/tips.faa > {S}/lsr_tips.aln 2> {S}/mafft.log")
        run(f"{TRIMAL} -in {S}/lsr_tips.aln -out {S}/lsr_tips.trim.aln -gt 0.5")
        run(f"{FASTTREE} -lg -gamma {S}/lsr_tips.trim.aln > {S}/lsr_tree.unrooted.nwk 2> {S}/fasttree.log")
        t = Phylo.read(S + "/lsr_tree.unrooted.nwk", "newick")
        t.root_at_midpoint()
        Phylo.write(t, S + "/lsr_tree.rooted.nwk", "newick")
        method = "mafft --auto; trimAl -gt 0.5; FastTreeMP -lg -gamma (SH-like local supports); midpoint root"
    aln = list(SeqIO.parse(S + "/lsr_tips.trim.aln", "fasta"))
    L = len(aln[0].seq)
    print("trimmed alignment length", L)
    t = Phylo.read(S + "/lsr_tree.rooted.nwk", "newick")
    assert {x.name for x in t.get_terminals()} == set(df.protein), "the tips of the tree are not the tips of tips.csv"
    st = dict(zip(df.protein, df.with_inverted_repeat))
    obs = fitch(t.root, st)
    rnd = random.Random(SEED)
    keys = list(st); vals = [st[k] for k in keys]; null = []
    for _ in range(2000):
        rnd.shuffle(vals); null.append(fitch(t.root, dict(zip(keys, vals))))
    p = (1 + sum(x <= obs for x in null)) / 2001
    pure = []
    def walk(c):
        tips = c.get_terminals()
        if all(st[x.name] for x in tips):
            if len(tips) >= 2:
                pure.append([x.name for x in tips])
            return
        for k in c.clades:
            walk(k)
    walk(t.root)
    inpure = {x for g in pure for x in g}
    outside = sum(1 for k, v in st.items() if v and k not in inpure)
    rows = [("n_tips", len(df)), ("n_with_ir", sum(vals)), ("n_without_ir", len(df) - sum(vals)),
            ("elements_without_lsr_tip", len(el) - len(df)), ("trimmed_alignment_columns", L),
            ("fitch_steps_observed", obs), ("fitch_steps_null_mean", round(sum(null) / len(null), 2)),
            ("fitch_steps_null_min", min(null)), ("permutations", 2000), ("P", p), ("n_pure_clades", len(pure)),
            ("pure_clade_sizes", " ".join(str(len(g)) for g in sorted(pure, key=len, reverse=True))),
            ("with_tips_in_pure_clades", len(inpure)), ("with_tips_outside_pure_clades", outside),
            ("hand_corrected_in_pure_clades", len(HAND & set(df[df.protein.isin(inpure)].rec))), ("tree_method", method)]
    pd.DataFrame(rows, columns=["test", "value"]).to_csv(S + "/tests.csv", index=False)
    print(pd.DataFrame(rows).to_string())
    df["in_pure_clade"] = df.protein.isin(inpure).astype(int)
    df["tip"] = df.protein
    df[["rec", "element", "protein", "aa_len", "genome_id", "habitat", "tax_class", "ggkbase_broad_group", "ggkbase_subgroup", "lineage_drawn", "tRNA", "aa_group", "strict_call",
        "with_inverted_repeat", "hand_corrected", "in_pure_clade", "cluster"]].to_csv(S + "/tips.csv", index=False)
    pd.DataFrame({"clade": range(1, len(pure) + 1), "n_tips": [len(g) for g in pure],
                  "tips": [" ".join(g) for g in pure]}).to_csv(S + "/pure_clades.csv", index=False)


def t4_role(c, d):
    """role of one protein from its CONJScan hits c and Pfam hits d ({profile: bits}); None = no T4SS gene"""
    c = {k: v for k, v in c.items() if k not in CJ_NOT}
    if c:
        top = max(c, key=c.get)
        return "virb4" if top == "virb4" else "t4cp" if top in ("t4cp1", "t4cp2") else "relaxase" if top.startswith("MOB") else "mpf"
    if set(d) & PF_T4CP:
        return "t4cp"
    if set(d) & PF_RELAX:
        return "relaxase"
    if set(d) - PF_NOT:
        return "mpf"
    return "relaxase_like" if "Replic_Relax" in d else "pilin_like" if "T4SS_pilin" in d else None


def annot(threads):
    """T4SS genes and LOOT RNA of every tip's element -> source_data/tip_annotations.csv, t4ss_genes.csv"""
    S = OUT + "/source_data"
    faa = R + "/inverted_junction/element_proteins.faa"
    for hmm, opt, name in ((T4 + "/pfam_t4ss.hmm", "--cut_ga", "pfam"), (T4 + "/conjscan.hmm", "-E 1e-3", "conjscan")):
        run(f"{BAK}/hmmsearch {opt} --cpu {threads} --domtblout {S}/t4ss_{name}.domtbl -o /dev/null {hmm} {faa}")
    GA = {}
    for line in open(T4 + "/conjscan.hmm"):
        if line.startswith("NAME"):
            nm = line.split()[1]
        elif line.startswith("GA"):
            GA[nm] = float(line.split()[1])
    pf, cj, cov = collections.defaultdict(dict), collections.defaultdict(dict), collections.defaultdict(float)
    for line in open(S + "/t4ss_pfam.domtbl"):
        if line[0] != "#":
            f = line.split(); pf[f[0]][f[3]] = max(pf[f[0]].get(f[3], 0.0), float(f[7]))
    for line in open(S + "/t4ss_conjscan.domtbl"):
        if line[0] != "#":
            f = line.split()
            if float(f[7]) >= GA[f[3]]:
                cov[(f[0], f[3])] = max(cov[(f[0], f[3])], (int(f[16]) - int(f[15]) + 1) / int(f[5]))
                cj[f[0]][f[3]] = float(f[7])
    for (q, k), c in cov.items():
        if c < 0.5:
            del cj[q][k]
    g = pd.read_csv(R + "/input/elements_genes.tsv", sep="\t")
    g = g[g.place == "in_element"]
    have = {x.id for x in SeqIO.parse(faa, "fasta")}
    print("in-element genes", len(g), "with a protein in the faa", int(g.protein.isin(have).sum()))
    rows = []
    for r in g.itertuples():
        k = t4_role(cj.get(r.protein, {}), pf.get(r.protein, {}))
        if k:
            ev = ";".join([f"CONJScan:{a}({b:.0f})" for a, b in sorted(cj.get(r.protein, {}).items(), key=lambda x: -x[1])]
                          + [f"Pfam:{a}({b:.0f})" for a, b in sorted(pf.get(r.protein, {}).items(), key=lambda x: -x[1])])
            rows.append(dict(rec=r.rec, protein=r.protein, aa_len=r.aa_len, role=k, evidence=ev))
    tg = pd.DataFrame(rows, columns=["rec", "protein", "aa_len", "role", "evidence"])
    tg.to_csv(S + "/t4ss_genes.csv", index=False)
    el = pd.read_csv(R + "/input/elements.tsv", sep="\t").set_index("rec")
    df = pd.read_csv(S + "/tips.csv", keep_default_na=False)
    roles = tg.groupby("rec").role.apply(lambda x: ";".join(sorted(x)))
    out = df[["rec", "protein"]].copy()
    out["t4ss_roles"] = out.rec.map(roles).fillna("")
    def cls(x):
        x = set(x.split(";")) - {""}
        return ("none" if not x else "VirB4 + T4CP" if {"virb4", "t4cp"} <= x else "T4CP" if "t4cp" in x
                else "VirB4" if "virb4" in x else "other T4SS gene")
    out["t4ss_class"] = out.t4ss_roles.map(cls)
    out["n_loot_ga_in_element"] = out.rec.map(el.n_loot_ga_in_element).fillna(0).astype(int)
    out["n_loot_ga_in_flank"] = out.rec.map(el.n_loot_ga_in_flank).fillna(0).astype(int)
    out["loot_in_element"] = (out.n_loot_ga_in_element > 0).astype(int)
    out.to_csv(S + "/tip_annotations.csv", index=False)
    x = out.merge(df[["rec", "with_inverted_repeat", "lineage_drawn"]], on="rec")
    print(x.t4ss_class.value_counts().to_string()); print(x.t4ss_roles.value_counts().to_string())
    print(pd.crosstab(x.t4ss_class, x.with_inverted_repeat).to_string())
    print(pd.crosstab(x.loot_in_element, x.with_inverted_repeat).to_string())
    print(pd.crosstab(x.loot_in_element, x.lineage_drawn).to_string())
    print(pd.crosstab(x.t4ss_class != "none", x.loot_in_element).to_string())
    print("flank-only LOOT", int(((x.n_loot_ga_in_flank > 0) & (x.loot_in_element == 0)).sum()))
    from scipy.stats import fisher_exact
    ir = x.with_inverted_repeat == 1
    tr = []
    for name, m in (("any T4SS gene", x.t4ss_class != "none"), ("VirB4 + T4CP", x.t4ss_class == "VirB4 + T4CP"),
                    ("T4CP without VirB4", x.t4ss_class == "T4CP"), ("LOOT RNA", x.loot_in_element == 1)):
        a, b, c, d = int((m & ir).sum()), int((~m & ir).sum()), int((m & ~ir).sum()), int((~m & ~ir).sum())
        tr.append(dict(feature=name, n_elements=a + c, with_ir=f"{a}/{a + b}", without_ir=f"{c}/{c + d}",
                       fisher_two_sided_P=fisher_exact([[a, b], [c, d]])[1]))
    both = int(((x.t4ss_class != "none") & (x.loot_in_element == 1)).sum())
    tr.append(dict(feature="T4SS gene and LOOT RNA in one element", n_elements=both, with_ir="", without_ir="",
                   fisher_two_sided_P=fisher_exact(pd.crosstab(x.t4ss_class != "none", x.loot_in_element).values)[1]))
    pd.DataFrame(tr).to_csv(S + "/annotation_tests.csv", index=False)
    print(pd.DataFrame(tr).to_string())


BLASTN = "/shared/software/bin/blastn"
# repeat length in six steps, short to long (shuai 2026-11-19: the continuous log scale 30-720 bp "不是很清楚": one 717 bp
# repeat stretched it and most repeats, 75 to 350 bp, shared a few close shades). Steps about 1.4-fold apart, the
# first and the last open: < 75, 75-124, 125-174, 175-249, 250-349, >= 350 bp; none = NOREP
REP_BOUNDS = [75, 125, 175, 250, 350]
REPCOLS = ["#DEC8EE", "#C29EDA", "#A06CC2", "#7B3294", "#4F1A6B", "#1F0730"]
NOREP = "#EFEFEF"


def self_inverted_pairs(seq, min_len=30, min_pid=80.0):
    """inverted repeat pairs of one sequence against itself: minus-strand blastn HSPs (word 7, no dust; the scan of
    bench/lsr_inverted_junction.py), as (left start, left end, right start, right end, aligned bp, identity), 1-based"""
    import tempfile
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as f:
        f.write(">q\n" + seq + "\n")
    out = subprocess.run([BLASTN, "-query", f.name, "-subject", f.name, "-strand", "minus", "-word_size", "7", "-dust", "no",
                          "-evalue", "1e-3", "-outfmt", "6 qstart qend sstart send length pident"], check=True,
                         capture_output=True, text=True).stdout
    os.remove(f.name)
    pairs = set()
    for line in out.splitlines():
        q1, q2, s1, s2, ln, pid = line.split()
        q1, q2, s2, s1, ln, pid = int(q1), int(q2), int(s2), int(s1), int(ln), float(pid)     # s1 > s2 on the minus strand
        if ln >= min_len and pid >= min_pid and q2 < s2:
            pairs.add((q1, q2, s2, s1, ln, pid))
    return sorted(pairs)


def repeats():
    """The inverted repeat of the LSR unit and of the cargo unit of every tip's element -> source_data/tip_repeats.csv
    (shuai 2026-11-19: one ring for "the LSR has an inverted repeat", one for "the cargo has one", colour = repeat length).
    element = s . U . rc(s) | rc(e) . V . e (bench/lsr_inverted_junction.py): the s arm bounds unit 1, the e arm unit 2;
    the unit with the LSR gene (lsr_unit) is the LSR unit, the other one the cargo unit. Lengths and identities = the
    strict arms of arch_elements.tsv (>= 30 bp, >= 90 %, at the element end). The three elements that are one unit alone
    (alone_tir_elements.tsv: s arm = e arm, the element is the LSR unit) have no cargo unit. The hand-corrected elements:
    R00056 = its relaxed arms (88 to 89 % identity); R21301, R25773 = replacement records with the element inside, so no
    arm touches a record end: the pair around the LSR gene and the pair abutting it, from the self-alignment of the record
    (self_inverted_pairs, >= 30 bp, >= 80 %)."""
    S = OUT + "/source_data"
    df = pd.read_csv(S + "/tips.csv", keep_default_na=False)
    ar = pd.read_csv(R + "/inverted_junction/arch_elements.tsv", sep="\t", keep_default_na=False).set_index("rec")
    tir = set(pd.read_csv(R + "/inverted_junction/alone_tir_elements.tsv", sep="\t").rec)
    el = pd.read_csv(R + "/input/elements.tsv", sep="\t", keep_default_na=False).set_index("rec")
    lg = pd.read_csv(R + "/input/lsr_genes.tsv", sep="\t").set_index("protein")
    fa = SeqIO.index(R + "/input/elements_only.fna", "fasta")
    rows = []
    for r in df.itertuples():
        a = ar.loc[r.rec]
        d = dict(rec=r.rec, element=r.element, protein=r.protein, with_inverted_repeat=r.with_inverted_repeat, strict_call=a.strict_call,
                 relaxed_call=a.relaxed_call, lsr_unit=a.lsr_unit, lsr_repeat_bp="", lsr_repeat_identity="", cargo_repeat_bp="",
                 cargo_repeat_identity="", gap_between_inner_copies=a.strict_gap_rcs_rce if a.strict_call == "both" else "",
                 layout="none", source="")
        arms = None
        if a.strict_call != "none":
            arms = {"1": (a.strict_s_arm_len, a.strict_s_arm_pid), "2": (a.strict_e_arm_len, a.strict_e_arm_pid)}; d["source"] = "strict"
        elif r.rec in HAND and a.relaxed_call == "both":
            arms = {"1": (a.relaxed_s_arm_len, a.relaxed_s_arm_pid), "2": (a.relaxed_e_arm_len, a.relaxed_e_arm_pid)}
            d["source"] = "hand: relaxed arms"; d["gap_between_inner_copies"] = a.relaxed_gap_rcs_rce
        if arms is not None:
            assert a.lsr_unit in ("1", "2"), (r.rec, "no LSR unit")
            lsr, cargo = arms[a.lsr_unit], arms["2" if a.lsr_unit == "1" else "1"]
            if r.rec in tir:
                cargo = ("", ""); d["gap_between_inner_copies"] = ""
            d.update(lsr_repeat_bp=lsr[0], lsr_repeat_identity=lsr[1], cargo_repeat_bp=cargo[0], cargo_repeat_identity=cargo[1])
        elif r.rec in HAND:
            off = int(el.loc[r.rec, "el_ctx_start"]) - 1
            g1, g2 = int(lg.loc[r.protein, "ctx_start"]) - off, int(lg.loc[r.protein, "ctx_end"]) - off
            mid = (g1 + g2) / 2
            pp = self_inverted_pairs(str(fa[r.rec].seq))
            around = sorted((x for x in pp if x[0] < mid < x[3]), key=lambda x: x[3] - x[0])
            assert around, (r.rec, "no inverted pair around the LSR gene")
            L = around[0]
            ab = [x for x in pp if x != L and not (x[0] < mid < x[3]) and (abs(x[3] - L[0]) <= 15 or abs(x[0] - L[3]) <= 15)]
            d.update(lsr_repeat_bp=L[4], lsr_repeat_identity=L[5], source="hand: self-alignment of the record",
                     lsr_unit=f"{L[0]}-{L[3]}")
            if ab:
                C = max(ab, key=lambda x: x[4])
                d.update(cargo_repeat_bp=C[4], cargo_repeat_identity=C[5],
                         gap_between_inner_copies=(L[0] - C[3] - 1) if C[3] <= L[3] and C[0] < L[0] else (C[0] - L[3] - 1))
        has_l, has_c = d["lsr_repeat_bp"] != "", d["cargo_repeat_bp"] != ""
        d["layout"] = ("LSR unit alone" if r.rec in tir else "LSR unit and cargo unit" if has_l and has_c
                       else "LSR unit only" if has_l else "cargo unit only" if has_c else "none")
        assert (d["layout"] != "none") == bool(r.with_inverted_repeat), (r.rec, d)
        rows.append(d)
    out = pd.DataFrame(rows)
    # LSR genes of the element (the tip is one of them); with two, the "cargo unit" of a two-unit element holds the other LSR
    ev = pd.read_csv(EX + "/lsr_events.tsv", sep="\t", keep_default_na=False).drop_duplicates("protein").set_index("protein")
    out["lsr_genes_in_element"] = out.protein.map(ev.lsr_genes_in_event).astype(int)
    out.to_csv(S + "/tip_repeats.csv", index=False)
    print(pd.crosstab(out.layout, out.lsr_genes_in_element).to_string())
    print(out.layout.value_counts().to_string())
    print(out[out.source.str.startswith("hand")].to_string(index=False))
    for c in ("lsr_repeat_bp", "cargo_repeat_bp"):
        v = pd.to_numeric(out[c], errors="coerce").dropna()
        print(c, "n", len(v), "min", v.min(), "median", v.median(), "max", v.max())


def best_ir_clade(t, state, lineage=None):
    """The ONE clade that the text calls "the clade of the LSRs with inverted repeats" (2026-12-21, a co-author could not find it
    among the 15 pure clades of the figure): the internal node whose membership agrees best with the repeat state, i.e. with the
    most tips for which "inside the clade" = "with an inverted repeat". No share or size threshold; the maximum must be unique.
    state: {tip name: 0 / 1}; lineage: {tip name: lineage}, for the counts per lineage. Returns (node, set of tip names, stats)."""
    n_all, ir_all = len(state), sum(state.values())
    best = []
    for c in t.get_nonterminals():
        if c is t.root:
            continue
        tn = [x.name for x in c.get_terminals()]
        k = sum(state[x] for x in tn)
        best.append((k + (n_all - ir_all) - (len(tn) - k), len(tn), k, c))
    best.sort(key=lambda r: -r[0])
    assert best[0][0] > best[1][0], f"two clades agree equally well with the repeat state: {best[0][:3]}, {best[1][:3]}"
    agree, n, k, c = best[0]
    tips = {x.name for x in c.get_terminals()}
    stats = dict(tips_in_tree=n_all, with_ir_in_tree=ir_all, clade_tips=n, clade_with_ir=k, clade_without_ir=n - k, with_ir_outside_clade=ir_all - k,
                 tips_in_agreement=agree, next_best_agreement=best[1][0], next_best_clade_tips=best[1][1], **node_support(c))
    if lineage is not None:
        cnt = pd.Series([lineage[x] for x in tips]).value_counts()
        stats["clade_lineages"] = "; ".join(f"{g} {v}" for g, v in cnt.items())
    return c, tips, stats


def draw_fan(ax, t, rings, pure_tips, hand_tips, state_tips=None, corner_room=True, scale_fs=6, scale_beside=False,
             ircol=IRCOL, hand_col="#D55E00", clade_tips=None, clade_mid=None):
    """fan tree + strips on the axes ax (shared by fan() and by panel c of Figure 3, bench/plot_fig3_cpr.py).
    rings: list of {tip name: colour or None (blank)}; corner_room: a wider frame for the corner legends of fan();
    scale_beside: the label of the scale bar to the right of the bar (a panel with a neighbour on its left);
    ircol, hand_col: the colour of the branches of pure clades and of the hand-corrected dots (a figure with its own palette);
    clade_tips (2026-12-21): the tips of ONE clade (best_ir_clade) to mark instead of the pure clades: every branch from its node down
    (its stem too) in ircol, and an arc in ircol outside the last ring, in the margin the frame already has (lim is not changed).
    clade_mid (degrees): the fan is turned so that the middle of that arc stands at this angle. The tree file fixes the order of the tips
    around the fan, not where the first tip stands (0 degrees without clade_mid), so a figure whose label and keys are placed around
    the marked clade keeps its layout when the tree is rebuilt.
    Returns the arc as dict(a0, a1, r, lim) (degrees, axes units), None without clade_tips."""
    tips = t.get_terminals(); n = len(tips)
    ang = {}; dep = {}
    turn = 0.0
    if clade_mid is not None:
        ci = [i for i, x in enumerate(tips) if x.name in clade_tips]
        turn = clade_mid - 180.0 * (min(ci) + max(ci)) / n
    for i, x in enumerate(tips):
        ang[x] = turn + 360.0 * i / n
    def go(c, d):
        dep[c] = d
        for k in c.clades:
            go(k, d + (k.branch_length or 0))
    go(t.root, 0.0)
    def an(c):
        if c.is_terminal():
            return ang[c]
        v = [an(k) for k in c.clades]; ang[c] = 0.5 * (min(v) + max(v)); return ang[c]
    an(t.root)
    maxd = max(dep[x] for x in tips)
    pure_nodes = set()
    for c in t.find_clades():
        tn = [x.name for x in c.get_terminals() if state_tips is None or x.name in state_tips]
        if len(tn) >= 2 and all(x in pure_tips for x in tn):
            # only the branches that lead to a tip of the pure clade: a pure clade of the existing tree also holds
            # tips without a state (other bacteria), whose branches stay grey
            pure_nodes.update(d for d in c.find_clades() if any(x.name in pure_tips for x in d.get_terminals()))
    clade_node = None
    if clade_tips is not None:                      # the one marked clade replaces the pure clades as the coloured branches
        clade_node = t.common_ancestor([x for x in tips if x.name in clade_tips])
        assert {x.name for x in clade_node.get_terminals()} == set(clade_tips), "clade_tips is not one clade of this tree"
        pure_nodes = set(clade_node.find_clades())
    xy = lambda r, a: (r * math.cos(math.radians(a)), r * math.sin(math.radians(a)))
    segs, cols, lws = [], [], []
    for c in t.find_clades(order="preorder"):
        if c.clades:
            a = [ang[k] for k in c.clades]
            lo, hi = min(a), max(a)
            steps = max(2, int((hi - lo) / 2) + 2)
            arc = [xy(dep[c], lo + (hi - lo) * j / (steps - 1)) for j in range(steps)]
            for u, v in zip(arc[:-1], arc[1:]):
                segs.append([u, v]); cols.append(ircol if c in pure_nodes else "#555555"); lws.append(0.35)
        for k in c.clades:
            segs.append([xy(dep[c], ang[k]), xy(dep[k], ang[k])])
            cols.append(ircol if k in pure_nodes else "#555555"); lws.append(0.35)
    ax.set_aspect("equal"); ax.axis("off")
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=lws, capstyle="round"))
    r0 = maxd * 1.04; w = maxd * 0.075; gap = maxd * 0.012
    half = 180.0 / n
    nr = len(rings)
    for x in tips:
        a = ang[x]
        for j, ring in enumerate(rings):
            col = ring.get(x.name)
            if col is None:
                continue
            ax.add_patch(Wedge((0, 0), r0 + (j + 1) * w + j * gap, a - half, a + half, width=w, fc=col,
                               ec="#999999" if col == "#ffffff" else "none", lw=0.15 if col == "#ffffff" else 0))
        if x.name in hand_tips:
            ax.plot(*xy(r0 + nr * w + (nr - 1) * gap + maxd * 0.04, a), "o", ms=2.2, mfc=hand_col, mec="k", mew=0.3)
    sb = 0.5 if maxd > 3 else 0.2 if maxd > 1.2 else 0.1
    lim = r0 + max(3, nr) * w + (max(3, nr) - 1) * gap + maxd * 0.08   # the same frame for two or three strips
    if nr > 3 and corner_room:
        lim *= 1.06                                                    # room for the corner legends and the text
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.plot([-lim * 0.97, -lim * 0.97 + sb], [-lim * 0.97, -lim * 0.97], "k-", lw=0.8)
    if scale_beside:
        ax.text(-lim * 0.97 + sb + lim * 0.02, -lim * 0.97, f"{sb:g} substitutions per site", ha="left", va="center", fontsize=scale_fs)
    else:
        ax.text(-lim * 0.97 + sb / 2, -lim * 0.95, f"{sb:g} substitutions per site", ha="center", va="bottom", fontsize=scale_fs)
    if clade_node is None:
        return None
    ca = [ang[x] for x in clade_node.get_terminals()]
    a0, a1, ra = min(ca) - half, max(ca) + half, r0 + nr * w + (nr - 1) * gap + maxd * 0.035
    assert a1 - a0 < 360 * (len(ca) + 0.5) / n, "the tips of the clade are not side by side on the fan"
    assert ra < lim, "no margin for the arc of the clade"
    ax.add_patch(Arc((0, 0), 2 * ra, 2 * ra, theta1=a0, theta2=a1, color=ircol, lw=1.2, capstyle="butt"))
    return dict(a0=a0, a1=a1, r=ra, lim=lim)


def fan(t, rings, pure_tips, hand_tips, handles, txt, name, state_tips=None):
    """the tree as its own figure. handles: [(title, handles, loc, anchor, kwargs)]"""
    W = 183 * 0.03937
    fig = plt.figure(figsize=(W, W * 0.82))
    ax = fig.add_axes([0.0, 0.0, 1, 1])
    draw_fan(ax, t, rings, pure_tips, hand_tips, state_tips)
    kw = dict(fontsize=6, frameon=False, handlelength=1.1, handleheight=0.9, labelspacing=0.3, borderpad=0.2,
              alignment="left", title_fontsize=6.5)
    for title, h, loc, anchor, extra in handles:
        fig.legend(handles=h, title=title, loc=loc, bbox_to_anchor=anchor, **kw, **extra)
    fig.text(1.0, 0.0, txt, ha="right", va="bottom", fontsize=6.5)
    os.makedirs(OUT, exist_ok=True)
    fig.savefig(OUT + f"/{name}.pdf"); fig.savefig(OUT + f"/{name}.png", dpi=300)
    plt.close(fig)
    print("saved", name)


def hand_h(col="#D55E00"):
    return Line2D([], [], marker="o", ls="", mfc=col, mec="k", mew=0.3, ms=3, label="hand-corrected call")


def new_tree_parts(S, pal=None, repeat_rings=False):
    """the tree of the CPR LSR elements, its four strips, legend handles and tests, read from the source data folder S
    (shared by plot() and by panel c of Figure 3, bench/plot_fig3_cpr.py). pal: colours of a figure with its own
    palette, any of ir, noir, hand, loot (the colour of an element with a LOOT RNA); ring 3 = lineage, colours of cpr_names; default =
    the colours of this script. repeat_rings: the ring "with / without inverted repeat" is replaced by two rings, the
    repeat of the LSR unit and the repeat of the cargo unit, coloured by repeat length (tip_repeats.csv of repeats();
    six steps REP_BOUNDS with the colours REPCOLS, none = NOREP); the result then holds rep_cmap, rep_norm and rep_bounds
    for a colour bar"""
    pal = pal or {}
    IRCOL, NOIR, hand = pal.get("ir", globals()["IRCOL"]), pal.get("noir", globals()["NOIR"]), pal.get("hand", "#D55E00")
    LOOTCOL = {**globals()["LOOTCOL"], **({1: pal["loot"]} if "loot" in pal else {})}
    df = lineage_columns(pd.read_csv(S + "/tips.csv", keep_default_na=False))   # tips.csv of the data root holds the old class_group: replaced
    T = dict(pd.read_csv(S + "/tests.csv", keep_default_na=False).values)
    t = Phylo.read(S + "/lsr_tree.rooted.nwk", "newick")
    pc = pd.read_csv(S + "/pure_clades.csv")
    pure_tips = {x for g in pc.tips for x in g.split()}
    byp = df.set_index("protein")
    assert os.path.exists(S + "/tip_annotations.csv"), "run with --annot first"
    an = pd.read_csv(S + "/tip_annotations.csv", keep_default_na=False).set_index("protein")
    AT = pd.read_csv(S + "/annotation_tests.csv", keep_default_na=False).set_index("feature")
    rings = [{p: (IRCOL if r.with_inverted_repeat else NOIR) for p, r in byp.iterrows()},
             {p: cpr_names.GROUP_COLOR[r.lineage_drawn] for p, r in byp.iterrows()},   # no tRNA strip (shuai 2026-11-19); aa_group stays in tips.csv
             {p: T4COL[r.t4ss_class] for p, r in an.iterrows()},
             {p: LOOTCOL[int(r.loot_in_element)] for p, r in an.iterrows()}]
    n4 = an.t4ss_class.value_counts()
    h4 = [Patch(fc=T4COL[k], label=f"{k} ({n4.get(k, 0)})") for k in ("VirB4 + T4CP", "T4CP", "other T4SS gene") if n4.get(k, 0)]
    h4.append(Patch(fc=T4COL["none"], ec="#999999", lw=0.3, label="none"))
    h5 = [Patch(fc=LOOTCOL[1], label=f"with LOOT RNA ({int(an.loot_in_element.sum())})"),
          Patch(fc=LOOTCOL[0], ec="#999999", lw=0.3, label="none")]
    h1 = [Patch(fc=IRCOL, label="with inverted repeat"), Patch(fc=NOIR, label="without"), hand_h(hand),
          Line2D([], [], color=IRCOL, lw=1, label="branches of pure clades")]
    drawn = set(df.lineage_drawn)                   # key: the shown groups that occur among the tips, in the order of cpr_names.SHOWN, "other CPR" last
    h3 = [Patch(fc=cpr_names.GROUP_COLOR[k], label=k) for k in cpr_names.SHOWN + [cpr_names.OTHER] if k in drawn]
    out = dict(t=t, rings=rings, pure_tips=pure_tips, hand_tips=set(df[df.hand_corrected == 1].protein), h_ir=h1,
               h_class=h3, h_t4ss=h4, h_loot=h5, tips=df, T=T, AT=AT, ircol=IRCOL, hand_col=hand)
    _, out["clade_tips"], out["clade_stats"] = best_ir_clade(t, {p: int(r.with_inverted_repeat) for p, r in byp.iterrows()},
                                                              {p: r.lineage_drawn for p, r in byp.iterrows()})
    if repeat_rings:
        from matplotlib.colors import BoundaryNorm, ListedColormap
        assert os.path.exists(S + "/tip_repeats.csv"), "run with --repeats first"
        rp = pd.read_csv(S + "/tip_repeats.csv").set_index("protein")
        cmap, norm = ListedColormap(REPCOLS), BoundaryNorm([0] + REP_BOUNDS + [10 ** 6], len(REPCOLS))
        col = lambda v: NOREP if pd.isna(v) else cmap(norm(v))  # noqa: E731
        out["rings"] = [{p: col(v) for p, v in rp.lsr_repeat_bp.items()}, {p: col(v) for p, v in rp.cargo_repeat_bp.items()}] + rings[1:]
        out.update(rep_cmap=cmap, rep_norm=norm, rep_bounds=REP_BOUNDS, repeats=rp,
                   h_ir=[Patch(fc=NOREP, ec="#999999", lw=0.3, label="no repeat"), hand_h(hand),
                         Line2D([], [], color=IRCOL, lw=1, label="branches of pure clades")])
    return out


def plot():
    P = new_tree_parts(OUT + "/source_data")
    T, AT, h1, h3, h4, h5 = P["T"], P["AT"], P["h_ir"], P["h_class"], P["h_t4ss"], P["h_loot"]
    txt = (f"Fitch steps {T['fitch_steps_observed']} vs {float(T['fitch_steps_null_mean']):.0f} expected, "
           f"P = {float(T['P']):.1g}\n{T['n_pure_clades']} pure clades hold {T['with_tips_in_pure_clades']} of "
           f"{T['n_with_ir']} IR tips\n"
           f"n = {T['n_tips']} LSR tips ({T['n_with_ir']} with, {T['n_without_ir']} without IR)\n"
           f"VirB4 + T4CP: {AT.loc['VirB4 + T4CP', 'with_ir']} with IR vs {AT.loc['VirB4 + T4CP', 'without_ir']} without\n"
           f"LOOT RNA: {AT.loc['LOOT RNA', 'with_ir']} with IR vs {AT.loc['LOOT RNA', 'without_ir']} without")
    fan(P["t"], P["rings"], P["pure_tips"], P["hand_tips"], [
        ("1  Inverted repeat", h1, "upper left", (0.0, 1.0), {}),
        ("2  Class", h3, "upper right", (1.0, 1.0), {}),
        ("3  T4SS gene in the element", h4, "lower left", (0.0, 0.06), {}),
        ("4  LOOT RNA in the element", h5, "upper right", (1.0, 0.86), {})], txt, "Fig_lsr_ir_tree")


EX = "/groups/banfield/projects/multienv/findel/release/fig3_lsr_tree_2026-11-16"
HOSTCOL = {"CPR": "#222222", "bacteria (other)": "#C8B58A", "mixed": "#8C8C8C"}   # not the blue of strip 1


def fitch_na(root, state):
    """Fitch steps, tips without a state ignored (as cmd_distrib)"""
    steps = 0
    def rec(v):
        nonlocal steps
        if v.is_terminal():
            return {state[v.name]} if v.name in state else None
        sets = [x for x in (rec(c) for c in v.clades) if x is not None]
        if not sets:
            return None
        inter = set.intersection(*sets)
        if inter:
            return inter
        steps += 1
        return set.union(*sets)
    rec(root)
    return steps


def pure_of(root, state):
    pure = []
    def tips_of(v):
        return [x.name for x in v.get_terminals() if x.name in state]
    def walk(v):
        tt = tips_of(v)
        if len(tt) >= 2 and all(state[x] for x in tt):
            pure.append(tt); return
        for c in v.clades:
            walk(c)
    walk(root)
    return pure


def existing(build_only=False):
    S = OUT + "/source_data"
    t = Phylo.read(EX + "/lsr_tree.rooted.nwk", "newick")
    tree_tips = {x.name for x in t.get_terminals()}
    tt = pd.read_csv(EX + "/lsr_tree_tips.csv", keep_default_na=False)
    tt = tt[tt.tip.isin(tree_tips)].set_index("tip")
    ev = pd.read_csv(EX + "/lsr_events.tsv", sep="\t", keep_default_na=False).drop_duplicates("protein").set_index("protein")["tip"]
    el = pd.read_csv(R + "/input/elements.tsv", sep="\t", keep_default_na=False)
    el = el[el.element_rep == 1].set_index("rec")
    lg = pd.read_csv(R + "/input/lsr_genes.tsv", sep="\t")
    lg = lg[(lg.place == "in_element") & lg.rec.isin(el.index)].drop_duplicates("rec")   # first row per element, as cmd_distrib (lsr[rec][0])
    ar = pd.read_csv(R + "/inverted_junction/arch_elements.tsv", sep="\t", keep_default_na=False).set_index("rec")["strict_call"]
    rows = collections.defaultdict(list)
    for _, g in lg.iterrows():
        rec = g["rec"]; prot = g["protein"]
        tp = ev.get(prot, prot)
        if tp in tree_tips:
            rows[tp].append(rec)
    def agg(strict):
        st = {}
        for tp, recs in rows.items():
            st[tp] = int(any((ar[r] != "none") or ((not strict) and r in HAND) for r in recs))
        return st
    out = []
    res = {}
    for label, strict in (("strict", True), ("corrected", False)):
        st = agg(strict)
        obs = fitch_na(t.root, st)
        rnd = random.Random(SEED); keys = list(st); vals = [st[k] for k in keys]; null = []
        for _ in range(2000):
            rnd.shuffle(vals); null.append(fitch_na(t.root, dict(zip(keys, vals))))
        p = (1 + sum(x <= obs for x in null)) / 2001
        pure = pure_of(t.root, st)
        n1 = sum(st.values())
        d = {"tips_with_element": len(st), "elements": sum(len(v) for v in rows.values()), "tips_with_ir": n1,
             "tips_without_ir": len(st) - n1, "fitch_observed": obs, "fitch_null_mean": round(sum(null) / len(null), 2),
             "fitch_null_min": min(null), "P": p, "n_pure_clades": len(pure),
             "pure_clade_sizes": " ".join(str(len(g)) for g in sorted(pure, key=len, reverse=True)),
             "ir_tips_outside_pure": n1 - sum(len(g) for g in pure)}
        res[label] = (st, pure, d)
        print(label, d)
    pd.DataFrame({"test": list(res["strict"][2]), "strict": list(res["strict"][2].values()),
                  "corrected": list(res["corrected"][2].values())}).to_csv(S + "/tests_existing.csv", index=False)
    st, pure, d = res["corrected"]
    pure_tips = {x for g in pure for x in g}
    pd.DataFrame({"clade": range(1, len(pure) + 1), "n_tips": [len(g) for g in pure],
                  "tips": [" ".join(g) for g in pure]}).to_csv(S + "/pure_clades_existing.csv", index=False)
    def aa_major(recs):
        c = collections.Counter(aa_group(el.loc[r, "tRNA"]) for r in recs)
        return sorted(c.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
    recs_rows = []
    for tp in tt.index:
        rr = rows.get(tp, [])
        nw = sum((ar[r] != "none") or (r in HAND) for r in rr)
        recs_rows.append(dict(tip=tp, host_group=tt.loc[tp, "host_group"], has_element=int(bool(rr)), n_elements=len(rr),
                              n_with=nw, with_inverted_repeat=(st[tp] if rr else ""),
                              mixed=int(bool(rr) and 0 < nw < len(rr)), hand_corrected=int(any(r in HAND for r in rr)),
                              recs=" ".join(rr), aa_group=(aa_major(rr) if rr else ""),
                              in_pure_clade=int(tp in pure_tips)))
    tx = pd.DataFrame(recs_rows)
    tx.to_csv(S + "/tips_existing.csv", index=False)
    byt = tx.set_index("tip")
    rings = [{p: (None if not r.has_element else IRCOL if r.with_inverted_repeat == 1 else NOIR) for p, r in byt.iterrows()},
             {p: HOSTCOL.get(r.host_group, "#999999") for p, r in byt.iterrows()},
             {p: (AACOL[r.aa_group] if r.has_element else None) for p, r in byt.iterrows()}]
    h1 = [Patch(fc=IRCOL, label="with inverted repeat"), Patch(fc=NOIR, label="without"),
          Patch(fc="white", ec="#999999", lw=0.3, label="no element of the set"), hand_h(),
          Line2D([], [], color=IRCOL, lw=1, label="branches of pure clades")]
    h2 = [Patch(fc=c, label=k) for k, c in HOSTCOL.items()]
    h3 = [Patch(fc=AACOL[k], ec="#999999" if k == "none" else "none", lw=0.3, label=k) for k in AACOL]
    txt = (f"Tips with an element: {d['tips_with_element']} of {len(tt)} ({d['tips_with_ir']} with, {d['tips_without_ir']} without)\n"
           f"Fitch steps {d['fitch_observed']} vs {d['fitch_null_mean']:.0f} expected, P = {d['P']:.1g}\n"
           f"{d['n_pure_clades']} pure clades (sizes {d['pure_clade_sizes']}); {d['ir_tips_outside_pure']} IR tips outside")
    fan(t, rings, pure_tips, set(tx[tx.hand_corrected == 1].tip), [
        ("1  Inverted repeat", h1, "upper left", (0.0, 1.0), {}),
        ("2  Host group of the tip", h2, "upper left", (0.0, 0.8), {}),
        ("3  tRNA of the site", h3, "upper right", (1.0, 1.0), dict(ncol=2))], txt, "Fig_lsr_ir_tree_existing",
        state_tips=set(st))
    return res


def readme(cmd):
    S = OUT + "/source_data"
    T = dict(pd.read_csv(S + "/tests.csv", keep_default_na=False).values)
    A = pd.read_csv(S + "/annotation_tests.csv", keep_default_na=False).set_index("feature")
    ann = "; ".join(f"{k} {A.loc[k, 'n_elements']} elements ({A.loc[k, 'with_ir']} with the inverted repeat vs "
                    f"{A.loc[k, 'without_ir']} without, Fisher P = {float(A.loc[k, 'fisher_two_sided_P']):.2g})"
                    for k in ("any T4SS gene", "VirB4 + T4CP", "T4CP without VirB4", "LOOT RNA"))
    open(OUT + "/README.md", "w").write(f"""# LSR tree with the inverted-repeat layout

Caption: Tree of the large serine recombinases (LSR) of the CPR LSR elements ({T['n_tips']} tips, one LSR gene per
non-redundant element: when an element holds two LSR genes, 8 tips, the one nearest to an element end, column
lsr_genes_in_element of tip_repeats.csv; {T['elements_without_lsr_tip']} of 274 elements have no LSR gene row and no tip).
Strip 1: element with the inverted-repeat (two-unit) layout (blue) or without (grey); an orange dot marks the three
elements (R00056, R21301, R25773) whose repeats the end-based call missed and that were verified by hand. Strip 2:
taxonomic class (the tRNA of each site is in source_data/tips.csv, column aa_group). Blue branches: maximal clades (>= 2 tips) in which every
tip has the inverted repeat. Branch lengths to scale, midpoint root, no outgroup.
Strip 3: T4SS genes among the genes inside the tip's element (black = VirB4 and a coupling protein T4CP, dark grey =
T4CP without VirB4, light grey = only a relaxase or Replic_Relax gene). Strip 4: a LOOT RNA (Rfam RF03000, gathering
score) inside the element. {ann}. Elements with a T4SS gene and a LOOT RNA: {A.loc['T4SS gene and LOOT RNA in one element', 'n_elements']}.
T4SS genes: the profiles and the role rule of bench/cpr_t4ss_lsr.py (125 CONJScan profiles at their own gathering score
with profile coverage >= 0.5, 70 Pfam 36 conjugation families at --cut_ga) on inverted_junction/element_proteins.faa,
genes with place = in_element only. LOOT: n_loot_ga_in_element of input/elements.tsv; five more tips have a LOOT RNA only
in the 5 kb flank (not drawn). The tests are not corrected for phylogeny: related tips are not independent, and four of
the 16 VirB4 tips are alleles of one site in wwtp_slu3_3359_C.

Method: {T.get('tree_method', 'mafft --auto; trimAl -gt 0.5; FastTreeMP -lg -gamma (SH-like local supports); midpoint root')}
(full-length proteins, {T['trimmed_alignment_columns']} columns after trimAl; the supports are the node labels of lsr_tree.rooted.nwk).
Test: Fitch parsimony steps of the inverted-repeat state, observed {T['fitch_steps_observed']} vs mean
{T['fitch_steps_null_mean']} (min {T['fitch_steps_null_min']}) in 2,000 tip-state permutations, P = {float(T['P']):.1g} (1 / 2,001, the smallest possible).
Pure clades: {T['n_pure_clades']} (sizes {T['pure_clade_sizes']}); {T['with_tips_in_pure_clades']} with-IR tips inside them,
{T['with_tips_outside_pure_clades']} outside. With-IR tips: {T['n_with_ir']}, without: {T['n_without_ir']}.
State: strict_call != none plus the three hand-corrected elements (both in source_data/tips.csv).

Files: source_data/tips.csv (one row per tip), lsr_tree.rooted.nwk, lsr_tips.trim.aln, tests.csv, pure_clades.csv,
tip_annotations.csv (T4SS roles and class, LOOT counts per tip), t4ss_genes.csv (every T4SS gene with its evidence, the
274 representative elements; the protein file holds no other record), annotation_tests.csv, t4ss_pfam.domtbl, t4ss_conjscan.domtbl,
tip_repeats.csv (per tip the inverted repeat of the LSR unit and of the cargo unit: aligned length, identity, layout; not
drawn in this figure, the two repeat rings of Figure 3 c read it; `--repeats`).
Script: bench/plot_lsr_ir_tree.py. Command: see COMMAND.txt.
""")
    ex = S + "/tests_existing.csv"
    if os.path.exists(ex):
        E = pd.read_csv(ex, keep_default_na=False).set_index("test")
        g = lambda k, c: E.loc[k, c]
        open(OUT + "/README.md", "a").write(f"""
## Second figure: inverted repeat on the existing LSR tree (`--tree existing`)

Fig_lsr_ir_tree_existing: the same state drawn on the Figure 3c tree (release/fig3_lsr_tree_2026-11-16: 475 tips, all
habitats, catalytic-domain alignment of 146 columns, proteins dereplicated at 95 % identity). The first tree differs: 254
tips, one per element, full-length alignment of CPR LSRs only. Here an element maps by its first in_element LSR row (as
cmd_distrib) through lsr_events.tsv to its representative tip; a tip is "with" when any of its elements is. Strip 1: with
(blue) / without (grey) / blank = no element of the set; strip 2: host group of the tip; strip 3: majority tRNA amino
acid of its elements. Pure clades and the Fitch test use only tips with a state.
Strict call (reproduces the 2026-11-16 report): {g('tips_with_element','strict')} tips, {g('elements','strict')} elements, {g('tips_with_ir','strict')} with, Fitch {g('fitch_observed','strict')} vs
{g('fitch_null_mean','strict')}, {g('n_pure_clades','strict')} pure clades.
Corrected grouping (three hand-corrected elements added): {g('tips_with_element','corrected')} tips, {g('tips_with_ir','corrected')} with, {g('tips_without_ir','corrected')} without, Fitch
{g('fitch_observed','corrected')} vs {g('fitch_null_mean','corrected')} (P = {float(g('P','corrected')):.1g}), {g('n_pure_clades','corrected')} pure clades (sizes {g('pure_clade_sizes','corrected')}),
{g('ir_tips_outside_pure','corrected')} with-IR tips outside. Source data: tips_existing.csv, tests_existing.csv, pure_clades_existing.csv.
""")
    open(OUT + "/COMMAND.txt", "w").write(cmd + "\n")


def hand_candidates():
    """Tips that may need the check the three HAND elements got (2026-11-19: end-based strict call none, state present anyway). Two
    criteria, the ones that sent R00056 and R21301 / R25773 to a hand check: (1) strict call none and relaxed call both (>= 20 bp,
    >= 80 % arms at both element ends: R00056); (2) strict call none and the self-alignment of the element (self_inverted_pairs, >= 30 bp,
    >= 80 %) holds an inverted pair around the LSR gene (R21301, R25773: replacement records with the element inside the record).
    Tips already marked by --hand are listed too (column hand). -> source_data/hand_candidates.csv"""
    S = OUT + "/source_data"
    df = pd.read_csv(S + "/tips.csv", keep_default_na=False)
    ar = pd.read_csv(R + "/inverted_junction/arch_elements.tsv", sep="\t", keep_default_na=False).set_index("rec")
    el = pd.read_csv(R + "/input/elements.tsv", sep="\t", keep_default_na=False).set_index("rec")
    lg = pd.read_csv(R + "/input/lsr_genes.tsv", sep="\t").set_index("protein")
    fa = SeqIO.index(R + "/input/elements_only.fna", "fasta")
    rows = []
    for r in df[df.strict_call == "none"].itertuples():
        a = ar.loc[r.rec]
        c1 = a.relaxed_call == "both"
        off = int(el.loc[r.rec, "el_ctx_start"]) - 1
        g1, g2 = int(lg.loc[r.protein, "ctx_start"]) - off, int(lg.loc[r.protein, "ctx_end"]) - off
        mid = (g1 + g2) / 2
        around = [x for x in self_inverted_pairs(str(fa[r.rec].seq)) if x[0] < mid < x[3]]
        c2 = bool(around)
        if c1 or c2 or r.rec in HAND:
            best = min(around, key=lambda x: x[3] - x[0]) if around else None
            rows.append(dict(rec=r.rec, element=r.element, record_uid=el.loc[r.rec, "record_uid"] if "record_uid" in el.columns else "", genome_id=r.genome_id,
                             type=el.loc[r.rec, "type"], element_len=len(fa[r.rec]), hand=int(r.rec in HAND), relaxed_call=a.relaxed_call,
                             relaxed_s_arm_len=a.relaxed_s_arm_len, relaxed_s_arm_pid=a.relaxed_s_arm_pid, relaxed_e_arm_len=a.relaxed_e_arm_len,
                             relaxed_e_arm_pid=a.relaxed_e_arm_pid, inverted_pair_around_lsr_gene=int(c2),
                             pair_len=best[4] if best else "", pair_pid=best[5] if best else ""))
    out = pd.DataFrame(rows)
    out.to_csv(S + "/hand_candidates.csv", index=False)
    print(len(out), "tips with strict call none that meet a hand-check criterion")
    print(out.to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree", choices=["new", "existing"], default="new", help="existing = Figure 3c tree (475 tips)")
    ap.add_argument("--build", action="store_true"); ap.add_argument("--threads", default="8")
    ap.add_argument("--iqtree-work", default="", help="with --build: read the tree from this work folder of scripts/run_all_genome_lsr_fulltree_slurm.sh "
                                                      "(reps.faa = the tips; mafft L-INS-i, trimAl, IQ-TREE) instead of building a FastTree tree")
    ap.add_argument("--annot", action="store_true", help="T4SS genes and LOOT RNA of the tips' elements (no tree rebuild)")
    ap.add_argument("--repeats", action="store_true", help="repeat of the LSR unit and of the cargo unit per tip -> tip_repeats.csv (no tree rebuild)")
    ap.add_argument("--hand-candidates", action="store_true",
                    help="list the tips whose strict call is none but that look like the three hand-checked elements (relaxed arms on both ends, or an "
                         "inverted pair around the LSR gene in the self-alignment of the element) -> source_data/hand_candidates.csv; reads tips.csv")
    # folders of another release (2026-11-24); every default is the 2026-11-16 / 2026-11-19 value above, so a run without options is unchanged
    ap.add_argument("--root", default=R, help="lsr_element_set.py output folder (input/, inverted_junction/)")
    ap.add_argument("--alt-sides", default=ALT, help="context_proteins.faa of the sides folder (fallback for tip proteins)")
    ap.add_argument("--out", default=OUT, help="output folder (source_data/, figures, README, COMMAND)")
    ap.add_argument("--tree-dir", default=EX, help="fig3_lsr_tree_* folder (lsr_events.tsv; the 'existing' tree)")
    ap.add_argument("--cargo", default=CARGO, help="lsr_cargo_exchange elements.csv for the consistency print; '' skips it")
    ap.add_argument("--t4-work", default=T4, help="folder with pfam_t4ss.hmm and conjscan.hmm")
    ap.add_argument("--hand", default=",".join(sorted(HAND)), help="comma-separated rec ids whose state was checked by hand")
    ap.add_argument("--repo-copy", default=REPO, help="copy of the figure and source data in the repo ('' = none)")
    a = ap.parse_args()
    R, ALT, OUT, EX, CARGO, T4, REPO = a.root, a.alt_sides, a.out, a.tree_dir, a.cargo, a.t4_work, a.repo_copy
    HAND = {x for x in a.hand.split(",") if x}
    IQTREE_WORK = a.iqtree_work
    assert not IQTREE_WORK or a.build, "--iqtree-work belongs to --build"
    if a.hand_candidates:
        hand_candidates()
        sys.exit(0)
    if a.build:
        build(a.threads)
    if a.build or a.annot:
        annot(a.threads)
    if a.build or a.repeats:
        repeats()
    if a.tree == "existing":
        existing()
    else:
        plot()
    readme("/home/shuaiw/miniconda3/envs/sv_bench/bin/python " + " ".join(sys.argv) + "\n# --build = tree + annotations (with --iqtree-work W the tree "
           "of that folder); --annot = annotations only; --repeats = tip_repeats.csv only; plain run = replot")
    if not REPO:
        sys.exit(0)
    os.makedirs(REPO + "/source_data", exist_ok=True)
    for f in ("Fig_lsr_ir_tree.pdf", "Fig_lsr_ir_tree.png", "Fig_lsr_ir_tree_existing.pdf",
              "Fig_lsr_ir_tree_existing.png", "README.md", "COMMAND.txt"):
        if os.path.exists(OUT + "/" + f):
            shutil.copy(OUT + "/" + f, REPO)
    for f in os.listdir(OUT + "/source_data"):
        p = OUT + "/source_data/" + f
        if os.path.getsize(p) < 5e6 and f not in ("mafft.log",):
            shutil.copy(p, REPO + "/source_data/" + f)
