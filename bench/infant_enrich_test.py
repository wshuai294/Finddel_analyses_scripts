#!/usr/bin/env python
"""KEGG / GO enrichment of the genes carried by the complete InDels of the infant gut genomes (shuai 2026-11-13).

Input: <out dir>/work of bench/infant_enrich_data.py (genome genes, InDel genes, protein families at 0.9 identity, KOfam hits,
eggNOG-mapper and InterProScan annotations of the family representatives), the KEGG hierarchy ko00001.keg, go-basic.obo.

Annotation of a family = annotation of its representative:
  KEGG  the best-scoring KOfam KO above the KO's adaptive threshold, placed by ko00001.keg:
        kegg_pathway   C-level maps of Metabolism, Genetic / Environmental Information Processing, Cellular Processes, plus
                       09171 Infectious disease: bacterial and 09175 Drug resistance: antimicrobial
        kegg_category  the B level of the same maps
        kegg_brite     C-level BRITE hierarchies (A 09180; without 01000 Enzymes)
  GO    the union of the GOs column of eggNOG-mapper (eggNOG 5.0.2, orthology transfer, non-electronic evidence) and the
        InterPro2GO terms of InterProScan (Pfam, NCBIfam, Hamap, PIRSF), propagated to every ancestor (is_a, part_of) with
        go-basic.obo; go_bp / go_mf / go_cc
  COG   every letter of the eggNOG-mapper COG_category

Three tests per term, all two-sided, BH within one ontology of one record set:
  A  family level (the conventional over-representation test). Universe = the families of the set with >= 1 term of the
     ontology; foreground = the families with >= 1 complete InDel gene (an InDel family), background = the other families.
     Hypergeometric p; fold = share of the InDel families with the term / share of the other families.
  B  element level, position null, annotated genes only. Element = a record side (removed / inserted sequence) with >= 1 complete
     gene, dereplicated by gene content (the same set of families = one element; representative = the first record). Observed =
     number of elements with >= 1 gene of the term. Null = every element replaced by a window of consecutive genes at a uniformly
     random start of the genome of its representative record (circular), as many genes as the element has genes with >= 1 term of
     the ontology, the window running over the genome's genes with >= 1 term of the ontology. The probability that such a window
     holds the term is computed exactly per element; the observed count is tested against the resulting Poisson-binomial
     distribution (exact tails). This null keeps what test A ignores: the species mix of the InDels, the element sizes and the
     clustering of genes of one function along a genome.
  C  as B on ALL genes (the window = as many consecutive genes as the element has complete genes): the absolute density, whether a
     function sits on InDels more often than on random genome segments of the same size. InDel genes are far less often
     annotated than genome genes, so most functions are depleted in C; C is reported, not used for `robust`.
A term is `robust` when q_A < 0.05, q_B < 0.05 and both point the same way.

Record sets: all (PASS records of the 272 genomes), nicu (infant_* samples), tips (asthma_* samples), no_IS (records whose
finddel annotate class is not IS_transposon), and by the recombinase class of the record side (release/ie_sites_2026-11-11,
sides >= 1 kb): recombinase (LSR, tyrosine or small serine recombinase in the element), tyrosine, serine (LSR or small serine
recombinase), DDE_IS (DDE / IS transposase and none of the former), no_recombinase (none). In the recombinase sets the terms of
the recombinase itself (DNA integration, DNA recombination, DNA binding) are enriched by the selection, not a finding. The
background of every set but nicu / tips is the genes of all 272 genomes.

Output in <out dir>: enrichment_all.tsv (every set x ontology x term), enrichment_<set>_<ontology>.tsv, families.tsv (one row per
family), summary.tsv (denominators and annotation rates per set).
usage: python bench/infant_enrich_test.py <out dir>     (env sv_bench)
"""
import collections
import csv
import glob
import os
import re
import sys

import numpy as np
import scipy.sparse as sp
import scipy.stats as st

OUT = sys.argv[1]
W = f"{OUT}/work"
ROOT = "/groups/banfield/projects/multienv/findel"
REL = f"{ROOT}/release/complete_indels_2026-11-16"
# a run folder built by scripts/release_increment.sh names its release in <out dir>/release.txt (2026-11-25: the
# path above was hard-coded and travelled with the copied code, so the tests of a later release read an older one)
if os.path.exists(f"{OUT}/release.txt"):
    REL = open(f"{OUT}/release.txt").read().strip()
assert os.path.exists(f"{REL}/genomes.tsv"), REL
IE = f"{ROOT}/release/ie_sites_2026-11-11/records.tsv"
KEG = f"{ROOT}/release/metabolism_indels_2026-11-12/work/ko/ko00001.keg"
KO_LIST = "/shared/db/kegg/kofam/latest/metadata/ko_list"
OBO = "/shared/db/eggnog/go-basic.obo"
MIN_TERM = 10  # a term is tested when >= 10 families of the universe carry it
# ENRICH_SCOPE=cpr (env; shuai 2026-11-13, Figure 3): the scope of bench/infant_enrich_data.py with the same variable = the
# release genomes with host_group CPR and the record sides of <out dir>/events.csv (record_uid, side, mobility_gene: the
# counted events of Figure 2). KOfam only (no eggNOG-mapper / InterProScan: the GO and COG ontologies stay empty). Record
# sets: all, LSR, recombinase (LSR, tyrosine or small serine), DDE_IS. Default "infant": everything below unchanged.
SCOPE = os.environ.get("ENRICH_SCOPE", "infant")
assert SCOPE in ("infant", "cpr")
# ENRICH_ELEMENT_UNIT (env; 2026-11-28, Figure 4 panel c): the element of tests B / C. "content" (default, unchanged) = record sides
# dereplicated by gene content. "cluster" = the non-redundant elements of the paper (sequence clusters, identity >= 0.95, coverage
# >= 0.80): ENRICH_ELEMENT_REPS = csv with record_uid, side, element, element_rep (bench/figures/fig3_cpr_indels_*/fig3_elements.csv);
# the elements of a record set = its rows with element_rep == 1 and host_group CPR; one element each, window = the representative's
# complete genes (a representative without a complete gene stays an element with window 0: adds 0 to observed and expected).
# elements_C is then the number of elements, elements_C_with_gene the number with >= 1 complete gene. Test A is unchanged.
UNIT = os.environ.get("ENRICH_ELEMENT_UNIT", "content")
assert UNIT in ("content", "cluster")
REPS_CSV = os.environ.get("ENRICH_ELEMENT_REPS", "")
assert UNIT == "content" or (SCOPE == "cpr" and os.path.exists(REPS_CSV)), "cluster unit needs ENRICH_SCOPE=cpr and ENRICH_ELEMENT_REPS"
csv.field_size_limit(10 ** 9)
COG = {"J": "Translation, ribosomal structure and biogenesis", "A": "RNA processing and modification", "K": "Transcription",
       "L": "Replication, recombination and repair", "B": "Chromatin structure and dynamics", "D": "Cell cycle control, cell division",
       "Y": "Nuclear structure", "V": "Defense mechanisms", "T": "Signal transduction mechanisms", "M": "Cell wall/membrane/envelope biogenesis",
       "N": "Cell motility", "Z": "Cytoskeleton", "W": "Extracellular structures", "U": "Intracellular trafficking, secretion",
       "O": "Posttranslational modification, protein turnover, chaperones", "X": "Mobilome: prophages, transposons", "C": "Energy production and conversion",
       "G": "Carbohydrate transport and metabolism", "E": "Amino acid transport and metabolism", "F": "Nucleotide transport and metabolism",
       "H": "Coenzyme transport and metabolism", "I": "Lipid transport and metabolism", "P": "Inorganic ion transport and metabolism",
       "Q": "Secondary metabolites biosynthesis, transport and catabolism", "R": "General function prediction only", "S": "Function unknown"}


def tsv(fn):
    return csv.DictReader(open(fn), delimiter="\t")


def read_keg():
    """ko -> {ontology: {(term id, name)}}"""
    place = collections.defaultdict(lambda: collections.defaultdict(set))
    a = b = c = ""
    for l in open(KEG):
        if l.startswith("A"):
            a = l[1:].strip()
        elif l.startswith("B  "):
            b = l[3:].strip()
        elif l.startswith("C    "):
            c = re.sub(r"\s*\[(PATH|BR):.*\]$", "", l[5:].strip())
        elif l.startswith("D      "):
            ko = l.split()[1]
            if a[:5] in ("09100", "09120", "09130", "09140") and not b.startswith("09112") or b[:5] in ("09171", "09175"):
                place[ko]["kegg_pathway"].add(("ko" + c[:5], c[6:]))
                place[ko]["kegg_category"].add((b[:5], b[6:]))
            elif a.startswith("09180") and not c.startswith("01000"):
                place[ko]["kegg_brite"].add(("br" + c[:5], c[6:]))
    return place


def read_obo():
    name, ns, parents, alt, obsolete = {}, {}, collections.defaultdict(set), {}, set()
    cur = None
    for l in open(OBO):
        l = l.rstrip("\n")
        if l.startswith("["):
            cur = None if l != "[Term]" else ""
        elif cur is None:
            continue
        elif l.startswith("id: "):
            cur = l[4:]
        elif l.startswith("name: "):
            name[cur] = l[6:]
        elif l.startswith("namespace: "):
            ns[cur] = l[11:]
        elif l.startswith("alt_id: "):
            alt[l[8:]] = cur
        elif l.startswith("is_a: "):
            parents[cur].add(l[6:].split(" ! ")[0])
        elif l.startswith("relationship: part_of "):
            parents[cur].add(l.split()[2])
        elif l.startswith("is_obsolete: true"):
            obsolete.add(cur)
    anc = {}

    def up(t):
        if t not in anc:
            s = {t}
            for p in parents[t]:
                s |= up(p)
            anc[t] = s
        return anc[t]
    return name, ns, alt, obsolete, up


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


# ---------------------------------------------------------------- data
fam_of, fam_index = {}, {}
for r in tsv(f"{W}/families.tsv"):
    fam_of[r["protein"]] = fam_index.setdefault(r["family"], len(fam_index))
FAMS = list(fam_index)
NF = len(FAMS)
genomes = {r["genome_id"]: r for r in tsv(f"{REL}/genomes.tsv") if r["dataset"] == "human"}
recs = {r["record_uid"]: r for r in tsv(f"{REL}/complete_indels_ge500bp.tsv") if r["dataset"] == "human" and r["filter"] == "PASS"}
if SCOPE == "cpr":
    EVENTS = {(r["record_uid"], r["side"]): r["mobility_gene"] for r in csv.DictReader(open(f"{OUT}/events.csv"))}
    genomes = {r["genome_id"]: r for r in tsv(f"{REL}/genomes.tsv") if r["host_group"] == "CPR"}
    recs = {r["record_uid"]: r for r in tsv(f"{REL}/complete_indels_ge500bp.tsv") if r["host_group"] == "CPR"}
    assert {k[0] for k in EVENTS} <= set(recs), (f"events.csv holds records that {REL} does not: wrong release? "
                                                 f"(<out dir>/release.txt, linked into a sub-folder like work and events.csv)")
ggenes = collections.defaultdict(list)  # genome -> family index of every gene, in genome order
for r in tsv(f"{W}/genome_genes.tsv"):
    ggenes[r["genome_id"]].append(fam_of[r["protein"]])
ggenes = {g: np.array(v) for g, v in ggenes.items()}
sides = collections.defaultdict(list)  # (record_uid, side) -> family index of every complete gene
n_partial = 0
for r in tsv(f"{W}/indel_genes.tsv"):
    if r["used"] == "1":
        sides[(r["record_uid"], r["side"])].append(fam_of[r["protein"]])
    else:
        n_partial += 1

# ---------------------------------------------------------------- annotation of the families
ko_def = {r["knum"]: r["definition"] for r in tsv(KO_LIST)}
best = {}
for fn in glob.glob(f"{W}/kofam_part_*.tsv"):
    for r in tsv(fn):
        s = float(r["score"])
        if r["protein"] not in best or s > best[r["protein"]][1]:
            best[r["protein"]] = (r["ko"], s)
fam_ko = {fam_index[f]: ko for f, (ko, s) in best.items()}
place = read_keg()
go_name, go_ns, go_alt, go_obsolete, go_up = read_obo()
NS = {"biological_process": "go_bp", "molecular_function": "go_mf", "cellular_component": "go_cc"}
ROOTS = {"GO:0008150", "GO:0003674", "GO:0005575"}
terms = collections.defaultdict(lambda: collections.defaultdict(set))  # ontology -> (id, name) -> families
for i, ko in fam_ko.items():
    for onto, ts in place.get(ko, {}).items():
        for t in ts:
            terms[onto][t].add(i)
fam_desc, fam_cog, fam_em = {}, {}, set()
fam_go_em, fam_go_ipr = collections.defaultdict(set), collections.defaultdict(set)
for fn in glob.glob(f"{W}/emapper_*.emapper.annotations"):
    cols = None
    for l in open(fn):
        if l.startswith("#query"):
            cols = l[1:].rstrip("\n").split("\t")
        elif l[0] != "#":
            r = dict(zip(cols, l.rstrip("\n").split("\t")))
            i = fam_index[r["query"]]
            fam_em.add(i)
            fam_desc[i] = (r["Preferred_name"] if r["Preferred_name"] != "-" else "") + "|" + (r["Description"] if r["Description"] != "-" else "")
            fam_cog[i] = r["COG_category"]
            for c in r["COG_category"]:
                if c in COG:
                    terms["cog"][(c, COG[c])].add(i)
            for g in r["GOs"].split(","):
                if g.startswith("GO:"):
                    fam_go_em[i].add(g)
for fn in glob.glob(f"{W}/ipr_*.tsv"):  # InterProScan tsv: 1 protein, 12 InterPro entry, 14 GO terms "GO:0003677(InterPro)|..."
    for l in open(fn):
        f = l.rstrip("\n").split("\t")
        if len(f) > 13 and f[13] != "-":
            fam_go_ipr[fam_index[f[0]]] |= {g.split("(")[0] for g in f[13].split("|")}
# GO by structure (shuai 2026-11-13: "foldseek 匹配到的 AlphaFold / Swiss-Prot 条目自带 GO，可以转移过来做 GO 富集，而且用
# foldseek 的 ProstT5 模式"; scripts/run_cpr_foldseek_go_slurm.sh): the 3Di sequence of the representative predicted by
# ProstT5, searched against the AlphaFold models of Swiss-Prot. A family takes the GO terms of its best hit (highest bit
# score) among the hits with e <= FS_E that cover >= FS_COV of the query and of the target; a best hit without a GO term
# gives none (no walking down the hit list). ENRICH_GO_SOURCES (env) = the GO sources that are used, default
# "emapper,interpro" (the infant run, unchanged); "foldseek" alone or added for the CPR run.
GO_SRC = set(os.environ.get("ENRICH_GO_SOURCES", "emapper,interpro").split(","))
assert GO_SRC <= {"emapper", "interpro", "foldseek"}
FS_E, FS_COV = 1e-5, 0.6
fam_go_fs, fam_fs_hit, fam_fs_any = collections.defaultdict(set), {}, set()
if "foldseek" in GO_SRC:
    acc_go = {}
    for l in open(f"{W}/foldseek/swissprot_go.tsv"):
        f = l.rstrip("\n").split("\t")
        acc_go[f[0]] = (f[1], {g.strip() for g in f[2].split(";") if g.strip().startswith("GO:")})
    fs_parts = sorted(glob.glob(f"{W}/foldseek/swissprot_*.m8"))
    assert len(fs_parts) == len(glob.glob(f"{W}/foldseek/chunk_*.faa")), "foldseek chunks missing"
    for fn in fs_parts:
        for l in open(fn):
            f = l.rstrip("\n").split("\t")
            i = fam_index[f[0]]
            fam_fs_any.add(i)
            if float(f[10]) <= FS_E and float(f[12]) >= FS_COV and float(f[13]) >= FS_COV and (i not in fam_fs_hit or float(f[11]) > fam_fs_hit[i][1]):
                fam_fs_hit[i] = (re.sub(r"^AF-|-F\d+-model_v\d+$", "", f[1]), float(f[11]), float(f[10]), f[14].split(" ", 1)[-1])
    for i, (acc, bits, ev, name) in fam_fs_hit.items():
        if acc_go.get(acc, ("", set()))[1]:
            fam_go_fs[i] = acc_go[acc][1]
if "emapper" not in GO_SRC:
    fam_go_em.clear()
if "interpro" not in GO_SRC:
    fam_go_ipr.clear()
fam_go = set()
for i in set(fam_go_em) | set(fam_go_ipr) | set(fam_go_fs):
    gos = set()
    for g in fam_go_em.get(i, set()) | fam_go_ipr.get(i, set()) | fam_go_fs.get(i, set()):
        g = go_alt.get(g, g)
        if g in go_name and g not in go_obsolete:
            gos |= go_up(g)
    for g in gos - ROOTS:
        if g not in go_obsolete:
            terms[NS[go_ns[g]]][(g, go_name[g])].add(i)
            fam_go.add(i)
ONTO = ["kegg_pathway", "kegg_category", "kegg_brite", "go_bp", "go_mf", "go_cc", "cog"]
if SCOPE == "cpr":      # KOfam only: every part of the array must be there (kofam_part_<task>_of_<n>.tsv)
    parts = glob.glob(f"{W}/kofam_part_*.tsv")
    # a run extended by bench/enrich_delta.py holds one set of parts per increment (kofam_part_<tag><i>_of_<n>.tsv):
    # every set must be complete (2026-11-16; the check was len(parts) == n for the single set of a fresh run)
    import re as _re, collections as _c
    # the tag may hold digits (kofam_part_new2026-11-24_<i>_of_<n>.tsv, 2026-11-25: the tag "new" of two increments
    # collided, the second KOfam search found the first one's files and did nothing); the task index is the last number
    _sets = _c.Counter(_re.search(r"kofam_part_(.*?)\d+_of_(\d+)\.tsv$", p).groups() for p in parts)
    assert parts and all(k == int(n) for (_, n), k in _sets.items()), f"KOfam parts missing: {dict(_sets)}"
    assert set(sides) <= set(EVENTS), "indel_genes.tsv holds record sides that are not in events.csv"
else:
    assert os.environ.get("IE_PARTIAL") or len(glob.glob(f"{W}/kofam_part_*.tsv")) == 10 and len(glob.glob(f"{W}/emapper_*.emapper.annotations")) == 10 and len(glob.glob(f"{W}/ipr_*.tsv")) == 10


def gene_name(i):
    if i in fam_ko:
        return f"{fam_ko[i]} {ko_def.get(fam_ko[i], '')}"
    if i in fam_fs_hit:
        return f"{fam_fs_hit[i][0]} {fam_fs_hit[i][3]} (fold)"
    return fam_desc.get(i, "|").strip("|") or FAMS[i]


# ---------------------------------------------------------------- position null
def window_prob(el_genome, el_k, genes, Mk):
    """P[i, t] = share of the start positions of genome(i) at which a window of el_k[i] consecutive genes (circular) holds >= 1 gene
    of term t. genes[g] = family index of the genes of g in genome order. For the sorted positions of the genes of t the number of
    such starts is the sum over the circular gaps between neighbours of min(gap, k)."""
    P = np.zeros((len(el_genome), Mk.shape[1]))
    by_g = collections.defaultdict(list)
    for i, g in enumerate(el_genome):
        if el_k[i] > 0:
            by_g[g].append(i)
    for g, idx in by_g.items():
        G = len(genes[g])
        if not G:
            continue
        sub = Mk[genes[g]].tocsc()
        sub.sort_indices()
        cols = np.where(np.diff(sub.indptr) > 0)[0]
        if not len(cols):
            continue
        first, last = sub.indptr[cols], sub.indptr[cols + 1] - 1
        gaps = np.roll(sub.indices, -1).astype(np.int64) - sub.indices
        gaps[last] = sub.indices[first] + G - sub.indices[last]
        for k in {int(el_k[i]) for i in idx}:
            cov = np.add.reduceat(np.minimum(gaps, k), first) / G
            for i in idx:
                if el_k[i] == k:
                    P[i, cols] = cov
    return P


def poisson_binomial_tails(P, obs):
    """exact P(X >= obs), P(X <= obs) per column for X = sum of independent Bernoulli(P[i, t]) over the rows i"""
    n, T = P.shape
    hi, lo = np.empty(T), np.empty(T)
    for c0 in range(0, T, 500):
        p = P[:, c0:c0 + 500]
        pmf = np.zeros((p.shape[1], n + 1))
        pmf[:, 0] = 1
        top = 0
        for i in np.where(p.any(axis=1))[0]:
            pi = p[i][:, None]
            top += 1
            new = pmf[:, :top + 1] * (1 - pi)
            new[:, 1:] += pmf[:, :top] * pi
            pmf[:, :top + 1] = new
        o = obs[c0:c0 + 500]
        cum = np.cumsum(pmf, axis=1)
        rev = np.cumsum(pmf[:, ::-1], axis=1)[:, ::-1]
        r = np.arange(len(o))
        lo[c0:c0 + 500] = cum[r, np.minimum(o, n)]
        hi[c0:c0 + 500] = np.where(o <= n, rev[r, np.minimum(o, n)], 0)
    return hi, lo


# ---------------------------------------------------------------- one record set
def analyse(tag, rec_ok, genome_ok):
    use_g = [g for g in genomes if genome_ok(genomes[g])]
    use_s = {k: v for k, v in sides.items() if rec_ok(k)}
    in_set = np.zeros(NF, bool)
    for g in use_g:
        in_set[ggenes[g]] = True
    is_indel = np.zeros(NF, bool)
    for v in use_s.values():
        is_indel[v] = True
    in_set |= is_indel
    # elements: sides dereplicated by gene content
    if UNIT == "content":
        el = {}
        for k, v in use_s.items():
            el.setdefault(frozenset(v), (k, v))
        el = list(el.values())
    else:
        el = [(k, use_s.get(k, [])) for k in REPS if rec_ok(k)]
        assert len({k for k, v in el}) == len(el)
    el_genome = [recs[k[0]]["genome_id"] for k, v in el]
    # support of a term in the InDel genes: records, genomes, species
    fam_recs = collections.defaultdict(set)
    for (uid, side), v in use_s.items():
        for i in v:
            fam_recs[i].add(uid)
    summ = dict(set=tag, genomes=len(use_g), records=len({k[0] for k in use_s}), record_sides_with_complete_gene=len(use_s), elements=len(el),
                indel_genes=int(sum(len(v) for v in use_s.values())), genome_genes=int(sum(len(ggenes[g]) for g in use_g)), families=int(in_set.sum()), indel_families=int(is_indel.sum()))
    labs = [("kofam_ko", set(fam_ko)), ("emapper_hit", fam_em), ("go_emapper", set(fam_go_em)), ("go_interpro", set(fam_go_ipr)), ("go_any", fam_go)]
    if "foldseek" in GO_SRC:
        labs += [("foldseek_any_hit", fam_fs_any), ("foldseek_strict_hit", set(fam_fs_hit)), ("go_foldseek", set(fam_go_fs))]
    for lab, s in labs:
        m = np.zeros(NF, bool)
        m[list(s)] = True
        summ[f"indel_families_with_{lab}"] = int((m & is_indel).sum())
        summ[f"other_families_with_{lab}"] = int((m & in_set & ~is_indel).sum())
    out = []
    for onto in ONTO:
        tl = sorted(terms[onto])  # sorted: set iteration order of strings changes between runs
        if not tl:
            continue
        M = sp.csr_matrix((np.ones(sum(len(terms[onto][t]) for t in tl), np.int32),
                           (np.concatenate([np.fromiter(terms[onto][t], int) for t in tl]), np.concatenate([np.full(len(terms[onto][t]), j) for j, t in enumerate(tl)]))),
                          shape=(NF, len(tl)))
        univ = in_set & (M.getnnz(axis=1) > 0)
        fg, bgm = univ & is_indel, univ & ~is_indel
        a = np.asarray(M[fg].sum(axis=0)).ravel()
        c = np.asarray(M[bgm].sum(axis=0)).ravel()
        nfg, nbg = int(fg.sum()), int(bgm.sum())
        summ[f"{onto}_indel_families"], summ[f"{onto}_other_families"] = nfg, nbg
        keep = np.where(a + c >= MIN_TERM)[0]
        if not len(keep) or not nfg:
            continue
        a, c = a[keep], c[keep]
        p_hi = st.hypergeom.sf(a - 1, nfg + nbg, a + c, nfg)
        p_lo = st.hypergeom.cdf(a, nfg + nbg, a + c, nfg)
        pA = np.minimum(1, 2 * np.minimum(p_hi, p_lo))
        fold = ((a + 0.5) / (nfg + 0.5)) / ((c + 0.5) / (nbg + 0.5))
        # tests B (annotated genes only) and C (all genes): windows of consecutive genes in the genome of the element
        Mk = M[:, keep].tocsr()
        annot = np.asarray(M.getnnz(axis=1) > 0)
        A = sp.csr_matrix((np.ones(sum(len(v) for k, v in el), np.int32), (np.repeat(np.arange(len(el)), [len(v) for k, v in el]), np.concatenate([np.array(v) for k, v in el]))),
                          shape=(len(el), NF))
        obs = np.asarray((A @ Mk).getnnz(axis=0)).ravel()
        res = {}
        for lab, mask in (("B", annot), ("C", np.ones(NF, bool))):
            kk = np.array([int(mask[v].sum()) for k, v in el])
            P = window_prob(el_genome, kk, {g: ggenes[g][mask[ggenes[g]]] for g in set(el_genome)}, Mk)
            ok = kk > 0
            if lab == "C":
                ok_C = ok
            res[lab] = (int(ok.sum()) if not (UNIT == "cluster" and lab == "C") else len(el), P[ok].sum(axis=0)) + poisson_binomial_tails(P[ok], obs)
        nB, meanB, pB = res["B"][0], res["B"][1], np.minimum(1, 2 * np.minimum(res["B"][2], res["B"][3]))
        nC, meanC, pC = res["C"][0], res["C"][1], np.minimum(1, 2 * np.minimum(res["C"][2], res["C"][3]))
        qA, qB, qC = bh(pA), bh(pB), bh(pC)
        for j, t in enumerate(keep):
            tid, tname = tl[t]
            fi = [i for i in terms[onto][tl[t]] if fg[i]]
            rs = set().union(*[fam_recs[i] for i in fi]) if fi else set()
            top = collections.Counter(gene_name(i) for i in fi).most_common(6)
            dA = "enriched" if fold[j] > 1 else "depleted"
            dB = "enriched" if obs[j] > meanB[j] else "depleted"
            out.append(dict(set=tag, ontology=onto, term=tid, name=tname, indel_families_with_term=int(a[j]), indel_families=nfg, other_families_with_term=int(c[j]),
                            other_families=nbg, fold_A=f"{fold[j]:.3f}", log2_fold_A=f"{np.log2(fold[j]):.3f}", p_A=f"{pA[j]:.3g}", q_A=f"{qA[j]:.3g}", direction_A=dA,
                            elements_with_term=int(obs[j]), elements_B=nB, expected_B=f"{meanB[j]:.2f}", fold_B=f"{(obs[j] + 0.5) / (meanB[j] + 0.5):.3f}",
                            p_B=f"{pB[j]:.3g}", q_B=f"{qB[j]:.3g}", direction_B=dB,
                            elements_C=nC, expected_C=f"{meanC[j]:.2f}", fold_C=f"{(obs[j] + 0.5) / (meanC[j] + 0.5):.3f}", p_C=f"{pC[j]:.3g}", q_C=f"{qC[j]:.3g}",
                            direction_C="enriched" if obs[j] > meanC[j] else "depleted",
                            **({"elements_C_with_gene": int(ok_C.sum())} if UNIT == "cluster" else {}),
                            robust=int(qA[j] < 0.05 and qB[j] < 0.05 and dA == dB), records_with_term=len(rs),
                            genomes_with_term=len({recs[u]["genome_id"] for u in rs}), species_with_term=len({recs[u]["tax_species"] or recs[u]["genome_id"] for u in rs}),
                            samples_with_term=len({recs[u]["sample"] for u in rs}), top_indel_genes="; ".join(f"{n} (x{k})" for n, k in top)))
        print(tag, onto, "terms tested", len(keep), "robust", sum(o["robust"] for o in out if o["ontology"] == onto), flush=True)
    return out, summ, is_indel


# recombinase class of a record side >= 1 kb (bench/release_ie_classify.py: first of LSR > tyrosine recombinase > small serine
# recombinase > DDE / IS transposase > none among the genes >= 50 % inside the element); a side < 1 kb has no class
IE_CLASS = {(r["record_uid"], r["side"]): r["class_in_element"] for r in tsv(IE) if r["dataset"] == "human"} if SCOPE == "infant" else EVENTS
SSR = ("LSR", "tyrosine_recombinase", "small_serine_recombinase")
ALL_G = lambda g: True
REPS = []
if UNIT == "cluster":
    # the representative sides (element_rep == 1) of the CPR elements; every one must be an event of events.csv and a record of the release
    REPS = [(r["record_uid"], r["side"]) for r in csv.DictReader(open(REPS_CSV)) if r["host_group"] == "CPR" and r["element_rep"] == "1"]
    assert len(set(REPS)) == len(REPS) and all(k in EVENTS and k[0] in recs for k in REPS), "a representative is not in events.csv / the release"
    assert len({r["element"] for r in csv.DictReader(open(REPS_CSV)) if r["host_group"] == "CPR" and r["element_rep"] == "1"}) == len(REPS)
    # 358 on release 2026-12-13; ENRICH_EXPECT_LSR (env) = the count of a later release (361 on 2026-12-22), the check itself stays
    _N_LSR = int(os.environ.get("ENRICH_EXPECT_LSR", "358"))
    assert sum(1 for k in REPS if IE_CLASS.get(k) == "LSR") == _N_LSR, f"the LSR set must have {_N_LSR} elements"
SETS = [("all", lambda k: True, ALL_G),
        ("nicu", lambda k: recs[k[0]]["sample"].startswith("infant_"), lambda g: g["sample"].startswith("infant_")),
        ("tips", lambda k: recs[k[0]]["sample"].startswith("asthma_"), lambda g: g["sample"].startswith("asthma_")),
        ("no_IS", lambda k: recs[k[0]]["sv_class"] != "IS_transposon", ALL_G),
        ("recombinase", lambda k: IE_CLASS.get(k) in SSR, ALL_G),
        ("tyrosine", lambda k: IE_CLASS.get(k) == "tyrosine_recombinase", ALL_G),
        ("serine", lambda k: IE_CLASS.get(k) in ("LSR", "small_serine_recombinase"), ALL_G),
        ("DDE_IS", lambda k: IE_CLASS.get(k) == "DDE_IS_transposase", ALL_G),
        ("no_recombinase", lambda k: IE_CLASS.get(k) == "none", ALL_G)]
if SCOPE == "cpr":
    SETS = [("all", lambda k: True, ALL_G), ("LSR", lambda k: IE_CLASS.get(k) == "LSR", ALL_G),
            ("recombinase", lambda k: IE_CLASS.get(k) in SSR, ALL_G),
            ("DDE_IS", lambda k: IE_CLASS.get(k) == "DDE_IS_transposase", ALL_G)]
rows_all, summs = [], []
for tag, rec_ok, genome_ok in SETS:
    out, summ, is_indel = analyse(tag, rec_ok, genome_ok)
    summ["indel_genes_partial_not_used_all_sets"] = n_partial
    rows_all += out
    summs.append(summ)
    if tag == "all":
        indel_all = is_indel
cols = list(rows_all[0])
with open(f"{OUT}/enrichment_all.tsv", "w") as fo:
    w = csv.DictWriter(fo, cols, delimiter="\t")
    w.writeheader()
    w.writerows(rows_all)
for tag, _, _ in SETS:
    for onto in ONTO:
        sub = sorted((r for r in rows_all if r["set"] == tag and r["ontology"] == onto), key=lambda r: (float(r["p_A"]), -abs(float(r["log2_fold_A"]))))
        with open(f"{OUT}/enrichment_{tag}_{onto}.tsv", "w") as fo:
            w = csv.DictWriter(fo, cols, delimiter="\t")
            w.writeheader()
            w.writerows(sub)
with open(f"{OUT}/summary.tsv", "w") as fo:
    keys = list(summs[0])
    fo.write("quantity\t" + "\t".join(s["set"] for s in summs) + "\n")
    for k in keys[1:]:
        fo.write(k + "\t" + "\t".join(str(s.get(k, "")) for s in summs) + "\n")
n_mem, n_ind = np.zeros(NF, int), np.zeros(NF, int)
for g in ggenes.values():
    np.add.at(n_mem, g, 1)
for v in sides.values():
    np.add.at(n_ind, np.array(v), 1)
with open(f"{OUT}/families.tsv", "w") as fo:
    fo.write("family\tgenome_genes\tindel_genes\tindel_family\tko\tko_definition\tcog_category\teggnog_name_description\n")
    for i, f in enumerate(FAMS):
        ko = fam_ko.get(i, "")
        fo.write(f"{f}\t{n_mem[i]}\t{n_ind[i]}\t{int(indel_all[i])}\t{ko}\t{ko_def.get(ko, '')}\t{fam_cog.get(i, '')}\t{fam_desc.get(i, '|').strip('|')}\n")
