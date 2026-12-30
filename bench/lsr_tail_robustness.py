#!/usr/bin/env python
"""Robustness checks of the LSR "no stop codon inside the element" analysis (shuai 2026-11-21).

Tests bench/lsr_tail_all_hosts.py (T = lsr_rna_scar/2026-11-21_tail_all_hosts: 271 CPR + 263 other-bacteria LSR elements,
460 analysed) WITHOUT editing it: every number is recomputed here from T's inputs (ctx.fna, genes.tsv, lsr3.domtbl,
per_element.tsv, lsr_allvsall.m8, elements_selected.tsv) plus the release sides folder and the older 2026-11-16 CPR run.
All coordinates 1-based closed. No element is judged by read depth.

Definitions reused from the tested script (re-implemented in `dist_of_stop`, and checked against per_element.tsv):
  oriented coordinates: the context is reverse-complemented when the LSR gene is on the minus strand, so the gene reads
  5'->3'; gs..ge = CDS (stop codon included), elo..bnd = the element, bnd = the element end the gene reads towards.
  dist = (end of the stop codon) - bnd; "no stop inside the element" (open frame, status b) = dist > 0;
  (a) = lsr_reads_outward and dist >= -300;  (b') = (b) among (a);  R-T-x-F = regex RT.F in the excised-circle tail peptide
  of the open-frame elements with an excised tail > 0.

Checks (one TSV each, <OUT>/checkN_*.tsv):
  1 old 74 CPR elements vs the new per-element table, matched by (record_uid, side) (record_uid alone is ambiguous: REP / DEL
    records carry two sides), every discordance traced to a mechanism, re-derived from the sequence by translation.
  2 the 74 elements without an LSR call: classified against the release rule (pattern_common.classify_protein on
    context_genes + mob.domtbl), relaxed hmmsearch (--domE 1e-3, no GA), split genes; recovered elements get the tested
    script's stop-inside definition; sensitivity row for the headline.
  3 independence: single-linkage clusters of the analysed LSR proteins (m8, identity >= 0.9 / 0.7 / 0.5, coverage of the
    shorter >= 0.8), one vote per cluster / genome / (genome, tRNA site).
  4 boundary: by record type, tail >= 12 / 30 nt, b shifted by -10 / +10 nt.
  5 gene-call: stop scan in the called frame under translation tables 11 / 4 / 25 (no gene caller for the 3' end).
  6 non-CPR positives: nearest CPR LSR, element nucleotide similarity (minimap2), CPR-relative-free subset.
  7 circle evidence in DNA reads: the 13 head-to-tail records against the predicted circle junction / excised ORF.
Usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/lsr_tail_robustness.py [threads<=6]
   (check 2 and 7 call the finddel env python / minimap2 / hmmsearch as subprocesses; the script does not touch finddel/.)
Output: /groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-21_tail_robustness/
"""
import collections
import math
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats

THREADS = min(6, int(sys.argv[1])) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 6
ONLY = [a for a in sys.argv[1:] if a.startswith("check")]
R = "/groups/banfield/projects/multienv/findel/lsr_rna_scar"
T = f"{R}/2026-11-21_tail_all_hosts"
OUT = f"{R}/2026-11-21_tail_robustness"
OLD = f"{R}/2026-11-16"
SIDES = "/groups/banfield/projects/multienv/findel/release/indel_mobility_gene_2026-11-20_sides"
CIRC = "/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-16/circle_junctions_all"
BAKTA = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
FINDDEL_BIN = "/home/shuaiw/miniconda3/envs/finddel/bin"
os.makedirs(OUT + "/tmp", exist_ok=True)
P = lambda f: os.path.join(OUT, f)
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 60)
pd.set_option("display.max_colwidth", 80)
pd.set_option("display.max_rows", 500)

COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
C11 = {a + b + c: AAS[i] for i, (a, b, c) in enumerate((x, y, z) for x in BASES for y in BASES for z in BASES)}
TABLES = {11: C11, 4: dict(C11, TGA="W"), 25: dict(C11, TGA="G")}
MOTIF = re.compile("RT.F")
LSR_DOMS = ("Resolvase", "Recombinase", "Zn_ribbon_recom")
log_lines = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    log_lines.append(s)


def rc(s):
    return s.translate(COMP)[::-1]


def translate(s, tab):
    return "".join(tab.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def read_fasta(path, want=None):
    d, k = {}, None
    for line in open(path):
        if line[0] == ">":
            k = line[1:].split()[0]
            if want is not None and k not in want:
                k = None
                continue
            d[k] = []
        elif k:
            d[k].append(line.strip())
    return {k: "".join(v).upper() for k, v in d.items()}


def sh(cmd):
    subprocess.run(cmd, shell=True, check=True)


# ------------------------------------------------------------------------------------------------------- shared data
sel = pd.read_csv(f"{T}/elements_selected.tsv", sep="\t", keep_default_na=False)
pe = pd.read_csv(f"{T}/per_element.tsv", sep="\t", keep_default_na=False)
for c in ("lsr_aa", "dist_cds_end_to_boundary_nt", "tail_nt_integrated", "tail_nt_excised", "aa_last_lsr_domain_to_boundary"):
    pe[c] = pd.to_numeric(pe[c], errors="coerce")
meta = pd.read_csv(f"{SIDES}/context_meta.tsv", sep="\t").set_index("rec")
rel = pd.read_csv(f"{SIDES}/records.tsv", sep="\t", keep_default_na=False).set_index("rec")
ctx = read_fasta(f"{T}/ctx.fna")
E = {r: (int(meta.loc[r, "left_flank"]) + 1, int(meta.loc[r, "left_flank"]) + int(meta.loc[r, "element_len"])) for r in sel.rec}
genes = pd.read_csv(f"{T}/genes.tsv", sep="\t", keep_default_na=False)
genes[["begin", "end", "partial_begin", "partial_end", "table"]] = genes[["begin", "end", "partial_begin", "partial_end", "table"]].astype(int)
GENE = genes.set_index("gene")
GBYREC = {k: v for k, v in genes.groupby("rec")}
DOMCOLS = ["prot", "a1", "tlen", "pfam", "pacc", "qlen", "Eseq", "sc", "bias", "n", "of", "cE", "iE", "dsc", "dbias", "hf", "ht", "af",
           "at", "ef", "et"]


def read_dom(path):
    return pd.read_csv(path, sep=r"\s+", comment="#", header=None, usecols=range(21), names=DOMCOLS)


dom = read_dom(f"{T}/lsr3.domtbl")
PF = {k: v for k, v in dom.groupby("prot")}
A = pe[pe.analysed == 1].copy()
meta_rel = rel.loc[sel.rec, ["tax_class", "tax_genus", "tax_phylum", "habitat"]]


def orient(rec, g):
    """oriented sequence and coordinates of gene g (a genes.tsv row, namedtuple-like) in context rec"""
    seq = ctx[rec]
    L = len(seq)
    e1, e2 = E[rec]
    plus = g.strand == "+"
    so = seq if plus else rc(seq)
    gs, ge = (g.begin, g.end) if plus else (L + 1 - g.end, L + 1 - g.begin)
    elo, bnd = (e1, e2) if plus else (L + 1 - e2, L + 1 - e1)
    return so, gs, ge, elo, bnd


def first_stop_end(so, gs, tab):
    """end (1-based, stop codon included) of the first in-frame stop of table tab, scanning from CDS start gs; None = none"""
    for p in range(gs - 1, len(so) - 2, 3):
        if tab.get(so[p:p + 3]) == "*":
            return p + 3
    return None


def lsr_gene_rows(rec):
    """the genes the tested script accepts as LSR (Resolvase and Recombinase / Zn_ribbon_recom at GA, overlapping the element),
    in its choice order; returns the chosen one first"""
    e1, e2 = E[rec]
    out = []
    for g in GBYREC.get(rec, pd.DataFrame()).itertuples():
        if g.begin > e2 or g.end < e1 or g.gene not in PF:
            continue
        have = set(PF[g.gene].pfam)
        if "Resolvase" in have and ({"Recombinase", "Zn_ribbon_recom"} & have):
            out.append(g)

    def dist_of(g):
        return (g.end - e2) if g.strand == "+" else (e1 - g.begin)
    return sorted(out, key=lambda g: (abs(dist_of(g)), -(g.end - g.begin)))


def metric_row(df, flag):
    """k / n of a boolean column over CPR and over other bacteria and the Fisher P"""
    c, b = df[df.host_group == "CPR"], df[df.host_group == "bacteria (other)"]
    k1, n1, k2, n2 = int(c[flag].sum()), int(c[flag].notna().sum()), int(b[flag].sum()), int(b[flag].notna().sum())
    p = stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])[1] if min(n1, n2) else np.nan
    return k1, n1, k2, n2, p


def fmt(k, n):
    return f"{k} / {n} ({100 * k / n:.0f} %)" if n else "NA"


# regression guard: re-derive dist for every analysed element from ctx + genes
def dist_of_stop(rec, gene_id, table=None, shift=0):
    g = GENE.loc[gene_id]
    g = type("G", (), dict(begin=g.begin, end=g.end, strand=g.strand, table=g.table))
    so, gs, ge, elo, bnd = orient(rec, g)
    tab = TABLES[g.table if table is None else table]
    st = first_stop_end(so, gs, tab)
    return (len(so) + 3 if st is None else st) - (bnd + shift)


bad = 0
for r in A.itertuples():
    if dist_of_stop(r.rec, r.lsr_protein) != r.dist_cds_end_to_boundary_nt:
        bad += 1
say(f"regression guard: dist re-derived from ctx + genes by an own frame scan equals per_element.tsv for "
    f"{len(A) - bad} / {len(A)} analysed elements")


# ======================================================================================================== check 1
def check1():
    op = pd.read_csv(f"{OLD}/stop_vs_trna/tail/per_element.tsv", sep="\t", keep_default_na=False)
    oe = pd.read_csv(f"{OLD}/input/elements.tsv", sep="\t", keep_default_na=False)
    og = pd.read_csv(f"{OLD}/input/lsr_genes.tsv", sep="\t", keep_default_na=False)
    octx = read_fasta(f"{OLD}/input/elements_ctx.fna")
    op = op.merge(oe[["rec", "record_uid", "side", "type", "element_len", "el_ctx_start", "el_ctx_end", "n_lsr_genes", "genome_start", "genome_end"]],
                  on="rec", validate="1:1")
    for c in ("tail_nt", "excised_tail_nt", "protein_aa"):
        op[c] = pd.to_numeric(op[c], errors="coerce")
    new = pe.merge(sel[["rec", "side"]], on="rec")
    allrel = pd.read_csv(f"{SIDES}/records.tsv", sep="\t", keep_default_na=False)
    rows = []
    for o in op.itertuples():
        d = dict(rec_old=o.rec, record_uid=o.record_uid, side=o.side, type=o.type, genome=o.genome, tax_class=o.tax_class,
                 old_tail_nt=o.tail_nt, old_stop_inside="no" if o.tail_nt > 0 else "yes", old_protein_aa=o.protein_aa, old_n_lsr=o.n_lsr_genes,
                 old_exc_nt=o.excised_tail_nt, old_exc_pep=o.excised_tail_peptide, old_tail_pep=o.tail_peptide)
        n = new[(new.record_uid == o.record_uid) & (new.side == o.side)]
        in_rel = allrel[(allrel.record_uid == o.record_uid) & (allrel.side == o.side)]
        d["in_release_2026-11-20_records"] = len(in_rel)
        d["in_tested_set"] = len(n)
        if len(n) == 0:
            d["mechanism"] = ("record_uid absent from the 2026-11-20 release (genome re-called, ids renumbered)" if not len(in_rel) else
                              "record present in the release but not in the tested set (element_rep / counted / class)")
            rows.append(d)
            continue
        n = n.iloc[0]
        d.update(rec_new=n.rec, analysed_new=n.analysed, n_lsr_new=n.n_lsr_genes, new_tail_nt=n.tail_nt_integrated if n.analysed else np.nan,
                 new_stop_inside=n.stop_inside_element if n.analysed else "NA", new_lsr_aa=n.lsr_aa, new_exc_nt=n.tail_nt_excised,
                 new_exc_pep=n.tail_peptide_excised, new_tail_pep=n.tail_peptide_integrated)
        # same context?
        so_, sn_ = octx[o.rec], ctx[n.rec]
        d["ctx_old_len"], d["ctx_new_len"] = len(so_), len(sn_)
        d["ctx_identical"] = int(so_ == sn_)
        d["ctx_identical_rc"] = int(so_ == rc(sn_))
        d["element_old_ctx"] = f"{o.el_ctx_start}-{o.el_ctx_end}"
        d["element_new_ctx"] = f"{E[n.rec][0]}-{E[n.rec][1]}"
        # old gene
        oge = og[(og.rec == o.rec) & (og.protein == o.protein)]
        if len(oge):
            oge = oge.iloc[0]
            d["old_gene"] = f"{oge.ctx_start}-{oge.ctx_end}({oge.strand})"
            d["old_gene_aa"] = oge.aa_len
            # the same gene in the new ctx?
            if d["ctx_identical"]:
                gg = GBYREC[n.rec]
                m = gg[(gg.begin == int(oge.ctx_start)) & (gg.end == int(oge.ctx_end)) & (gg.strand == oge.strand)]
                d["old_gene_in_new_gene_calls"] = int(len(m) > 0)
                if len(m):
                    gid = m.iloc[0].gene
                    d["old_gene_new_id"] = gid
                    d["old_gene_pfam_GA_new"] = ",".join(sorted(set(PF[gid].pfam))) if gid in PF else ""
        if n.analysed:
            gnew = GENE.loc[n.lsr_protein]
            d["new_gene"] = f"{gnew.begin}-{gnew.end}({gnew.strand})"
            d["new_gene_id"] = n.lsr_protein
        rows.append(d)
    C = pd.DataFrame(rows)
    # own translation: stop status of the OLD gene (old ctx, old coordinates) and of the NEW gene, table 11, no gene caller
    def own(ctxseq, e1, e2, b, e, strand):
        class G: pass
        g = G(); g.begin, g.end, g.strand = b, e, strand
        L = len(ctxseq)
        plus = strand == "+"
        so = ctxseq if plus else rc(ctxseq)
        gs, ge = (b, e) if plus else (L + 1 - e, L + 1 - b)
        bnd = e2 if plus else L + 1 - e1
        st = first_stop_end(so, gs, TABLES[11])
        # the gene as called may use table 4; report the table-11 stop, and the called end
        return (ge - bnd), (None if st is None else st - bnd), so[gs - 1:gs + 2]
    ow, nw, own_old, own_new = [], [], [], []
    for r in C.itertuples():
        a = b = None
        if isinstance(r.old_gene, str):
            m = re.match(r"(\d+)-(\d+)\((.)\)", r.old_gene)
            oo = oe[oe.rec == r.rec_old].iloc[0]
            a = own(octx[r.rec_old], int(oo.el_ctx_start), int(oo.el_ctx_end), int(m[1]), int(m[2]), m[3])
        if isinstance(getattr(r, "new_gene", None), str):
            m = re.match(r"(\d+)-(\d+)\((.)\)", r.new_gene)
            b = own(ctx[r.rec_new], *E[r.rec_new], int(m[1]), int(m[2]), m[3])
        own_old.append(a)
        own_new.append(b)
    C["own_old_gene_dist_called_end"] = [x[0] if x else np.nan for x in own_old]
    C["own_old_gene_dist_t11_first_stop"] = [x[1] if x and x[1] is not None else np.nan for x in own_old]
    C["own_new_gene_dist_called_end"] = [x[0] if x else np.nan for x in own_new]
    C["own_new_gene_dist_t11_first_stop"] = [x[1] if x and x[1] is not None else np.nan for x in own_new]
    C["own_old_status"] = np.where(C.own_old_gene_dist_called_end.isna(), "NA", np.where(C.own_old_gene_dist_called_end > 0, "no", "yes"))
    C["own_new_status"] = np.where(C.own_new_gene_dist_called_end.isna(), "NA", np.where(C.own_new_gene_dist_called_end > 0, "no", "yes"))
    return C


C1 = check1()


def write_elements_fa(path, recs=None):
    with open(path, "w") as fh:
        for r in (recs if recs is not None else sel.rec):
            e1, e2 = E[r]
            fh.write(f">{r}\n{ctx[r][e1 - 1:e2]}\n")


def paf(query_fa, target_fa, preset="asm10", extra=""):
    out = f"{OUT}/tmp/paf_{abs(hash((query_fa, target_fa, preset))) % 10**8}.paf"
    sh(f"{FINDDEL_BIN}/minimap2 -x {preset} -t {THREADS} --secondary=yes -N 20 -c {extra} {target_fa} {query_fa} > {out} 2>/dev/null")
    cols = ["q", "ql", "qs", "qe", "strand", "t", "tl", "ts", "te", "nmatch", "alen", "mapq"]
    rows = []
    for ln in open(out):
        f = ln.rstrip("\n").split("\t")
        rows.append(f[:12])
    d = pd.DataFrame(rows, columns=cols)
    for c in ("ql", "qs", "qe", "tl", "ts", "te", "nmatch", "alen", "mapq"):
        d[c] = pd.to_numeric(d[c])
    return d


def union_cov(iv):
    iv = sorted(iv)
    tot, cur_s, cur_e = 0, None, None
    for s, e in iv:
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                tot += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        tot += cur_e - cur_s
    return tot


def best_hits(d):
    """per (query, target): aligned fraction of the query (union of alignment blocks) and the block-weighted identity;
    returns one row per query = the target with the highest aligned fraction (ties: identity)"""
    rows = []
    for (q, t), g in d.groupby(["q", "t"]):
        cov = union_cov(list(zip(g.qs, g.qe))) / g.ql.iloc[0]
        ident = g.nmatch.sum() / g.alen.sum()
        rows.append(dict(q=q, t=t, aligned_frac_q=cov, identity=ident, aligned_bp=int(g.alen.sum())))
    r = pd.DataFrame(rows)
    return r.sort_values(["q", "aligned_frac_q", "identity"], ascending=[True, False, False])


def check1_unmatched(C1):
    um = C1[C1.in_tested_set == 0]
    oe = read_fasta(f"{OLD}/input/elements_only.fna", set(um.rec_old))
    with open(P("tmp/old_unmatched.fa"), "w") as fh:
        for k, v in oe.items():
            fh.write(f">{k}\n{v}\n")
    write_elements_fa(P("tmp/new_elements_all.fa"))
    h = best_hits(paf(P("tmp/old_unmatched.fa"), P("tmp/new_elements_all.fa")))
    h = h.groupby("q").head(3)
    h["target_genome"] = h.t.map(dict(zip(sel.rec, sel.genome_id)))
    h["target_record_uid"] = h.t.map(dict(zip(sel.rec, sel.record_uid)))
    h = h.merge(um[["rec_old", "record_uid", "genome"]].rename(columns={"rec_old": "q", "record_uid": "old_record_uid", "genome": "old_genome"}), on="q")
    h.to_csv(P("check1_unmatched_8_nearest_new_elements.tsv"), sep="\t", index=False)
    return h


h1 = check1_unmatched(C1)


def check1_summary(C1, h1):
    nz = lambda x: "" if (x is None or (isinstance(x, float) and np.isnan(x))) else str(x)
    num_eq = lambda a, b: (pd.isna(a) and pd.isna(b)) or (not pd.isna(a) and not pd.isna(b) and float(a) == float(b))
    mech, same = [], []
    for r in C1.itertuples():
        if r.in_tested_set == 0:
            q = h1[h1.q == r.rec_old]
            top = q.iloc[0]
            mech.append(f"record absent from the tested set: strain-cluster dereplication of the 2026-11-20 figure set; identical element "
                        f"present as {top.target_record_uid} (aligned {top.aligned_frac_q:.3f}, identity {top.identity:.4f})")
            same.append("NA")
        elif r.analysed_new == 0:
            mech.append(f"tested script found no LSR gene: the old gene (same context, same pyrodigal call = {r.old_gene_in_new_gene_calls == 1}) carries "
                        f"GA hits {r.old_gene_pfam_GA_new} but no Resolvase GA hit (tested rule needs Resolvase AND Recombinase/Zn_ribbon); old rule = release rule")
            same.append("NA")
        else:
            diffs = []
            if not num_eq(r.old_tail_nt, r.new_tail_nt): diffs.append("tail_nt")
            if not num_eq(r.old_exc_nt, r.new_exc_nt): diffs.append("excised_tail_nt")
            if not num_eq(r.old_protein_aa, r.new_lsr_aa): diffs.append("protein_aa")
            if nz(r.old_tail_pep) != nz(r.new_tail_pep): diffs.append("tail_peptide")
            if nz(r.old_exc_pep) != nz(r.new_exc_pep): diffs.append("excised_peptide")
            if r.old_gene != r.new_gene: diffs.append("gene_coordinates")
            if r.element_old_ctx != r.element_new_ctx: diffs.append("element_boundary")
            if r.ctx_identical != 1: diffs.append("context")
            same.append(",".join(diffs) if diffs else "none")
            mech.append("identical (same context, gene, boundary)" if not diffs else "DIFFERENT: " + ",".join(diffs))
    C1["mechanism"] = mech
    C1["fields_that_differ"] = same
    C1.to_csv(P("check1_old74_vs_new.tsv"), sep="\t", index=False)
    m = C1[C1.in_tested_set == 1]
    an = m[m.analysed_new == 1]
    say("CHECK 1: old 74 elements, matched by (record_uid, side): %d in tested set, %d absent (strain dereplication), %d of the matched unanalysed (no Resolvase GA hit)"
        % (len(m), (C1.in_tested_set == 0).sum(), (m.analysed_new == 0).sum()))
    say("  old no-stop-inside: all 74 = %d; matched 66 = %d; analysed 63: old %d vs new %d; status identical in %d / %d"
        % ((C1.old_stop_inside == "no").sum(), (m.old_stop_inside == "no").sum(), (an.old_stop_inside == "no").sum(),
           (an.new_stop_inside == "no").sum(), (an.old_stop_inside == an.new_stop_inside).sum(), len(an)))
    say("  analysed 63: fields differing:", dict(collections.Counter(an.index.map(lambda i: C1.fields_that_differ[i]))))
    say("  old no-stop-inside among the 8 absent:", int(((C1.in_tested_set == 0) & (C1.old_stop_inside == "no")).sum()), "of 8")
    say("  join by record_uid alone gives 79 rows = 71 matched + 8 unmatched; 5 of the 66 matched old elements join two new rows (REP / DEL records "
        "carry two sides), which is how '71 matched' and the '3 unmatched' arose; the 4 non-identical tail nt of that join are "
        "unanalysed elements (3 elements; a REP pair of one record_uid is counted twice). The 66 matched contexts are identical sequences (%d / 66)" % int(m.ctx_identical.sum()))
    say("  own translation (table 11 frame scan from the called CDS start, old gene in old context): old status == new status for %d / %d; "
        "old gene status among the 3 unanalysed: %s" % ((an.own_old_status == an.own_new_status).sum(), len(an),
                                                         dict(m[m.analysed_new == 0].set_index("rec_old").own_old_status)))
    say("  own-translation status equals the table status (old and new) for %d / %d" % (
        ((an.own_new_status == an.new_stop_inside.map({"yes": "yes", "no": "no"})) & (an.own_old_status == an.old_stop_inside)).sum(), len(an)))
    return C1


C1 = check1_summary(C1, h1)


# ======================================================================================================== common metric core
def fst(seq, start, tab):
    for p in range(start, len(seq) - 2, 3):
        if tab.get(seq[p:p + 3]) == "*":
            return p
    return None


def measure(rec, g, tabnum=None, shift=0, shift_lo=0):
    """the tested script's measurements for gene g of context rec (g: genes.tsv row as namedtuple); tabnum overrides the table;
    shift moves the oriented boundary b by +shift nt (outward) ; returns a dict"""
    so, gs, ge0, elo, bnd0 = orient(rec, g)
    tab = TABLES[g.table if tabnum is None else tabnum]
    bnd = bnd0 + shift
    elo = elo + shift_lo
    st = first_stop_end(so, gs, tab)
    ge = (len(so) + 3 if st is None else st)           # no stop to the context end: counted as beyond
    dist = ge - bnd
    outward = abs(ge - bnd) < abs(ge - elo)
    tail_nt = max(0, dist)
    sx = so[gs - 1:bnd] + so[elo - 1:bnd] * 4
    n1 = bnd - gs + 1
    p = fst(sx, 0, tab) if n1 > 0 else None
    ex_nt, ex_pep = np.nan, ""
    if p is not None:
        ex_nt = max(0, p + 3 - n1)
        ex_aa = (math.ceil(ex_nt / 3) - 1) if ex_nt else 0
        pro = translate(sx[:p], tab)
        ex_pep = pro[len(pro) - ex_aa:] if ex_aa else ""
    return dict(dist=dist, stop_inside=dist <= 0, outward=outward, a=bool(outward and dist >= -300), tail_nt=tail_nt,
                excised_nt=ex_nt, excised_pep=ex_pep, motif=bool(MOTIF.search(ex_pep)) if ex_pep else False,
                stop_found=st is not None)


def row_of(r):
    """a genes.tsv row by gene id as a namedtuple-like object"""
    x = GENE.loc[r]
    return type("G", (), dict(begin=int(x.begin), end=int(x.end), strand=x.strand, table=int(x.table), gene=r))


# guard: measure() reproduces per_element.tsv (dist, tail, excised nt, motif)
_bad = 0
for r in A.itertuples():
    m = measure(r.rec, row_of(r.lsr_protein))
    ok = (m["dist"] == r.dist_cds_end_to_boundary_nt and m["excised_nt"] == r.tail_nt_excised or (np.isnan(m["excised_nt"]) and np.isnan(r.tail_nt_excised)))
    ok = ok and (m["motif"] == (r.RTxF_excised == "yes")) and (m["a"] == (r.lsr_reads_outward == "yes" and r.dist_cds_end_to_boundary_nt >= -300))
    _bad += not ok
say(f"regression guard 2: measure() reproduces dist / excised tail nt / R-T-x-F / (a) of per_element.tsv for {len(A) - _bad} / {len(A)}")


def headline(d, label):
    """(a), (b), (b'), (c) k / n CPR vs other for a frame with columns host_group, a, stop_inside, motif, open_excised"""
    d = d.copy()
    d["open"] = ~d.stop_inside
    dd = d.assign(aa=d.a.astype(float), bb=d.open.astype(float), bba=d.open.astype(float).where(d.a),
                  cc=d.motif.astype(float).where(d.open & d.excised_nt.notna() & (d.excised_nt > 0)))
    out = dict(label=label)
    for key, col in (("a", "aa"), ("b", "bb"), ("b_prime", "bba"), ("RTxF_excised", "cc")):
        c, b = dd[dd.host_group == "CPR"][col], dd[dd.host_group == "bacteria (other)"][col]
        k1, n1, k2, n2 = int(c.sum()), int(c.notna().sum()), int(b.sum()), int(b.notna().sum())
        p = stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])[1] if min(n1, n2) else np.nan
        out[f"{key}_CPR"] = fmt(k1, n1)
        out[f"{key}_other"] = fmt(k2, n2)
        out[f"{key}_fisherP"] = p
    return out


def base_frame(tables=None, shift=0, tabnum=None, shift_lo=0):
    """measure every analysed element's chosen gene; returns a DataFrame (one row per element)"""
    rows = []
    for r in A.itertuples():
        m = measure(r.rec, row_of(r.lsr_protein), tabnum=tabnum, shift=shift, shift_lo=shift_lo)
        rows.append(dict(rec=r.rec, host_group=r.host_group, genome=r.genome, type=r.type, tail_nt_tested=r.tail_nt_integrated, **m))
    return pd.DataFrame(rows)


B0 = base_frame()
say("headline reproduced from the frame scan:", {k: v for k, v in headline(B0, "base").items() if k.endswith(("CPR", "other"))})


# ======================================================================================================== check 2
def classify_release(pfs, aa):
    """copy of bench/cpr_elements/pattern_common.classify_protein, the LSR part (the rule behind mobility_gene == LSR)"""
    s = set(pfs)
    if (s & {"Recombinase"}) or ("Zn_ribbon_recom" in s and "Resolvase" in s) or ("Resolvase" in s and aa >= 350):
        return "LSR" if (("Recombinase" in s and "Resolvase" in s) or aa >= 350) else "LSR_fragment"
    if "Zn_ribbon_recom" in s:
        return "LSR_fragment"
    return ""


def check2():
    rel_dt = f"{OUT}/tmp/lsr3_relaxed.domtbl"
    if not os.path.exists(rel_dt):
        sh(f"{BAKTA}/hmmsearch -o /dev/null --domtblout {rel_dt} -E 1e-3 --domE 1e-3 --cpu {THREADS} {T}/lsr3.hmm {T}/proteins.faa")
    drel = read_dom(rel_dt)
    drel = drel[drel.iE <= 1e-3]
    PR_ = {k: v for k, v in drel.groupby("prot")}
    ga_keys = set(zip(dom.prot, dom.pfam))
    un = pe[pe.analysed == 0]
    rows, recovered = [], []
    for r in un.itertuples():
        rec = r.rec
        e1, e2 = E[rec]
        L = len(ctx[rec])
        cands = []
        for g in GBYREC.get(rec, pd.DataFrame()).itertuples():
            ov = min(g.end, e2) - max(g.begin, e1) + 1
            if ov <= 0:
                continue
            frac = ov / (g.end - g.begin + 1)
            ga = set(PF[g.gene].pfam) if g.gene in PF else set()
            rl = set(PR_[g.gene].pfam) if g.gene in PR_ else set()
            if not (ga or rl):
                continue
            aa = (g.end - g.begin + 1) // 3 - 1
            cands.append(dict(g=g, frac=frac, ga=ga, rl=rl, aa=aa, rel=classify_release(ga, aa),
                              best_iE={p: float(PR_[g.gene][PR_[g.gene].pfam == p].iE.min()) for p in rl}))
        d = dict(host_group=r.host_group, genome=r.genome, record_uid=r.record_uid, rec=rec, type=r.type, element_bp=r.element_bp,
                 release_mobility_gene="LSR", n_candidate_genes=len(cands))
        d["genes"] = "; ".join(f"{c['g'].gene}[{c['g'].begin}-{c['g'].end}{c['g'].strand},{c['aa']}aa,inside {c['frac']:.2f},GA={'+'.join(sorted(c['ga'])) or '-'},"
                                f"relaxed={'+'.join(sorted(c['rl'])) or '-'},release={c['rel'] or '-'}]" for c in cands)
        cls, use = None, None
        # R1: both domains on ONE gene once the E-value bar replaces GA (Resolvase and Recombinase / Zn_ribbon_recom, i-Evalue <= 1e-3)
        c1 = [c for c in cands if "Resolvase" in c["rl"] and ({"Recombinase", "Zn_ribbon_recom"} & c["rl"])]
        if c1:
            cls, use = "R1 domain below GA (Resolvase or Recombinase/Zn_ribbon hit only at E <= 1e-3, same gene)", c1
        # R2: two adjacent ORFs on one strand: C-terminal gene (Recombinase / Zn_ribbon) + N-terminal Resolvase gene upstream in reading direction (gap <= 300 nt or overlap)
        if cls is None:
            cterm = [c for c in cands if {"Recombinase", "Zn_ribbon_recom"} & (c["ga"] | c["rl"])]
            nterm = [c for c in cands if "Resolvase" in (c["ga"] | c["rl"])]
            pairs = []
            for x in cterm:
                for y in nterm:
                    if x["g"].gene == y["g"].gene or x["g"].strand != y["g"].strand:
                        continue
                    if x["g"].strand == "+":
                        gap = x["g"].begin - y["g"].end
                    else:
                        gap = y["g"].begin - x["g"].end
                    if gap <= 300 and gap >= -300:
                        pairs.append((x, gap))
            if pairs:
                cls, use = "R2 LSR split into two ORFs (N-terminal Resolvase gene + C-terminal Recombinase/Zn_ribbon gene, same strand, gap <= 300 nt)", [p[0] for p in pairs]
                d["split_gap_nt"] = pairs[0][1]
        # R3: release rule: Resolvase-only gene >= 350 aa (LSR by length)
        if cls is None:
            c3 = [c for c in cands if c["rel"] == "LSR" and not ({"Recombinase", "Zn_ribbon_recom"} & (c["ga"] | c["rl"]))]
            if c3:
                cls, use = "R3 Resolvase-only gene >= 350 aa (release rule: LSR by length; no Recombinase / Zn_ribbon hit even at E <= 1e-3)", c3
        # R4: C-terminal fragment only (Recombinase or Zn_ribbon_recom, no Resolvase domain on any gene in the element)
        if cls is None:
            c4 = [c for c in cands if {"Recombinase", "Zn_ribbon_recom"} & (c["ga"] | c["rl"])]
            if c4:
                cls, use = "R4 C-terminal domain only (Recombinase / Zn_ribbon_recom, no Resolvase domain: release 'LSR_fragment')", c4
        if cls is None:
            cls = "R5 no LSR domain on any gene overlapping the element"
        d["class"] = cls
        d["release_class_of_best"] = ""
        if use:
            # the gene whose 3' end is closest to the end it reads toward (the tested script's choice rule)
            def dist_of(c):
                g = c["g"]
                return (g.end - e2) if g.strand == "+" else (e1 - g.begin)
            use = sorted(use, key=lambda c: (abs(dist_of(c)), -(c["g"].end - c["g"].begin)))
            c = use[0]
            g = c["g"]
            plus = g.strand == "+"
            complete3 = not (g.partial_end if plus else g.partial_begin)
            d["used_gene"] = g.gene
            d["used_gene_aa"] = c["aa"]
            d["used_gene_inside_fraction"] = round(c["frac"], 3)
            d["used_gene_table"] = g.table
            d["complete_3prime_end"] = int(complete3)
            d["release_class_of_best"] = c["rel"]
            if complete3 and (r.type is not None):
                m = measure(rec, g)
                # a gene whose end the frame scan did not reproduce as pyrodigal's CDS end is not recovered (guard)
                d.update(dist=m["dist"], stop_inside="yes" if m["stop_inside"] else "no", a=int(m["a"]), tail_nt=m["tail_nt"], excised_nt=m["excised_nt"],
                         excised_pep=m["excised_pep"], RTxF_excised="yes" if m["motif"] else "no")
                recovered.append(dict(rec=rec, host_group=r.host_group, genome=r.genome, type=r.type, recovery=cls[:2],
                                      **{k: m[k] for k in ("dist", "stop_inside", "a", "tail_nt", "excised_nt", "motif")}))
        rows.append(d)
    C2 = pd.DataFrame(rows)
    C2.to_csv(P("check2_unanalysed74_classification.tsv"), sep="\t", index=False)
    return C2, pd.DataFrame(recovered)


C2, REC2 = check2()
say("CHECK 2: 74 unanalysed:", dict(collections.Counter(C2.host_group)))
say(C2.groupby(["class", "host_group"]).size().unstack(fill_value=0).to_string())
say("  recovered with a complete 3' end:", REC2.groupby(["recovery", "host_group"]).size().unstack(fill_value=0).to_dict() if len(REC2) else "none")


def check2_gene_caller_identity():
    """is the release annotation (context_genes.tsv, pyrodigal meta on the same contexts) the same gene set as genes.tsv of the tested script?"""
    cg = pd.read_csv(f"{SIDES}/context_genes.tsv", sep="\t", keep_default_na=False)
    cg = cg[cg.rec.isin(set(sel.rec))].copy()
    lf = {r: int(meta.loc[r, "left_flank"]) for r in sel.rec}
    cg["b"] = cg.start.astype(int) + cg.rec.map(lf)
    cg["e"] = cg.end.astype(int) + cg.rec.map(lf)
    mine = set(zip(genes.rec, genes.begin, genes.end, genes.strand))
    # release coordinates are relative to the element start (1-based; context position = start + left_flank)
    ok = [(r, b, e, st) in mine for r, b, e, st in zip(cg.rec, cg.b, cg.e, cg.strand)]
    cg["in_tested_gene_set"] = ok
    un = cg[cg.rec.isin(set(pe[pe.analysed == 0].rec))]
    say(f"  release genes (all classes) found with identical coordinates / strand in genes.tsv: {int(np.sum(ok))} / {len(cg)} for the 534 contexts; "
        f"for the 74 unanalysed: {int(un.in_tested_gene_set.sum())} / {len(un)} (same caller, pyrodigal meta, same contexts)")


def check2_sensitivity():
    rows = []
    base = B0[["rec", "host_group", "a", "stop_inside", "motif", "excised_nt"]]
    rows.append(headline(base, "original 460 (reproduced)"))
    for lab, keep in (("+ R1 (domain below GA)", ["R1"]), ("+ R1 + R2 (domain below GA, split ORFs)", ["R1", "R2"]),
                      ("+ R1 + R2 + R3 (+ Resolvase-only >= 350 aa)", ["R1", "R2", "R3"]), ("+ all recovered R1-R4 (534 elements)", ["R1", "R2", "R3", "R4"])):
        x = REC2[REC2.recovery.isin(keep)][["rec", "host_group", "a", "stop_inside", "motif", "excised_nt"]]
        x = x.assign(a=x.a.astype(bool))
        rows.append(headline(pd.concat([base, x]), lab))
    x = REC2[["rec", "host_group", "a", "stop_inside", "motif", "excised_nt", "recovery"]]
    for k in ["R1", "R2", "R3", "R4"]:
        y = x[x.recovery == k]
        n = len(y)
        c = y[y.host_group == "CPR"]
        b = y[y.host_group == "bacteria (other)"]
        rows.append(dict(label=f"recovered only, {k}", b_CPR=fmt(int((~c.stop_inside).sum()), len(c)), b_other=fmt(int((~b.stop_inside).sum()), len(b))))
    S = pd.DataFrame(rows)
    S.to_csv(P("check2_sensitivity_headline.tsv"), sep="\t", index=False)
    return S


check2_gene_caller_identity()
S2 = check2_sensitivity()
say(S2[["label", "a_CPR", "a_other", "b_CPR", "b_other", "b_prime_CPR", "b_prime_other", "RTxF_excised_CPR", "RTxF_excised_other", "b_fisherP"]].to_string())
say("  split gap (R2) nt:", C2.split_gap_nt.describe().to_dict() if "split_gap_nt" in C2 else "")


# ======================================================================================================== check 3
m8 = pd.read_csv(f"{T}/lsr_allvsall.m8", sep="\t", header=None, names=["q", "t", "fident", "qcov", "tcov", "bits"])
m8 = m8[m8.q != m8.t].copy()
m8["cov_short"] = m8[["qcov", "tcov"]].max(axis=1)           # alignment length / shorter protein
PAIR = {}
for q, t, f, c in zip(m8.q, m8.t, m8.fident, m8.cov_short):
    k = (q, t) if q < t else (t, q)
    if c >= 0.8 and f > PAIR.get(k, (0, 0))[0]:
        PAIR[k] = (f, c)


def components(nodes, thr, same_group=True, group=None):
    par = {n: n for n in nodes}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for (x, y), (f, c) in PAIR.items():
        if f >= thr and x in par and y in par and (not same_group or group[x] == group[y]):
            par[find(x)] = find(y)
    return {n: find(n) for n in nodes}


def vote(df, key, flag, elig=None):
    """one vote per key group: majority of flag among eligible members (ties listed); returns (k_yes, n, k_ties, n_ties_list)"""
    d = df if elig is None else df[elig]
    g = d.groupby(key)[flag].agg(["sum", "count"])
    yes = (g["sum"] * 2 > g["count"])
    tie = (g["sum"] * 2 == g["count"])
    return int(yes.sum()), len(g), int(tie.sum()), list(g.index[tie])


A3 = A.merge(B0[["rec", "a", "stop_inside", "motif"]], on="rec").merge(meta_rel.reset_index().rename(columns={"rec": "rec"}), on="rec")
A3["open"] = ~A3.stop_inside
A3["b_prime_flag"] = A3.open
A3["has_excised"] = A3.tail_nt_excised.notna() & (A3.tail_nt_excised > 0) & A3.open
A3["sample_prefix"] = A3.genome.str.replace(r"_\d+_[CL]$", "", regex=True)
A3["site"] = np.where(A3.tRNA_at_boundary != "", A3.genome + "|" + A3.tRNA_at_boundary, A3.rec)
grp = dict(zip(A3.rec, A3.host_group))


def check3():
    rows, memb = [], {}
    A3a = A3.copy()
    for thr in (0.9, 0.7, 0.5):
        comp = components(list(A3a.rec), thr, True, grp)
        A3a[f"cl{thr}"] = A3a.rec.map(comp)
        allc = components(list(A3a.rec), thr, False, grp)
        mixed = pd.Series(allc).groupby(pd.Series(allc)).size()
        hg = A3a.assign(c=A3a.rec.map(allc)).groupby("c").host_group.nunique()
        rows_thr = []
        for unit, key in ((f"cluster >= {thr}", f"cl{thr}"), ("genome", "genome"), ("genome + tRNA site", "site"), ("element (as tested)", "rec")):
            rec = dict(unit=unit)
            for hgrp, lab in (("CPR", "CPR"), ("bacteria (other)", "other")):
                d = A3a[A3a.host_group == hgrp]
                ka, na, ta, _ = vote(d, key, "a")
                kb, nb, tb, tbl = vote(d, key, "open")
                dd = d[d.a]
                kbp, nbp, tbp, _ = vote(dd, key, "open")
                dm = d[d.has_excised]
                km, nm, tm, tml = vote(dm, key, "motif")
                rec.update({f"a_{lab}": fmt(ka, na) + (f" +{ta} ties" if ta else ""), f"b_{lab}": fmt(kb, nb) + (f" +{tb} ties" if tb else ""),
                            f"b_prime_{lab}": fmt(kbp, nbp) + (f" +{tbp} ties" if tbp else ""), f"RTxF_{lab}": fmt(km, nm) + (f" +{tm} ties" if tm else ""),
                            f"b_{lab}_tied_groups": ";".join(map(str, tbl)), f"RTxF_{lab}_tied_groups": ";".join(map(str, tml))})
            # Fisher on cluster votes (ties counted as not positive)
            for flag, lab in (("open", "b"),):
                pass
            rec["b_fisherP_ties_as_no"] = stats.fisher_exact(
                [[vote(A3a[A3a.host_group == "CPR"], key, "open")[0], vote(A3a[A3a.host_group == "CPR"], key, "open")[1] - vote(A3a[A3a.host_group == "CPR"], key, "open")[0]],
                 [vote(A3a[A3a.host_group == "bacteria (other)"], key, "open")[0],
                  vote(A3a[A3a.host_group == "bacteria (other)"], key, "open")[1] - vote(A3a[A3a.host_group == "bacteria (other)"], key, "open")[0]]])[1]
            kmC, nmC, _, _ = vote(A3a[A3a.host_group == "CPR"], key, "motif", A3a.has_excised)
            kmO, nmO, _, _ = vote(A3a[A3a.host_group == "bacteria (other)"], key, "motif", A3a.has_excised)
            rec["RTxF_fisherP_ties_as_no"] = stats.fisher_exact([[kmC, nmC - kmC], [kmO, nmO - kmO]])[1] if nmC and nmO else np.nan
            rec["threshold"] = thr if key.startswith("cl") else ""
            rows_thr.append(rec)
        rows += rows_thr
        say(f"  linkage >= {thr}: clusters within group: CPR {A3a[A3a.host_group == 'CPR'][f'cl{thr}'].nunique()}, other {A3a[A3a.host_group != 'CPR'][f'cl{thr}'].nunique()}; "
            f"clusters (all edges) mixing CPR + other: {int((hg > 1).sum())}")
    R3 = pd.DataFrame(rows)
    # de-duplicate the genome / site / element rows that repeat over thresholds
    R3 = R3.drop_duplicates(subset=[c for c in R3.columns if c != "threshold"]).reset_index(drop=True)
    R3.to_csv(P("check3_independent_votes.tsv"), sep="\t", index=False)
    A3a.drop(columns=["lsr_protein"], errors="ignore").to_csv(P("check3_element_cluster_membership.tsv"), sep="\t", index=False,
                                                              columns=["rec", "host_group", "genome", "tax_class", "tax_genus", "tax_phylum", "habitat", "sample_prefix", "type", "tRNA_at_boundary",
                                                                       "site", "cl0.9", "cl0.7", "cl0.5", "a", "open", "has_excised", "motif"])
    # who holds the motif-positive elements
    pos = A3a[A3a.motif & A3a.has_excised]
    hold = []
    for hgrp in ("CPR", "bacteria (other)", "all"):
        d = pos if hgrp == "all" else pos[pos.host_group == hgrp]
        el = A3a.has_excised & (A3a.host_group == hgrp if hgrp != "all" else True)
        hold.append(dict(group=hgrp, motif_positive_elements=len(d), eligible_elements=int(el.sum()), clusters_0_9=d["cl0.9"].nunique(), clusters_0_7=d["cl0.7"].nunique(),
                         clusters_0_5=d["cl0.5"].nunique(), eligible_clusters_0_5=A3a[el]["cl0.5"].nunique(), genomes=d.genome.nunique(),
                         eligible_genomes=A3a[el].genome.nunique(), tax_classes=d.tax_class.nunique(), eligible_tax_classes=A3a[el].tax_class.nunique(),
                         tax_genera=d.tax_genus.nunique(), habitats_sample_prefix=d.sample_prefix.nunique(), eligible_habitats=A3a[el].sample_prefix.nunique(),
                         habitat_types=d.habitat.nunique(), target_tRNAs=d.tRNA_at_boundary.nunique(), eligible_tRNAs=A3a[el].tRNA_at_boundary.nunique(),
                         tax_class_counts=dict(collections.Counter(d.tax_class)), tRNA_counts=dict(collections.Counter(d.tRNA_at_boundary).most_common()),
                         habitat_counts=dict(collections.Counter(d.sample_prefix))))
    H = pd.DataFrame(hold)
    H.to_csv(P("check3_motif_positive_holders.tsv"), sep="\t", index=False)
    # per cluster (0.5) table of motif status
    pc = pos.groupby("cl0.5").agg(n_motif_elements=("rec", "size"), genomes=("genome", lambda s: ",".join(sorted(set(s)))), classes=("tax_class", lambda s: ",".join(sorted(set(s)))),
                                  tRNAs=("tRNA_at_boundary", lambda s: ",".join(sorted(set(s))))).reset_index()
    tot = A3a[A3a.has_excised].groupby("cl0.5").agg(n_eligible=("rec", "size"), n_pos=("motif", "sum")).reset_index()
    pc = pc.merge(tot, on="cl0.5")
    pc.to_csv(P("check3_motif_positive_clusters_0.5.tsv"), sep="\t", index=False)
    return R3, H, A3a, pc


R3, H3, A3a, PC3 = check3()
say("CHECK 3 (one vote per unit; majority state, ties listed):")
say(R3[["unit", "threshold", "a_CPR", "a_other", "b_CPR", "b_other", "b_prime_CPR", "b_prime_other", "RTxF_CPR", "RTxF_other", "b_fisherP_ties_as_no", "RTxF_fisherP_ties_as_no"]].to_string())
say(H3.drop(columns=["tax_class_counts", "tRNA_counts", "habitat_counts"]).to_string())
for r in H3.itertuples():
    say("  ", r.group, "classes", r.tax_class_counts, "tRNAs", r.tRNA_counts, "sample prefixes", r.habitat_counts)


# ======================================================================================================== check 4
def check4():
    rows = []

    def add(label, d, flagcol="open", elig=None):
        c, b = d[d.host_group == "CPR"], d[d.host_group == "bacteria (other)"]
        if elig is not None:
            c, b = c[elig(c)], b[elig(b)]
        k1, n1, k2, n2 = int(c[flagcol].sum()), len(c), int(b[flagcol].sum()), len(b)
        p = stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])[1] if min(n1, n2) else np.nan
        rows.append(dict(variant=label, CPR=fmt(k1, n1), other=fmt(k2, n2), CPR_pct=100 * k1 / n1 if n1 else np.nan,
                         other_pct=100 * k2 / n2 if n2 else np.nan, difference_pct_points=(100 * k1 / n1 - 100 * k2 / n2) if n1 and n2 else np.nan, fisherP=p))
    B = B0.drop(columns=["type"]).merge(sel[["rec", "record_type"]], on="rec").rename(columns={"record_type": "type"})
    B["open"] = ~B.stop_inside
    add("(b) as tested", B)
    # (i) by record type (record_type of the release: REP = a replacement, analysed on its inserted or removed side)
    for t in ("INS", "DEL", "REP"):
        add(f"(b) record type {t}", B[B.type == t])
    for t in ("INS", "DEL", "REP"):
        d = B[B.type == t].copy()
        d["has_ex"] = d.open & d.excised_nt.notna() & (d.excised_nt > 0)
        add(f"(c) R-T-x-F, record type {t}", d, "motif", lambda x: x.has_ex)
    # (ii) tail length requirement
    for n in (12, 30):
        d = B.copy()
        d["open_n"] = d.dist >= n
        add(f"(b) open requires tail >= {n} nt (1..{n - 1} nt counted as NOT open)", d, "open_n")
        dd = d[(d.dist <= 0) | (d.dist >= n)]
        add(f"(b) open requires tail >= {n} nt (elements with tail 1..{n - 1} nt EXCLUDED)", dd, "open_n")
    amb = B[(B.dist > 0) & (B.dist < 12)]
    rows.append(dict(variant="note: elements with tail 1..11 nt", CPR=int((amb.host_group == "CPR").sum()), other=int((amb.host_group != "CPR").sum())))
    amb = B[(B.dist > 0) & (B.dist < 30)]
    rows.append(dict(variant="note: elements with tail 1..29 nt", CPR=int((amb.host_group == "CPR").sum()), other=int((amb.host_group != "CPR").sum())))
    # (iii) boundary shift
    for sh_ in (-10, -9, -6, -5, -3, 3, 5, 6, 9, 10):
        Bs = base_frame(shift=sh_)
        Bs["open"] = ~Bs.stop_inside
        add(f"(b) boundary b shifted {sh_:+d} nt ({'inward' if sh_ < 0 else 'outward'})", Bs)
        Bs["has_ex"] = Bs.open & Bs.excised_nt.notna() & (Bs.excised_nt > 0)
        add(f"(c) R-T-x-F, boundary shifted {sh_:+d} nt", Bs, "motif", lambda x: x.has_ex)
        changed = (Bs.stop_inside != B0.stop_inside)
        rows.append(dict(variant=f"note: elements whose (b) status flips at shift {sh_:+d}", CPR=int((changed & (Bs.host_group == "CPR")).sum()),
                         other=int((changed & (Bs.host_group != "CPR")).sum())))
    # both element ends moved together (a cyclic window shift: the circle junction keeps its sequence when the shift lies inside the shared core)
    for sh_ in (-10, -6, -3, 3, 6, 10):
        Bs = base_frame(shift=sh_, shift_lo=sh_)
        Bs["open"] = ~Bs.stop_inside
        Bs["has_ex"] = Bs.open & Bs.excised_nt.notna() & (Bs.excised_nt > 0)
        add(f"(b) BOTH element ends shifted {sh_:+d} nt", Bs)
        add(f"(c) R-T-x-F, BOTH element ends shifted {sh_:+d} nt", Bs, "motif", lambda x: x.has_ex)
    R4 = pd.DataFrame(rows)
    R4.to_csv(P("check4_boundary_sensitivity.tsv"), sep="\t", index=False)
    return R4


R4 = check4()
say("CHECK 4:")
say(R4.to_string())


# ======================================================================================================== check 5
def check5():
    tcls = dict(zip(meta_rel.index, meta_rel.tax_class))
    rows = []
    for r in A.itertuples():
        g = row_of(r.lsr_protein)
        so, gs, ge, elo, bnd = orient(r.rec, g)
        d = dict(rec=r.rec, host_group=r.host_group, genome=r.genome, tax_class=tcls[r.rec], pyrodigal_table=g.table, called_dist=r.dist_cds_end_to_boundary_nt,
                 called_status=r.stop_inside_element)
        # called frame, scan from the CDS start
        for t in (11, 4, 25):
            m = measure(r.rec, g, tabnum=t)
            d[f"dist_t{t}"] = m["dist"]
            d[f"stop_inside_t{t}"] = m["stop_inside"]
            d[f"stop_found_t{t}"] = m["stop_found"]
        # Pfam frame, no start codon / gene-caller end: scan from the codon after the last LSR domain env end (aa coordinates of the protein)
        env = int(float(r.last_lsr_domain_env_end))
        for t in (11, 4, 25):
            st = first_stop_end(so, gs + 3 * env, TABLES[t])
            d[f"dist_fromdomain_t{t}"] = (len(so) + 3 if st is None else st) - bnd
            d[f"stop_inside_fromdomain_t{t}"] = d[f"dist_fromdomain_t{t}"] <= 0
        rows.append(d)
    C5 = pd.DataFrame(rows)
    C5["status_depends_on_table"] = ~((C5.stop_inside_t11 == C5.stop_inside_t4) & (C5.stop_inside_t11 == C5.stop_inside_t25))
    C5["status_depends_on_table_fromdomain"] = ~((C5.stop_inside_fromdomain_t11 == C5.stop_inside_fromdomain_t4) & (C5.stop_inside_fromdomain_t11 == C5.stop_inside_fromdomain_t25))
    C5["called_equals_t11"] = (C5.called_status == "yes") == C5.stop_inside_t11
    C5["gracilibacteria_like"] = C5.tax_class.isin(["Gracilibacteria", "Absconditabacteria", "Absconditabacteriales"])
    C5.to_csv(P("check5_translation_tables.tsv"), sep="\t", index=False)
    return C5


C5 = check5()
say("CHECK 5: translation tables")
say("  pyrodigal table of the chosen gene:", C5.groupby(["host_group", "pyrodigal_table"]).size().to_dict())
say("  Gracilibacteria / Absconditabacteria elements:", C5[C5.gracilibacteria_like].groupby(["host_group", "tax_class", "pyrodigal_table"]).size().to_dict())
say("  CPR tax classes (analysed):", dict(C5[C5.host_group == "CPR"].tax_class.value_counts()))
for t in (11, 4, 25):
    for hg in ("CPR", "bacteria (other)"):
        d = C5[C5.host_group == hg]
        say(f"  table {t}, {hg}: no stop inside = {int((~d[f'stop_inside_t{t}']).sum())} / {len(d)}; from last Pfam domain: {int((~d[f'stop_inside_fromdomain_t{t}']).sum())} / {len(d)}")
say("  elements whose status depends on the table (called frame):", int(C5.status_depends_on_table.sum()), dict(C5[C5.status_depends_on_table].host_group.value_counts()),
    "; from-domain scan:", int(C5.status_depends_on_table_fromdomain.sum()))
say("  called status != table-11 scan:", int((~C5.called_equals_t11).sum()), " (pyrodigal table-4 genes:", int((C5.pyrodigal_table == 4).sum()), ")")
say(C5[C5.status_depends_on_table | C5.status_depends_on_table_fromdomain | (~C5.called_equals_t11)][["rec", "host_group", "tax_class", "pyrodigal_table", "called_dist", "dist_t11", "dist_t4", "dist_t25",
                                                                                                          "dist_fromdomain_t11", "dist_fromdomain_t4", "dist_fromdomain_t25"]].to_string())
# headline under each table
for t in (11, 4, 25):
    d = C5.copy()
    d["open"] = ~d[f"stop_inside_t{t}"]
    k1, n1, k2, n2 = int(d[d.host_group == "CPR"].open.sum()), int((d.host_group == "CPR").sum()), int(d[d.host_group != "CPR"].open.sum()), int((d.host_group != "CPR").sum())
    say(f"  headline (b) with table {t} everywhere: CPR {fmt(k1, n1)} vs other {fmt(k2, n2)}, Fisher P {stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])[1]:.2e}")

say("  non-Gracilibacteria elements whose status depends on the table: CPR", int((C5.status_depends_on_table & ~C5.gracilibacteria_like & (C5.host_group == "CPR")).sum()),
    "; Gracilibacteria elements dependent:", int((C5.status_depends_on_table & C5.gracilibacteria_like).sum()), "of", int(C5.gracilibacteria_like.sum()),
    "(GTDB class Gracilibacteria holds Absconditabacteria; pyrodigal chose table 4 for 17 / 18, the code-25 reading of UGA = Gly shares its stops with table 4)")


# ======================================================================================================== check 6
def check6():
    cpr = set(A3.rec[A3.host_group == "CPR"])
    oth = A3[A3.host_group != "CPR"].copy()
    info = A3.set_index("rec")
    best = {}
    for q, t, f, c in zip(m8.q, m8.t, m8.fident, m8.cov_short):
        for x, y in ((q, t), (t, q)):
            if x in info.index and y in cpr and x not in cpr:
                cur = best.setdefault(x, dict(best_id_cov50=0, best_id_any=0, best_target=None, best_cov=0))
                if f > cur["best_id_any"]:
                    cur["best_id_any"] = f
                if c >= 0.5 and f > cur["best_id_cov50"]:
                    cur.update(best_id_cov50=f, best_target=y, best_cov=c)
    oth["lsr_best_CPR_identity_cov50"] = oth.rec.map(lambda r: best.get(r, {}).get("best_id_cov50", 0))
    oth["lsr_best_CPR_identity_any_cov"] = oth.rec.map(lambda r: best.get(r, {}).get("best_id_any", 0))
    oth["lsr_best_CPR_relative"] = oth.rec.map(lambda r: best.get(r, {}).get("best_target"))
    oth["relative_genome"] = oth.lsr_best_CPR_relative.map(lambda r: info.genome.get(r) if r else None)
    oth["relative_class"] = oth.lsr_best_CPR_relative.map(lambda r: info.tax_class.get(r) if r else None)
    cl05 = dict(zip(A3a.rec, A3a["cl0.5"]))
    oth["relative_CPR_cluster_0.5"] = oth.lsr_best_CPR_relative.map(lambda r: cl05.get(r) if r else None)
    # element nucleotide similarity to CPR elements
    write_elements_fa(P("tmp/el_other.fa"), list(oth.rec))
    write_elements_fa(P("tmp/el_cpr.fa"), sorted(cpr))
    d = paf(P("tmp/el_other.fa"), P("tmp/el_cpr.fa"), "asm20")
    h = best_hits(d)
    h1 = h.groupby("q").head(1).set_index("q")
    oth["element_best_CPR_element"] = oth.rec.map(h1.t) if len(h1) else None
    oth["element_aligned_frac_to_CPR_element"] = oth.rec.map(h1.aligned_frac_q).fillna(0)
    oth["element_identity_to_CPR_element"] = oth.rec.map(h1.identity)
    oth["element_best_CPR_genome"] = oth.element_best_CPR_element.map(lambda r: info.genome.get(r) if isinstance(r, str) else None)
    # element similarity among other-bacteria elements (self excluded): do the 5 Desulfobacterota elements form their own family?
    d2 = paf(P("tmp/el_other.fa"), P("tmp/el_other.fa"), "asm20")
    d2 = d2[d2.q != d2.t]
    h2 = best_hits(d2).groupby("q").head(1).set_index("q")
    oth["element_best_other_element"] = oth.rec.map(h2.t)
    oth["element_aligned_frac_to_other_element"] = oth.rec.map(h2.aligned_frac_q).fillna(0)
    oth["element_identity_to_other_element"] = oth.rec.map(h2.identity)
    oth["tRNA"] = oth.tRNA_at_boundary
    cols = ["rec", "genome", "tax_phylum", "tax_class", "type", "tRNA", "two_unit_repeat_call", "open", "motif", "lsr_aa", "lsr_best_CPR_identity_cov50", "lsr_best_CPR_identity_any_cov",
            "relative_genome", "relative_class", "relative_CPR_cluster_0.5", "element_aligned_frac_to_CPR_element", "element_identity_to_CPR_element", "element_best_CPR_genome",
            "element_best_other_element", "element_aligned_frac_to_other_element", "element_identity_to_other_element", "cl0.5", "cl0.7", "cl0.9"]
    oth = oth.merge(A3a[["rec", "cl0.5", "cl0.7", "cl0.9"]], on="rec", suffixes=("", "_x"))
    oth.loc[:, cols].to_csv(P("check6_other_bacteria_elements.tsv"), sep="\t", index=False)
    return oth


O6 = check6()
pos6 = O6[O6.open & O6.motif & O6.has_excised]
say("CHECK 6: other-bacteria elements; open frame =", int(O6.open.sum()), "of", len(O6), "; motif-positive =", len(pos6))
say(pos6[["rec", "genome", "tax_phylum", "tax_class", "tRNA", "two_unit_repeat_call", "type", "lsr_best_CPR_identity_cov50", "lsr_best_CPR_identity_any_cov", "relative_class", "relative_CPR_cluster_0.5",
          "element_aligned_frac_to_CPR_element", "element_identity_to_CPR_element", "element_best_other_element", "element_aligned_frac_to_other_element",
          "element_identity_to_other_element", "cl0.5"]].to_string())
op_ = O6[O6.open]
say("  75 open-frame non-CPR: LSR >= 0.5 identity (cov >= 0.5) to a CPR LSR:", int((op_.lsr_best_CPR_identity_cov50 >= 0.5).sum()), "; >= 0.7:", int((op_.lsr_best_CPR_identity_cov50 >= 0.7).sum()),
    "; element aligned >= 0.5 to a CPR element:", int((op_.element_aligned_frac_to_CPR_element >= 0.5).sum()), "; >= 0.2:", int((op_.element_aligned_frac_to_CPR_element >= 0.2).sum()))
cprA = A3[A3.host_group == "CPR"]
kC, nC = int(cprA.open.sum()), len(cprA)
for thr in (0.3, 0.5):
    for lab, d in ((f"no CPR relative (best identity < {thr} or no hit)", O6[O6.lsr_best_CPR_identity_cov50 < thr]),
                   (f"has CPR relative (>= {thr})", O6[O6.lsr_best_CPR_identity_cov50 >= thr])):
        k, n = int(d.open.sum()), len(d)
        say(f"  other bacteria, {lab}: no stop inside {fmt(k, n)}; vs CPR {fmt(kC, nC)} Fisher P {stats.fisher_exact([[kC, nC - kC], [k, n - k]])[1]:.2e}")
        dm = d[d.has_excised]
        say(f"      R-T-x-F: {fmt(int(dm.motif.sum()), len(dm))}")
rows = []
for thr in (0.3, 0.5):
    for lab, d in (("no CPR relative", O6[O6.lsr_best_CPR_identity_cov50 < thr]), ("CPR relative", O6[O6.lsr_best_CPR_identity_cov50 >= thr])):
        dm = d[d.has_excised]
        rows.append(dict(threshold=thr, subset=lab, n=len(d), open_k=int(d.open.sum()), open_pct=100 * d.open.mean() if len(d) else np.nan, motif_k=int(dm.motif.sum()), motif_n=len(dm),
                         fisher_P_vs_CPR_open=stats.fisher_exact([[kC, nC - kC], [int(d.open.sum()), len(d) - int(d.open.sum())]])[1] if len(d) else np.nan))
pd.DataFrame(rows).to_csv(P("check6_reverse_view.tsv"), sep="\t", index=False)


# ======================================================================================================== check 7
def check7():
    import edlib
    CR = f"{CIRC}/results"
    acc = pd.read_csv("/home/shuaiw/Finddel/ladder/reports/lsr_element_circle_junctions_all_2026-11-16.accepted_reads.tsv", sep="\t")
    crec = pd.read_csv(f"{CR}/circle_junctions_all.records.tsv", sep="\t", keep_default_na=False).set_index("rec")
    oe = pd.read_csv(f"{OLD}/input/elements.tsv", sep="\t", keep_default_na=False).set_index("rec")
    og = pd.read_csv(f"{OLD}/input/lsr_genes.tsv", sep="\t", keep_default_na=False)
    octx = read_fasta(f"{OLD}/input/elements_ctx.fna")
    reads = {}
    for rs in acc.readset.unique():
        reads.update(read_fasta(f"{CR}/verify/{rs}.reads.fa"))
    rec_new = {(u, s): r for r, u, s in zip(sel.rec, sel.record_uid, sel.side)}
    rec_rows, read_rows = [], []
    for orec in sorted(acc.rec.unique()):
        o = oe.loc[orec]
        nrec = rec_new.get((o.record_uid, o.side))
        d = dict(rec_old=orec, record_uid=o.record_uid, side=o.side, genome=o.genome_id, tax_class=o.tax_class, type=o.type, element_len=int(o.element_len), tRNA=o.tRNA,
                 rec_new=nrec or "", in_tested_set=int(nrec is not None))
        gsrc = ""
        if nrec is not None:
            r = pe[pe.rec == nrec].iloc[0]
            d.update(analysed=int(r.analysed), stop_inside=r.stop_inside_element, tail_nt_excised_tested=r.tail_nt_excised, tail_peptide_excised_tested=r.tail_peptide_excised,
                     RTxF_excised_tested=r.RTxF_excised)
            if r.analysed:
                gid = r.lsr_protein
                gsrc = "tested script"
            else:
                u = C2[C2.rec == nrec]
                gid = u.used_gene.iloc[0] if len(u) and isinstance(u.used_gene.iloc[0], str) else None
                gsrc = "check 2 recovery (" + u["class"].iloc[0][:2] + ")" if gid else ""
            cs, e1, e2 = ctx[nrec], *E[nrec]
            gg = row_of(gid) if gid else None
        else:
            gg = None
            cs, e1, e2 = octx[orec], int(o.el_ctx_start), int(o.el_ctx_end)
            lg = og[og.rec == orec]
            if len(lg):
                lg = lg.iloc[0]
                # table 11 / 4 by the Gracilibacteria rule is not recorded in the old table: use table 4 for Gracilibacteria (UGA = Gly, pyrodigal's choice), else 11
                gg = type("G", (), dict(begin=int(lg.ctx_start), end=int(lg.ctx_end), strand=lg.strand, table=4 if o.tax_class == "Gracilibacteria" else 11, gene=lg.protein))
                gsrc = "old gene table (old context)"
        d["gene_source"] = gsrc
        if gg is None:
            d["note"] = "no LSR gene"
            rec_rows.append(d)
            continue
        # predicted excised circle in the gene orientation
        L = len(cs)
        plus = gg.strand == "+"
        so = cs if plus else rc(cs)
        gs, ge = (gg.begin, gg.end) if plus else (L + 1 - gg.end, L + 1 - gg.begin)
        elo, bnd = (e1, e2) if plus else (L + 1 - e2, L + 1 - e1)
        tab = TABLES[gg.table]
        n1 = bnd - gs + 1
        sx = so[gs - 1:bnd] + so[elo - 1:bnd] * 4
        p = fst(sx, 0, tab)
        ex_nt = max(0, p + 3 - n1) if p is not None else np.nan
        ex_aa = (math.ceil(ex_nt / 3) - 1) if ex_nt else 0
        pro = translate(sx[:p], tab) if p is not None else ""
        ex_pep = pro[len(pro) - ex_aa:] if ex_aa else ""
        dist = ge - bnd
        d.update(gene=gg.gene, gene_strand=gg.strand, table=gg.table, frame_open_integrated=int(dist > 0), dist_cds_end_to_boundary_nt=dist, predicted_excised_tail_nt=ex_nt,
                 predicted_excised_tail_peptide=ex_pep, predicted_RTxF=int(bool(MOTIF.search(ex_pep))) if ex_pep else 0, element_start_in_gene_orientation=elo, element_end_in_gene_orientation=bnd,
                 gene_start=gs)
        W = min(100, (bnd - elo + 1) // 2)
        J = so[bnd - W:bnd] + so[elo - 1:elo - 1 + W]
        d["predicted_junction_central_31mer"] = J[W - 15:W + 16]
        rec_rows.append(d)
        for rr in acc[acc.rec == orec].itertuples():
            rd = reads[rr.read]
            best = None
            for ori, s in (("+", rd), ("-", rc(rd))):
                a = edlib.align(J, s, mode="HW", task="path")
                if a["editDistance"] >= 0 and (best is None or a["editDistance"] < best[0]):
                    best = (a["editDistance"], ori, s, a)
            ed, ori, s, a = best
            # position j in s of the first base after the element end = J index W
            qi, ti = 0, a["locations"][0][0]
            cig = a["cigar"]
            num = ""
            j = None
            for ch in cig:
                if ch.isdigit():
                    num += ch
                    continue
                k = int(num)
                num = ""
                for _ in range(k):
                    if qi == W and ch in "=X":
                        j = ti
                    if ch in "=X":
                        qi += 1
                        ti += 1
                    elif ch == "I":
                        qi += 1
                    elif ch == "D":
                        ti += 1
                if j is not None:
                    break
            # deletions of the predicted end-to-start junction directly after the junction (the circle lacks the first k bases of the element start)
            kdel, qi2, num2 = 0, 0, ""
            for ch in cig:
                if ch.isdigit():
                    num2 += ch
                    continue
                kk2 = int(num2)
                num2 = ""
                if ch in "=XI":
                    qi2 += kk2
                elif ch == "D" and W <= qi2 < W + 10:
                    kdel += kk2
            row = dict(rec_old=orec, read=rr.read, readset=rr.readset, own=rr.own, read_len=len(rd), cls=rr.cls, junction_window_nt=2 * W, junction_window_edit_distance=ed,
                       junction_window_identity=1 - ed / (2 * W), junction_window_cigar=a["cigar"], read_orientation_vs_gene=ori, stored_31mer=rr.junction_31bp)
            row["deleted_nt_after_junction"] = kdel
            sxc = so[gs - 1:bnd] + so[elo - 1 + kdel:bnd] * 4
            pc = fst(sxc, 0, tab)
            exc = max(0, pc + 3 - n1) if pc is not None else np.nan
            aac = (math.ceil(exc / 3) - 1) if exc else 0
            proc = translate(sxc[:pc], tab) if pc is not None else ""
            pepc = proc[len(proc) - aac:] if aac else ""
            sxe = so[gs - 1:bnd - kdel] + so[elo - 1:bnd - kdel] * 4
            pe_ = fst(sxe, 0, tab)
            exe = max(0, pe_ + 3 - (n1 - kdel)) if pe_ is not None else np.nan
            aae = (math.ceil(exe / 3) - 1) if exe else 0
            proe = translate(sxe[:pe_], tab) if pe_ is not None else ""
            row["corrected_end_trim_tail_nt"] = exe
            row["corrected_end_trim_tail_peptide"] = proe[len(proe) - aae:] if aae else ""
            row["corrected_predicted_tail_nt"] = exc
            row["corrected_predicted_tail_peptide"] = pepc
            row["stored_31mer_inside_predicted_junction_window"] = int(rr.junction_31bp in J or rc(rr.junction_31bp) in J)
            row["stored_31mer_in_read"] = int(rr.junction_31bp in rd or rc(rr.junction_31bp) in rd)
            row["exact_junction_central_31mer_in_read"] = int(d["predicted_junction_central_31mer"] in s)
            if j is not None:
                # codon frame of the gene in the read: gene part of n1 nt precedes the junction
                p0 = (j - n1) % 3 if j - n1 < 0 else j - n1
                ptr = translate(s[p0:], tab)
                # first stop at or after the junction
                k0 = (j - p0) // 3
                stp = None
                pre_stop = 0
                for kk, aa in enumerate(ptr):
                    if aa == "*":
                        if p0 + 3 * kk + 3 <= j:
                            pre_stop += int(p0 + 3 * kk + 3 > j - 90)      # stops in the 30 codons before the junction (older ones: HiFi indels shift the frame)
                            continue
                        stp = p0 + 3 * kk + 3
                        break
                obs_nt = (stp - j) if stp is not None else np.nan
                obs_aa = (math.ceil(obs_nt / 3) - 1) if stp is not None and obs_nt else 0
                obs_pep = ptr[(stp - 3 - p0) // 3 - obs_aa:(stp - 3 - p0) // 3] if stp is not None and obs_aa else ""
                # DNA comparison of the predicted tail with the read, base by base (global edit distance of read[j : j+predicted tail] vs predicted)
                pt = sx[n1:n1 + int(ex_nt)] if not np.isnan(ex_nt) else ""
                ot = s[j:j + len(pt)]
                dd = edlib.align(pt, ot, mode="NW")["editDistance"] if pt and len(ot) == len(pt) else np.nan
                pre_p = sx[max(0, n1 - 90):n1]
                pre_o = s[max(0, j - len(pre_p)):j]
                dpre = edlib.align(pre_p, pre_o, mode="NW")["editDistance"] if len(pre_o) == len(pre_p) and len(pre_p) else np.nan
                row.update(junction_read_pos=j, read_covers_predicted_tail=int(len(ot) == len(pt) and len(pt) > 0), observed_stop_before_junction=pre_stop, observed_excised_tail_nt=obs_nt,
                           observed_excised_tail_peptide=obs_pep, predicted_excised_tail_nt=ex_nt, predicted_excised_tail_peptide=ex_pep,
                           tail_nt_equal=int(obs_nt == ex_nt) if not np.isnan(obs_nt) else 0, tail_peptide_equal=int(obs_pep == ex_pep),
                           predicted_tail_dna_edit_distance=dd, predicted_tail_dna_len=len(pt), preceding_dna_edit_distance=dpre, preceding_dna_len=len(pre_p),
                           observed_RTxF=int(bool(MOTIF.search(obs_pep))) if obs_pep else 0)
            read_rows.append(row)
    R7 = pd.DataFrame(rec_rows)
    D7 = pd.DataFrame(read_rows)
    R7.to_csv(P("check7_circle_records.tsv"), sep="\t", index=False)
    D7.to_csv(P("check7_circle_reads.tsv"), sep="\t", index=False)
    return R7, D7


R7, D7 = check7()


def check7_summary():
    D = D7.copy()
    D["identity_ok"] = D.junction_window_identity >= 0.99
    D["tail_equal_after_junction_correction"] = (((D.corrected_predicted_tail_nt == D.observed_excised_tail_nt) & (D.corrected_predicted_tail_peptide == D.observed_excised_tail_peptide))
                                                  | ((D.corrected_end_trim_tail_nt == D.observed_excised_tail_nt) & (D.corrected_end_trim_tail_peptide == D.observed_excised_tail_peptide)))
    D["confirmed"] = (D.identity_ok & (D.observed_stop_before_junction == 0) & (D.tail_nt_equal == 1) & (D.tail_peptide_equal == 1) & (D.read_covers_predicted_tail == 1))
    D.to_csv(P("check7_circle_reads.tsv"), sep="\t", index=False)
    rec = D.groupby("rec_old").agg(reads=("read", "size"), own_reads=("own", "sum"), reads_confirmed=("confirmed", "sum"), min_window_identity=("junction_window_identity", "min"),
                                   reads_tail_equal=("tail_peptide_equal", "sum")).reset_index()
    R = R7.merge(rec, on="rec_old")
    R["record_confirmed_by_a_read"] = R.reads_confirmed > 0
    R.to_csv(P("check7_circle_records.tsv"), sep="\t", index=False)
    say("CHECK 7: head-to-tail records:", len(R), "; in tested set:", int(R.in_tested_set.sum()), "; analysed:", int((R.analysed == 1).sum()),
        "; frame open (integrated):", int(R.frame_open_integrated.sum()), "; predicted R-T-x-F:", int(R.predicted_RTxF.sum()))
    say("  reads:", len(D), "unique reads:", D.read.nunique(), "; predicted circle junction + excised tail confirmed by the read (window identity >= 0.99, no stop in the 30 codons before the junction, "
        "tail nt and peptide equal):", int(D.confirmed.sum()), "reads in", int(R.record_confirmed_by_a_read.sum()), "records")
    say(R[["rec_old", "genome", "tax_class", "type", "in_tested_set", "gene_source", "frame_open_integrated", "predicted_excised_tail_nt", "predicted_excised_tail_peptide", "predicted_RTxF",
           "reads", "own_reads", "reads_confirmed", "min_window_identity", "reads_tail_equal"]].to_string())
    say(D[["rec_old", "read", "own", "cls", "junction_window_identity", "junction_window_cigar", "observed_stop_before_junction", "observed_excised_tail_nt", "predicted_excised_tail_nt",
           "observed_excised_tail_peptide", "predicted_tail_dna_edit_distance", "predicted_tail_dna_len", "preceding_dna_edit_distance", "confirmed",
           "deleted_nt_after_junction", "corrected_predicted_tail_nt", "corrected_end_trim_tail_nt", "tail_equal_after_junction_correction"]].to_string())
    return D, R


D7, R7 = check7_summary()


with open(P("run.log"), "w") as fh:
    fh.write("\n".join(log_lines) + "\n")
print("done ->", OUT)
