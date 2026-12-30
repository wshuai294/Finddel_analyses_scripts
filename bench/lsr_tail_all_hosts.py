#!/usr/bin/env python
"""LSR gene 3' end / excised-circle tail for ALL LSR elements of CPR and of bacteria (other) (shuai 2026-11-21).

The CPR analysis (bench/lsr_stop_vs_trna.py, bench/lsr_tail_conservation.py, 74 CPR elements with a called LSR-unit
inverted repeat) found: the LSR reading frame has no stop codon inside the element, it runs past the element end
(host-encoded integrated tail), and in the excised circle (element end joined to element start) it stops in the other
element end (conserved tail). This script makes the missing control: the SAME measurements, one pipeline and the same
rules for every LSR element of the paper figure (bench/figures/paper_final/fig3_cpr_indels/source_data/fig3_elements.csv:
mobility_gene == LSR, element_rep == 1, counted == 1, host_group CPR (271) or bacteria (other) (263)).
The inverted-repeat calls (fig3_panel_e_inverted_repeat_elements.csv) define NOTHING; they are an annotation column.

Pipeline (one pass, both groups):
  1  contexts: element + <= 5 kb flank on both sides = context.fna of the release sides folder
     (release/indel_mobility_gene_2026-11-20_sides, the folder family that built the older R/input too; INS: element
     sequence assembled in the record; DEL / REP: the removed sequence), the record is keyed by (record_uid, side).
  2  genes: pyrodigal meta on every context (stage run in the finddel env, this script calls itself), translation
     table of the gene as called (11, or 4 for TGA = W); hmmsearch --cut_ga of Pfam 36 Resolvase / Recombinase /
     Zn_ribbon_recom; LSR gene = Resolvase and (Recombinase or Zn_ribbon_recom) and overlapping the element. Several:
     the one whose 3' end is closest (|dist|) to the element end its reading direction points to; n_lsr_genes recorded.
  3  per element, oriented so the gene reads 5'->3' toward the boundary B (B = element end on the side the gene reads
     to; b = last element base on that side in oriented coordinates):
       dist_cds_end_to_boundary_nt = 3' end of the CDS (stop codon included) - b: negative = stop inside the element by
         that many nt, 0 = the stop codon ends on b, positive = overhang beyond b;
       stop_inside_element = dist <= 0;  lsr_reads_outward = the CDS 3' end is nearer to B than to the opposite
         element end;  tail_nt = max(0, dist);
       integrated tail peptide = codons with a base beyond b, stop excluded: ceil(tail_nt/3) - 1 aa; in-element aa =
         protein aa - tail aa;
       excised circle: oriented ctx[gene start .. b] + element[elo .. b] x 4; first in-frame stop; tail nt = nt beyond b to
         the end of the stop codon; peptide as above (OLD definition, identical to lsr_tail_conservation.py);
       aa from the end of the last LSR Pfam domain (env end of the three models) to the boundary = in-element aa - env end;
       tRNA: aragorn -t -gcbact -w and tRNAscan-SE -B on the contexts; the call nearest to B (ties: tRNAscan-SE first;
         aragorn contributes its nearest call only), "at the boundary" when <= 25 nt away; antisense = strand differs from
         the LSR; where = stop codon inside the tRNA / straddles its 5' end / ORF runs through the whole tRNA and beyond
         (only for tail_nt > 0 and a tRNA at the boundary), else no tRNA / stop inside the element;
       R-T-x-F = regex RT.F in the excised tail peptide and in the integrated tail peptide.
  4  consistency with the 74 old elements (old per_element.tsv matched through record_uid).
  5  comparison CPR vs bacteria (other), subsets, Fisher exact (scipy), permutation of the host-group label over
     genomes (10,000, seed 1, proportions only), pair analysis (mmseqs easy-search of the analysed LSR proteins, identity
     = fident max of both directions, >= 0.7 within a host group; peptide identity = Biopython global BLOSUM62 open -10
     extend -0.5, identity over the shorter peptide; tails of both elements >= 10 aa) with and without one element per
     genome-and-tRNA-site.
All coordinates 1-based closed. Gene calls only (pyrodigal), no expression data; the circle is predicted; element
boundaries are Finddel placements that can shift by the length of the shared core (2 to 10 bp).

Usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/lsr_tail_all_hosts.py [threads]
Output: /groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-21_tail_all_hosts/
"""
import sys

OUT = "/groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-21_tail_all_hosts"
SIDES = "/groups/banfield/projects/multienv/findel/release/indel_mobility_gene_2026-11-20_sides"
FINDDEL_PY = "/home/shuaiw/miniconda3/envs/finddel/bin/python"


# ------------------------------------------------------------------------------------------ stage: genes (finddel env)
def stage_genes(ctx_fa, out_tsv):
    import pyrodigal
    gf = pyrodigal.GeneFinder(meta=True)
    name, seq = None, []
    recs = []
    for line in open(ctx_fa):
        if line[0] == ">":
            if name:
                recs.append((name, "".join(seq)))
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    recs.append((name, "".join(seq)))
    with open(out_tsv, "w") as o:
        o.write("rec\tgene\tbegin\tend\tstrand\tpartial_begin\tpartial_end\ttable\tprotein\n")
        for rec, s in recs:
            for i, g in enumerate(gf.find_genes(s.encode()), 1):
                prot = g.translate().rstrip("*")
                o.write(f"{rec}\t{rec}_g{i:03d}\t{g.begin}\t{g.end}\t{'+' if g.strand == 1 else '-'}\t"
                        f"{int(g.partial_begin)}\t{int(g.partial_end)}\t{g.translation_table}\t{prot}\n")


if len(sys.argv) > 1 and sys.argv[1] == "--genes":
    stage_genes(sys.argv[2], sys.argv[3])
    sys.exit(0)

import math
import os
import re
import subprocess
from itertools import combinations

import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner, substitution_matrices
from scipy import stats

THREADS = int(sys.argv[1]) if len(sys.argv) > 1 else 8
FIG = "/home/shuaiw/Finddel/bench/figures/paper_final/fig3_cpr_indels/source_data"
R_OLD = "/groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
BAKTA = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
MMSEQS = "/shared/software/bin/mmseqs"
EXCLUDED = ("asthma_", "pozobravo_1", "RES_22_07_11_W2_D1_B_MG_PACBIO")
os.makedirs(OUT + "/tmp", exist_ok=True)
P = lambda f: os.path.join(OUT, f)
COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON11 = {a + b + c: AAS[i] for i, (a, b, c) in enumerate((x, y, z) for x in BASES for y in BASES for z in BASES)}
CODON4 = dict(CODON11, TGA="W")
LSR_DOMS = ("Resolvase", "Recombinase", "Zn_ribbon_recom")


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


def run(cmd):
    subprocess.run(cmd, shell=True, check=True)


# ------------------------------------------------------------------------------------------ 1 element set + contexts
fig = pd.read_csv(f"{FIG}/fig3_elements.csv")
ir = pd.read_csv(f"{FIG}/fig3_panel_e_inverted_repeat_elements.csv")[["element", "record_uid", "two_inverted_repeats"]]
fig = fig.merge(ir, on=["element", "record_uid"], how="left", validate="m:1")
sel = fig[(fig.mobility_gene == "LSR") & (fig.element_rep == 1) & (fig.counted == 1)
          & fig.host_group.isin(["CPR", "bacteria (other)"])].copy()
sel = sel[~sel.genome_id.str.startswith(EXCLUDED) & ~sel.record_uid.str.startswith(EXCLUDED)]
print("elements:", sel.host_group.value_counts().to_dict())
assert (sel.host_group == "CPR").sum() == 271 and (sel.host_group == "bacteria (other)").sum() == 263, "element counts differ"
recs = pd.read_csv(f"{SIDES}/records.tsv", sep="\t", usecols=["rec", "record_uid", "side"])
meta = pd.read_csv(f"{SIDES}/context_meta.tsv", sep="\t").set_index("rec")
sel = sel.merge(recs, on=["record_uid", "side"], how="left", validate="1:1")
assert sel.rec.notna().all()
sel = sel.sort_values("rec").reset_index(drop=True)
ctx = read_fasta(f"{SIDES}/context.fna", set(sel.rec))
assert len(ctx) == len(sel)
E = {}
with open(P("ctx.fna"), "w") as fh:
    for r in sel.itertuples():
        lf, rf, el = int(meta.loc[r.rec, "left_flank"]), int(meta.loc[r.rec, "right_flank"]), int(meta.loc[r.rec, "element_len"])
        assert len(ctx[r.rec]) == lf + el + rf, r.rec
        E[r.rec] = (lf + 1, lf + el)
        fh.write(f">{r.rec}\n{ctx[r.rec]}\n")
sel.to_csv(P("elements_selected.tsv"), sep="\t", index=False)

# ------------------------------------------------------------------------------------------ 2 genes + Pfam
if not os.path.exists(P("genes.tsv")):
    run(f"{FINDDEL_PY} {os.path.abspath(__file__)} --genes {P('ctx.fna')} {P('genes.tsv')}")
genes = pd.read_csv(P("genes.tsv"), sep="\t", keep_default_na=False)
genes[["begin", "end", "partial_begin", "partial_end", "table"]] = genes[["begin", "end", "partial_begin", "partial_end", "table"]].astype(int)
with open(P("proteins.faa"), "w") as fh:
    for g in genes.itertuples():
        fh.write(f">{g.gene}\n{g.protein}\n")
if not os.path.exists(P("lsr3.hmm")):
    buf, ok = [], False
    with open(P("lsr3.hmm"), "w") as o:
        for line in open(PFAM):
            buf.append(line)
            if line.startswith("NAME  "):
                ok = line.split()[1] in LSR_DOMS
            if line.startswith("//"):
                if ok:
                    o.writelines(buf)
                buf, ok = [], False
if not os.path.exists(P("lsr3.domtbl")):
    run(f"{BAKTA}/hmmsearch -o /dev/null --domtblout {P('lsr3.domtbl')} --cut_ga --cpu {THREADS} {P('lsr3.hmm')} {P('proteins.faa')}")
dom = pd.read_csv(P("lsr3.domtbl"), sep=r"\s+", comment="#", header=None, usecols=range(21),
                  names=["prot", "a1", "tlen", "pfam", "pacc", "qlen", "Eseq", "sc", "bias", "n", "of", "cE", "iE", "dsc",
                         "dbias", "hf", "ht", "af", "at", "ef", "et"])
pf_by = {k: v for k, v in dom.groupby("prot")}

# ------------------------------------------------------------------------------------------ tRNA calls
if not os.path.exists(P("aragorn.txt")):
    run(f"{BAKTA}/aragorn -t -gcbact -w -o {P('aragorn.txt')} {P('ctx.fna')}")
if not os.path.exists(P("trnascan.out")):     # tRNAscan-SE prompts forever when its output file exists: never re-run over it
    run(f"PATH={os.path.dirname(FINDDEL_PY)}:$PATH tRNAscan-SE -B -q --thread {THREADS} -o {P('trnascan.out')} {P('ctx.fna')} < /dev/null")
calls = []
cur = None
for ln in open(P("aragorn.txt")):
    if ln.startswith(">"):
        cur = ln[1:].split()[0]
        continue
    m = re.match(r"\s*\d+\s+(tRNA-\S+)\s+(c?)\[(-?\d+),(\d+)\]\s+\S+\s+\((\w+)\)", ln)
    if m:
        calls.append((cur, "aragorn", int(m[3]), int(m[4]), "-" if m[2] else "+", f"{m[1]}({m[5].upper()})", "", 0))
for ln in open(P("trnascan.out")).read().splitlines()[3:]:
    f = [x.strip() for x in ln.split("\t")]
    b, e = int(f[2]), int(f[3])
    calls.append((f[0], "tRNAscan-SE", min(b, e), max(b, e), "+" if b < e else "-", f"tRNA-{f[4]}({f[5]})",
                  float(f[8]), int("pseudo" in f[-1])))
pd.DataFrame(calls, columns=["rec", "caller", "ctx_start", "ctx_end", "strand", "name", "score", "pseudo"]
             ).to_csv(P("trnas_all.tsv"), sep="\t", index=False)
ara, scan = {}, {}
for c in calls:
    (ara if c[1] == "aragorn" else scan).setdefault(c[0], []).append(c)

# ------------------------------------------------------------------------------------------ 3 per element
MOTIF = re.compile("RT.F")
LSRG = {}
for rec, gd in genes.groupby("rec"):
    e1, e2 = E[rec]
    for g in gd.itertuples():
        if g.begin > e2 or g.end < e1:
            continue
        d = pf_by.get(g.gene)
        if d is None:
            continue
        have = set(d.pfam)
        if "Resolvase" in have and ({"Recombinase", "Zn_ribbon_recom"} & have):
            LSRG.setdefault(rec, []).append(g)


def fst(seq, start, tab):
    for p in range(start, len(seq) - 2, 3):
        if tab.get(seq[p:p + 3]) == "*":
            return p
    return None


rows = []
for r in sel.itertuples():
    rec = r.rec
    seq = ctx[rec]
    L = len(seq)
    e1, e2 = E[rec]
    base = dict(host_group=r.host_group, phylum=r.tax_phylum, genome=r.genome_id, record_uid=r.record_uid, rec=rec,
                element=r.element, element_bp=e2 - e1 + 1, type=r.type, at_trna_3prime_end=int(r.at_trna),
                two_unit_repeat_call=int(r.two_inverted_repeats) if pd.notna(r.two_inverted_repeats) else 0,
                n_lsr_genes=len(LSRG.get(rec, [])), analysed=0, note="")
    cand = LSRG.get(rec, [])
    if not cand:
        base["note"] = "no LSR gene by pyrodigal + Pfam"
        rows.append(base)
        continue

    def dist_of(g):
        return (g.end - e2) if g.strand == "+" else (e1 - g.begin)
    g = sorted(cand, key=lambda g: (abs(dist_of(g)), -(g.end - g.begin)))[0]
    tab = CODON4 if g.table == 4 else CODON11
    plus = g.strand == "+"
    so = seq if plus else rc(seq)
    gs, ge = (g.begin, g.end) if plus else (L + 1 - g.end, L + 1 - g.begin)
    elo, bnd = (e1, e2) if plus else (L + 1 - e2, L + 1 - e1)
    dist = ge - bnd
    cds = so[gs - 1:ge]
    prot = translate(cds, tab)
    ok3 = (not (g.partial_end if plus else g.partial_begin)) and prot.endswith("*") and "*" not in prot[:-1]
    outward = abs(ge - bnd) < abs(ge - elo)          # oriented: B = bnd, the opposite element end = elo
    base.update(lsr_protein=g.gene, lsr_aa=len(prot) - 1 if ok3 else np.nan, lsr_strand_rel_element=g.strand,
                transl_table=g.table, lsr_reads_outward="yes" if outward else "no",
                dist_cds_end_to_boundary_nt=dist, stop_inside_element="yes" if dist <= 0 else "no")
    if not ok3:
        base["note"] = "LSR CDS without a complete 3' end"
        rows.append(base)
        continue
    base["analysed"] = 1
    prot = prot[:-1]
    tail_nt = max(0, dist)
    tail_aa_n = (math.ceil(tail_nt / 3) - 1) if tail_nt else 0
    in_aa = len(prot) - tail_aa_n
    tail_pep = prot[len(prot) - tail_aa_n:] if tail_aa_n else ""
    d = pf_by[g.gene]
    d = d[d.pfam.isin(LSR_DOMS)]
    last_env = int(d.et.max())
    # excised circle
    sx = so[gs - 1:bnd] + so[elo - 1:bnd] * 4
    n1 = bnd - gs + 1
    p = fst(sx, 0, tab)
    ex_nt, ex_pep = np.nan, None
    if p is not None:
        ex_nt = max(0, p + 3 - n1)
        ex_aa = (math.ceil(ex_nt / 3) - 1) if ex_nt else 0
        pro = translate(sx[:p], tab)
        ex_pep = pro[len(pro) - ex_aa:] if ex_aa else ""
    # tRNA nearest to B (unoriented context coordinates)
    bctx = e2 if plus else e1
    cl = [(x[2], x[3], x[4], x[5], "aragorn") for x in sorted(ara.get(rec, []), key=lambda x: max(0, x[2] - bctx, bctx - x[3]))[:1]]
    cl += [(x[2], x[3], x[4], x[5], "tRNAscan") for x in scan.get(rec, [])]
    cl = sorted(cl, key=lambda t: (max(0, t[0] - bctx, bctx - t[1]), t[4] != "tRNAscan"))
    trna_name = trna_strand = anti = ""
    trna_dist = np.nan
    where = "stop codon inside the element" if tail_nt == 0 else "no tRNA called"
    if cl:
        s, e, ts, nm, src = cl[0]
        trna_dist = max(0, s - bctx, bctx - e)
        trna_name, trna_strand, anti = nm, ("antisense" if ts != g.strand else "sense") + f"({ts})", "yes" if ts != g.strand else "no"
        if tail_nt > 0:
            if trna_dist <= 25:
                stp = (g.begin, g.begin + 2) if g.strand == "-" else (g.end - 2, g.end)
                if stp[0] >= s and stp[1] <= e:
                    where = "stop codon inside the tRNA"
                elif stp[1] >= s and stp[0] <= e:
                    where = "stop codon straddles the tRNA 5' end"
                else:
                    where = "ORF runs through the whole tRNA and beyond"
            else:
                where = "no tRNA at the boundary (nearest %d nt away)" % trna_dist
    at_b = bool(cl) and trna_dist <= 25
    simp = ("stop inside element" if tail_nt == 0 else "no tRNA" if not at_b else
            "stop inside the tRNA" if where == "stop codon inside the tRNA" else "stop at / beyond the tRNA 5' end")
    mi = MOTIF.search(tail_pep) if tail_pep else None
    me = MOTIF.search(ex_pep) if ex_pep else None
    base.update(
        protein_aa_in_element=in_aa, aa_last_lsr_domain_to_boundary=in_aa - last_env, last_lsr_domain_env_end=last_env,
        tail_nt_integrated=tail_nt, tail_peptide_integrated=tail_pep,
        tail_nt_excised=ex_nt, tail_peptide_excised=ex_pep if ex_pep is not None else "",
        tRNA_at_boundary=trna_name if at_b else "", tRNA_strand_vs_lsr=trna_strand if at_b else "",
        tRNA_dist_nt=trna_dist if at_b else np.nan, tRNA_antisense=anti if at_b else "",
        tRNA_nearest=trna_name, tRNA_nearest_dist_nt=trna_dist,
        integrated_stop_vs_tRNA=simp, integrated_stop_vs_tRNA_detail=where,
        RTxF_excised="yes" if me else "no", RTxF_integrated="yes" if mi else "no")
    rows.append(base)
pe = pd.DataFrame(rows)
for c in ("tail_nt_excised", "dist_cds_end_to_boundary_nt", "tail_nt_integrated", "aa_last_lsr_domain_to_boundary"):
    pe[c] = pd.to_numeric(pe[c])
pe.to_csv(P("per_element.tsv"), sep="\t", index=False)
A = pe[pe.analysed == 1].copy()
print("analysed", len(A), "of", len(pe), pe.groupby("host_group").analysed.agg(["sum", "size"]).to_dict())

# ------------------------------------------------------------------------------------------ 4 consistency with the old 74
old = pd.read_csv(f"{R_OLD}/stop_vs_trna/tail/per_element.tsv", sep="\t", keep_default_na=False)
oel = pd.read_csv(f"{R_OLD}/input/elements.tsv", sep="\t", keep_default_na=False)[["rec", "record_uid"]]
old = old.merge(oel, on="rec", how="left")
for c in ("tail_nt", "excised_tail_nt", "protein_aa"):
    old[c] = pd.to_numeric(old[c], errors="coerce")
m = old.merge(pe, on="record_uid", how="inner", suffixes=("_old", "_new"))
cons = []
for r in m.itertuples():
    ok = r.analysed == 1
    cons.append(dict(
        record_uid=r.record_uid, rec_old=r.rec_old, rec_new=r.rec_new, genome=r.genome_new, analysed_new=r.analysed,
        tail_nt_old=r.tail_nt, tail_nt_new=r.tail_nt_integrated if ok else np.nan,
        same_tail_nt=int(ok and r.tail_nt == r.tail_nt_integrated),
        tail_pep_old=r.tail_peptide, tail_pep_new=r.tail_peptide_integrated if ok else "",
        same_tail_pep=int(ok and r.tail_peptide == r.tail_peptide_integrated),
        exc_nt_old=r.excised_tail_nt, exc_nt_new=r.tail_nt_excised if ok else np.nan,
        same_exc_nt=int(ok and r.excised_tail_nt == r.tail_nt_excised),
        exc_pep_old=r.excised_tail_peptide, exc_pep_new=r.tail_peptide_excised if ok else "",
        same_exc_pep=int(ok and r.excised_tail_peptide == r.tail_peptide_excised),
        protein_aa_old=r.protein_aa, lsr_aa_new=r.lsr_aa, same_protein_aa=int(ok and r.protein_aa == r.lsr_aa),
        n_lsr_genes_new=r.n_lsr_genes, stop_inside_new=r.stop_inside_element, note_new=r.note))
cons = pd.DataFrame(cons)
cons.to_csv(P("consistency_old74.tsv"), sep="\t", index=False)
cons_sum = dict(old_elements=len(old), matched_by_record_uid=len(m),
                old_no_stop_inside_all=int((old.tail_nt > 0).sum()),
                old_no_stop_inside_among_matched=int((m.tail_nt > 0).sum()),
                new_no_stop_inside_among_matched=int((m.stop_inside_element == "no").sum()),
                identical_tail_nt=int(cons.same_tail_nt.sum()), identical_integrated_tail_peptide=int(cons.same_tail_pep.sum()),
                identical_excised_tail_nt=int(cons.same_exc_nt.sum()), identical_excised_tail_peptide=int(cons.same_exc_pep.sum()),
                identical_protein_aa=int(cons.same_protein_aa.sum()))
pd.Series(cons_sum).to_csv(P("consistency_old74_summary.tsv"), sep="\t", header=["value"])
print(cons_sum)

# ------------------------------------------------------------------------------------------ pairs (d)
gp = genes.set_index("gene").protein
with open(P("lsr_analysed.faa"), "w") as fh:
    for r in A.itertuples():
        fh.write(f">{r.rec}\n{gp[r.lsr_protein]}\n")
if not os.path.exists(P("lsr_allvsall.m8")):
    run(f"{MMSEQS} easy-search {P('lsr_analysed.faa')} {P('lsr_analysed.faa')} {P('lsr_allvsall.m8')} {P('tmp/mm')} "
        f"--threads {THREADS} -e 1e-3 -s 7.5 --max-seqs 2000 --format-output query,target,fident,qcov,tcov,bits > {P('tmp/mmseqs.log')} 2>&1")
m8 = pd.read_csv(P("lsr_allvsall.m8"), sep="\t", header=None, names=["q", "t", "fident", "qcov", "tcov", "bits"])
idm, covm = {}, {}
for q, t, f, qc, tc in zip(m8.q, m8.t, m8.fident, m8.qcov, m8.tcov):
    if q != t:
        k = (q, t) if q < t else (t, q)
        if f > idm.get(k, 0):
            idm[k] = f
            covm[k] = min(qc, tc)

pal = PairwiseAligner()
pal.mode = "global"
pal.substitution_matrix = substitution_matrices.load("BLOSUM62")
pal.open_gap_score = -10
pal.extend_gap_score = -0.5


def pid(a, b):
    if not a or not b:
        return np.nan
    aln = pal.align(a, b)[0]
    n = 0
    for (s1, e1_), (s2, e2_) in zip(*aln.aligned):
        n += sum(1 for x, y in zip(a[s1:e1_], b[s2:e2_]) if x == y)
    return n / min(len(a), len(b))


Ai = A.set_index("rec")
prow = []
for x, y in combinations(sorted(Ai.index), 2):
    if Ai.host_group[x] != Ai.host_group[y]:
        continue
    f = idm.get((x, y), 0)
    if f < 0.7:
        continue
    a, b = Ai.loc[x], Ai.loc[y]
    okI = len(a.tail_peptide_integrated) >= 10 and len(b.tail_peptide_integrated) >= 10
    okE = len(a.tail_peptide_excised) >= 10 and len(b.tail_peptide_excised) >= 10
    prow.append(dict(host_group=a.host_group, rec_a=x, rec_b=y, genome_a=a.genome, genome_b=b.genome,
                     tRNA_a=a.tRNA_at_boundary, tRNA_b=b.tRNA_at_boundary, lsr_identity=f, min_cov=covm[(x, y)],
                     int_tail_aa_a=len(a.tail_peptide_integrated), int_tail_aa_b=len(b.tail_peptide_integrated),
                     exc_tail_aa_a=len(a.tail_peptide_excised), exc_tail_aa_b=len(b.tail_peptide_excised),
                     integrated_identity=pid(a.tail_peptide_integrated, b.tail_peptide_integrated) if okI else np.nan,
                     excised_identity=pid(a.tail_peptide_excised, b.tail_peptide_excised) if okE else np.nan))
PR = pd.DataFrame(prow, columns=["host_group", "rec_a", "rec_b", "genome_a", "genome_b", "tRNA_a", "tRNA_b", "lsr_identity",
                                 "min_cov", "int_tail_aa_a", "int_tail_aa_b", "exc_tail_aa_a", "exc_tail_aa_b",
                                 "integrated_identity", "excised_identity"])
PR.to_csv(P("pairs_ge0.7.tsv"), sep="\t", index=False)

# one element per genome and tRNA site (an element at no tRNA is its own site)
A["site"] = np.where(A.tRNA_at_boundary != "", A.genome + "|" + A.tRNA_at_boundary, A.rec)
keep1 = set(A.sort_values("rec").drop_duplicates("site").rec)


# ------------------------------------------------------------------------------------------ 5 statistics
def q3(v):
    v = pd.Series(v).dropna()
    return (float(v.median()), float(v.quantile(.25)), float(v.quantile(.75))) if len(v) else (np.nan,) * 3


def fq(v):
    m_, a_, b_ = q3(v)
    return "NA" if np.isnan(m_) else f"{m_:.0f} ({a_:.0f}-{b_:.0f})"


def fq2(v):
    m_, a_, b_ = q3(v)
    return "NA" if np.isnan(m_) else f"{m_:.2f} ({a_:.2f}-{b_:.2f})"


def metrics(df):
    """df = analysed elements of a subset; pair statistics use pairs with both elements in df"""
    a = df[(df.lsr_reads_outward == "yes") & (df.dist_cds_end_to_boundary_nt >= -300)]
    open_ = df[df.stop_inside_element == "no"]
    oa = a[a.stop_inside_element == "no"]
    ex = open_[open_.tail_nt_excised.notna() & (open_.tail_nt_excised > 0)]
    recs_ = set(df.rec)
    pp = PR[PR.rec_a.isin(recs_) & PR.rec_b.isin(recs_)]
    pk = pp[pp.rec_a.isin(keep1) & pp.rec_b.isin(keep1)]
    return dict(n=len(df), a_k=len(a), a_n=len(df), b_all_k=len(open_), b_all_n=len(df), b_a_k=len(oa), b_a_n=len(a),
                c_n=len(ex), c_tail_nt_excised=fq(ex.tail_nt_excised), c_motif_excised_k=int((ex.RTxF_excised == "yes").sum()),
                c_motif_integrated_k=int((open_.RTxF_integrated == "yes").sum()), c_motif_integrated_n=len(open_),
                c_tail_nt_integrated_open=fq(open_.tail_nt_integrated),
                e_all=fq(df.aa_last_lsr_domain_to_boundary), e_a=fq(a.aa_last_lsr_domain_to_boundary),
                d_pairs=len(pp), d_exc_n=int(pp.excised_identity.notna().sum()), d_exc_median=fq2(pp.excised_identity),
                d_int_n=int(pp.integrated_identity.notna().sum()), d_int_median=fq2(pp.integrated_identity),
                d1_pairs=len(pk), d1_exc_n=int(pk.excised_identity.notna().sum()), d1_exc_median=fq2(pk.excised_identity),
                d1_int_n=int(pk.integrated_identity.notna().sum()), d1_int_median=fq2(pk.integrated_identity))


def fisher(k1, n1, k2, n2):
    if n1 == 0 or n2 == 0:
        return np.nan
    return stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])[1]


def mwu(x, y):
    x, y = pd.Series(x).dropna(), pd.Series(y).dropna()
    return stats.mannwhitneyu(x, y)[1] if len(x) and len(y) else np.nan


def perm_p(dfx, dfy, mask_fn, n_perm=10000, seed=1):
    """label permutation over genomes (counts of genomes per group kept): statistic = proportion(x) - proportion(y) of the
    outcome among the elements chosen by mask_fn (NaN = not eligible)"""
    d = pd.concat([dfx.assign(_g=1), dfy.assign(_g=0)])
    o = mask_fn(d)
    d = d[o.notna()].assign(_o=o[o.notna()].astype(float))
    gg = d.groupby("genome").agg(n=("_o", "size"), k=("_o", "sum"), g=("_g", "first"))
    n_, k_, lab = gg.n.values, gg.k.values, gg.g.values
    n1 = int(lab.sum())
    obs = k_[lab == 1].sum() / n_[lab == 1].sum() - k_[lab == 0].sum() / n_[lab == 0].sum()
    rng = np.random.default_rng(seed)
    cnt = 0
    idx = np.arange(len(lab))
    for _ in range(n_perm):
        pm = rng.permutation(idx)
        s1, s0 = pm[:n1], pm[n1:]
        stat = k_[s1].sum() / n_[s1].sum() - k_[s0].sum() / n_[s0].sum()
        cnt += abs(stat) >= abs(obs) - 1e-12
    return (cnt + 1) / (n_perm + 1)


def f_a(d):
    return ((d.lsr_reads_outward == "yes") & (d.dist_cds_end_to_boundary_nt >= -300)).astype(float)


def f_b(d):
    return (d.stop_inside_element == "no").astype(float)


def f_ba(d):
    return f_b(d).where(f_a(d) == 1)


def f_c(d):
    o = (d.RTxF_excised == "yes").astype(float)
    return o.where((d.stop_inside_element == "no") & d.tail_nt_excised.notna() & (d.tail_nt_excised > 0))


CPR, BAC = A[A.host_group == "CPR"], A[A.host_group == "bacteria (other)"]
mc, mb = metrics(CPR), metrics(BAC)
main = []
for key, lab, fn in (("a", "(a) LSR CDS end at an element end, reading outward (end within 300 nt of the boundary or beyond it)", f_a),
                     ("b_all", "(b) no stop codon inside the element, all analysed elements", f_b),
                     ("b_a", "(b') no stop codon inside the element, elements of (a) only", f_ba)):
    k1, n1, k2, n2 = mc[key + "_k"], mc[key + "_n"], mb[key + "_k"], mb[key + "_n"]
    main.append(dict(quantity=lab, CPR=f"{k1} / {n1} ({100 * k1 / n1:.0f} %)", bacteria_other=f"{k2} / {n2} ({100 * k2 / n2:.0f} %)",
                     fisher_P=fisher(k1, n1, k2, n2), permutation_P_genomes=perm_p(CPR, BAC, fn)))
k1, n1, k2, n2 = mc["c_motif_excised_k"], mc["c_n"], mb["c_motif_excised_k"], mb["c_n"]
main.append(dict(quantity="(c) excised-circle tail with R-T-x-F (elements with an open frame and an excised tail)",
                 CPR=f"{k1} / {n1} ({100 * k1 / max(n1, 1):.0f} %)", bacteria_other=f"{k2} / {n2} ({100 * k2 / max(n2, 1):.0f} %)",
                 fisher_P=fisher(k1, n1, k2, n2), permutation_P_genomes=perm_p(CPR, BAC, f_c)))
xc = CPR[(CPR.stop_inside_element == "no") & (CPR.tail_nt_excised > 0)].tail_nt_excised
xb = BAC[(BAC.stop_inside_element == "no") & (BAC.tail_nt_excised > 0)].tail_nt_excised
main.append(dict(quantity="(c) excised-circle tail length nt, median (IQR) [P = Mann-Whitney]", CPR=mc["c_tail_nt_excised"],
                 bacteria_other=mb["c_tail_nt_excised"], fisher_P=mwu(xc, xb), permutation_P_genomes=np.nan))
k1, n1, k2, n2 = mc["c_motif_integrated_k"], mc["c_motif_integrated_n"], mb["c_motif_integrated_k"], mb["c_motif_integrated_n"]
main.append(dict(quantity="(c) integrated tail with R-T-x-F (elements with an open frame)", CPR=f"{k1} / {n1}",
                 bacteria_other=f"{k2} / {n2}", fisher_P=fisher(k1, n1, k2, n2), permutation_P_genomes=np.nan))
PR1 = PR[PR.rec_a.isin(keep1) & PR.rec_b.isin(keep1)]
for lab, key, col, pp in (("(d) LSR pairs >= 0.7 within the group: n pairs", "d_pairs", None, PR),
                          ("(d) excised-tail peptide identity, median (IQR), n pairs [P = Mann-Whitney over pairs]", "d_exc", "excised_identity", PR),
                          ("(d) integrated-tail peptide identity, median (IQR), n pairs", "d_int", "integrated_identity", PR),
                          ("(d) one element per genome and tRNA: n pairs", "d1_pairs", None, PR1),
                          ("(d) same, excised-tail identity", "d1_exc", "excised_identity", PR1),
                          ("(d) same, integrated-tail identity", "d1_int", "integrated_identity", PR1)):
    if col:
        v1, v2 = f"{mc[key + '_median']} n={mc[key + '_n']}", f"{mb[key + '_median']} n={mb[key + '_n']}"
        pv = mwu(pp[pp.host_group == "CPR"][col], pp[pp.host_group == "bacteria (other)"][col])
    else:
        v1, v2, pv = mc[key], mb[key], np.nan
    main.append(dict(quantity=lab, CPR=v1, bacteria_other=v2, fisher_P=pv, permutation_P_genomes=np.nan))
main.append(dict(quantity="(e) aa from the last LSR Pfam domain to the boundary, median (IQR), all analysed [P = Mann-Whitney]",
                 CPR=mc["e_all"], bacteria_other=mb["e_all"],
                 fisher_P=mwu(CPR.aa_last_lsr_domain_to_boundary, BAC.aa_last_lsr_domain_to_boundary), permutation_P_genomes=np.nan))
ca, ba_ = CPR[f_a(CPR) == 1], BAC[f_a(BAC) == 1]
main.append(dict(quantity="(e) same, elements of (a) only", CPR=mc["e_a"], bacteria_other=mb["e_a"],
                 fisher_P=mwu(ca.aa_last_lsr_domain_to_boundary, ba_.aa_last_lsr_domain_to_boundary), permutation_P_genomes=np.nan))
main.append(dict(quantity="elements analysed / selected", CPR=f"{len(CPR)} / {int((pe.host_group == 'CPR').sum())}",
                 bacteria_other=f"{len(BAC)} / {int((pe.host_group == 'bacteria (other)').sum())}", fisher_P=np.nan,
                 permutation_P_genomes=np.nan))
main.append(dict(quantity="elements with > 1 LSR gene", CPR=int((pe[pe.host_group == 'CPR'].n_lsr_genes > 1).sum()),
                 bacteria_other=int((pe[pe.host_group == 'bacteria (other)'].n_lsr_genes > 1).sum()), fisher_P=np.nan,
                 permutation_P_genomes=np.nan))
main = pd.DataFrame(main)
main.to_csv(P("comparison_cpr_vs_bacteria.tsv"), sep="\t", index=False)

# subsets
old_uids = set(old.record_uid)
subs = []


def add(name, df, vs_name=None, vs_df=None):
    d = dict(subset=name, **metrics(df))
    if vs_df is not None:
        vm = metrics(vs_df)
        d["vs"] = vs_name
        for key in ("a", "b_all", "b_a"):
            d[key + "_fisher_P_vs"] = fisher(d[key + "_k"], d[key + "_n"], vm[key + "_k"], vm[key + "_n"])
        d["c_motif_fisher_P_vs"] = fisher(d["c_motif_excised_k"], d["c_n"], vm["c_motif_excised_k"], vm["c_n"])
    subs.append(d)


add("CPR all", CPR)
add("bacteria (other) all", BAC)
add("bacteria: at tRNA 3' end", BAC[BAC.at_trna_3prime_end == 1], "bacteria: not at tRNA 3' end", BAC[BAC.at_trna_3prime_end == 0])
add("bacteria: not at tRNA 3' end", BAC[BAC.at_trna_3prime_end == 0])
add("bacteria: two-unit repeat call", BAC[BAC.two_unit_repeat_call == 1], "bacteria: no two-unit call", BAC[BAC.two_unit_repeat_call == 0])
add("bacteria: no two-unit call", BAC[BAC.two_unit_repeat_call == 0])
for ph, n in BAC.phylum.value_counts().items():
    if n >= 10:
        add(f"bacteria phylum {ph}", BAC[BAC.phylum == ph], "bacteria: other phyla", BAC[BAC.phylum != ph])
add("CPR: two-unit repeat call (this figure)", CPR[CPR.two_unit_repeat_call == 1], "CPR: no two-unit call", CPR[CPR.two_unit_repeat_call == 0])
add("CPR: no two-unit call", CPR[CPR.two_unit_repeat_call == 0])
add("CPR: the old 74 (matched)", CPR[CPR.record_uid.isin(old_uids)], "CPR: not among the old 74", CPR[~CPR.record_uid.isin(old_uids)])
add("CPR: not among the old 74", CPR[~CPR.record_uid.isin(old_uids)])
add("CPR: at tRNA 3' end", CPR[CPR.at_trna_3prime_end == 1], "CPR: not at tRNA 3' end", CPR[CPR.at_trna_3prime_end == 0])
add("CPR: not at tRNA 3' end", CPR[CPR.at_trna_3prime_end == 0])
S = pd.DataFrame(subs)
S.to_csv(P("comparison_subsets.tsv"), sep="\t", index=False)

tt = A.groupby(["host_group", "integrated_stop_vs_tRNA"]).size().unstack(fill_value=0)
tt.to_csv(P("integrated_stop_vs_tRNA_by_group.tsv"), sep="\t")
ta = A[A.tail_nt_integrated > 0].groupby("host_group").agg(
    n=("rec", "size"), tail_nt_median=("tail_nt_integrated", "median"),
    tRNA_at_boundary=("tRNA_at_boundary", lambda s: int((s != "").sum())), antisense=("tRNA_antisense", lambda s: int((s == "yes").sum())))
ta.to_csv(P("integrated_tail_summary_by_group.tsv"), sep="\t")
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 120)
print(main.to_string())
print(S.T.to_string())
print(tt)
print(ta)
