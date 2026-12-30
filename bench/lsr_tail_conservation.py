#!/usr/bin/env python
"""LSR gene 3' end ("tail") conservation, Pfam architecture, ORF-through-tRNA test and excised-circle tail.

Question set (CPR integrative elements with a large serine recombinase, LSR, at the element end next to the 3' end
of a host tRNA; the LSR reads toward the element end, antisense to the tRNA):
  A1 does the tail (part of the LSR CDS outside the element) lie beyond all Pfam LSR domains,
  A2 is the tail conserved between elements (same tRNA vs related LSR),
  A3 is an ORF across the tRNA more than chance (actual frame vs the two other frames, and other tRNAs),
  A4 what is the 3' end of the LSR gene in the excised circle (element end joined to element start),
  A5 does the excised-circle tail carry a recurring C-terminal peptide that the integrated (host-encoded) tail lacks.

Inputs (R = /groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16):
  R/stop_vs_trna/lsr_stop_vs_tRNA.tsv, R/stop_vs_trna/trnas_all.tsv, R/input/elements.tsv,
  R/input/elements_ctx.fna, R/input/elements_genes.tsv, R/inverted_junction/arch_elements.tsv,
  R/inverted_junction/element_pfam.domtbl, R/inverted_junction/lsr_allvsall.m8 (mmseqs: query target fident qcov
  tcov bits; identity = fident, max over both directions), bench/figures/lsr_arm_vs_lsr_2026-11-19/source_data/arms.csv.

Definitions (all coordinates 1-based closed):
  * Every locus is oriented so the LSR reads 5'->3' toward the element end (context reverse-complemented when the
    gene is on the minus strand). b = last element base on the LSR side, elo = first element base in that orientation.
  * tail_nt = CDS nt beyond b, stop codon included (checked against overhang_nt of the input table).
  * tail peptide = codons that lie entirely or partly beyond b, stop excluded: ceil(tail_nt/3) - 1 aa.
    in-element aa = protein aa - tail aa (the straddling codon counts as tail).
  * Elements with tail peptide < 10 aa are listed but excluded from pairwise comparisons.
  * Peptide identity: Biopython PairwiseAligner, global, BLOSUM62, gap open -10, extend -0.5 (end gaps penalised);
    identity = identical aligned positions / length of the shorter peptide.
    Nucleotide identity: global, match 2, mismatch -3, open -5, extend -2, same normalisation. Tail DNA = host bases
    b+1 .. stop codon start - 1. "Beyond tRNA 5' end" = tail DNA beyond the tRNA's 5' end, needs >= 30 nt in both.
  * LSR identity bins: >= 0.9, 0.7-0.9, 0.5-0.7, 0.3-0.5, none (no row in the all-vs-all, i.e. < 0.3).
  * A3: frame 0 = the LSR frame; frames 1, 2 = shifted by +1, +2. Real elements: codons with last base beyond b;
    "open through the whole tRNA" = the first stop codon ends beyond the tRNA 5' end (oriented coordinate te).
    Control: every call of trnas_all.tsv that does not overlap a boundary tRNA of its context (deduplicated,
    non-pseudo), read on the antisense strand starting at the tRNA 3' end, three frames.
  * A4: excised sequence = oriented ctx[gene start .. b] + element[elo .. b] repeated; first in-frame stop codon.
    excised tail nt = nt beyond b to the end of that stop codon. Stop codon is "in the cargo outer arm" when its
    first base lies in the outer copy of an arms.csv unit == "cargo" arm (element coordinates).

  * A5: on the elements with a tail (tail_nt > 0) the peptide R-T-x-F (regex RT.F, first match) is searched in
    the excised-circle tail peptide and in the integrated tail peptide. phase = number of bases of the first tail
    codon that lie before b (0 = the tail peptide starts exactly after b); motif_nt_from_junction = distance of the
    motif's first base from b (3 * motif_aa_pos - phase). Codons are tallied per motif position: synonymous variation
    under a constant peptide is what protein-level constraint predicts, but this is a count, not a selection test
    (the same DNA may be a recombinase binding half-site).

Outputs (outdir, default R/stop_vs_trna/tail): per_element.tsv, tail_pairs.tsv, tail_pair_summary.tsv, frames.tsv,
  frames_summary.tsv, excised_pairs.tsv, excised_motif.tsv, excised_motif_summary.tsv.
Usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/lsr_tail_conservation.py [outdir]
(needs pandas, numpy, Biopython; the finddel env has no Biopython).
"""
import math
import os
import re
import sys
from collections import Counter
from itertools import combinations

import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner, substitution_matrices

R = "/groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16"
ARMS = "/groups/banfield/projects/multienv/findel/bench/figures/lsr_arm_vs_lsr_2026-11-19/source_data/arms.csv"
OUT = sys.argv[1] if len(sys.argv) > 1 else f"{R}/stop_vs_trna/tail"
os.makedirs(OUT, exist_ok=True)

COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AAS[i] for i, (a, b, c) in enumerate((x, y, z) for x in BASES for y in BASES for z in BASES)}


def rc(s):
    return s.translate(COMP)[::-1]


def translate(s):
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def read_fasta(path):
    d, k = {}, None
    for line in open(path):
        if line.startswith(">"):
            k = line[1:].split()[0]
            d[k] = []
        else:
            d[k].append(line.strip())
    return {k: "".join(v).upper() for k, v in d.items()}


def parse_iv(s):  # "11110-12771(+)" or "-77-1551(-)" or "11615-11737(-,60.8)"
    st = s[s.rindex("(") + 1:-1].split(",")[0]
    body = s[:s.rindex("(")]
    i = body.index("-", 1)
    return int(body[:i]), int(body[i + 1:]), st


def first_stop(seq, start):
    """index (0-based) of the first base of the first in-frame stop codon at index >= start, or None"""
    for p in range(start, len(seq) - 2, 3):
        if CODON.get(seq[p:p + 3]) == "*":
            return p
    return None


# ---------------------------------------------------------------- aligners
pal = PairwiseAligner()
pal.mode = "global"
pal.substitution_matrix = substitution_matrices.load("BLOSUM62")
pal.open_gap_score = -10
pal.extend_gap_score = -0.5
nal = PairwiseAligner()
nal.mode = "global"
nal.match_score, nal.mismatch_score = 2, -3
nal.open_gap_score, nal.extend_gap_score = -5, -2


def identity(a, b, al):
    if not isinstance(a, str) or not isinstance(b, str) or not a or not b:
        return np.nan
    aln = al.align(a, b)[0]
    n = 0
    for (s1, e1), (s2, e2) in zip(*aln.aligned):
        n += sum(1 for x, y in zip(a[s1:e1], b[s2:e2]) if x == y)
    return n / min(len(a), len(b))


# ---------------------------------------------------------------- load
st = pd.read_csv(f"{R}/stop_vs_trna/lsr_stop_vs_tRNA.tsv", sep="\t")
el = pd.read_csv(f"{R}/input/elements.tsv", sep="\t").set_index("rec")
ctxs = read_fasta(f"{R}/input/elements_ctx.fna")
genes = pd.read_csv(f"{R}/input/elements_genes.tsv", sep="\t")
arch = pd.read_csv(f"{R}/inverted_junction/arch_elements.tsv", sep="\t").set_index("rec")
trna_all = pd.read_csv(f"{R}/stop_vs_trna/trnas_all.tsv", sep="\t")
arms = pd.read_csv(ARMS)
dom_cols = ["prot", "acc", "tlen", "pfam", "pacc", "qlen", "Eseq", "sc", "bias", "n", "of", "cE", "iE", "dsc", "dbias",
            "hf", "ht", "af", "at", "ef", "et"]
dom = pd.read_csv(f"{R}/inverted_junction/element_pfam.domtbl", sep=r"\s+", comment="#", header=None,
                  usecols=range(21), names=dom_cols)
m8 = pd.read_csv(f"{R}/inverted_junction/lsr_allvsall.m8", sep="\t", header=None,
                 names=["q", "t", "fident", "qcov", "tcov", "bits"])
idm = {}
for qq, t, f in zip(m8.q, m8.t, m8.fident):
    if qq != t:
        k = (qq, t) if qq < t else (t, qq)
        idm[k] = max(idm.get(k, 0), f)

LSR_DOM = "Resolvase|Recombinase|Zn_ribbon_recom|recom"


def lsr_bin(x):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "none"
    return ">=0.9" if x >= 0.9 else "0.7-0.9" if x >= 0.7 else "0.5-0.7" if x >= 0.5 else "0.3-0.5" if x >= 0.3 else "none"


# ---------------------------------------------------------------- per element geometry
rows, geo = [], {}
for r in st.itertuples():
    rec = r.rec
    seq = ctxs[rec]
    L = len(seq)
    a, b_, strand = parse_iv(r.lsr_ctx)
    plus = strand == "+"
    o = (lambda p: p) if plus else (lambda p: L + 1 - p)
    so = seq if plus else rc(seq)
    gs, ge = (a, b_) if plus else (L + 1 - b_, L + 1 - a)
    e0, e1 = int(el.loc[rec, "el_ctx_start"]), int(el.loc[rec, "el_ctx_end"])
    elo, bnd = (e0, e1) if plus else (L + 1 - e1, L + 1 - e0)
    assert o(int(r.element_end_ctx)) == bnd, (rec, "element end mismatch")
    Lel = bnd - elo + 1
    tail_nt = max(0, ge - bnd)
    assert tail_nt == r.overhang_nt, (rec, tail_nt, r.overhang_nt)
    cds = so[gs - 1:ge]
    prot = translate(cds)
    assert prot.endswith("*") and "*" not in prot[:-1], rec
    prot = prot[:-1]
    tail_aa_n = (math.ceil(tail_nt / 3) - 1) if tail_nt else 0
    in_aa = len(prot) - tail_aa_n
    tail_pep = prot[len(prot) - tail_aa_n:] if tail_aa_n else ""
    tail_dna = so[bnd:bnd + max(0, tail_nt - 3)]
    # protein id and Pfam domains
    g = genes[(genes.rec == rec) & (genes.ctx_start == a) & (genes.ctx_end == b_)]
    pid = g.protein.iloc[0] if len(g) else None
    if len(g):
        assert int(g.aa_len.iloc[0]) in (len(prot), len(prot) + 1), (rec, g.aa_len.iloc[0], len(prot))
    ds = dom[(dom.prot == pid) & (dom.iE <= 1e-5)].sort_values("ef") if pid else dom.iloc[0:0]
    archs = ";".join(f"{x.pfam}({x.ef}-{x.et})" for x in ds.itertuples())
    last = ds.sort_values("et").iloc[-1] if len(ds) else None
    dl = ds[ds.pfam.str.contains(LSR_DOM)]
    lastl = dl.sort_values("et").iloc[-1] if len(dl) else None
    tail_overlap = bool(len(ds) and (ds.et > in_aa).any())
    # tRNA geometry (oriented)
    ts = te = np.nan
    if isinstance(r.tRNA_ctx, str):
        ta, tb, _ = parse_iv(r.tRNA_ctx)
        ts, te = (ta, tb) if plus else (L + 1 - tb, L + 1 - ta)
    # tail DNA / peptide beyond the tRNA 5' end
    beyond_dna = beyond_pep = ""
    if tail_nt > 3 and not np.isnan(te):
        stop_start = bnd + tail_nt - 3  # 1-based first base of the stop codon
        if stop_start - 1 - te >= 1:
            beyond_dna = so[int(te):stop_start - 1]
            p0 = gs + 3 * math.ceil((te + 1 - gs) / 3)  # first LSR-frame codon start > te
            beyond_pep = translate(so[p0 - 1:stop_start - 1])
    # excised form
    sx = so[gs - 1:bnd] + so[elo - 1:bnd] * 4
    n1 = bnd - gs + 1
    p = first_stop(sx, 0)
    ex_nt = np.nan
    ex_pep = ex_dna = None
    ex_stop_ec = np.nan
    ex_in_cargo = ex_arm = ""
    if p is not None:
        ex_nt = max(0, p + 3 - n1)
        ex_aa = (math.ceil(ex_nt / 3) - 1) if ex_nt else 0
        pro = translate(sx[:p])
        ex_pep = pro[len(pro) - ex_aa:] if ex_aa else ""
        ex_dna = sx[n1:p] if ex_nt else ""
        if ex_nt > 0:
            oc = elo + ((p - n1) % Lel)  # oriented position of the stop codon's first base
            ctxp = oc if plus else L + 1 - oc
            ex_stop_ec = ctxp - e0 + 1
            ca = arms[(arms.rec == rec) & (arms.unit == "cargo")]
            if len(ca) == 0:
                ex_in_cargo = "no_cargo_arm"
            else:
                ex_in_cargo = "no"
                for x in ca.itertuples():
                    lo, hi = sorted((x.outer_start, x.outer_end))
                    if lo <= ex_stop_ec <= hi:
                        ex_in_cargo, ex_arm = "yes", x.arm
    # codon-aligned tail DNA (from the first codon with a base beyond b, stop excluded) for the motif tally (A5)
    kph = n1 % 3
    int_cod = cds[n1 - kph:len(cds) - 3] if tail_aa_n else ""
    ex_cod = sx[n1 - kph:p] if (p is not None and ex_pep) else ""
    assert translate(int_cod) == tail_pep and translate(ex_cod) == (ex_pep or ""), rec
    # shared prefix of the integrated and excised tails
    pre = 0
    if p is not None:
        for x, y in zip(so[bnd:bnd + tail_nt], sx[n1:n1 + int(ex_nt)]):
            if x != y:
                break
            pre += 1
    geo[rec] = dict(so=so, gs=gs, ge=ge, bnd=bnd, elo=elo, ts=ts, te=te, tail_dna=tail_dna, tail_pep=tail_pep,
                    beyond_dna=beyond_dna, beyond_pep=beyond_pep, ex_pep=ex_pep, ex_dna=ex_dna, pid=pid,
                    kph=kph, int_cod=int_cod, ex_cod=ex_cod)
    rows.append(dict(
        rec=rec, genome=r.genome, tax_class=r.tax_class, tRNA=r.tRNA if isinstance(r.tRNA, str) else "",
        lsr_unit=arch.loc[rec, "lsr_unit"] if rec in arch.index else np.nan, protein=pid,
        att_core=el.loc[rec, "att_core"], where=r.where,
        protein_aa=len(prot), in_element_aa=in_aa, tail_nt=tail_nt, tail_aa=tail_aa_n,
        stop_codon=r.stop_codon, tRNA_oriented=f"{int(ts)}-{int(te)}" if not np.isnan(te) else "",
        overhang_past_tRNA_5p_nt=r.overhang_past_tRNA_5p_nt,
        pfam_architecture=archs,
        last_domain=last.pfam if last is not None else "",
        last_domain_env_end=int(last.et) if last is not None else np.nan,
        last_domain_to_boundary_aa=(in_aa - int(last.et)) if last is not None else np.nan,
        last_lsr_domain=lastl.pfam if lastl is not None else "",
        last_lsr_domain_env_end=int(lastl.et) if lastl is not None else np.nan,
        last_lsr_domain_to_boundary_aa=(in_aa - int(lastl.et)) if lastl is not None else np.nan,
        domain_overlaps_tail=tail_overlap, tail_peptide=tail_pep,
        excised_tail_nt=ex_nt, excised_tail_aa=(len(ex_pep) if ex_pep is not None else np.nan),
        excised_tail_peptide=ex_pep if ex_pep is not None else "", excised_stop_elem_coord=ex_stop_ec,
        excised_stop_in_cargo_outer_arm=ex_in_cargo, excised_stop_arm=ex_arm,
        tail_shared_prefix_nt_integrated_vs_excised=pre,
        in_pairwise=(tail_aa_n >= 10)))
pe = pd.DataFrame(rows)
pe.to_csv(f"{OUT}/per_element.tsv", sep="\t", index=False)
pes = pe.set_index("rec")

# ---------------------------------------------------------------- A2 pairs of tails
use = pe[pe.in_pairwise].rec.tolist()
import random
rng = random.Random(1)


def shuf(t):
    l = list(t)
    rng.shuffle(l)
    return "".join(l)


pairs = []
for x, y in combinations(use, 2):
    gx, gy = geo[x], geo[y]
    k = tuple(sorted((gx["pid"], gy["pid"])))
    lid = idm.get(k, np.nan)
    tx, ty = pes.tRNA[x], pes.tRNA[y]
    same = "NA" if not tx or not ty else ("yes" if tx == ty else "no")
    bx, by = len(gx["beyond_dna"]) >= 30, len(gy["beyond_dna"]) >= 30
    pairs.append(dict(
        rec_a=x, rec_b=y, genome_a=pes.genome[x], genome_b=pes.genome[y],
        tRNA_a=tx, tRNA_b=ty, same_tRNA=same, lsr_identity=lid, lsr_bin=lsr_bin(lid),
        tail_aa_a=len(gx["tail_pep"]), tail_aa_b=len(gy["tail_pep"]),
        tail_pep_identity=identity(gx["tail_pep"], gy["tail_pep"], pal),
        tail_dna_identity=identity(gx["tail_dna"], gy["tail_dna"], nal),
        # null: the same alignment with the second tail shuffled (composition kept, seed 1)
        tail_pep_identity_shuffled=identity(gx["tail_pep"], shuf(gy["tail_pep"]), pal),
        tail_dna_identity_shuffled=identity(gx["tail_dna"], shuf(gy["tail_dna"]), nal),
        beyond_nt_a=len(gx["beyond_dna"]), beyond_nt_b=len(gy["beyond_dna"]),
        beyond_pep_identity=identity(gx["beyond_pep"], gy["beyond_pep"], pal) if bx and by else np.nan,
        beyond_dna_identity=identity(gx["beyond_dna"], gy["beyond_dna"], nal) if bx and by else np.nan,
        beyond_dna_identity_shuffled=identity(gx["beyond_dna"], shuf(gy["beyond_dna"]), nal) if bx and by else np.nan))
tp = pd.DataFrame(pairs)
tp.to_csv(f"{OUT}/tail_pairs.tsv", sep="\t", index=False)


def quant(s, p):
    s = s.dropna()
    return float(np.quantile(s, p)) if len(s) else np.nan


order = [">=0.9", "0.7-0.9", "0.5-0.7", "0.3-0.5", "none"]
summ = []
for same in ("yes", "no"):
    for b in order:
        s = tp[(tp.same_tRNA == same) & (tp.lsr_bin == b)]
        row = dict(same_tRNA=same, lsr_bin=b, n_pairs=len(s))
        for col in ("tail_pep_identity", "tail_dna_identity", "beyond_pep_identity", "beyond_dna_identity",
                    "tail_pep_identity_shuffled", "tail_dna_identity_shuffled"):
            v = s[col].dropna()
            row[col + "_n"] = len(v)
            row[col + "_median"] = quant(v, .5)
            row[col + "_q1"] = quant(v, .25)
            row[col + "_q3"] = quant(v, .75)
        summ.append(row)
summd = pd.DataFrame(summ)
summd.to_csv(f"{OUT}/tail_pair_summary.tsv", sep="\t", index=False)


# ---------------------------------------------------------------- A3 frames
def stop_scan(so, start0, frame_mod, mode):
    """end position (1-based) of the first in-frame stop codon. Codon starts p have p % 3 == frame_mod;
    real: codons whose last base is > start0 - 1 (p >= start0 - 2); control: p >= start0."""
    L = len(so)
    p = start0 - 2 if mode == "real" else start0
    while p % 3 != frame_mod:
        p += 1
    while p + 2 <= L:
        if CODON.get(so[p - 1:p + 2]) == "*":
            return p + 2
        p += 3
    return None


frows = []
bset = pe[(pe.tail_nt > 0) & pe.rec.isin(st[st.overhang_in_tRNA_nt.notna()].rec)]  # 60: tRNA at the boundary
for r in bset.itertuples():
    g = geo[r.rec]
    for f in (0, 1, 2):
        end = stop_scan(g["so"], g["bnd"] + 1, (g["gs"] + f) % 3, "real")
        frows.append(dict(set="boundary", rec=r.rec, tRNA=r.tRNA, frame=f, tRNA_len=int(g["te"] - g["ts"] + 1),
                          stop_end_oriented=end if end else np.nan,
                          nt_to_first_stop=(end - g["bnd"]) if end else np.nan,
                          open_through_tRNA=(end is None) or end > g["te"]))
bound = {r.rec: parse_iv(r.tRNA_ctx)[:2] for r in st.itertuples() if isinstance(r.tRNA_ctx, str)}
t2 = trna_all[trna_all.pseudo.fillna(0) == 0]


def ov(a, b):
    return max(0, min(a[1], b[1]) - max(a[0], b[0]) + 1)


for rec, d in t2.groupby("rec"):
    if rec not in ctxs:
        continue
    seq = ctxs[rec]
    L = len(seq)
    kept = []
    for x in d.sort_values("ctx_start").itertuples():
        iv = (x.ctx_start, x.ctx_end)
        if rec in bound and ov(iv, bound[rec]) > 0:
            continue
        if any(ov(iv, k[0]) > 0.5 * min(iv[1] - iv[0] + 1, k[0][1] - k[0][0] + 1) and k[1] == x.strand for k in kept):
            continue
        kept.append((iv, x.strand, x.name))
    for iv, strand, name in kept:
        so = seq if strand == "-" else rc(seq)  # the tRNA lies on the minus strand of the oriented sequence
        ts, te = (iv if strand == "-" else (L + 1 - iv[1], L + 1 - iv[0]))
        for f in (0, 1, 2):
            end = stop_scan(so, ts, (ts + f) % 3, "control")
            frows.append(dict(set="control", rec=rec, tRNA=name, frame=f, tRNA_len=te - ts + 1,
                              stop_end_oriented=end if end else np.nan,
                              nt_to_first_stop=(end - ts + 1) if end else np.nan,
                              open_through_tRNA=(end is None) or end > te))
fr = pd.DataFrame(frows)
fr.to_csv(f"{OUT}/frames.tsv", sep="\t", index=False)


def binom_sf(k, n, p):  # P(X >= k)
    return sum(math.comb(n, i) * p**i * (1 - p)**(n - i) for i in range(k, n + 1))


fs = []
for name, d in [("boundary_frame0", fr[(fr.set == "boundary") & (fr.frame == 0)]),
                ("boundary_frame1", fr[(fr.set == "boundary") & (fr.frame == 1)]),
                ("boundary_frame2", fr[(fr.set == "boundary") & (fr.frame == 2)]),
                ("boundary_frames1+2", fr[(fr.set == "boundary") & (fr.frame > 0)]),
                ("control_all_frames", fr[fr.set == "control"])]:
    fs.append(dict(group=name, n=len(d), n_open=int(d.open_through_tRNA.sum()),
                   frac_open=d.open_through_tRNA.mean(),
                   median_nt_to_first_stop=d.nt_to_first_stop.median(),
                   q1_nt=d.nt_to_first_stop.quantile(.25), q3_nt=d.nt_to_first_stop.quantile(.75),
                   n_no_stop_in_context=int(d.nt_to_first_stop.isna().sum()),
                   median_tRNA_len=d.tRNA_len.median()))
fsd = pd.DataFrame(fs)
bg = fr[((fr.set == "boundary") & (fr.frame > 0)) | (fr.set == "control")]
p_bg = float(bg.open_through_tRNA.mean())
fsd["pooled_background_frac_open"] = p_bg
fsd["binom_p_frame0_vs_pooled_background"] = [
    binom_sf(int(fsd.loc[0, "n_open"]), int(fsd.loc[0, "n"]), p_bg) if i == 0 else np.nan for i in range(len(fsd))]
fsd.to_csv(f"{OUT}/frames_summary.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- A4 pairs of related LSRs
ep = []
for x, y in combinations(pe.rec.tolist(), 2):
    k = tuple(sorted((geo[x]["pid"], geo[y]["pid"])))
    lid = idm.get(k, np.nan)
    if not (lid >= 0.7):
        continue
    gx, gy = geo[x], geo[y]
    ok_int = len(gx["tail_pep"]) >= 10 and len(gy["tail_pep"]) >= 10
    ok_ex = (gx["ex_pep"] is not None and gy["ex_pep"] is not None
             and len(gx["ex_pep"]) >= 10 and len(gy["ex_pep"]) >= 10)
    tx, ty = pes.tRNA[x], pes.tRNA[y]
    ep.append(dict(
        rec_a=x, rec_b=y, tRNA_a=tx, tRNA_b=ty,
        same_tRNA=("NA" if not tx or not ty else "yes" if tx == ty else "no"),
        lsr_identity=lid, lsr_bin=lsr_bin(lid),
        int_tail_aa_a=len(gx["tail_pep"]), int_tail_aa_b=len(gy["tail_pep"]),
        exc_tail_aa_a=len(gx["ex_pep"]) if gx["ex_pep"] is not None else np.nan,
        exc_tail_aa_b=len(gy["ex_pep"]) if gy["ex_pep"] is not None else np.nan,
        integrated_tail_pep_identity=identity(gx["tail_pep"], gy["tail_pep"], pal) if ok_int else np.nan,
        excised_tail_pep_identity=identity(gx["ex_pep"], gy["ex_pep"], pal) if ok_ex else np.nan,
        integrated_tail_dna_identity=identity(gx["tail_dna"], gy["tail_dna"], nal) if ok_int else np.nan,
        excised_tail_dna_identity=identity(gx["ex_dna"], gy["ex_dna"], nal) if ok_ex else np.nan))
epd = pd.DataFrame(ep)
epd.to_csv(f"{OUT}/excised_pairs.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- A5 the C-terminal peptide of the excised-circle tail
MOTIF = re.compile("RT.F")
mrows = []
for x in pe[pe.tail_nt > 0].itertuples():
    g = geo[x.rec]
    d = dict(rec=x.rec, tax_class=x.tax_class, tRNA=x.tRNA, phase=g["kph"],
             excised_tail_peptide=g["ex_pep"] or "", integrated_tail_peptide=g["tail_pep"])
    for tag, pep, cod in (("excised", g["ex_pep"] or "", g["ex_cod"]), ("integrated", g["tail_pep"], g["int_cod"])):
        m = MOTIF.search(pep)
        d[f"{tag}_motif"] = m.group(0) if m else ""
        d[f"{tag}_motif_aa_pos"] = m.start() if m else -1
        d[f"{tag}_motif_nt_from_junction"] = 3 * m.start() - g["kph"] if m else -1
        d[f"{tag}_motif_codons"] = " ".join(cod[3 * (m.start() + i):3 * (m.start() + i) + 3] for i in range(4)) if m else ""
    mrows.append(d)
mo = pd.DataFrame(mrows)
mo.to_csv(f"{OUT}/excised_motif.tsv", sep="\t", index=False)
hit = mo[mo.excised_motif != ""]
ms = [("elements_with_tail", len(mo)),
      ("excised_tail_with_motif", len(hit)),
      ("integrated_tail_with_motif", int((mo.integrated_motif != "").sum())),
      ("excised_motif_classes", hit.tax_class.nunique()),
      ("excised_motif_tRNAs", hit.loc[hit.tRNA != "", "tRNA"].nunique()),
      ("excised_motif_distinct_peptides", hit.excised_motif.nunique()),
      ("excised_motif_distinct_12nt", hit.excised_motif_codons.nunique()),
      ("excised_motif_nt_from_junction_min", int(hit.excised_motif_nt_from_junction.min())),
      ("excised_motif_nt_from_junction_max", int(hit.excised_motif_nt_from_junction.max()))]
ms += [(f"excised_motif_peptide_{k}", v) for k, v in Counter(hit.excised_motif).most_common()]
for i, aa in enumerate(("R", "T", "x", "F")):
    ms += [(f"excised_motif_codon_pos{i + 1}_{aa}_{k}", v)
           for k, v in Counter(c.split()[i] for c in hit.excised_motif_codons).most_common()]
msd = pd.DataFrame(ms, columns=["quantity", "value"])
msd.to_csv(f"{OUT}/excised_motif_summary.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- stdout summary
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 40)
print("elements", len(pe), "tail>0", int((pe.tail_nt > 0).sum()), "tail>=10aa", int(pe.in_pairwise.sum()))
print(fsd.T)
print(summd.iloc[:, :3].assign(**{c: summd[c] for c in ["tail_pep_identity_median", "tail_dna_identity_median",
                                                       "beyond_pep_identity_n", "beyond_pep_identity_median"]}))
print("excised pairs", len(epd))
print(msd.to_string(index=False))
