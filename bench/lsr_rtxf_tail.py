#!/usr/bin/env python
"""The R-T-x-F excised-circle tail of large serine recombinase (LSR) genes (shuai 2026-11-21).

Input: the output of bench/lsr_tail_all_hosts.py (T = .../lsr_rna_scar/2026-11-21_tail_all_hosts/: per_element.tsv, ctx.fna,
genes.tsv, lsr_analysed.faa, lsr_allvsall.m8) and the release sides folder (context_meta.tsv: flank lengths). Nothing in T is
edited. The geometry of lsr_tail_all_hosts.py is copied: per element the context is oriented so the LSR reads 5'->3' toward
the boundary B; gs / ge = CDS start / end (stop included), elo = the far element end (first element base), bnd = b = the last
element base at B; sx = so[gs..b] + so[elo..b] x 4 = the excised circle read from the gene start; n1 = b - gs + 1 = number of
sx bases at or before b; p = 0-based start of the first in-frame stop codon of sx; excised tail nt = p + 3 - n1; tail peptide
= codons with a base beyond b, stop excluded (ceil(nt/3) - 1 aa). The first tail codon can straddle b by up to 2 nt.
"Open frame" = analysed and stop_inside_element == no (CPR 169, other 75); "has an excised tail" = the excised circle has a
stop (CPR 168, other 75). Motif = regex RT.F (x = any residue except stop) in the excised tail peptide.
Coordinates are 1-based closed. "oriented element position" o = elo + k (k = 0 at the far element end);
"ctx" = context coordinate (plus: o, minus: L + 1 - o); "elem" = ctx - e1 + 1 (position in the element in its forward
orientation, the coordinates of the 2026-11-16 arm tables).

Questions (one output TSV family each, prefix q1_ .. q6_):
 1 anatomy of the motif in the tail, motif-anchored alignment (10 aa of in-element sequence + tail + stop), per-column residue
   counts, consensus / regex, relaxed pattern defined post hoc from single-residue variants (labelled POST HOC).
 2 chance expectation: frames +1 / +2 of the same excised-tail DNA window (stops break), reverse-complement frames, tail
   peptides shuffled 1,000x (seed 1), integrated tails, last 30 in-element aa before the junction.
 3 where the tail is encoded: element span of the tail DNA and of the RT.F codons; arm-table overlap (old elements);
   direct search for an inverted copy (>= 80 % identity, >= 25 aligned nt) of the tail part and of the last 40 nt before b
   (local alignment of the reverse complement inside the element), control = the tail of another random element.
 4 coding or DNA site: pairs of motif-positive elements (tail DNA = b - 30 nt .. stop), substitutions by codon position and
   synonymous vs nonsynonymous (single-mismatch codons) in the LSR frame vs +1 / +2, amino-acid identity per frame, stop
   position, indels; LSR clusters (mmseqs m8, identity >= 0.7 and min coverage >= 0.5, single linkage).
 5 C-termini of complete LSRs (stop_inside_element == yes) and an HMM of the motif-positive excised C-termini (hmmbuild of the
   anchored block, hmmsearch against the analysed LSR proteins and the six-frame translation of ctx.fna).
 6 the tRNA T-arm idea: codons / DNA columns of the motif, excised-tail DNA vs integrated-tail DNA (identity per offset),
   T-arm-like TTCGAA blocks, aragorn on the far element end.

Usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/lsr_rtxf_tail.py [threads<=6]
Output: /groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-21_rtxf_tail/
"""
import math
import os
import random
import re
import subprocess
import sys
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner, substitution_matrices
from scipy import stats

THREADS = min(6, int(sys.argv[1])) if len(sys.argv) > 1 else 4
T = "/groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-21_tail_all_hosts"
SIDES = "/groups/banfield/projects/multienv/findel/release/indel_mobility_gene_2026-11-20_sides"
R_OLD = "/groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16"
OUT = "/groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-21_rtxf_tail"
BAKTA = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
os.makedirs(OUT + "/tmp", exist_ok=True)
P = lambda f: os.path.join(OUT, f)
COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON11 = {a + b + c: AAS[i] for i, (a, b, c) in enumerate((x, y, z) for x in BASES for y in BASES for z in BASES)}
CODON4 = dict(CODON11, TGA="W")
MOTIF = re.compile("RT[^*]F")
SEED = 1


def rc(s):
    return s.translate(COMP)[::-1]


def translate(s, tab):
    return "".join(tab.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def read_fasta(path):
    d, k = {}, None
    for line in open(path):
        if line[0] == ">":
            k = line[1:].split()[0]
            d[k] = []
        elif k:
            d[k].append(line.strip())
    return {k: "".join(v).upper() for k, v in d.items()}


def fst(seq, start, tab):
    for p in range(start, len(seq) - 2, 3):
        if tab.get(seq[p:p + 3]) == "*":
            return p
    return None


def wr(df, name, **kw):
    df.to_csv(P(name), sep="\t", index=False, **kw)
    return df


# ------------------------------------------------------------------------------------------ load + geometry
pe = pd.read_csv(f"{T}/per_element.tsv", sep="\t", keep_default_na=False)
meta = pd.read_csv(f"{SIDES}/context_meta.tsv", sep="\t").set_index("rec")
ctx = read_fasta(f"{T}/ctx.fna")
genes = pd.read_csv(f"{T}/genes.tsv", sep="\t", keep_default_na=False)
genes = genes.set_index("gene")
for c in ("tail_nt_excised", "tail_nt_integrated", "dist_cds_end_to_boundary_nt"):
    pe[c] = pd.to_numeric(pe[c], errors="coerce")
A = pe[pe.analysed == 1].copy()
G = {}                       # per analysed element geometry
for r in A.itertuples():
    rec = r.rec
    seq = ctx[rec]
    L = len(seq)
    e1 = int(meta.loc[rec, "left_flank"]) + 1
    e2 = int(meta.loc[rec, "left_flank"]) + int(meta.loc[rec, "element_len"])
    g = genes.loc[r.lsr_protein]
    tab = CODON4 if int(g.table) == 4 else CODON11
    plus = g.strand == "+"
    so = seq if plus else rc(seq)
    gs, ge = (int(g.begin), int(g.end)) if plus else (L + 1 - int(g.end), L + 1 - int(g.begin))
    elo, bnd = (e1, e2) if plus else (L + 1 - e2, L + 1 - e1)
    sx = so[gs - 1:bnd] + so[elo - 1:bnd] * 4
    n1 = bnd - gs + 1
    p = fst(sx, 0, tab)
    d = dict(rec=rec, L=L, e1=e1, e2=e2, tab=tab, plus=plus, so=so, gs=gs, ge=ge, elo=elo, bnd=bnd, sx=sx, n1=n1, p=p,
             prot_full=g.protein)
    if p is not None:
        ex_nt = max(0, p + 3 - n1)
        ex_aa = (math.ceil(ex_nt / 3) - 1) if ex_nt > 0 else 0
        pro = translate(sx[:p], tab)
        d.update(ex_nt=ex_nt, ex_aa=ex_aa, pro=pro, tail=pro[len(pro) - ex_aa:] if ex_aa else "",
                 inel=pro[:len(pro) - ex_aa], c_first=3 * (len(pro) - ex_aa))
        assert d["tail"] == r.tail_peptide_excised, rec
        assert ex_nt == r.tail_nt_excised, rec
    G[rec] = d


def opos(d, idx):
    """oriented element position of sx index idx (idx >= n1: far element end, wrapped)"""
    return d["gs"] + idx if idx < d["n1"] else d["elo"] + (idx - d["n1"])


def to_ctx(d, o):
    return o if d["plus"] else d["L"] + 1 - o


def to_elem(d, o):
    return to_ctx(d, o) - d["e1"] + 1


def span_fwd(d, o1, o2):
    a, b = to_elem(d, o1), to_elem(d, o2)
    return min(a, b), max(a, b)


open_ = A[A.stop_inside_element == "no"]
OX = [r.rec for r in open_.itertuples() if G[r.rec]["p"] is not None]          # open frame + excised tail
isA = A.set_index("rec")
grp = {r: ("CPR" if isA.host_group[r] == "CPR" else "other") for r in OX}
two = {r: int(isA.two_unit_repeat_call[r]) for r in OX}
pos = {r: bool(MOTIF.search(G[r]["tail"])) for r in OX}
chk = Counter((grp[r], pos[r]) for r in OX)
print("open + excised tail:", Counter(grp.values()), "motif+:", {k: v for k, v in chk.items() if k[1]})
assert Counter(grp.values()) == {"CPR": 168, "other": 75}
assert chk[("CPR", True)] == 44 and chk[("other", True)] == 6, "motif counts differ from T/per_element.tsv"
assert ((isA.RTxF_excised == "yes") == pd.Series(pos).reindex(isA.index).fillna(False)).loc[OX].all()
POS = [r for r in OX if pos[r]]

# ------------------------------------------------------------------------------------------ LSR clusters (m8)
m8 = pd.read_csv(f"{T}/lsr_allvsall.m8", sep="\t", header=None, names=["q", "t", "fident", "qcov", "tcov", "bits"])
par = {r: r for r in A.rec}


def find(x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


for q, t, f, qc, tc in zip(m8.q, m8.t, m8.fident, m8.qcov, m8.tcov):
    if q != t and f >= 0.7 and min(qc, tc) >= 0.5 and q in par and t in par:
        par[find(q)] = find(t)
roots = {r: find(r) for r in A.rec}
cl_name = {}
for r in sorted(A.rec):
    cl_name.setdefault(roots[r], "C" + r)
CL = {r: cl_name[roots[r]] for r in A.rec}
csize = Counter(CL[r] for r in OX)
wr(pd.DataFrame([dict(rec=r, cluster=CL[r], group=grp[r], motif=int(pos[r]), two_unit=two[r]) for r in OX]), "q4_clusters.tsv")
pd.DataFrame([dict(cluster=c, n_open_excised=n, n_motif_pos=sum(1 for r in POS if CL[r] == c)) for c, n in csize.items()]
             ).sort_values("n_motif_pos", ascending=False).to_csv(P("q4_cluster_sizes.tsv"), sep="\t", index=False)

# ------------------------------------------------------------------------------------------ Q1 anatomy
rows = []
for r in OX:
    d = G[r]
    tail = d["tail"]
    m = MOTIF.search(tail)
    row = dict(rec=r, group=grp[r], phylum=isA.phylum[r], genome=isA.genome[r], tRNA=isA.tRNA_at_boundary[r], two_unit=two[r],
               tail_aa=len(tail), tail_nt=d["ex_nt"], motif=int(bool(m)))
    if m:
        i = m.start()
        row.update(motif_aa_from_junction=i + 1, motif_end_to_stop_aa=len(tail) - (i + 4), motif_peptide=m.group(0),
                   x_residue=m.group(0)[2], tail_marked=tail[:i] + "[" + m.group(0) + "]" + tail[i + 4:],
                   n_motifs_in_tail=len(MOTIF.findall(tail)))
    else:
        row.update(tail_marked=tail)
    rows.append(row)
Q1 = wr(pd.DataFrame(rows), "q1_anatomy.tsv")
pp = Q1[Q1.motif == 1]
summ = []
for name, sub in [("all", pp), ("CPR", pp[pp.group == "CPR"]), ("other", pp[pp.group == "other"]),
                  ("CPR two-unit", pp[(pp.group == "CPR") & (pp.two_unit == 1)]),
                  ("CPR no two-unit", pp[(pp.group == "CPR") & (pp.two_unit == 0)])]:
    if len(sub):
        summ.append(dict(set=name, n=len(sub), median_motif_aa_from_junction=sub.motif_aa_from_junction.median(),
                         min=sub.motif_aa_from_junction.min(), max=sub.motif_aa_from_junction.max(),
                         median_motif_end_to_stop_aa=sub.motif_end_to_stop_aa.median(),
                         min_end_to_stop=sub.motif_end_to_stop_aa.min(), max_end_to_stop=sub.motif_end_to_stop_aa.max(),
                         median_tail_aa=sub.tail_aa.median(), x_residues=dict(Counter(sub.x_residue)).__repr__()))
neg = Q1[Q1.motif == 0]
summ.append(dict(set="motif-negative (all open + excised)", n=len(neg), median_tail_aa=neg.tail_aa.median()))
wr(pd.DataFrame(summ), "q1_anatomy_summary.tsv")

PRE = 10
blocks = {}
for r in POS:
    d = G[r]
    i = MOTIF.search(d["tail"]).start()
    pre = d["inel"][-PRE:].rjust(PRE, "-") if len(d["inel"]) else "-" * PRE
    blocks[r] = (pre, d["tail"], i)
maxi = max(b[2] for b in blocks.values())
maxr = max(len(b[1]) - b[2] + 1 for b in blocks.values())         # + stop
left = PRE + maxi
width = left + maxr
aln = {}
for r, (pre, tail, i) in blocks.items():
    s = ("-" * (left - PRE - i)) + pre + tail + "*"
    aln[r] = s.ljust(width, "-")
with open(P("q1_motif_anchored_alignment.fasta"), "w") as fh:
    for r in POS:
        fh.write(f">{r} {grp[r]} two_unit={two[r]} {isA.genome[r]}\n{aln[r]}\n")
colrows = []
AAL = sorted(set("".join(aln.values())) - {"-"})
for c in range(width):
    rel = c - left
    cnt = Counter(aln[r][c] for r in POS if aln[r][c] != "-")
    n = sum(cnt.values())
    top = cnt.most_common(1)
    colrows.append(dict(column=c + 1, rel_to_R=rel, n=n, top=top[0][0] if top else "-", top_freq=round(top[0][1] / n, 3) if n else 0,
                        **{a: cnt.get(a, 0) for a in AAL}))
COLS = pd.DataFrame(colrows)
with open(P("q1_motif_anchored_column_counts.txt"), "w") as fh:
    fh.write("Motif-anchored alignment of %d motif-positive excised tails; column 0 = R of RT.F; the junction (first codon with a "
             "base beyond b) lies i aa upstream of R (i varies); 10 aa of in-element sequence precede it; * = stop.\n" % len(POS))
    fh.write(COLS.to_string(index=False) + "\n")
COLS.to_csv(P("q1_motif_anchored_column_counts.tsv"), sep="\t", index=False)


def consensus(rows_idx, lo=-8, hi=12, minn=20):
    out = []
    for rel in range(lo, hi + 1):
        rr = COLS[COLS.rel_to_R == rel].iloc[0]
        cnt = {a: rr[a] for a in AAL if rr[a] > 0}
        n = rr.n
        if n < minn:
            out.append("-")
            continue
        s = sorted(cnt.items(), key=lambda x: -x[1])
        if s[0][1] / n >= 0.5:
            out.append(s[0][0])
        elif (s[0][1] + s[1][1]) / n >= 0.6:
            out.append("[" + s[0][0] + s[1][0] + "]")
        else:
            out.append(".")
    return "".join(out)


CONS = consensus(None)
# consensus with one element per LSR cluster (the first motif-positive element of the cluster)
reps = {}
for r in POS:
    reps.setdefault(CL[r], r)
cc = []
for c in range(width):
    cnt = Counter(aln[r][c] for r in reps.values() if aln[r][c] != "-")
    cc.append(cnt)


def consensus_cnt(cnts, lo=-8, hi=12, minn=10):
    out = []
    for rel in range(lo, hi + 1):
        cnt = cnts[left + rel]
        n = sum(cnt.values())
        if n < minn:
            out.append("-")
            continue
        s = cnt.most_common(2) + [("", 0)]
        if s[0][1] / n >= 0.5:
            out.append(s[0][0])
        elif (s[0][1] + s[1][1]) / n >= 0.6:
            out.append("[" + s[0][0] + s[1][0] + "]")
        else:
            out.append(".")
    return "".join(out)


CONS_REP = consensus_cnt(cc)
print("consensus (R at index 8):", CONS, "| one per cluster (%d):" % len(reps), CONS_REP)
# x residue + flanking column frequency summary
xcol = COLS[COLS.rel_to_R == 2].iloc[0]
pat_rows = [dict(item="consensus_all_columns -8..+12 (R = position 9)", value=CONS, n=len(POS)),
            dict(item="consensus_one_per_cluster", value=CONS_REP, n=len(reps)),
            dict(item="x residue counts", value=str({a: int(xcol[a]) for a in AAL if xcol[a] > 0}), n=len(POS))]

# ---- relaxed pattern (POST HOC): single-residue variants of R, T, F in the motif-negative tails
rng = random.Random(SEED)
AA20 = "ACDEFGHIKLMNPQRSTVWY"
negs = [r for r in OX if not pos[r]]
two_neg = [r for r in negs if two[r] == 1]


def variant_count(rs, pat):
    rg = re.compile(pat)
    return sum(1 for r in rs if rg.search(G[r]["tail"]))


NSH = 200
shuf = []
for _ in range(NSH):
    sh = {}
    for r in OX:
        l = list(G[r]["tail"])
        rng.shuffle(l)
        sh[r] = "".join(l)
    shuf.append(sh)
vrows = []
for posn, wt in ((0, "R"), (1, "T"), (3, "F")):
    for aa in AA20:
        if aa == wt:
            continue
        mot = ["R", "T", "[^*]", "F"]
        mot[posn] = aa
        pat = "".join(mot)
        rg = re.compile(pat)
        obs_all = sum(1 for r in negs if rg.search(G[r]["tail"]))
        obs_two = sum(1 for r in two_neg if rg.search(G[r]["tail"]))
        obs_non = obs_all - obs_two
        exp = np.mean([sum(1 for r in negs if rg.search(sh[r])) for sh in shuf])
        exp2 = np.mean([sum(1 for r in two_neg if rg.search(sh[r])) for sh in shuf])
        vrows.append(dict(position=wt + str(posn + 1 if posn < 2 else 4), alt_aa=aa, variant_regex=pat, n_motif_negative_tails=len(negs),
                          obs_all_negative=obs_all, exp_shuffled_all=round(exp, 2), obs_two_unit_negative=obs_two,
                          n_two_unit_negative=len(two_neg), exp_shuffled_two_unit=round(exp2, 2), obs_no_two_unit_negative=obs_non))
VAR = pd.DataFrame(vrows)
VAR["enrich_two_unit"] = (VAR.obs_two_unit_negative + 0.5) / (VAR.exp_shuffled_two_unit + 0.5)
VAR["selected_post_hoc"] = ((VAR.obs_two_unit_negative >= 2) & (VAR.enrich_two_unit >= 3)).astype(int)
wr(VAR, "q1_relaxed_single_variants_POST_HOC.tsv")
alt = {0: "R", 1: "T", 3: "F"}
for v in VAR[VAR.selected_post_hoc == 1].itertuples():
    alt[{"R": 0, "T": 1, "F": 3}[v.position[0]]] += v.alt_aa
RELAXED = "[%s]-[%s]-x-[%s]" % (alt[0], alt[1], alt[3])
RELAXED_RE = re.compile("[%s][%s][^*][%s]" % (alt[0], alt[1], alt[3]))
print("relaxed (POST HOC):", RELAXED)
pat_rows.append(dict(item="relaxed pattern POST HOC (variants with >= 2 two-unit-negative hits and >= 3x shuffle expectation)",
                     value=RELAXED, n=int(VAR.selected_post_hoc.sum())))
CONS_RE = None


def cons_regex(cs):
    """core regex from the consensus around R: columns -3..+5 of the consensus string with '.' for unresolved"""
    toks = re.findall(r"\[[A-Z]{2}\]|.", cs)
    return toks


toks = cons_regex(CONS)
# index of R in tokens is 8 (columns -8..-1 = 8 tokens)
core = "".join(t if t not in "-" else "." for t in toks[8 - 3:8 + 6]).replace("[", "[").replace("-", ".")
CONS_CORE = core
CONS_RE = re.compile(core)
pat_rows.append(dict(item="consensus core regex (columns -3..+5 around R)", value=core, n=len(POS)))
wr(pd.DataFrame(pat_rows), "q1_patterns.tsv")


def count_in(rs, pat, field="tail"):
    rg = re.compile(pat) if isinstance(pat, str) else pat
    return sum(1 for r in rs if rg.search(G[r][field]))


relrows = []
for name, rs in [("CPR open+excised", [r for r in OX if grp[r] == "CPR"]), ("other open+excised", [r for r in OX if grp[r] == "other"]),
                 ("CPR two-unit", [r for r in OX if grp[r] == "CPR" and two[r]]),
                 ("CPR no two-unit", [r for r in OX if grp[r] == "CPR" and not two[r]]),
                 ("other two-unit", [r for r in OX if grp[r] == "other" and two[r]]),
                 ("other no two-unit", [r for r in OX if grp[r] == "other" and not two[r]])]:
    e = np.mean([sum(1 for r in rs if RELAXED_RE.search(sh[r])) for sh in shuf])
    relrows.append(dict(set=name, n=len(rs), strict_RT_x_F=count_in(rs, MOTIF), relaxed_POST_HOC=count_in(rs, RELAXED_RE),
                        relaxed_shuffled_expectation=round(e, 2), consensus_core=count_in(rs, CONS_RE)))
for name, f in [("integrated tails CPR", "CPR"), ("integrated tails other", "other")]:
    rs = [r for r in open_.rec if (grp.get(r) == f) or (r not in grp and (isA.host_group[r] == "CPR") == (f == "CPR"))]
    ti = [isA.tail_peptide_integrated[r] for r in rs]
    relrows.append(dict(set=name, n=len(rs), strict_RT_x_F=sum(1 for t in ti if MOTIF.search(t)),
                        relaxed_POST_HOC=sum(1 for t in ti if RELAXED_RE.search(t)), consensus_core=sum(1 for t in ti if CONS_RE.search(t))))
wr(pd.DataFrame(relrows), "q1_relaxed_counts_POST_HOC.tsv")

# ------------------------------------------------------------------------------------------ Q2 chance
def frames_peps(dna, tab):
    return [translate(dna[k:], tab) for k in range(3)]


def nmatch(pep, rg=MOTIF):
    return len(rg.findall(pep))


q2 = []
perel = []
for r in OX:
    d = G[r]
    tab = d["tab"]
    win = d["sx"][d["c_first"]:d["p"]]
    f = frames_peps(win, tab)
    assert f[0] == d["tail"]
    fr = frames_peps(rc(win), tab)
    li = isA.tail_peptide_integrated[r]
    last30 = d["inel"][-30:]
    perel.append(dict(rec=r, group=grp[r], two_unit=two[r], f0=nmatch(f[0]), f1=nmatch(f[1]), f2=nmatch(f[2]),
                      rc0=nmatch(fr[0]), rc1=nmatch(fr[1]), rc2=nmatch(fr[2]), integrated=nmatch(li), last30_inel=nmatch(last30),
                      win_nt=len(win), tail_aa=len(f[0])))
PE = pd.DataFrame(perel)
wr(PE, "q2_per_element_counts.tsv")
# integrated tails also for open frames without an excised stop
extra_int = [r for r in open_.rec if r not in OX]


def shuffle_counts(rs, field_tails, n=1000, seed=SEED):
    rg = random.Random(seed)
    tails = [list(t) for t in field_tails]
    tot, el = [], []
    for _ in range(n):
        t_ = 0
        e_ = 0
        for l in tails:
            rg.shuffle(l)
            k = len(MOTIF.findall("".join(l)))
            t_ += k
            e_ += k > 0
        tot.append(t_)
        el.append(e_)
    return np.array(tot), np.array(el)


sets = {"CPR": [r for r in OX if grp[r] == "CPR"], "other": [r for r in OX if grp[r] == "other"],
        "CPR two-unit": [r for r in OX if grp[r] == "CPR" and two[r]], "CPR no two-unit": [r for r in OX if grp[r] == "CPR" and not two[r]]}
sets["all"] = list(OX)
rows2 = []
for name, rs in sets.items():
    sub = PE[PE.rec.isin(rs)]
    n = len(sub)
    obs_el = int((sub.f0 > 0).sum())
    obs_tot = int(sub.f0.sum())
    tot, el = shuffle_counts(rs, [G[r]["tail"] for r in rs])
    alt_el = [int((sub[c] > 0).sum()) for c in ("f1", "f2", "rc0", "rc1", "rc2")]
    lam = np.mean(alt_el)
    rows2.append(dict(set=name, n_elements=n, observed_elements_with_motif=obs_el, observed_total_matches=obs_tot,
                      frame_p1_elements=alt_el[0], frame_p2_elements=alt_el[1], rc_frame0=alt_el[2], rc_frame1=alt_el[3],
                      rc_frame2=alt_el[4], mean_alt_frames=round(lam, 2),
                      shuffled_mean_elements=round(el.mean(), 2), shuffled_max_elements=int(el.max()),
                      shuffled_mean_total=round(tot.mean(), 2), P_shuffle_elements=(1 + (el >= obs_el).sum()) / 1001,
                      P_shuffle_total=(1 + (tot >= obs_tot).sum()) / 1001,
                      P_poisson_vs_alt_frames=stats.poisson.sf(obs_el - 1, max(lam, 0.5))))
wr(pd.DataFrame(rows2), "q2_observed_vs_expected.tsv")


def cluster_level(rs, n=1000):
    """clusters of the open + excised elements with >= 1 motif; null = tail peptides shuffled within element"""
    rg = random.Random(SEED)
    cl = sorted(set(CL[r] for r in rs))
    obs = len(set(CL[r] for r in rs if pos[r]))
    tails = [(CL[r], list(G[r]["tail"])) for r in rs]
    cnt = []
    for _ in range(n):
        hit = set()
        for c, l in tails:
            rg.shuffle(l)
            if MOTIF.search("".join(l)):
                hit.add(c)
        cnt.append(len(hit))
    cnt = np.array(cnt)
    return dict(n_clusters=len(cl), clusters_with_motif=obs, shuffled_mean_clusters=round(cnt.mean(), 2),
                shuffled_max_clusters=int(cnt.max()), P_shuffle_clusters=(1 + (cnt >= obs).sum()) / 1001)


wr(pd.DataFrame([dict(set=k, **cluster_level(v)) for k, v in sets.items()]), "q2_cluster_level.tsv")
rows2b = []
for name, rs in [("CPR", [r for r in open_.rec if isA.host_group[r] == "CPR"]), ("other", [r for r in open_.rec if isA.host_group[r] != "CPR"])]:
    ti = [isA.tail_peptide_integrated[r] for r in rs]
    obs = sum(1 for t in ti if MOTIF.search(t))
    tot, el = shuffle_counts(rs, ti)
    sub = PE[PE.rec.isin(rs)]
    l30 = [G[r]["inel"][-30:] for r in rs if r in G and G[r].get("p") is not None]
    rows2b.append(dict(set=name, n_open_frame=len(rs), integrated_tail_with_motif=obs, shuffled_mean=round(el.mean(), 2),
                       P_shuffle=(1 + (el >= obs).sum()) / 1001, last30_inel_with_motif=sum(1 for x in l30 if MOTIF.search(x)),
                       n_last30=len(l30)))
wr(pd.DataFrame(rows2b), "q2_integrated_and_inelement.tsv")
# fixed-composition null from the proteome-like background: the same in-element 30 aa shuffled
q2c = []
for name, rs in sets.items():
    l30 = [list(G[r]["inel"][-30:]) for r in rs]
    obs = sum(1 for x in l30 if MOTIF.search("".join(x)))
    q2c.append(dict(set=name, n=len(rs), last30_inel_with_motif=obs))
wr(pd.DataFrame(q2c), "q2_last30_inelement.tsv")

# ------------------------------------------------------------------------------------------ Q3 where encoded
def loc_al(q, tgt):
    al = PairwiseAligner()
    al.mode = "local"
    al.match_score, al.mismatch_score = 1, -1
    al.open_gap_score, al.extend_gap_score = -3, -1
    if len(q) < 10 or len(tgt) < 10:
        return None
    a = al.align(q, tgt)[0]
    qb, tb = a.aligned
    nq = int(sum(e - s for s, e in qb))
    mt = 0
    for (s1, e1_), (s2, e2_) in zip(qb, tb):
        mt += sum(1 for x, y in zip(q[s1:e1_], tgt[s2:e2_]) if x == y)
    span = (int(qb[0][0]), int(qb[-1][1]))
    gaps = 0
    for k in range(1, len(qb)):
        gaps += (qb[k][0] - qb[k - 1][1]) + (tb[k][0] - tb[k - 1][1])
    ident = mt / (nq + gaps) if nq else 0
    return dict(aligned_q=nq, ident=ident, q_span=span, t_span=(int(tb[0][0]), int(tb[-1][1])), qblocks=[(int(s), int(e)) for s, e in qb])


def pass_hit(h):
    return h is not None and h["aligned_q"] >= 25 and h["ident"] >= 0.8


arm = pd.read_csv(f"{R_OLD}/inverted_junction/arms_raw_all.tsv", sep="\t", keep_default_na=False)
oel = pd.read_csv(f"{R_OLD}/input/elements.tsv", sep="\t", keep_default_na=False)[["rec", "record_uid"]]
arm = arm.merge(oel, on="rec").drop_duplicates("record_uid").set_index("record_uid")


def arm_cov(uid, plus, f1, f2):
    """strict arm at the FAR end of the tail (plus: start arm s, minus: end arm e); is [f1,f2] inside the first range?"""
    if uid not in arm.index:
        return "", ""
    a = arm.loc[uid]
    col = a["strict_s_inv"] if plus else a["strict_e_inv"]
    if not col:
        return "no arm called", ""
    rng_ = col.split("|")[0]
    a1, a2 = (int(x) for x in rng_.split("-"))
    return col, "inside" if (f1 >= a1 and f2 <= a2) else ("partly" if (f2 >= a1 and f1 <= a2) else "outside")


rng3 = random.Random(SEED)
ctrl_pool = list(OX)
q3 = []
for r in OX:
    d = G[r]
    so, elo, bnd = d["so"], d["elo"], d["bnd"]
    elem_o = so[elo - 1:bnd]
    n1, p = d["n1"], d["p"]
    tail_dna = d["sx"][n1:p + 3]
    last40 = d["sx"][n1 - 40:n1]
    ex_nt = d["ex_nt"]
    o1, o2 = elo, elo + ex_nt - 1
    f1, f2 = span_fwd(d, o1, o2)
    row = dict(rec=r, group=grp[r], genome=isA.genome[r], tRNA=isA.tRNA_at_boundary[r], two_unit_call=two[r], motif=int(pos[r]),
               element_bp=len(elem_o), tail_nt=ex_nt, tail_span_oriented=f"{o1}-{o2}", tail_span_ctx=f"{to_ctx(d, o1)}-{to_ctx(d, o2)}",
               tail_span_elem=f"{f1}-{f2}", lsr_start_oriented=d["gs"], lsr_start_elem=to_elem(d, d["gs"]), element_end_b_elem=to_elem(d, bnd))
    if pos[r]:
        i = MOTIF.search(d["tail"]).start()
        c0 = d["c_first"] + 3 * i
        ro1, ro2 = opos(d, c0), opos(d, c0 + 11)
        row.update(rtxf_codons=d["sx"][c0:c0 + 12], rtxf_span_oriented=f"{ro1}-{ro2}", rtxf_span_elem="%d-%d" % span_fwd(d, ro1, ro2))
    uid = isA.record_uid[r]
    row["arm_table_far_end_strict"], row["tail_vs_arm_table"] = arm_cov(uid, d["plus"], f1, f2)
    hit_t = loc_al(rc(tail_dna), elem_o)
    hit_e = loc_al(rc(last40), elem_o)
    c_r = rng3.choice([x for x in ctrl_pool if x != r])
    cd = G[c_r]
    ctrl_tail = cd["sx"][cd["n1"]:cd["p"] + 3]
    hit_c = loc_al(rc(ctrl_tail), elem_o)
    row["control_tail_hit"] = int(pass_hit(hit_c))
    for nm, h, qlen, off in (("tail", hit_t, len(tail_dna), 0), ("last40", hit_e, 40, 0)):
        if h is None:
            row[nm + "_hit"] = 0
            continue
        row[nm + "_hit"] = int(pass_hit(h))
        row[nm + "_aligned_nt"] = h["aligned_q"]
        row[nm + "_identity"] = round(h["ident"], 3)
        ts, te = h["t_span"]
        row[nm + "_hit_oriented"] = f"{elo + ts}-{elo + te - 1}"
        row[nm + "_hit_elem"] = "%d-%d" % span_fwd(d, elo + ts, elo + te - 1)
        row[nm + "_hit_vs_LSR_start"] = ("upstream of the LSR start" if elo + te - 1 < d["gs"] else
                                           "inside the LSR CDS" if elo + ts <= d["ge"] else "beyond the LSR")
        row[nm + "_hit_dist_to_LSR_start_nt"] = d["gs"] - (elo + te - 1)
    if pass_hit(hit_t):
        # query positions of rc(tail): rc index k <-> tail position len-1-k ; coverage of the stop codon (tail last 3 nt)
        cov = np.zeros(len(tail_dna), bool)
        for s, e in hit_t["qblocks"]:
            for k in range(s, e):
                cov[len(tail_dna) - 1 - k] = True
        row["tail_nt_in_inverted_copy"] = int(cov.sum())
        row["stop_codon_in_inverted_copy"] = "yes" if cov[-3:].all() else ("partly" if cov[-3:].any() else "no")
        row["tail_covered_from_junction_nt"] = int(np.argmin(cov)) if not cov.all() else len(cov)
    if pass_hit(hit_t) and pass_hit(hit_e):
        # inner junction = rc(far-end start) | rc(last40): tail-hit must end where the last40 hit begins
        gap = hit_e["t_span"][0] - hit_t["t_span"][1]
        row["inner_junction_gap_nt"] = gap
        row["inner_junction_contiguous"] = int(abs(gap) <= 5)
    q3.append(row)
Q3 = wr(pd.DataFrame(q3), "q3_encoding_per_element.tsv")
q3s = []
for name, f in [("motif+ CPR two-unit", lambda x: x.motif == 1 and x.group == "CPR" and x.two_unit_call == 1),
                ("motif+ CPR no two-unit", lambda x: x.motif == 1 and x.group == "CPR" and x.two_unit_call == 0),
                ("motif+ other two-unit", lambda x: x.motif == 1 and x.group == "other" and x.two_unit_call == 1),
                ("motif+ other no two-unit", lambda x: x.motif == 1 and x.group == "other" and x.two_unit_call == 0),
                ("motif- CPR two-unit", lambda x: x.motif == 0 and x.group == "CPR" and x.two_unit_call == 1),
                ("motif- CPR no two-unit", lambda x: x.motif == 0 and x.group == "CPR" and x.two_unit_call == 0),
                ("motif- other two-unit", lambda x: x.motif == 0 and x.group == "other" and x.two_unit_call == 1),
                ("motif- other no two-unit", lambda x: x.motif == 0 and x.group == "other" and x.two_unit_call == 0)]:
    s = Q3[Q3.apply(f, axis=1)]
    if not len(s):
        q3s.append(dict(set=name, n=0))
        continue
    q3s.append(dict(set=name, n=len(s), tail_inverted_copy=int(s.tail_hit.sum()), last40_inverted_copy=int(s.last40_hit.sum()),
                    both_contiguous_inner_junction=int(s.get("inner_junction_contiguous", pd.Series(dtype=float)).fillna(0).sum()),
                    control_random_tail_hit=int(s.control_tail_hit.sum()),
                    tail_inside_arm_table=int((s.tail_vs_arm_table == "inside").sum()),
                    arm_table_no_arm=int((s.arm_table_far_end_strict == "no arm called").sum()),
                    median_tail_nt=s.tail_nt.median(),
                    median_tail_nt_in_inverted_copy=s.tail_nt_in_inverted_copy.median() if "tail_nt_in_inverted_copy" in s else np.nan,
                    stop_in_copy_yes=int((s.get("stop_codon_in_inverted_copy", pd.Series(dtype=str)) == "yes").sum()),
                    hit_upstream_of_LSR=int((s.get("tail_hit_vs_LSR_start", pd.Series(dtype=str)) == "upstream of the LSR start").sum())))
wr(pd.DataFrame(q3s), "q3_summary.tsv")
print(pd.DataFrame(q3s).to_string())

# ------------------------------------------------------------------------------------------ Q4 pairs
al4 = PairwiseAligner()
al4.mode = "global"
al4.match_score, al4.mismatch_score = 1, -1
al4.open_gap_score, al4.extend_gap_score = -3, -1


def seg_of(d):
    return d["sx"][d["n1"] - 30:d["p"] + 3], (d["n1"] - 30) % 3         # segment, frame phase of its first base (0 = codon start)


def pair_stats(ra, rb):
    da, db = G[ra], G[rb]
    sa, oa = seg_of(da)
    sb, ob = seg_of(db)
    a = al4.align(sa, sb)[0]
    cols = []       # (ia, ib)
    gaps = []
    blocks = list(zip(*a.aligned))
    mt = 0
    for (s1, e1_), (s2, e2_) in blocks:
        for k in range(e1_ - s1):
            cols.append((s1 + k, s2 + k))
    for k in range(1, len(blocks)):
        ga = blocks[k][0][0] - blocks[k - 1][0][1]
        gb = blocks[k][1][0] - blocks[k - 1][1][1]
        gaps.append(max(ga, gb))
    mt = sum(1 for i, j in cols if sa[i] == sb[j])
    ncol = len(cols) + sum(gaps) + (len(sa) - blocks[-1][0][1] if False else 0)
    ident = mt / (len(cols) + sum(gaps)) if cols else 0
    cmap = {i: j for i, j in cols}
    res = dict(rec_a=ra, rec_b=rb, cluster_a=CL[ra], cluster_b=CL[rb], same_cluster=int(CL[ra] == CL[rb]), group_a=grp[ra], group_b=grp[rb],
               len_a=len(sa), len_b=len(sb), nt_identity=round(ident, 3), n_cols=len(cols), n_gaps=len(gaps),
               indels_mult3=sum(1 for g in gaps if g % 3 == 0), indels_not_mult3=sum(1 for g in gaps if g % 3),
               stop_aligned=int(all(cmap.get(len(sa) - 3 + k) == len(sb) - 3 + k for k in range(3))),
               same_stop_codon=int(sa[-3:] == sb[-3:]))
    ma, mb = MOTIF.search(da["tail"]), MOTIF.search(db["tail"])
    res["motif_to_stop_aa_a"] = len(da["tail"]) - (ma.start() + 4)
    res["motif_to_stop_aa_b"] = len(db["tail"]) - (mb.start() + 4)
    res["motif_to_stop_equal"] = int(res["motif_to_stop_aa_a"] == res["motif_to_stop_aa_b"])
    for reg, test in (("all", lambda i: True), ("inel", lambda i: i < 30), ("tail", lambda i: i >= 30)):
        rcols = [(i, j) for i, j in cols if test(i)]
        res[f"{reg}_cols"] = len(rcols)
        res[f"{reg}_ungapped_identity"] = round(sum(1 for i, j in rcols if sa[i] == sb[j]) / len(rcols), 3) if rcols else np.nan
        for shift in (0, 1, 2):
            mm = Counter()
            nn = Counter()
            for i, j in rcols:
                cp = (oa + i + shift) % 3
                nn[cp] += 1
                if sa[i] != sb[j]:
                    mm[cp] += 1
            ncod = nsame = nsyn1 = nnon1 = 0
            for i in range(len(sa) - 2):
                if (oa + i + shift) % 3 or not test(i):
                    continue
                js = [cmap.get(i + k) for k in range(3)]
                if None in js or js[1] != js[0] + 1 or js[2] != js[0] + 2:
                    continue
                ca, cb = sa[i:i + 3], sb[js[0]:js[0] + 3]
                if "N" in ca or "N" in cb:
                    continue
                ncod += 1
                xa, xb = da["tab"].get(ca, "X"), db["tab"].get(cb, "X")
                nsame += xa == xb
                diff = sum(1 for k in range(3) if ca[k] != cb[k])
                if diff == 1:
                    if xa == xb:
                        nsyn1 += 1
                    else:
                        nnon1 += 1
            for cp in range(3):
                res[f"{reg}_s{shift}_mismatch_pos{cp + 1}"] = mm[cp]
                res[f"{reg}_s{shift}_cols_pos{cp + 1}"] = nn[cp]
            res[f"{reg}_s{shift}_codons_aligned"] = ncod
            res[f"{reg}_s{shift}_codons_same_aa"] = nsame
            res[f"{reg}_s{shift}_single_mismatch_syn"] = nsyn1
            res[f"{reg}_s{shift}_single_mismatch_nonsyn"] = nnon1
    return res


prs = []
for ra, rb in combinations(sorted(POS), 2):
    s = pair_stats(ra, rb)
    prs.append(s)
PRS = pd.DataFrame(prs)
wr(PRS, "q4_pairs_all.tsv")
sel_ = PRS[(PRS.nt_identity >= 0.6) & (PRS.nt_identity < 1)]
wr(sel_, "q4_pairs_0.6_to_<1.tsv")
repset = set(reps.values())


def summarise(df, label, reg="all"):
    out = dict(set=label, region=reg, n_pairs=len(df), n_elements=len(set(df.rec_a) | set(df.rec_b)),
               n_clusters=len(set(df.cluster_a) | set(df.cluster_b)))
    if not len(df):
        return out
    for sh in (0, 1, 2):
        pre = f"{reg}_s{sh}_"
        tm = sum(df[f"{pre}mismatch_pos{c}"].sum() for c in (1, 2, 3))
        out[f"shift{sh}_mismatches"] = int(tm)
        for c in (1, 2, 3):
            cols = df[f"{pre}cols_pos{c}"].sum()
            out[f"shift{sh}_pos{c}_mismatch_rate"] = round(df[f"{pre}mismatch_pos{c}"].sum() / cols, 3) if cols else np.nan
        sy, no = df[f"{pre}single_mismatch_syn"].sum(), df[f"{pre}single_mismatch_nonsyn"].sum()
        out[f"shift{sh}_single_mismatch_syn"] = int(sy)
        out[f"shift{sh}_single_mismatch_nonsyn"] = int(no)
        out[f"shift{sh}_syn_fraction"] = round(sy / (sy + no), 3) if sy + no else np.nan
        cod, same = df[f"{pre}codons_aligned"].sum(), df[f"{pre}codons_same_aa"].sum()
        out[f"shift{sh}_aa_identity_of_aligned_codons"] = round(same / cod, 3) if cod else np.nan
    out["frame_keeping_indels"] = int(df.indels_mult3.sum())
    out["frame_shifting_indels"] = int(df.indels_not_mult3.sum())
    out["pairs_with_stop_aligned"] = int(df.stop_aligned.sum())
    out["pairs_same_stop_codon"] = int(df.same_stop_codon.sum())
    out["pairs_equal_motif_to_stop_aa"] = int(df.motif_to_stop_equal.sum())
    return out


subsets4 = [("pairs 0.6<=id<1, all", sel_), ("pairs 0.6<=id<1, different LSR clusters", sel_[sel_.same_cluster == 0]),
            ("pairs 0.6<=id<1, same LSR cluster", sel_[sel_.same_cluster == 1]),
            ("pairs 0.6<=id<1, one element per cluster (representatives)", sel_[sel_.rec_a.isin(repset) & sel_.rec_b.isin(repset)]),
            ("pairs tail-region ungapped identity 0.6<=id<1, all", PRS[(PRS.tail_ungapped_identity >= 0.6) & (PRS.tail_ungapped_identity < 1)]),
            ("pairs tail-region 0.6<=id<1, different clusters",
             PRS[(PRS.tail_ungapped_identity >= 0.6) & (PRS.tail_ungapped_identity < 1) & (PRS.same_cluster == 0)]),
            ("pairs id < 0.6 (reference)", PRS[PRS.nt_identity < 0.6])]
S4 = [summarise(df_, lab, reg) for lab, df_ in subsets4 for reg in ("all", "inel", "tail")]
wr(pd.DataFrame(S4), "q4_summary.tsv")
# one number per pair of LSR clusters (pairs within / between clusters pooled per cluster pair): tail-region syn fraction of the
# LSR frame (shift 0) vs the mean of the two shifted frames, and the 3rd-vs-2nd-position mismatch rate
cprow = []
for (ca, cb), df_ in sel_.groupby(["cluster_a", "cluster_b"]):
    row = dict(cluster_a=ca, cluster_b=cb, n_pairs=len(df_))
    for sh in (0, 1, 2):
        sy, no = df_[f"tail_s{sh}_single_mismatch_syn"].sum(), df_[f"tail_s{sh}_single_mismatch_nonsyn"].sum()
        row[f"syn_fraction_shift{sh}"] = sy / (sy + no) if sy + no else np.nan
        row[f"n_single_mismatch_shift{sh}"] = int(sy + no)
    for c in (1, 2, 3):
        row[f"pos{c}_rate_shift0"] = df_[f"tail_s0_mismatch_pos{c}"].sum() / max(1, df_[f"tail_s0_cols_pos{c}"].sum())
    cprow.append(row)
CPR_ = pd.DataFrame(cprow)
CPR_["frame0_syn_gt_both_shifted"] = ((CPR_.syn_fraction_shift0 > CPR_.syn_fraction_shift1) & (CPR_.syn_fraction_shift0 > CPR_.syn_fraction_shift2)).astype(int)
CPR_["pos2_lowest_pos3_highest_shift0"] = ((CPR_.pos2_rate_shift0 < CPR_.pos1_rate_shift0) & (CPR_.pos3_rate_shift0 > CPR_.pos2_rate_shift0)).astype(int)
wr(CPR_, "q4_per_cluster_pair_tail_region.tsv")
ok_ = CPR_.dropna(subset=["syn_fraction_shift0", "syn_fraction_shift1", "syn_fraction_shift2"])
wr(pd.DataFrame([dict(n_cluster_pairs=len(CPR_), n_with_single_mismatch_codons=len(ok_),
                      frame0_syn_fraction_exceeds_both_shifted=int(ok_.frame0_syn_gt_both_shifted.sum()),
                      sign_test_P_one_sided=stats.binomtest(int(ok_.frame0_syn_gt_both_shifted.sum()), max(1, len(ok_)), 0.5, alternative="greater").pvalue,
                      pos2_lowest_and_pos3_above_pos2=int(CPR_.pos2_lowest_pos3_highest_shift0.sum()))]), "q4_cluster_pair_sign_test.tsv")
cp = sel_.groupby(["cluster_a", "cluster_b"]).size().reset_index(name="n_pairs")
wr(cp.sort_values("n_pairs", ascending=False), "q4_pairs_per_cluster_pair.tsv")

# pair identity histogram (all pairs)
wr(pd.DataFrame({"nt_identity_bin": pd.cut(PRS.nt_identity, [0, .4, .5, .6, .7, .8, .9, .99, 1.0001], right=False).astype(str)}
                ).value_counts().reset_index(name="n_pairs"), "q4_identity_histogram.tsv")

# ------------------------------------------------------------------------------------------ Q5 C-termini + HMM
LSRP = read_fasta(f"{T}/lsr_analysed.faa")
q5 = []
for r in A.rec:
    d = G[r]
    if isA.stop_inside_element[r] != "yes":
        continue
    prot = LSRP[r]
    last40, last60 = prot[-40:], prot[-60:]
    q5.append(dict(rec=r, group=isA.host_group[r], genome=isA.genome[r], lsr_aa=len(prot), last60=last60,
                   RTxF_last40=int(bool(MOTIF.search(last40))), RTxF_anywhere=int(bool(MOTIF.search(prot))),
                   consensus_core_last40=int(bool(CONS_RE.search(last40))), relaxed_POST_HOC_last40=int(bool(RELAXED_RE.search(last40)))))
Q5 = wr(pd.DataFrame(q5), "q5_complete_lsr_cterm.tsv")
print("complete LSRs", len(Q5), Q5.groupby("group")[["RTxF_last40", "RTxF_anywhere", "consensus_core_last40", "relaxed_POST_HOC_last40"]].sum().to_string())
# reconstructed excised-form C-termini of motif-positive elements
with open(P("q5_excised_cterminal_peptides.faa"), "w") as fh:
    for r in POS:
        fh.write(f">{r} last30inel+tail\n{G[r]['inel'][-30:]}{G[r]['tail']}\n")
# HMM from the anchored alignment (Stockholm)
with open(P("tmp/block.sto"), "w") as fh:
    fh.write("# STOCKHOLM 1.0\n")
    for r in POS:
        fh.write(f"{r} {aln[r].replace('*', '-').replace('-', '-')}\n")
    fh.write("//\n")
subprocess.run(f"{BAKTA}/hmmbuild --amino --symfrac 0.3 -n rtxf_block {P('rtxf_block.hmm')} {P('tmp/block.sto')} > {P('tmp/hmmbuild.log')}", shell=True, check=True)
with open(P("tmp/sixframe.faa"), "w") as fh:
    for r, s in ctx.items():
        if r not in G:
            continue
        for st, dna in (("+", s), ("-", rc(s))):
            for f in range(3):
                pep = translate(dna[f:], CODON11).replace("*", "X")
                fh.write(f">{r}|{st}{f}\n{pep}\n")
for nm, db in (("lsr_proteins", f"{T}/lsr_analysed.faa"), ("sixframe_ctx", P("tmp/sixframe.faa"))):
    subprocess.run(f"{BAKTA}/hmmsearch -E 10 --domE 10 --cpu {THREADS} --domtblout {P('tmp/hits_' + nm + '.domtbl')} -o /dev/null "
                   f"{P('rtxf_block.hmm')} {db}", shell=True, check=True)


def read_dom(path):
    out = []
    for ln in open(path):
        if ln[0] == "#":
            continue
        f = ln.split()
        out.append(dict(target=f[0], tlen=int(f[2]), qlen=int(f[5]), seq_E=float(f[6]), dom_cE=float(f[11]), dom_iE=float(f[12]),
                        score=float(f[13]), hmm_from=int(f[15]), hmm_to=int(f[16]), ali_from=int(f[17]), ali_to=int(f[18])))
    return pd.DataFrame(out)


h1 = read_dom(P("tmp/hits_lsr_proteins.domtbl"))
rows = []
for h in h1.itertuples():
    r = h.target
    prot = LSRP[r]
    seq = prot[h.ali_from - 1:h.ali_to]
    d = G[r]
    in_el = len(d["prot_full"]) if False else None
    rows.append(dict(rec=r, group=isA.host_group[r], motif_positive=int(r in pos and pos[r]), stop_inside_element=isA.stop_inside_element[r],
                     lsr_aa=len(prot), E_value=h.dom_iE, score=h.score, hmm_from=h.hmm_from, hmm_to=h.hmm_to, aa_from=h.ali_from, aa_to=h.ali_to,
                     aa_from_C_term=len(prot) - h.ali_to, peptide=seq, rtxf_in_hit=int(bool(MOTIF.search(seq)))))
H1 = wr(pd.DataFrame(rows).sort_values("E_value") if rows else pd.DataFrame(columns=["rec"]), "q5_hits_lsr_proteins.tsv")
h2 = read_dom(P("tmp/hits_sixframe_ctx.domtbl"))
rows = []
for h in h2.itertuples():
    r, fr = h.target.split("|")
    d = G[r]
    L = d["L"]
    st, f = fr[0], int(fr[1])
    n0 = f + 3 * (h.ali_from - 1) + 1
    n1_ = f + 3 * h.ali_to
    if st == "+":
        c1, c2 = n0, n1_
    else:
        c1, c2 = L + 1 - n1_, L + 1 - n0
    dna = ctx[r][c1 - 1:c2]
    pep = translate(dna if st == "+" else rc(dna), CODON11)
    gl = genes[(genes.index.str.startswith(r + "_g"))]
    lsr = genes.loc[isA.lsr_protein[r]]
    own_lsr = c2 >= int(lsr.begin) and c1 <= int(lsr.end)
    same_strand = (st == "+") == (lsr.strand == "+")
    rows.append(dict(rec=r, group=isA.host_group[r], motif_positive=int(pos.get(r, False)), frame=fr, E_value=h.dom_iE, score=h.score,
                     ctx_start=c1, ctx_end=c2, elem_start=c1 - d["e1"] + 1, elem_end=c2 - d["e1"] + 1,
                     location="inside element" if (c1 >= d["e1"] and c2 <= d["e2"]) else "flank/partly flank", strand=st,
                     same_strand_as_LSR=int(same_strand), overlaps_own_LSR_CDS=int(own_lsr), hmm_from=h.hmm_from, hmm_to=h.hmm_to,
                     peptide=pep, rtxf_in_hit=int(bool(MOTIF.search(pep)))))
H2 = pd.DataFrame(rows).sort_values("E_value") if rows else pd.DataFrame(columns=["rec", "E_value"])
H2["class"] = np.where(H2.location == "inside element",
                       np.where(H2.same_strand_as_LSR == 1, "inside element, LSR strand", "inside element, opposite strand (inner junction copy)"),
                       np.where(H2.same_strand_as_LSR == 1, "flank (host side) or element end, LSR strand", "flank, opposite strand"))
wr(H2, "q5_hits_sixframe.tsv")
sig = H2[H2.E_value <= 1e-3]
wr(sig.groupby(["class", "motif_positive"]).agg(n_hits=("rec", "size"), n_elements=("rec", "nunique"), hits_with_RTxF=("rtxf_in_hit", "sum"),
                                                 best_E=("E_value", "min")).reset_index(), "q5_hits_sixframe_summary_E1e-3.tsv")
print("hits lsr proteins:", len(H1), "E<=1e-3:", int((H1.E_value <= 1e-3).sum()) if len(H1) else 0,
      "| six-frame:", len(H2), "E<=1e-3:", int((H2.E_value <= 1e-3).sum()) if len(H2) else 0)

# ------------------------------------------------------------------------------------------ Q6 T-arm idea
cod_rows, dna_cols = [], []
win_dna = {}
for r in POS:
    d = G[r]
    i = MOTIF.search(d["tail"]).start()
    c0 = d["c_first"] + 3 * i
    w = d["sx"][c0 - 12:c0 + 24]
    win_dna[r] = w
    cod_rows.append(dict(rec=r, group=grp[r], two_unit=two[r], R=w[12:15], T=w[15:18], x=w[18:21], F=w[21:24], flank12_before=w[:12],
                         flank12_after=w[24:36], aa=d["tail"][i:i + 4], codon_before_R=w[9:12], aa_before_R=d["tail"][i - 1] if i > 0 else
                         (d["inel"][-1] if d["inel"] else "")))
CR = wr(pd.DataFrame(cod_rows), "q6_motif_codons_per_element.tsv")
codsum = []
for pos_name in ("R", "T", "x", "F", "codon_before_R"):
    cnt = Counter(CR[pos_name])
    for c, n in cnt.most_common():
        codsum.append(dict(position=pos_name, codon=c, aa=CODON11.get(c, "X"), n=n, fraction=round(n / len(CR), 3)))
wr(pd.DataFrame(codsum), "q6_motif_codon_usage.tsv")
for k in range(36):
    cnt = Counter(w[k] for w in win_dna.values())
    dna_cols.append(dict(rel_nt_to_R_codon=k - 12, **{b: cnt.get(b, 0) for b in "ACGT"}, top=cnt.most_common(1)[0][0],
                         top_freq=round(cnt.most_common(1)[0][1] / len(win_dna), 3)))
DC = wr(pd.DataFrame(dna_cols), "q6_dna_columns_anchored_on_R_codon.tsv")
with open(P("q6_dna_columns_anchored_on_R_codon.txt"), "w") as fh:
    fh.write("DNA column counts, %d motif-positive elements, rel 0 = first base of the R codon (RTxF = rel 0..11)\n" % len(POS))
    fh.write(DC.to_string(index=False) + "\n")
dna_cons = "".join(DC.top)
print("DNA consensus (rel -12..23):", dna_cons)

TARM = re.compile("TTCGA|TCGAA")         # T-arm TTCGAA core (either strand)
TARM6 = re.compile("TTCGAA")


def best_offset(a, b, maxoff=8, nmax=60):
    best = (0, -1)
    res = {}
    for off in range(-maxoff, maxoff + 1):
        m = n = 0
        for i in range(min(len(a), nmax)):
            j = i + off
            if 0 <= j < len(b):
                n += 1
                m += a[i] == b[j]
        if n >= 15:
            res[off] = m / n
            if m / n > best[0]:
                best = (m / n, off)
    return best, res


rows6 = []
rngc = random.Random(SEED)
exc_list = {}
for r in OX:
    d = G[r]
    exc = d["sx"][d["n1"]:d["p"] + 3]
    integ = d["so"][d["bnd"]:d["ge"]]
    exc_list[r] = (exc, integ)
for r in OX:
    d = G[r]
    exc, integ = exc_list[r]
    (bid, boff), resd = best_offset(exc, integ)
    id0 = resd.get(0, np.nan)
    lead = 0
    while lead < min(len(exc), len(integ)) and exc[lead] == integ[lead]:
        lead += 1
    # control: this tail vs the integrated tail of a random other element
    o = rngc.choice([x for x in OX if x != r])
    (cid, coff), _ = best_offset(exc, exc_list[o][1])
    loc = loc_al(exc[:80], integ[:80]) if len(exc) >= 15 and len(integ) >= 15 else None
    locc = loc_al(exc[:80], exc_list[o][1][:80]) if len(exc) >= 15 and len(exc_list[o][1]) >= 15 else None
    far = d["so"][d["elo"] - 1:d["elo"] - 1 + 80]
    rows6.append(dict(rec=r, group=grp[r], motif=int(pos[r]), two_unit=two[r], tRNA=isA.tRNA_at_boundary[r], exc_tail_nt=len(exc),
                      int_tail_nt=len(integ), shared_leading_nt=lead, identity_offset0_first60=round(id0, 3) if id0 == id0 else np.nan,
                      best_identity_first60=round(bid, 3), best_offset=boff, control_best_identity=round(cid, 3),
                      local_ident=round(loc["ident"], 3) if loc else np.nan, local_aligned_nt=loc["aligned_q"] if loc else 0,
                      local_ctrl_ident=round(locc["ident"], 3) if locc else np.nan, local_ctrl_aligned_nt=locc["aligned_q"] if locc else 0,
                      local_exc_span=("%d-%d" % (loc["q_span"][0] + 1, loc["q_span"][1])) if loc else "",
                      local_int_span=("%d-%d" % (loc["t_span"][0] + 1, loc["t_span"][1])) if loc else "",
                      tarm_core_in_exc_tail=len(TARM.findall(exc)), tarm_core_in_int_tail=len(TARM.findall(integ)),
                      TTCGAA_in_exc_tail=len(TARM6.findall(exc)), TTCGAA_in_int_tail=len(TARM6.findall(integ)),
                      tarm_core_in_far_end_80nt=len(TARM.findall(far)), exc_tail_start=exc[:30], int_tail_start=integ[:30]))
B6 = wr(pd.DataFrame(rows6), "q6_excised_vs_integrated_tail_dna.tsv")
sum6 = []
for name, f in [("motif+", B6.motif == 1), ("motif-", B6.motif == 0), ("motif+ CPR two-unit", (B6.motif == 1) & (B6.group == "CPR") & (B6.two_unit == 1)),
                ("motif- two-unit", (B6.motif == 0) & (B6.two_unit == 1)), ("all", B6.motif >= 0)]:
    s = B6[f]
    sum6.append(dict(set=name, n=len(s), median_shared_leading_nt=s.shared_leading_nt.median(),
                     median_best_identity=s.best_identity_first60.median(), median_control_best_identity=s.control_best_identity.median(),
                     frac_best_ge_0p6=round((s.best_identity_first60 >= 0.6).mean(), 3),
                     frac_control_ge_0p6=round((s.control_best_identity >= 0.6).mean(), 3),
                     median_offset0_identity=s.identity_offset0_first60.median(),
                     frac_offset0_ge_0p6=round((s.identity_offset0_first60 >= 0.6).mean(), 3),
                     local_ge14nt_ge80=int(((s.local_aligned_nt >= 14) & (s.local_ident >= 0.8)).sum()),
                     local_ctrl_ge14nt_ge80=int(((s.local_ctrl_aligned_nt >= 14) & (s.local_ctrl_ident >= 0.8)).sum()),
                     median_local_aligned_nt=s.local_aligned_nt.median(), median_local_ctrl_aligned_nt=s.local_ctrl_aligned_nt.median(),
                     elements_with_TTCGA_core_in_exc_tail=int((s.tarm_core_in_exc_tail > 0).sum()),
                     elements_with_TTCGA_core_in_int_tail=int((s.tarm_core_in_int_tail > 0).sum()),
                     elements_with_TTCGAA_in_exc_tail=int((s.TTCGAA_in_exc_tail > 0).sum()),
                     elements_with_TTCGAA_in_int_tail=int((s.TTCGAA_in_int_tail > 0).sum())))
wr(pd.DataFrame(sum6), "q6_summary_tail_dna.tsv")
# T-arm core at the motif: within +-6 nt of RTxF codons vs random windows of the same element tail
trows = []
rg6 = random.Random(SEED)
nhit = 0
nexp = []
for r in POS:
    d = G[r]
    w = win_dna[r]
    core = w[12 - 6:24 + 6] if False else w[6:30]
    nhit += bool(TARM.search(core)) or bool(TARM.search(rc(core)))
    exc = exc_list[r][0]
    cnt = 0
    for _ in range(200):
        k = rg6.randrange(0, max(1, len(exc) - 24))
        sub = exc[k:k + 24]
        cnt += bool(TARM.search(sub)) or bool(TARM.search(rc(sub)))
    nexp.append(cnt / 200)
exact = sum(1 for r in POS if win_dna[r][12:18] == "CGAACC")
rtx = Counter(win_dna[r][12:18] for r in POS)
trows.append(dict(test="motif-positive elements with TTCGA/TCGAA (either strand) in the 24 nt around RTxF (+-6 nt)", observed=nhit,
                  n=len(POS), expected_random_24nt_windows_of_same_tail=round(sum(nexp), 2)))
trows.append(dict(test="R-T codons exactly CGAACC (the T-arm antisense register ATT CGA ACC)", observed=exact, n=len(POS),
                  expected_random_24nt_windows_of_same_tail=""))
trows.append(dict(test="exact TTCGAA at nt -2..+3 around the R codon (preceding codon ends TT, R = CGA, T starts A)",
                  observed=sum(1 for r in POS if win_dna[r][10:16] == "TTCGAA"), n=len(POS), expected_random_24nt_windows_of_same_tail="%.3f (1/4096 per window)" % (len(POS) / 4096)))
trows.append(dict(test="TTCGAA anywhere in the 36-nt DNA window", observed=sum(1 for r in POS if "TTCGAA" in win_dna[r]), n=len(POS),
                  expected_random_24nt_windows_of_same_tail=""))
trows.append(dict(test="top RT codon pairs", observed=str(rtx.most_common(6)), n=len(POS), expected_random_24nt_windows_of_same_tail=""))
wr(pd.DataFrame(trows), "q6_tarm_at_motif.tsv")
# aragorn on the far element end (oriented first 200 nt)
with open(P("tmp/far_end.fna"), "w") as fh:
    for r in OX:
        d = G[r]
        fh.write(f">{r}\n{d['so'][d['elo'] - 1:d['elo'] + 199]}\n")
subprocess.run(f"{BAKTA}/aragorn -t -gcbact -w -o {P('tmp/far_end_aragorn.txt')} {P('tmp/far_end.fna')}", shell=True, check=True)
ar = defaultdict(list)
cur = None
for ln in open(P("tmp/far_end_aragorn.txt")):
    if ln.startswith(">"):
        cur = ln[1:].split()[0]
        continue
    m = re.match(r"\s*\d+\s+(tRNA-\S+)\s+(c?)\[(-?\d+),(\d+)\]\s+\S+\s+\((\w+)\)", ln)
    if m:
        ar[cur].append((m[1], m[2] == "c", int(m[3]), int(m[4]), m[5]))
arow = []
for r in OX:
    d = G[r]
    ex = d["ex_nt"]
    ov = [x for x in ar.get(r, []) if x[2] <= ex and x[3] >= 1]
    arow.append(dict(rec=r, group=grp[r], motif=int(pos[r]), two_unit=two[r], far_end_trna_calls=len(ar.get(r, [])),
                     calls_overlapping_tail_span=len(ov), calls=";".join(f"{x[0]}({x[4]}){'c' if x[1] else ''}[{x[2]},{x[3]}]" for x in ar.get(r, []))))
AR = wr(pd.DataFrame(arow), "q6_far_end_aragorn.tsv")
wr(AR.groupby("motif").agg(n=("rec", "size"), with_trna_call=("far_end_trna_calls", lambda s: int((s > 0).sum())),
                           overlapping_tail=("calls_overlapping_tail_span", lambda s: int((s > 0).sum()))).reset_index(), "q6_far_end_aragorn_summary.tsv")

# ---- does the motif window resemble the host tRNA (the T-arm idea)? local alignment of the 36-nt window (R codon -12 .. +23)
# against the element's host tRNA gene (sense) and its reverse complement; controls = other 36-nt windows of the same excised tail
tr = pd.read_csv(f"{T}/trnas_all.tsv", sep="\t", keep_default_na=False)
trrows = []
rgt = random.Random(SEED)
for r in OX:
    nm = isA.tRNA_at_boundary[r]
    if not nm:
        continue
    d = G[r]
    bctx = d["e2"] if d["plus"] else d["e1"]
    cand = tr[(tr.rec == r) & (tr.name == nm)].copy()
    if not len(cand):
        continue
    cand["dist"] = cand.apply(lambda x: max(0, int(x.ctx_start) - bctx, bctx - int(x.ctx_end)), axis=1)
    c = cand.sort_values("dist").iloc[0]
    tseq = ctx[r][int(c.ctx_start) - 1:int(c.ctx_end)]
    sense = tseq if c.strand == "+" else rc(tseq)
    # tRNA position of the T-arm core TTCGA (sense)
    ti = sense.find("TTCGA")
    exc = exc_list[r][0]

    def best(w):
        out = []
        for lab, tg in (("sense", sense), ("antisense", rc(sense))):
            h = loc_al(w, tg)
            if h:
                out.append((h["aligned_q"] * h["ident"], lab, h))
        o = max(out, key=lambda x: x[0]) if out else None
        return o
    row = dict(rec=r, group=grp[r], motif=int(pos[r]), tRNA=nm, tRNA_len=len(sense), T_arm_core_pos_in_tRNA=ti + 1 if ti >= 0 else "")
    if pos[r]:
        w = win_dna[r]
        o = best(w)
        row.update(window_best_strand=o[1], window_aligned_nt=o[2]["aligned_q"], window_identity=round(o[2]["ident"], 3),
                   window_tRNA_span="%d-%d" % (o[2]["t_span"][0] + 1, o[2]["t_span"][1]))
        ctl = []
        for _ in range(30):
            k = rgt.randrange(0, max(1, len(exc) - 36 + 1))
            ww = exc[k:k + 36]
            if len(ww) == 36 and abs(k - 18) > 6:
                oo = best(ww)
                ctl.append(oo[2]["aligned_q"] if oo and oo[2]["ident"] >= 0.8 else 0)
        row["control_windows_n"] = len(ctl)
        row["control_windows_with_ge14nt_ge0.8"] = sum(1 for x in ctl if x >= 14)
        # integrated tail start vs tRNA (sanity: must be the antisense tRNA)
        integ = exc_list[r][1][:36]
        oi = best(integ)
        row.update(integrated_start_best_strand=oi[1] if oi else "", integrated_start_aligned_nt=oi[2]["aligned_q"] if oi else 0,
                   integrated_start_identity=round(oi[2]["ident"], 3) if oi else np.nan)
    trrows.append(row)
TR = wr(pd.DataFrame(trrows), "q6_motif_window_vs_host_trna.tsv")
tp = TR[TR.motif == 1]
sum_tr = dict(n_motif_positive_with_trna=len(tp), window_ge14nt_ge80pct=int(((tp.window_aligned_nt >= 14) & (tp.window_identity >= 0.8)).sum()),
              window_best_strand=str(dict(Counter(tp.window_best_strand))),
              controls_windows_total=int(tp.control_windows_n.sum()), controls_windows_hit=int(tp["control_windows_with_ge14nt_ge0.8"].sum()),
              integrated_start_ge14nt_ge80pct=int(((tp.integrated_start_aligned_nt >= 14) & (tp.integrated_start_identity >= 0.8)).sum()),
              integrated_start_strand=str(dict(Counter(tp.integrated_start_best_strand))))
wr(pd.DataFrame([sum_tr]), "q6_motif_window_vs_host_trna_summary.tsv")
# position of the TTCGAA core from the junction in excised and integrated tails (positives)
prow = []
for r in POS:
    exc, integ = exc_list[r]
    pe_ = [m.start() for m in TARM6.finditer(exc)]
    pi_ = [m.start() for m in TARM6.finditer(integ)]
    prow.append(dict(rec=r, TTCGAA_nt_from_junction_excised=pe_[0] + 1 if pe_ else "", TTCGAA_nt_from_junction_integrated=pi_[0] + 1 if pi_ else "",
                     RT_codon_nt_from_junction=(d_ := G[r])["c_first"] + 3 * MOTIF.search(d_["tail"]).start() - d_["n1"] + 1))
wr(pd.DataFrame(prow), "q6_TTCGAA_positions.tsv")
# background codon usage of Arg / Thr in the in-element LSR codons of the same 50 elements (is CGA / ACC the usual choice?)
bg = {"R": Counter(), "T": Counter()}
for r in POS:
    d = G[r]
    cds = d["sx"][:d["n1"] - d["n1"] % 3]
    for k in range(0, len(cds) - 2, 3):
        a_ = d["tab"].get(cds[k:k + 3])
        if a_ in bg:
            bg[a_][cds[k:k + 3]] += 1
wr(pd.DataFrame([dict(aa=a_, codon=c_, n=n_, fraction=round(n_ / sum(cn.values()), 3)) for a_, cn in bg.items() for c_, n_ in cn.most_common()]),
   "q6_background_codon_usage_inelement_lsr.tsv")
# ------------------------------------------------------------------------------------------ examples
EX = pd.DataFrame([dict(rec=r, genome=isA.genome[r], tRNA=isA.tRNA_at_boundary[r], tail_marked=Q1.set_index("rec").tail_marked[r],
                        tail_span_elem=Q3.set_index("rec").tail_span_elem[r], tail_span_ctx=Q3.set_index("rec").tail_span_ctx[r],
                        rtxf_span_elem=Q3.set_index("rec").rtxf_span_elem[r], two_unit=two[r], group=grp[r])
                   for r in POS[:0] + sorted(POS, key=lambda x: (grp[x], -two[x], x))])
wr(EX, "examples_all_motif_positive.tsv")
print("done")
