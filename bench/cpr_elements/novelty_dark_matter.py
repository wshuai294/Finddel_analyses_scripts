"""CPR element novelty, Q5: dark-matter fractions of the element proteins.

Recomputed, uniform for the 180 elements >= 5 kb (pyrodigal proteins, novelty/work/prot.faa):
  no_pfam      no hit to full Pfam 36 (hmmsearch --cut_ga)
  bakta_hyp    the overlapping bakta v6.0 CDS (same strand, >= 80 % of the shorter) is "hypothetical protein" (no bakta CDS: counted hypothetical)
  dark2        both of the above (neither a Pfam domain nor a bakta product)
Copied (54 batch integrative elements, 939 proteins of IE_protein_clusters, shared by all numbers there): UniProtKB 2025_01 hit
(elsewhere_proteins.tsv up_n, e <= 1e-5 and qcov >= 0.5), HHpred PDB100 hit of the protein's family (hh_pdb.tsv pdb_class = confident), a
foldseek match of the modelled superfamily (master_superfamilies.tsv, only the 32 superfamilies modelled; reported among those) and the
curated genomes' function_class of 355 proteins (curated_cpr struct_annot: pfam/bakta, hhblits, fold-only, unknown).
Host baseline: (a) 20 batch CPR genomes pyrodigal + Pfam 36 (hostbase/), (b) the six curated Saccharibacteria genomes' own bakta annotation
(annot_genomes/*/bakta, whole genome).
Strata: catalogue sv_class of the element (majority), and the group type (batch EG / curated element / new CPRE).
usage: python novelty_dark_matter.py <novelty dir>
"""
import collections
import csv
import glob
import os
import sys

import pandas as pd

ND = sys.argv[1]
F = "/groups/banfield/projects/multienv/findel"
CAT = f"{F}/cpr_elements/2026-11-09"
RUN = f"{F}/batch/runs/2026-11-05_a2a5675"
IEP = f"{RUN}/CPR_IE_protein_clusters"
CUR = f"{F}/curated_cpr/summary/2026-11-06_50c1fe7"
W = f"{ND}/work"

E = pd.read_csv(f"{CAT}/elements.tsv", sep="\t", low_memory=False)
E = E[E.length >= 5000].copy()
E["group_type"] = E.apply(lambda r: "batch_EG" if pd.notna(r.batch_EG) else "curated_element" if pd.notna(r.curated_element) else "new_CPRE", axis=1)
E["sv_class_f"] = E.sv_class.fillna("unannotated")

# --- proteins and Pfam
prot = {}
for line in open(f"{W}/prot.faa"):
    if line[0] == ">":
        f = line[1:].split(" # ")
        pid = f[0].split()[0]
        prot[pid] = dict(element_id=pid.rsplit("_", 1)[0], start=int(f[1]), end=int(f[2]), strand=int(f[3]))
pfam = collections.defaultdict(set)
for line in open(f"{W}/pfam36.domtbl"):
    if line[0] != "#":
        f = line.split()
        pfam[f[0]].add(f[3])

# --- bakta CDS
bk = collections.defaultdict(list)
bt = f"{ND}/bakta/elements.tsv"
if os.path.exists(bt):
    for line in open(bt):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        if f[1] == "cds":
            bk[f[0]].append((int(f[2]), int(f[3]), 1 if f[4] == "+" else -1, f[7]))


def bakta_product(p):
    d = prot[p]
    best = None
    for s, e, st, prod in bk.get(d["element_id"], []):
        if st != d["strand"]:
            continue
        ov = min(e, d["end"]) - max(s, d["start"]) + 1
        if ov >= 0.8 * min(e - s + 1, d["end"] - d["start"] + 1):
            best = prod
            break
    return best


rows = []
for p, d in prot.items():
    prod = bakta_product(p) if bk else None
    hyp = (prod is None) or prod in ("hypothetical protein", "")
    rows.append(dict(protein=p, element_id=d["element_id"], aa=(d["end"] - d["start"] + 1) // 3, no_pfam=int(p not in pfam),
                     bakta_product=prod if prod is not None else "", bakta_hyp=int(hyp) if bk else ""))
P = pd.DataFrame(rows).merge(E[["element_id", "sv_class_f", "group_type", "length"]], on="element_id", how="left")
if bk:
    P["dark2"] = ((P.no_pfam == 1) & (P.bakta_hyp == 1)).astype(int)
P.to_csv(f"{W}/dark_matter_proteins.tsv", sep="\t", index=False)


def summ(g, label):
    d = dict(stratum=label, n_elements=g.element_id.nunique(), n_proteins=len(g), frac_no_pfam=round(g.no_pfam.mean(), 3))
    if bk:
        d.update(frac_bakta_hypothetical=round(pd.to_numeric(g.bakta_hyp).mean(), 3), frac_dark2=round(g.dark2.mean(), 3))
    d["median_aa"] = int(g.aa.median())
    return d


out = [summ(P, "all_elements_ge5kb")]
for k, g in P.groupby("group_type"):
    out.append(summ(g, f"group_type:{k}"))
for k, g in P.groupby("sv_class_f"):
    out.append(summ(g, f"sv_class:{k}"))
# size classes
P["size_class"] = pd.cut(P.length, [0, 10000, 20000, 50000, 1e9], labels=["5-10kb", "10-20kb", "20-50kb", ">50kb"])
for k, g in P.groupby("size_class", observed=True):
    out.append(summ(g, f"size:{k}"))

# --- copied layers, 54 IEs
pa = pd.read_csv(f"{IEP}/proteins_annotated.tsv", sep="\t", low_memory=False)
ep = pd.read_csv(f"{IEP}/elsewhere_proteins.tsv", sep="\t", low_memory=False).set_index("protein")
hh = pd.read_csv(f"{IEP}/hh_pdb.tsv", sep="\t").set_index("rep")   # family = 30 % cluster, keyed by its representative protein (= clu30)
ms = pd.read_csv(f"{IEP}/master_superfamilies.tsv", sep="\t").set_index("sf")
pa["pfam_hit"] = pa.pfam.notna() & (pa.pfam.astype(str) != "")
pa["bakta_named"] = pa.bakta_product.notna() & (pa.bakta_product.astype(str) != "") & (pa.bakta_product != "hypothetical protein")
pa["up_hit"] = pa.protein.map(lambda x: (ep.loc[x, "up_n"] > 0) if x in ep.index and pd.notna(ep.loc[x, "up_n"]) else False)
pa["hh_confident"] = pa.clu30.map(lambda f: hh.loc[f, "pdb_class"] == "confident" if f in hh.index else False)
pa["modelled"] = pa.superfamily_id.map(lambda s: bool(ms.loc[s, "modelled"]) if s in ms.index else False)
pa["fold_hit"] = pa.superfamily_id.map(lambda s: bool(pd.notna(ms.loc[s, "fs_pdb"]) or pd.notna(ms.loc[s, "fs_alphafold_swissprot"]) or
                                                      pd.notna(ms.loc[s, "fs_bfvd"])) if s in ms.index else False)
pa["dark4"] = (~pa.pfam_hit) & (~pa.bakta_named) & (~pa.up_hit) & (~pa.hh_confident)
c = dict(stratum="copied: 54 IEs, 939 proteins", n_elements=pa.element.nunique(), n_proteins=len(pa),
         frac_no_pfam=round(1 - pa.pfam_hit.mean(), 3), frac_bakta_hypothetical=round(1 - pa.bakta_named.mean(), 3),
         frac_no_uniprot=round(1 - pa.up_hit.mean(), 3), frac_no_hhpred_pdb_confident=round(1 - pa.hh_confident.mean(), 3),
         frac_dark4=round(pa.dark4.mean(), 3), median_aa=int(pa.aa_len.median()))
mm = pa[pa.modelled]
c["n_modelled_proteins"] = len(mm)
c["frac_modelled_no_fold_hit"] = round(1 - mm.fold_hit.mean(), 3) if len(mm) else ""
out.append(c)
rec = pa[pa.is_recombinase.astype(str) == "True"]
oth = pa[pa.is_recombinase.astype(str) != "True"]
out.append(dict(stratum="copied: 54 IEs, non-recombinase proteins", n_proteins=len(oth), frac_no_pfam=round(1 - oth.pfam_hit.mean(), 3),
                frac_bakta_hypothetical=round(1 - oth.bakta_named.mean(), 3), frac_no_uniprot=round(1 - oth.up_hit.mean(), 3),
                frac_no_hhpred_pdb_confident=round(1 - oth.hh_confident.mean(), 3), frac_dark4=round(oth.dark4.mean(), 3)))

# --- copied: curated 355 proteins
sa = pd.read_csv(f"{CUR}/struct_annot/protein_annotation.tsv", sep="\t", low_memory=False)
cnt = sa.source.value_counts()
out.append(dict(stratum="copied: curated Saccharibacteria elements (struct_annot)", n_elements=sa.element.nunique(), n_proteins=len(sa),
                frac_no_pfam=round((sa.pfam.isna() | (sa.pfam.astype(str) == "")).mean(), 3),
                frac_bakta_hypothetical=round((sa.bakta_product.isna() | (sa.bakta_product == "hypothetical protein")).mean(), 3),
                frac_unknown_after_all=round((sa.source == "unknown").mean(), 3), note=";".join(f"{k}:{v}" for k, v in cnt.items())))

# --- host baselines
hb = f"{ND}/hostbase"
if os.path.exists(f"{hb}/pfam36.domtbl"):
    n = collections.Counter()
    for line in open(f"{hb}/prot.faa"):
        if line[0] == ">":
            n[line[1:].split("|")[0]] += 1
    hit = collections.defaultdict(set)
    for line in open(f"{hb}/pfam36.domtbl"):
        if line[0] != "#":
            f = line.split()
            hit[f[0].split("|")[0]].add(f[0])
    tot = sum(n.values())
    nh = sum(len(v) for v in hit.values())
    out.append(dict(stratum="host baseline: 20 batch CPR genomes (pyrodigal + Pfam 36 GA)", n_elements=len(n), n_proteins=tot,
                    frac_no_pfam=round(1 - nh / tot, 3)))
    per = [round(1 - len(hit[g]) / n[g], 3) for g in n]
    out[-1]["note"] = f"per genome range {min(per)}-{max(per)}"
hbk = f"{hb}/bakta/genomes.tsv"
if os.path.exists(hbk):
    n = collections.Counter()
    h = collections.Counter()
    for line in open(hbk):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) > 7 and f[1] == "cds":
            n[f[0]] += 1
            h[f[0]] += f[7] == "hypothetical protein"
    if n:
        out.append(dict(stratum=f"host baseline: bakta on {len(n)} of the 20 CPR genomes", n_elements=len(n), n_proteins=sum(n.values()),
                        frac_bakta_hypothetical=round(sum(h.values()) / sum(n.values()), 3),
                        note="per genome " + ";".join(f"{g}:{round(h[g] / n[g], 3)}" for g in n)))
D = pd.DataFrame(out)
D.to_csv(f"{ND}/dark_matter.tsv", sep="\t", index=False)
print(D.to_string())
