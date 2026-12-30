"""CPR element novelty, Q4: do the signature proteins of the CPR integrative elements (SF001 LSR, SF002 TorI-like RDF, SF004 DUF5659,
SF006 63 aa no-relative protein, SF017 CPR / DPANN wHTH) occur on non-CPR contigs of the soil + CoronaMine assemblies, and is a serine
recombinase next to them?

Inputs (run_cpr_novelty_asmsearch_slurm.sh, one set per assembly): <sample>.diamond.tsv (assembly proteins vs the 103 member proteins of the
five superfamilies), <sample>.sf.tbl (hmmsearch of the SF002 / SF004 / SF006 / SF017 family HMMs, E <= 1e-3), <sample>.pfam.tbl (Pfam 36
Resolvase / Recombinase / Zn_ribbon_recom / Phage_integrase, --cut_ga). Contig taxonomy = GTDB-Tk of the sample (run2: GTDB/gtdbtk.all.summary.tsv;
susan / susan2: results/susan_nc|susan2/gtdb_out), contigs absent from it or "Unclassified" are reported as unclassified, never as non-CPR.
A hit = the HMM at E <= 1e-5 or diamond e <= 1e-5 with >= 60 % of the member protein aligned and >= 30 % identity.
Neighbourhood: a serine recombinase gene (Resolvase and Recombinase Pfam hits on one protein, GA) whose extent lies within 10 kb of the
signature gene on the same contig.
Outputs: outside_cpr_hits.tsv (one row per hit gene), work/outside_cpr_summary.tsv.
usage: python novelty_outside_cpr.py <novelty dir>
"""
import collections
import os
import re
import sys

import pandas as pd

ND = sys.argv[1]
AS = f"{ND}/asm_search"
F = "/groups/banfield/projects/multienv/findel"
SAMPLES = ["soil_1", "soil_s1_1", "soil_s1_2", "soil_s3_1", "soil_s3_2", "soil_s4_1", "soil_s4_2", "soil_2", "susan", "susan2"]
DPANN = re.compile(r"Nanobdell|Nanoarch|Micrarch|Aenigmarch|Huberarch|Undinarch|Altiarch|Iainarch|Woese|Pacearch|Diapherotroph|Parvarch|"
                   r"Nanohalo|Mamarch|Methanobacteri.*Nano|Aenigmatarch", re.I)
WINDOW = 10000
SFS = ["SF001", "SF002", "SF004", "SF006", "SF017"]


def gtdb_path(s):
    if s == "susan":
        return f"{F}/results/susan_nc/gtdb_out/gtdbtk.all.summary.tsv"
    if s == "susan2":
        return f"{F}/results/susan2/gtdb_out/gtdbtk.all.summary.tsv"
    return f"/home/shuaiw/borg/paper/run2/{s}/GTDB/gtdbtk.all.summary.tsv"


def faa_path(s):
    p = f"/home/shuaiw/borg/paper/run2/{s}/prodigal/{s}.faa"
    return p if os.path.exists(p) and s != "soil_2" else f"{ND}/asm_proteins/{s}.faa"


def tax_class(cls):
    if not cls or cls.startswith("Unclassified"):
        return "unclassified", cls or ""
    if "p__Patescibacteri" in cls:
        return "CPR", cls
    if cls.startswith("d__Archaea") and DPANN.search(cls):
        return "DPANN", cls
    return "other", cls


def contig_of(p):
    return p.rsplit("_", 1)[0]


def read_tbl(path, col_e=4, col_s=5):
    out = []
    if not os.path.exists(path):
        return out
    for line in open(path):
        if line[0] == "#":
            continue
        f = line.split()
        out.append((f[0], f[2], float(f[col_e]), float(f[col_s])))   # target, query model, evalue, score
    return out


rows, per_sample = [], []
for s in SAMPLES:
    if not os.path.exists(f"{AS}/{s}.pfam.tbl"):
        per_sample.append(dict(sample=s, status="not searched"))
        continue
    tx = {}
    if os.path.exists(gtdb_path(s)):
        g = pd.read_csv(gtdb_path(s), sep="\t", usecols=["user_genome", "classification"])
        tx = dict(zip(g.user_genome, g.classification))
    # signature hits
    hits = collections.defaultdict(dict)    # gene -> {sf: (method, score/ident)}
    if os.path.exists(f"{AS}/{s}.diamond.tsv"):
        d = pd.read_csv(f"{AS}/{s}.diamond.tsv", sep="\t", header=None,
                        names="q t pident length qlen slen qs qe ss se e bits".split())
        d["sf"] = d.t.str.split("|").str[0]
        d["scov"] = (d.se - d.ss + 1) / d.slen
        d = d[(d.e <= 1e-5) & (d.pident >= 30) & (d.scov >= 0.6)]
        for (q, sf), gg in d.groupby(["q", "sf"]):
            b = gg.sort_values("bits", ascending=False).iloc[0]
            hits[q][sf] = dict(diamond_pident=b.pident, diamond_scov=round(b.scov, 2), diamond_bits=b.bits, diamond_ref=b.t.split("|")[1])
    for tgt, model, e, sc in read_tbl(f"{AS}/{s}.sf.tbl"):
        if e <= 1e-5:
            hits[tgt].setdefault(model, {}).update(hmm_evalue=e, hmm_score=sc)
    # serine recombinases = proteins with Resolvase + Recombinase GA hits; tyrosine = Phage_integrase
    pf = collections.defaultdict(set)
    for tgt, model, e, sc in read_tbl(f"{AS}/{s}.pfam.tbl"):
        pf[tgt].add(model)
    lsr = {p for p, m in pf.items() if "Resolvase" in m and "Recombinase" in m}
    ser_any = {p for p, m in pf.items() if m & {"Resolvase", "Recombinase"} and "Phage_integrase" not in m}
    tyr = {p for p, m in pf.items() if "Phage_integrase" in m}
    # coordinates of the genes on contigs that hold a signature hit, and of every recombinase gene
    need_contigs = {contig_of(p) for p in hits}
    coord = {}
    for line in open(faa_path(s)):
        if line[0] != ">":
            continue
        pid = line[1:].split()[0]
        c = contig_of(pid)
        if c in need_contigs or pid in lsr or pid in ser_any or pid in tyr:
            f = line.split(" # ")
            coord[pid] = (c, int(f[1]), int(f[2]), int(f[3]))
    by_contig = collections.defaultdict(list)
    for p in lsr | ser_any | tyr:
        if p in coord:
            by_contig[coord[p][0]].append(p)
    for gene, hd in hits.items():
        c = contig_of(gene)
        t, cls = tax_class(tx.get(c, ""))
        st, en = coord.get(gene, (c, 0, 0, 0))[1:3]
        for sf, h in hd.items():
            near = []
            for r in by_contig.get(c, []):
                if r == gene:
                    continue
                rs, re_ = coord[r][1:3]
                gap = max(rs - en, st - re_, 0)
                if gap <= WINDOW:
                    near.append((gap, r, "LSR" if r in lsr else "tyr" if r in tyr else "serine_partial"))
            near.sort()
            rows.append(dict(sample=s, gene=gene, contig=c, gene_start=st, gene_end=en, superfamily=sf, taxon_class=t, gtdb=cls,
                             gene_is_recombinase=("LSR" if gene in lsr else "tyr" if gene in tyr else ""),
                             lsr_within_10kb=int(any(n[2] == "LSR" for n in near)),
                             tyr_within_10kb=int(any(n[2] == "tyr" for n in near)),
                             any_recombinase_within_10kb=int(bool(near)),
                             nearest_recombinase=(f"{near[0][1]}({near[0][2]},{near[0][0]} bp)" if near else ""), **h))
    per_sample.append(dict(sample=s, status="ok", n_lsr_genes=len(lsr), n_lsr_unclassified=sum(1 for p in lsr if not tax_class(tx.get(contig_of(p), ""))[0] != "unclassified"),
                           n_lsr_other=sum(1 for p in lsr if tax_class(tx.get(contig_of(p), ""))[0] == "other"),
                           n_lsr_CPR=sum(1 for p in lsr if tax_class(tx.get(contig_of(p), ""))[0] == "CPR"),
                           n_lsr_DPANN=sum(1 for p in lsr if tax_class(tx.get(contig_of(p), ""))[0] == "DPANN")))
T = pd.DataFrame(rows)
T.insert(0, "source", "assembly")
# IMG/VR v5 UViGs (novelty_imgvr_context.py): same columns, host class = IMG/VR's own host prediction (blank = no prediction)
ivc = f"{ND}/imgvr_ctx/imgvr_context.tsv"
if os.path.exists(ivc):
    iv = pd.read_csv(ivc, sep="\t")
    iv["taxon_class"] = iv.hostcat if "hostcat" in iv else iv.host_taxonomy.map(
        lambda h: "unclassified" if pd.isna(h) else "CPR" if "Patescibacteri" in str(h) else "DPANN" if DPANN.search(str(h)) else "other")
    iv = iv.rename(columns={"uvig": "contig", "host_taxonomy": "gtdb"})
    iv["source"] = "IMG/VR v5"
    iv["sample"] = "IMG/VR v5"
    T = pd.concat([T, iv[[c for c in iv.columns if c in T.columns or c in ("hmm_score", "hmm_evalue", "uvig_length", "n_virus_hallmarks", "quality", "ecosystem")]]],
                  ignore_index=True)
T.to_csv(f"{ND}/outside_cpr_hits.tsv", sep="\t", index=False)
S = pd.DataFrame(per_sample)
S.to_csv(f"{ND}/work/outside_cpr_samples.tsv", sep="\t", index=False)
print(S.to_string())
if len(T):
    A = T[T.source == "assembly"]
    print(A.groupby(["superfamily", "taxon_class"]).size().unstack(fill_value=0).to_string())
    print(A[A.superfamily != "SF001"].groupby(["superfamily", "taxon_class"]).agg(
        genes=("gene", "size"), lsr10=("lsr_within_10kb", "sum"), tyr10=("tyr_within_10kb", "sum"),
        any10=("any_recombinase_within_10kb", "sum")).to_string())

# --- cassette co-occurrence: SF004 (DUF5659) gene with SF006 / SF017 / a strong SF002 (HMM score >= 40) gene and an LSR all within 10 kb
if len(T):
    cas = []
    strong = A[(A.superfamily != "SF002") | (A.hmm_score.fillna(0) >= 40)]
    for (smp, c), g in strong.groupby(["sample", "contig"]):
        g4 = g[g.superfamily == "SF004"]
        for _, a in g4.iterrows():
            nb = g[(g.superfamily.isin(["SF006", "SF017", "SF002"])) &
                   (g.apply(lambda r: max(r.gene_start - a.gene_end, a.gene_start - r.gene_end, 0) <= WINDOW, axis=1))]
            sfs = sorted(set(nb.superfamily))
            cas.append(dict(sample=smp, contig=c, sf004_gene=a.gene, taxon_class=a.taxon_class, gtdb=a.gtdb, neighbours=",".join(sfs),
                            n_cassette_members=1 + len(sfs), lsr_within_10kb=int(a.lsr_within_10kb)))
    C = pd.DataFrame(cas)
    C.to_csv(f"{ND}/work/outside_cpr_cassette.tsv", sep="\t", index=False)
    print("\nSF004 genes with >= 1 other cassette member (SF006 / SF017 / strong SF002) within 10 kb, and with an LSR in 10 kb:")
    if len(C):
        print(C.assign(has_nb=C.neighbours != "").groupby(["taxon_class", "has_nb", "lsr_within_10kb"]).size().to_string())
