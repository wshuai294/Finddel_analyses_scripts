"""CPR element novelty, Q4 part 1: genomic context of the IMG/VR v5 UViGs that carry relatives of the element signature proteins.

Input: novelty/imgvr_ctx/sig_hits.tsv (diamond --sensitive hits, e <= 1e-5, qcov >= 50 %, of the 939 IE proteins vs IMG/VR v5 METAVR from
IE_protein_clusters/elsewhere/imgvr.m8; SF002 only at >= 60 % identity), uvig_meta.tsv (METAVR_main_table.parquet rows: host_taxonomy,
n_virus_hallmarks, quality, length, ecosystem). For every UViG: sequence from METAVR.fna (samtools faidx), pyrodigal -p meta, hmmsearch of the
family HMMs (SF002 / SF004 / SF006 / SF017, E <= 1e-5) and of Pfam 36 Resolvase / Recombinase / Zn_ribbon_recom / Phage_integrase (--cut_ga), then
"a serine recombinase within 10 kb" of each signature gene. Host taxonomy is IMG/VR's own prediction; CPR = contains Patescibacteri.
usage: python novelty_imgvr_context.py <novelty dir>   (needs samtools, pyrodigal, hmmsearch on PATH)
"""
import collections
import os
import subprocess
import sys

import pandas as pd

ND = sys.argv[1]
D = f"{ND}/imgvr_ctx"
FNA = "/shared/db/imgvr/v5_IMG_VR_2026-11-05/nucleotide/METAVR.fna"
FAI = FNA + ".fai"
env = dict(os.environ, PATH="/home/shuaiw/miniconda3/envs/finddel/bin:/shared/software/bin:/home/shuaiw/miniconda3/envs/bakta_env/bin:" + os.environ["PATH"])
SFHMM = f"{ND}/asm_search/sf_sig.hmm"
PFHMM = f"{ND}/asm_search/pfam_recomb.hmm"

uv = [x.strip() for x in open(f"{D}/uvigs.txt") if x.strip()]
if not os.path.exists(f"{D}/uvig_names.txt"):
    want = set(uv)
    with open(f"{D}/uvig_names.txt", "w") as o:
        for line in open(FAI):
            n = line.split("\t", 1)[0]
            if n.split("|", 1)[0] in want:
                o.write(n + "\n")
names = [x.strip() for x in open(f"{D}/uvig_names.txt")]
if not os.path.exists(f"{D}/uvigs.fna"):
    with open(f"{D}/uvigs.fna", "w") as o:
        for i in range(0, len(names), 100):
            o.write(subprocess.run(["samtools", "faidx", FNA] + names[i:i + 100], env=env, capture_output=True, text=True, check=True).stdout)
if not os.path.exists(f"{D}/prot.faa"):
    subprocess.run(f"pyrodigal -p meta -j 4 -i {D}/uvigs.fna -a {D}/prot.faa -o /dev/null", shell=True, env=env, check=True)
for tag, hmm, extra in (("sf", SFHMM, "-E 1e-5"), ("pfam", PFHMM, "--cut_ga")):
    if not os.path.exists(f"{D}/{tag}.tbl"):
        subprocess.run(f"hmmsearch --cpu 4 {extra} --tblout {D}/{tag}.tbl -o /dev/null {hmm} {D}/prot.faa", shell=True, env=env, check=True)


def uvig_of(contig_gene):
    return contig_gene.rsplit("_", 1)[0].split("|", 1)[0]


coord = {}
for line in open(f"{D}/prot.faa"):
    if line[0] == ">":
        f = line[1:].split(" # ")
        pid = f[0].split()[0]
        coord[pid] = (pid.rsplit("_", 1)[0], int(f[1]), int(f[2]))


def tbl(path):
    out = collections.defaultdict(set)
    for line in open(path):
        if line[0] != "#":
            f = line.split()
            out[f[0]].add(f[2])
    return out


sf, pf = tbl(f"{D}/sf.tbl"), tbl(f"{D}/pfam.tbl")
lsr = {p for p, m in pf.items() if "Resolvase" in m and "Recombinase" in m}
anyrec = {p for p, m in pf.items()}
meta = pd.read_csv(f"{D}/uvig_meta.tsv", sep="\t").drop_duplicates("uvig").set_index("uvig")
contig_uvig = {c: c.split("|", 1)[0] for c, _, _ in coord.values()}
bycontig = collections.defaultdict(list)
for p in anyrec:
    if p in coord:
        bycontig[coord[p][0]].append(p)
rows = []
for g, ms in sf.items():
    if g not in coord:
        continue
    c, s, e = coord[g]
    u = contig_uvig[c]
    near_l = near_a = None
    for r in bycontig.get(c, []):
        if r == g:
            continue
        gap = max(coord[r][1] - e, s - coord[r][2], 0)
        if gap <= 10000:
            if r in lsr and (near_l is None or gap < near_l):
                near_l = gap
            if near_a is None or gap < near_a:
                near_a = gap
    m = meta.loc[u] if u in meta.index else None
    for model in ms:
        rows.append(dict(uvig=u, gene=g, superfamily=model, gene_start=s, gene_end=e, uvig_length=(m.length if m is not None else ""),
                         host_taxonomy=(m.host_taxonomy if m is not None else ""), n_virus_hallmarks=(m.n_virus_hallmarks if m is not None else ""),
                         quality=(m.quality if m is not None else ""), ecosystem=(m.Ecosystem if m is not None else ""),
                         lsr_within_10kb=int(near_l is not None), lsr_gap_bp=near_l if near_l is not None else "",
                         any_recombinase_within_10kb=int(near_a is not None)))
T = pd.DataFrame(rows)
T["host_is_CPR"] = T.host_taxonomy.fillna("").astype(str).str.contains("Patescibacteri")


def hostcat(h):
    h = str(h)
    if h in ("nan", ""):
        return "host_unknown"
    if "Patescibacteri" in h:
        return "CPR"
    if any(x in h for x in ("Nanobdell", "Micrarch", "Aenigmarch", "Huberarch", "Undinarch")):
        return "DPANN"
    return "other_known"


T["hostcat"] = T.host_taxonomy.map(hostcat)
sc = {}
for line in open(f"{D}/sf.tbl"):
    if line[0] != "#":
        f = line.split()
        sc[(f[0], f[2])] = (float(f[4]), float(f[5]))
T["hmm_evalue"] = [sc[(g, s)][0] for g, s in zip(T.gene, T.superfamily)]
T["hmm_score"] = [sc[(g, s)][1] for g, s in zip(T.gene, T.superfamily)]
T.to_csv(f"{D}/imgvr_context.tsv", sep="\t", index=False)
print(len(uv), "UViGs;", T.uvig.nunique(), "with a signature gene re-found")
print(T.groupby("superfamily").agg(genes=("gene", "nunique"), uvigs=("uvig", "nunique"), lsr10=("lsr_within_10kb", "sum"),
                                   anyrec10=("any_recombinase_within_10kb", "sum")).to_string())
print(T.groupby(["superfamily", "hostcat"]).agg(genes=("gene", "nunique"), uvigs=("uvig", "nunique"), lsr10=("lsr_within_10kb", "sum"), anyrec10=("any_recombinase_within_10kb", "sum")).to_string())
print(T[~T.host_is_CPR].host_taxonomy.str.split(";").str[:3].str.join(";").value_counts().head(12).to_string())
