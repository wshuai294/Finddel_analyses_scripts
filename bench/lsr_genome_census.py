#!/usr/bin/env python
"""Genome-wide census of serine recombinase (SR) genes, large serine recombinases (LSR) and LSR at tRNA 3' ends in ALL
genomes of release complete_indels_2026-11-20 (shuai 2026-11-21). Extends bench/cpr_all_lsr_set.py (190 CPR genomes) to
every genome; the gene-calling / classification / tRNA rules are IMPORTED from it (pyrodigal meta, hmmsearch --cut_ga of
Pfam 36 Resolvase / Recombinase / Zn_ribbon_recom, pattern_common.classify_protein, at_tRNA = gene 3' end within 300 bp
of a tRNA 3' end, circular distance, convergent = tRNA strand != gene strand).

Sub-commands (python bench/lsr_genome_census.py <cmd> [--root R] [--threads T]):
  chunk --task I --ntasks N [--table genomes.tsv]   genomes with index % N == I (genome_id sorted); env finddel (pyrodigal);
        per genome R/per_genome/<id>.sr.tsv + <id>.summary.tsv + R/trna/<id>.trna.out; resumable. Threads = process pool.
  merge     genes.tsv + genomes_census.tsv + consistency check against the 2026-11-16 CPR run (env sv_bench)
  relate    lsr_noncpr_vs_cpr.tsv (mmseqs easy-search -s 7.5)
  stats     stats_by_group.tsv, stats_by_phylum.tsv, stats_mannwhitney.tsv, noncpr_lsr_close_to_cpr.tsv
All coordinates 1-based closed. Output root default /groups/banfield/projects/multienv/findel/lsr_genome_census/2026-11-21.
"""
import argparse
import collections
import csv
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cpr_all_lsr_set as C  # noqa: E402  (rules; imports pattern_common from HERE/cpr_elements)

F = C.F
ROOT = f"{F}/lsr_genome_census/2026-11-21"
TABLE = f"{F}/release/complete_indels_2026-11-20/genomes.tsv"
OLD = f"{F}/cpr_all_lsr/2026-11-16/genome_sr_genes.tsv"
EXCLUDED = ("asthma_", "pozobravo_1", "RES_22_07_11_W2_D1_B_MG_PACBIO")
GENE_COLS = ["genome", "gene", "begin", "end", "strand", "aa", "kind", "pfam", "at_tRNA", "tRNA", "tRNA_strand",
             "tRNA_distance", "convergent", "seq"]
csv.field_size_limit(10 ** 9)


def load_table(path):
    rows = C.tsv(path)
    for r in rows:
        assert not r["sample"].startswith(EXCLUDED), f"excluded sample in table: {r['sample']}"
    return rows


def atomic_tsv(path, rows, cols):
    C.write_tsv(path + ".tmp", rows, cols)
    os.rename(path + ".tmp", path)


# ---------------------------------------------------------------------------------------------------- chunk
def one_genome(args):
    """Gene calling, hmmsearch, classification, tRNAscan-SE, tRNA association of one genome (one process)."""
    import pyrodigal
    root, hmm, r = args
    gid, fa = r["genome_id"], r["genome_fasta"]
    pg = f"{root}/per_genome"
    if os.path.exists(f"{pg}/{gid}.summary.tsv"):
        return gid, "skipped"
    s = C.seq_of(fa)                                           # asserts one contig
    L = len(s)
    genes = [(x.begin, x.end, "+" if x.strand == 1 else "-", x.translate().rstrip("*"))
             for x in pyrodigal.GeneFinder(meta=True).find_genes(s.encode())]
    faa, dom = f"{pg}/{gid}.tmp.faa", f"{pg}/{gid}.tmp.domtbl"
    with open(faa, "w") as o:
        for i, (b, e, st, aa) in enumerate(genes, 1):
            o.write(f">{gid}|{i}|{b}-{e}|{st}\n{aa}\n")
    subprocess.run([f"{C.BAK}/hmmsearch", "--cut_ga", "--cpu", "1", "--domtblout", dom, "-o", "/dev/null", hmm, faa],
                   check=True)
    hits = collections.defaultdict(dict)
    for line in open(dom):
        if line[0] != "#":
            f = line.split()
            hits[f[0]][f[3]] = max(hits[f[0]].get(f[3], 0.0), float(f[7]))
    # tRNAscan-SE: -A archaea / DPANN, -B bacteria / CPR / virus; the output file must not exist
    mode = "-A" if r["host_group"] in ("DPANN", "archaea (other)") else "-B"
    os.makedirs(f"{root}/trna", exist_ok=True)
    out, tmp = f"{root}/trna/{gid}.trna.out", f"{root}/trna/{gid}.tmp"
    if os.path.exists(tmp):
        os.remove(tmp)
    subprocess.run([f"{C.BAK}/tRNAscan-SE", mode, "-q", "--thread", "1", "-o", tmp, fa], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    os.rename(tmp, out)
    n_trna = len(C.read_trna(root, gid))
    rows = []
    aa_of = {}
    for i, (b, e, st, aa) in enumerate(genes, 1):
        n = f"{gid}|{i}|{b}-{e}|{st}"
        if n not in hits:
            continue
        k = C.classify_protein(sorted(hits[n]), (e - b + 1) // 3 - 1)[0]
        if not k:
            continue
        name, ts, d, at, conv = C.tail(root, gid, st, b, e, L)
        rows.append(dict(genome=gid, gene=n, begin=b, end=e, strand=st, aa=len(aa), kind=k,
                         pfam=";".join(f"{x}({v:.0f})" for x, v in sorted(hits[n].items(), key=lambda y: -y[1])),
                         at_tRNA=at, tRNA=name, tRNA_strand=ts, tRNA_distance=d, convergent=conv, seq=aa))
    atomic_tsv(f"{pg}/{gid}.sr.tsv", rows, GENE_COLS) if rows else atomic_tsv(f"{pg}/{gid}.sr.tsv", [], GENE_COLS)
    os.remove(faa)
    os.remove(dom)
    atomic_tsv(f"{pg}/{gid}.summary.tsv", [dict(genome=gid, genome_length=L, n_orf=len(genes), n_trna=n_trna)],
               ["genome", "genome_length", "n_orf", "n_trna"])      # written last = the completion marker
    return gid, "done"


def cmd_chunk(a):
    T = int(os.environ.get("SLURM_CPUS_ON_NODE", "1")) if a.threads is None else a.threads
    rows = sorted(load_table(a.table), key=lambda r: r["genome_id"])
    mine = [r for i, r in enumerate(rows) if i % a.ntasks == a.task]
    pg = f"{a.root}/per_genome"
    os.makedirs(pg, exist_ok=True)
    os.makedirs(f"{a.root}/work", exist_ok=True)
    hmm = f"{a.root}/work/sr_task{a.task}.hmm"
    names = f"{a.root}/work/sr_task{a.task}.names"
    open(names, "w").write("\n".join(C.SR_MODELS) + "\n")
    subprocess.run(f"{C.BAK}/hmmfetch -f {C.PFAM} {names} > {hmm}.tmp && mv {hmm}.tmp {hmm}", shell=True, check=True)
    todo = sorted((r for r in mine if not os.path.exists(f"{pg}/{r['genome_id']}.summary.tsv")),
                  key=lambda r: -int(r["genome_length"]))      # longest first: balanced tail
    print(f"task {a.task}/{a.ntasks}: {len(mine)} genomes, {len(todo)} to do, {T} processes", flush=True)
    n = 0
    with ProcessPoolExecutor(T) as ex:
        for gid, st in ex.map(one_genome, [(a.root, hmm, r) for r in todo]):
            n += 1
            if n % 20 == 0 or n == len(todo):
                print(f"  {n}/{len(todo)} last {gid}", flush=True)
    print("chunk done", flush=True)


# ---------------------------------------------------------------------------------------------------- merge
def cmd_merge(a):
    import pandas as pd
    G = pd.DataFrame(load_table(a.table)).sort_values("genome_id")
    pg = f"{a.root}/per_genome"
    gl, sl = [], []
    missing = []
    for gid in G.genome_id:
        if not os.path.exists(f"{pg}/{gid}.summary.tsv"):
            missing.append(gid)
            continue
        sl.append(C.tsv(f"{pg}/{gid}.summary.tsv")[0])
        gl += C.tsv(f"{pg}/{gid}.sr.tsv")
    assert not missing, f"{len(missing)} genomes without outputs, e.g. {missing[:3]}"
    meta = G.set_index("genome_id")[["host_group", "tax_phylum", "tax_class", "habitat", "sample"]]
    meta.columns = ["host_group", "phylum", "class", "habitat", "sample"]
    genes = pd.DataFrame(gl, columns=GENE_COLS).join(meta, on="genome")
    cols = ["genome", "host_group", "phylum", "class", "habitat", "sample", "gene", "begin", "end", "strand", "aa",
            "kind", "pfam", "at_tRNA", "tRNA", "tRNA_distance", "convergent", "seq"]
    for c in ("begin", "end", "aa", "at_tRNA", "convergent"):
        genes[c] = pd.to_numeric(genes[c])
    genes[cols].to_csv(f"{a.root}/genes.tsv", sep="\t", index=False)
    S = pd.DataFrame(sl)
    for c in ("genome_length", "n_orf", "n_trna"):
        S[c] = pd.to_numeric(S[c])
    S = S.rename(columns={"genome": "genome_id"}).set_index("genome_id")
    cen = meta.join(S)
    for k in ("LSR", "LSR_fragment", "small_SR"):
        cen[f"n_{k}"] = genes[genes.kind == k].groupby("genome").size().reindex(cen.index).fillna(0).astype(int)
    L = genes[genes.kind == "LSR"]
    cen["n_LSR_at_tRNA"] = L[L.at_tRNA == 1].groupby("genome").size().reindex(cen.index).fillna(0).astype(int)
    cen["n_LSR_at_tRNA_convergent"] = L[(L.at_tRNA == 1) & (L.convergent == 1)].groupby("genome").size() \
        .reindex(cen.index).fillna(0).astype(int)
    cen = cen.reset_index().rename(columns={"index": "genome_id"})
    cen[["genome_id", "host_group", "phylum", "class", "habitat", "sample", "genome_length", "n_orf", "n_trna", "n_LSR",
         "n_LSR_fragment", "n_small_SR", "n_LSR_at_tRNA", "n_LSR_at_tRNA_convergent"]] \
        .to_csv(f"{a.root}/genomes_census.tsv", sep="\t", index=False)
    # consistency with the 2026-11-16 CPR run
    cpr = set(G[G.host_group == "CPR"].genome_id)
    old = {r["gene"]: r for r in C.tsv(OLD) if r["genome"] in cpr}
    new = {r.gene: r for r in genes[genes.genome.isin(cpr)].itertuples()}
    same = set(old) & set(new)
    diffseq = sum(old[g]["seq"] != new[g].seq or old[g]["kind"] != new[g].kind for g in same)
    msg = (f"CPR consistency vs {OLD}: old {len(old)} genes (all kinds), new {len(new)}; identical ids {len(same)}, "
           f"missing in new {len(set(old) - set(new))}, extra in new {len(set(new) - set(old))}, "
           f"identical ids with different kind or sequence {diffseq}")
    print(msg)
    open(f"{a.root}/consistency_cpr.txt", "w").write(msg + "\n")
    print(f"{len(cen)} genomes, {len(genes)} SR genes, LSR {int((genes.kind == 'LSR').sum())}")


# ---------------------------------------------------------------------------------------------------- relate
def mmseqs_search(root, q, t, out, T, tag):
    tmp = f"{root}/work/tmp_mmseqs_{tag}"
    subprocess.run(f"{C.MMSEQS} easy-search {q} {t} {out} {tmp} -s 7.5 -e 1e-3 --max-seqs 5000 --threads {T} -v 1 "
                   f"--format-output query,target,fident,alnlen,qcov,tcov,evalue,bits > {root}/work/mmseqs_{tag}.log "
                   f"2>&1 && rm -rf {tmp}", shell=True, check=True)


def cmd_relate(a):
    import pandas as pd
    T = int(os.environ.get("SLURM_CPUS_ON_NODE", "1")) if a.threads is None else a.threads
    g = pd.read_csv(f"{a.root}/genes.tsv", sep="\t", low_memory=False)
    L = g[g.kind == "LSR"].set_index("gene")
    cpr, non = L[L.host_group == "CPR"], L[L.host_group != "CPR"]
    w = f"{a.root}/work"
    os.makedirs(w, exist_ok=True)
    C.write_fa(f"{w}/lsr_cpr.faa", cpr.seq.to_dict())
    C.write_fa(f"{w}/lsr_noncpr.faa", non.seq.to_dict())
    cols = ["query", "target", "fident", "alnlen", "qcov", "tcov", "evalue", "bits"]
    if len(non) == 0 or len(cpr) == 0:
        pd.DataFrame(columns=["gene", "genome", "host_group", "phylum", "sample", "aa"]).to_csv(
            f"{a.root}/lsr_noncpr_vs_cpr.tsv", sep="\t", index=False)
        print(f"no pairs to relate: {len(non)} non-CPR, {len(cpr)} CPR LSR genes")
        return
    mmseqs_search(a.root, f"{w}/lsr_noncpr.faa", f"{w}/lsr_cpr.faa", f"{w}/hits_noncpr_vs_cpr.m8", T, "cpr")
    mmseqs_search(a.root, f"{w}/lsr_noncpr.faa", f"{w}/lsr_noncpr.faa", f"{w}/hits_noncpr_vs_noncpr.m8", T, "non")
    h1 = pd.read_csv(f"{w}/hits_noncpr_vs_cpr.m8", sep="\t", names=cols)
    h2 = pd.read_csv(f"{w}/hits_noncpr_vs_noncpr.m8", sep="\t", names=cols)
    rows = []
    b1 = h1.sort_values("bits", ascending=False).drop_duplicates("query").set_index("query")
    h1c = h1[(h1.qcov >= 0.8) & (h1.tcov >= 0.8)].sort_values(["fident", "bits"], ascending=False) \
        .drop_duplicates("query").set_index("query")
    h2["qphy"] = h2["query"].map(non.phylum)
    h2["tphy"] = h2["target"].map(non.phylum)
    h2 = h2[h2.qphy != h2.tphy]
    b2 = h2.sort_values("bits", ascending=False).drop_duplicates("query").set_index("query")
    for gene, r in non.iterrows():
        d = dict(gene=gene, genome=r.genome, host_group=r.host_group, phylum=r.phylum, sample=r["sample"], aa=r.aa)
        for tag, b in (("cpr_best", b1), ("cpr_best_cov80", h1c)):
            if gene in b.index:
                x = b.loc[gene]
                tg = x.target
                d.update({f"{tag}_identity": x.fident, f"{tag}_qcov": x.qcov, f"{tag}_tcov": x.tcov,
                          f"{tag}_bits": x.bits, f"{tag}_gene": tg, f"{tag}_genome": cpr.loc[tg].genome,
                          f"{tag}_class": cpr.loc[tg]["class"], f"{tag}_same_sample":
                          "yes" if cpr.loc[tg]["sample"] == r["sample"] else "no"})
        if gene in b2.index:
            x = b2.loc[gene]
            d.update(other_phylum_identity=x.fident, other_phylum_qcov=x.qcov, other_phylum_tcov=x.tcov,
                     other_phylum_gene=x.target, other_phylum_genome=non.loc[x.target].genome,
                     other_phylum=non.loc[x.target].phylum, other_phylum_host_group=non.loc[x.target].host_group)
        rows.append(d)
    pd.DataFrame(rows).to_csv(f"{a.root}/lsr_noncpr_vs_cpr.tsv", sep="\t", index=False)
    print(f"{len(non)} non-CPR LSR genes related to {len(cpr)} CPR LSR genes; with a CPR hit {len(b1)}, "
          f"with a hit at >=80 % coverage of both {len(h1c)}")


# ---------------------------------------------------------------------------------------------------- stats
def summarise(df, genes):
    L = genes[genes.kind == "LSR"]
    n = len(df)
    ls = df.n_LSR
    mb = df.genome_length.sum() / 1e6
    return dict(genomes=n, genomes_with_LSR=int((ls > 0).sum()), LSR_genes=int(ls.sum()),
                LSR_per_genome_mean=ls.mean(), LSR_per_genome_median=ls.median(),
                LSR_per_Mb_pooled=ls.sum() / mb, LSR_per_Mb_mean=(ls / (df.genome_length / 1e6)).mean(),
                LSR_per_Mb_median=(ls / (df.genome_length / 1e6)).median(),
                LSR_per_1000_ORF=1000 * ls.sum() / max(1, df.n_orf.sum()),
                LSR_at_tRNA_per_genome=df.n_LSR_at_tRNA.mean(),
                LSR_at_tRNA_convergent_per_genome=df.n_LSR_at_tRNA_convergent.mean(),
                LSR_at_tRNA_convergent_per_100_tRNA=100 * df.n_LSR_at_tRNA_convergent.sum() / max(1, df.n_trna.sum()),
                genomes_with_LSR_at_tRNA_convergent=int((df.n_LSR_at_tRNA_convergent > 0).sum()),
                total_Mb=mb, total_ORF=int(df.n_orf.sum()), total_tRNA=int(df.n_trna.sum()))


def cmd_stats(a):
    import pandas as pd
    from scipy.stats import mannwhitneyu
    cen = pd.read_csv(f"{a.root}/genomes_census.tsv", sep="\t", low_memory=False)
    genes = pd.read_csv(f"{a.root}/genes.tsv", sep="\t", low_memory=False)
    cen["LSR_per_Mb"] = cen.n_LSR / (cen.genome_length / 1e6)
    grp = [dict(group=k, **summarise(d, genes)) for k, d in cen.groupby("host_group")]
    pd.DataFrame(grp).to_csv(f"{a.root}/stats_by_group.tsv", sep="\t", index=False)
    bac = cen[cen.host_group == "bacteria (other)"]
    ph = [dict(phylum=k, **summarise(d, genes)) for k, d in bac.groupby("phylum") if len(d) >= 10]
    pd.DataFrame(ph).to_csv(f"{a.root}/stats_by_phylum.tsv", sep="\t", index=False)
    cpr = cen[cen.host_group == "CPR"]
    mw = []
    sets = [(f"host_group:{k}", d) for k, d in cen.groupby("host_group") if k != "CPR"]
    sets += [(f"bacteria_phylum:{x['phylum']}", bac[bac.phylum == x["phylum"]]) for x in ph]
    for name, d in sets:
        for metric in ("LSR_per_Mb",):
            u = mannwhitneyu(cpr[metric], d[metric], alternative="two-sided")
            mw.append(dict(comparison=f"CPR vs {name}", metric=metric, n_CPR=len(cpr), n_other=len(d),
                           median_CPR=cpr[metric].median(), median_other=d[metric].median(), U=u.statistic,
                           p_two_sided=u.pvalue))
    pd.DataFrame(mw).to_csv(f"{a.root}/stats_mannwhitney.tsv", sep="\t", index=False)
    rel = pd.read_csv(f"{a.root}/lsr_noncpr_vs_cpr.tsv", sep="\t", low_memory=False)
    tax = pd.DataFrame(load_table(a.table)).set_index("genome_id")[["taxonomy"]]
    out = []
    for thr in (0.70, 0.90):
        if "cpr_best_cov80_identity" not in rel:
            break
        x = rel[rel.cpr_best_cov80_identity >= thr].copy()
        x["min_identity_threshold"] = thr
        x["taxonomy"] = x.genome.map(tax.taxonomy)
        out.append(x)
    if out:
        o = pd.concat(out)
        o = o.rename(columns={"cpr_best_cov80_identity": "identity_to_CPR_LSR", "cpr_best_cov80_genome": "CPR_genome",
                              "cpr_best_cov80_class": "CPR_class", "cpr_best_cov80_same_sample": "CPR_LSR_genome_in_same_sample"})
        o.to_csv(f"{a.root}/noncpr_lsr_close_to_cpr.tsv", sep="\t", index=False)
        print({thr: int((o.min_identity_threshold == thr).sum()) for thr in (0.7, 0.9)}, "non-CPR LSR genes close to a CPR LSR")
    print(pd.DataFrame(grp)[["group", "genomes", "genomes_with_LSR", "LSR_genes", "LSR_per_Mb_pooled"]].to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["chunk", "merge", "relate", "stats"])
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--table", default=TABLE)
    ap.add_argument("--task", type=int, default=0)
    ap.add_argument("--ntasks", type=int, default=1)
    ap.add_argument("--threads", type=int, default=None)
    a = ap.parse_args()
    os.makedirs(a.root, exist_ok=True)
    {"chunk": cmd_chunk, "merge": cmd_merge, "relate": cmd_relate, "stats": cmd_stats}[a.cmd](a)


if __name__ == "__main__":
    main()
