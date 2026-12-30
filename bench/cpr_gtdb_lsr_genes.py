#!/usr/bin/env python
"""LSR genes of the GTDB Patescibacteria species representatives (shuai 2026-11-17): the rule of
bench/cpr_all_lsr_set.py `genes` (pyrodigal meta genes, hmmsearch --cut_ga of the Pfam 36 models Resolvase,
Recombinase, Zn_ribbon_recom, pattern_common.classify_protein) on every p__Patescibacteriota representative of the
local GTDB release 226 (/shared/db/gtdb/226; FASTA under skani/database). A MAG has many contigs: genes are called
per contig, gene id = accession|contig|index|begin-end|strand (1-based closed, protein without the stop; index
counts the genes of the contig).

Usage (env finddel): python bench/cpr_gtdb_lsr_genes.py OUT [--threads 24] [--limit N]
Writes OUT/gtdb_genomes.tsv (accession, taxonomy ranks, path, contigs, bp, genes), OUT/gtdb_sr_genes.tsv (every
serine-recombinase-domain gene with its class), OUT/gtdb_lsr.faa (class LSR only). The ORF files are removed.
"""
import argparse
import collections
import csv
import gzip
import os
import subprocess
import sys
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + "/cpr_elements")
from pattern_common import classify_protein  # noqa: E402

GTDB = "/shared/db/gtdb/226"
BAK = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
SR_MODELS = ["Resolvase", "Recombinase", "Zn_ribbon_recom"]
RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]


def genomes():
    path = {}
    for line in open(f"{GTDB}/skani/genome_paths.tsv"):
        fn, d = line.split()[:2]
        path[fn.split("_genomic")[0]] = f"{GTDB}/skani/{d}{fn}"
    out = []
    for line in open(f"{GTDB}/taxonomy/bac120_taxonomy_r226_reps.tsv"):
        g, tax = line.rstrip("\n").split("\t")
        if ";p__Patescibacteriota;" not in tax:
            continue
        acc = g[3:]
        r = dict(accession=acc, path=path[acc])
        r.update(zip(RANKS, (x[3:] for x in tax.split(";"))))
        out.append(r)
    return out


def contigs(fn):
    name, seq = None, []
    with gzip.open(fn, "rt") as f:
        for line in f:
            if line[0] == ">":
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def chunk(a):
    """one worker: gene calls of a chunk of genomes -> ORF file, hmmsearch of the three models, the hits"""
    i, rows, out, hmm = a
    import pyrodigal
    gf = pyrodigal.GeneFinder(meta=True)
    stat, seqs = [], {}
    faa = f"{out}/work/orfs_{i}.faa"
    with open(faa, "w") as o:
        for r in rows:
            nc = bp = ng = 0
            for c, s in contigs(r["path"]):
                nc += 1
                bp += len(s)
                for k, x in enumerate(gf.find_genes(s.encode()), 1):
                    n = f"{r['accession']}|{c}|{k}|{x.begin}-{x.end}|{'+' if x.strand == 1 else '-'}"
                    aa = x.translate().rstrip("*")
                    o.write(f">{n}\n{aa}\n")
                    seqs[n] = aa
                    ng += 1
            stat.append((r["accession"], nc, bp, ng))
    tbl = f"{out}/work/sr_{i}.domtbl"
    subprocess.run(f"{BAK}/hmmsearch --cut_ga --cpu 1 --domtblout {tbl} -o /dev/null {hmm} {faa}", shell=True,
                   check=True)
    dom = collections.defaultdict(dict)
    for line in open(tbl):
        if line[0] != "#":
            f = line.split()
            dom[f[0]][f[3]] = max(dom[f[0]].get(f[3], 0.0), float(f[7]))
    hits = []
    for n, d in dom.items():
        acc, c, k, co, st = n.rsplit("|", 4)
        b, e = map(int, co.split("-"))
        kind = classify_protein(sorted(d), (e - b + 1) // 3 - 1)[0]
        if kind:
            hits.append(dict(genome=acc, contig=c, gene=n, begin=b, end=e, strand=st, aa=len(seqs[n]), kind=kind,
                             pfam=";".join(f"{m}({s:.0f})" for m, s in sorted(d.items(), key=lambda x: -x[1])),
                             seq=seqs[n]))
    os.remove(faa)
    os.remove(tbl)
    return stat, hits


def write_tsv(p, rows):
    with open(p, "w", newline="") as o:
        w = csv.DictWriter(o, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 4)))
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    os.makedirs(f"{a.out}/work", exist_ok=True)
    G = genomes()
    if a.limit:
        G = G[:: max(1, len(G) // a.limit)][: a.limit]
    hmm = f"{a.out}/work/sr.hmm"
    open(f"{a.out}/work/sr.names", "w").write("\n".join(SR_MODELS) + "\n")
    subprocess.run(f"{BAK}/hmmfetch -f {PFAM} {a.out}/work/sr.names > {hmm}", shell=True, check=True)
    size = 25
    jobs = [(i, G[k:k + size], a.out, hmm) for i, k in enumerate(range(0, len(G), size))]
    stat, hits = {}, []
    with Pool(a.threads) as p:
        for n, (s, h) in enumerate(p.imap_unordered(chunk, jobs), 1):
            stat.update((x[0], x[1:]) for x in s)
            hits += h
            print(f"chunk {n}/{len(jobs)} genomes {len(stat)} sr genes {len(hits)}", flush=True)
    for r in G:
        r["contigs"], r["bp"], r["genes"] = stat[r["accession"]]
    hits.sort(key=lambda r: (r["genome"], r["contig"], r["begin"]))
    write_tsv(f"{a.out}/gtdb_genomes.tsv", G)
    write_tsv(f"{a.out}/gtdb_sr_genes.tsv", hits)
    with open(f"{a.out}/gtdb_lsr.faa", "w") as o:
        for r in hits:
            if r["kind"] == "LSR":
                o.write(f">{r['gene']}\n{r['seq']}\n")
    cnt = collections.Counter(r["kind"] for r in hits)
    lsr = [r for r in hits if r["kind"] == "LSR"]
    print(f"{len(G)} genomes, {sum(r['bp'] for r in G)} bp, {sum(r['genes'] for r in G)} genes; "
          f"serine-recombinase-domain genes {dict(cnt)}; LSR in {len({r['genome'] for r in lsr})} genomes, "
          f">= 350 aa {sum(r['aa'] >= 350 for r in lsr)}")


if __name__ == "__main__":
    main()
