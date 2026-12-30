#!/usr/bin/env python
"""Extend a CPR enrichment run (bench/infant_enrich_data.py, ENRICH_SCOPE=cpr) to a release that grew, computing only
what is new (shuai 2026-11-16: "新的计算只集中在新的 genome 上，已有的 genome 不要重复计算").

A run folder holds, in work/: the genes of every CPR genome (genome_genes.tsv), the genes on the counted InDel sides
(indel_genes.tsv), the protein families (families.tsv, representatives reps.faa) and the annotation of the
representatives (kofam_part_*.tsv, emapper_*.emapper.annotations, ipr_*.tsv, foldseek/swissprot_*.m8). This script
writes the folder of the new release from the folder of the base release:

  genes     pyrodigal (meta) on the CPR genomes the base folder does not hold, and `pyrodigal -p meta` on the InDel
            sequences of the events (<new>/events.csv) the base does not hold: the callers of the base run. The base
            tables are copied, the new rows follow.
  families  a new protein joins a base family when it matches the family's representative at the family rule
            (mmseqs, identity >= 0.9, coverage >= 0.8 of both; the best hit by bit score); the others are clustered
            among themselves by the same rule and become new families, numbered after the base's. No base family
            changes its members' family or its representative, so its annotation holds.
  reps      work/reps_new.faa = the representatives of the new families, the only proteins to annotate; chunks
            work/reps_<i>.faa for eggNOG-mapper / InterProScan and work/foldseek/chunk_<i>.faa, numbered after the
            base's chunks. The base's annotation files are linked into the new folder (the tests read them by glob).
Difference to a fresh run on the whole release: families are not re-clustered, so two base families that a new
protein would bridge stay two. The annotation of the new representatives is run afterwards (commands printed).

usage (env finddel): python bench/enrich_delta.py <base run> <new run> <new release> <threads> [emapper chunks=4] [foldseek chunks=8]
"""
import collections
import csv
import glob
import multiprocessing
import os
import subprocess
import sys

BASE, OUT, REL, CPU = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
NEM = int(sys.argv[5]) if len(sys.argv) > 5 else 4
NFS = int(sys.argv[6]) if len(sys.argv) > 6 else 8
WB, W = f"{BASE}/work", f"{OUT}/work"
MMSEQS = "/home/shuaiw/miniconda3/envs/eggnog/bin/mmseqs"
PYRODIGAL = "/home/shuaiw/miniconda3/envs/finddel/bin/pyrodigal"
os.makedirs(f"{W}/foldseek", exist_ok=True)
csv.field_size_limit(10 ** 9)


def tsv(fn, d="\t"):
    return list(csv.DictReader(open(fn), delimiter=d))


def fasta(fn):
    name, seq = None, []
    for l in open(fn):
        if l[0] == ">":
            if name is not None:
                yield name, "".join(seq)
            name, seq = l[1:].strip(), []
        else:
            seq.append(l.strip())
    if name is not None:
        yield name, "".join(seq)


def call_genes(g):                                        # infant_enrich_data.call_genes
    import pyrodigal
    gf = pyrodigal.GeneFinder(meta=True)
    out, n = [], 0
    for name, seq in fasta(g["genome_fasta"]):
        for gene in gf.find_genes(seq.encode()):
            n += 1
            partial = ("1" if gene.partial_begin else "0") + ("1" if gene.partial_end else "0")
            out.append((f"{g['genome_id']}|g{n}", name.split()[0], gene.begin, gene.end, "+" if gene.strand == 1 else "-",
                        partial, gene.translate().rstrip("*")))
    return g["genome_id"], out


def sh(cmd):
    print("run:", cmd, flush=True)
    subprocess.run(cmd, shell=True, check=True)


# ---- what is new
events = {(r["record_uid"], r["side"]) for r in csv.DictReader(open(f"{OUT}/events.csv"))}
base_events = {(r["record_uid"], r["side"]) for r in csv.DictReader(open(f"{BASE}/events.csv"))}
assert base_events <= events, f"{len(base_events - events)} events of the base run are not events of the new release"
new_events = events - base_events
have = {l.split("\t", 2)[1] for l in open(f"{WB}/genome_genes.tsv")} - {"genome_id"}
cpr = [r for r in tsv(f"{REL}/genomes.tsv") if r["host_group"] == "CPR"]
assert have <= {r["genome_id"] for r in cpr}, "the base run holds genomes that are not CPR genomes of the release"
new_genomes = [r for r in cpr if r["genome_id"] not in have]
recs = {r["record_uid"]: r for r in tsv(f"{REL}/complete_indels_ge500bp.tsv") if r["host_group"] == "CPR"}
assert {u for u, _ in events} <= set(recs), "events.csv lists records that are not CPR records of the release"
print(f"CPR genomes {len(cpr)} ({len(new_genomes)} new), events {len(events)} ({len(new_events)} new)", flush=True)

# ---- genes of the new genomes and of the new events
if not os.path.exists(f"{W}/new.faa"):
    seqs = dict(fasta(f"{REL}/complete_indels_ge500bp.fna"))
    with open(f"{W}/new_events.fna", "w") as fo:
        for uid, side in sorted(new_events):
            name = f"{uid}|{side}" if recs[uid]["type"] == "REP" else uid
            fo.write(f">{name}\n{seqs[name]}\n")
    sh(f"{PYRODIGAL} -p meta -j {CPU} -i {W}/new_events.fna -a {W}/new_events.faa -o /dev/null")
    with open(f"{W}/new.faa.tmp", "w") as fa, open(f"{W}/genome_genes.tsv", "w") as fg, open(f"{W}/indel_genes.tsv", "w") as fi:
        fg.write(open(f"{WB}/genome_genes.tsv").read())
        fi.write(open(f"{WB}/indel_genes.tsv").read())
        with multiprocessing.Pool(CPU) as pool:
            for gid, genes in pool.imap(call_genes, new_genomes):
                assert len({x[1] for x in genes}) == 1, f"{gid}: more than one contig"
                for i, (p, contig, s, e, strand, partial, aa) in enumerate(genes):
                    fg.write(f"{p}\t{gid}\t{contig}\t{i}\t{s}\t{e}\t{strand}\t{partial}\t{len(aa)}\n")
                    fa.write(f">{p}\n{aa}\n")
        for head, aa in fasta(f"{W}/new_events.faa"):       # the parsing of infant_enrich_data.prepare
            f = head.split(" # ")
            seq = f[0].rsplit("_", 1)[0]
            uid, side = seq.rsplit("|", 1) if seq.count("|") == 2 else (seq, {"DEL": "removed", "INS": "inserted"}[recs[seq]["type"]])
            assert (uid, side) in new_events, head
            partial = f[4].split("partial=")[1][:2]
            aa = aa.rstrip("*")
            used = int(partial == "00")
            fi.write(f"{f[0]}\t{uid}\t{side}\t{recs[uid]['genome_id']}\t{f[1]}\t{f[2]}\t{'+' if f[3].strip() == '1' else '-'}\t{partial}\t{len(aa)}\t{used}\n")
            if used:
                fa.write(f">{f[0]}\n{aa}\n")
    os.rename(f"{W}/new.faa.tmp", f"{W}/new.faa")

# ---- families
if not os.path.exists(f"{W}/families.tsv"):
    new = dict(fasta(f"{W}/new.faa"))
    sh(f"{MMSEQS} easy-search {W}/new.faa {WB}/reps.faa {W}/new_vs_base.m8 {W}/mm_tmp --min-seq-id 0.9 -c 0.8 --cov-mode 0 "
       f"-s 4 --threads {CPU} -v 2 --format-output query,target,fident,qcov,tcov,bits > {W}/mmseqs_search.log 2>&1")
    best = {}
    for l in open(f"{W}/new_vs_base.m8"):
        q, t, ident, qc, tc, bits = l.split("\t")
        if float(ident) >= 0.9 and float(qc) >= 0.8 and float(tc) >= 0.8 and (q not in best or float(bits) > best[q][1]):
            best[q] = (t, float(bits))
    with open(f"{W}/new_rest.faa", "w") as fo:
        for p, s in new.items():
            if p not in best:
                fo.write(f">{p}\n{s}\n")
    sh(f"{MMSEQS} easy-cluster {W}/new_rest.faa {W}/mm {W}/mm_tmp --min-seq-id 0.9 -c 0.8 --cov-mode 0 --threads {CPU} -v 2 "
       f"> {W}/mmseqs.log 2>&1 && rm -rf {W}/mm_tmp {W}/mm_all_seqs.fasta")
    members = collections.defaultdict(list)
    for l in open(f"{W}/mm_cluster.tsv"):
        rep, mem = l.rstrip("\n").split("\t")
        members[rep].append(mem)
    n0 = max(int(n[1:]) for n, _ in fasta(f"{WB}/reps.faa"))
    fam = {rep: f"F{n0 + i + 1:07d}" for i, rep in enumerate(members)}
    with open(f"{W}/families.tsv.tmp", "w") as fo:
        fo.write(open(f"{WB}/families.tsv").read())
        for p, (t, _) in best.items():
            fo.write(f"{p}\t{t}\t0\n")
        for rep, mems in members.items():
            for m in mems:
                fo.write(f"{m}\t{fam[rep]}\t{int(m == rep)}\n")
    reps = [(fam[r], new[r]) for r in members]
    with open(f"{W}/reps_new.faa", "w") as fo:
        for n, s in reps:
            fo.write(f">{n}\n{s}\n")
    with open(f"{W}/reps.faa", "w") as fo:
        fo.write(open(f"{WB}/reps.faa").read())
        fo.write(open(f"{W}/reps_new.faa").read())
    k0 = len(glob.glob(f"{WB}/reps_[0-9]*.faa"))
    for i in range(NEM):
        with open(f"{W}/reps_{k0 + i}.faa", "w") as fo:
            for n, s in reps[i::NEM]:
                fo.write(f">{n}\n{s}\n")
    f0 = len(glob.glob(f"{WB}/foldseek/chunk_[0-9]*.faa"))
    for i in range(NFS):
        with open(f"{W}/foldseek/chunk_{f0 + i}.faa", "w") as fo:
            for n, s in reps[i::NFS]:
                fo.write(f">{n}\n{s}\n")
    os.rename(f"{W}/families.tsv.tmp", f"{W}/families.tsv")
    print(f"new proteins {len(new)}: {len(best)} in a base family, {len(new) - len(best)} in {len(fam)} new families "
          f"(base {n0}); emapper / InterProScan chunks {k0}..{k0 + NEM - 1}, foldseek chunks {f0}..{f0 + NFS - 1}", flush=True)

# ---- the base's annotation, linked
n = 0
for pat in ("kofam_part_*.tsv", "emapper_*.emapper.annotations", "ipr_*.tsv", "reps_[0-9]*.faa", "foldseek/swissprot_[0-9]*.m8",
            "foldseek/chunk_[0-9]*.faa"):
    for fn in glob.glob(f"{WB}/{pat}"):
        dst = f"{W}/{os.path.relpath(fn, WB)}"
        if not os.path.lexists(dst):
            os.symlink(fn, dst); n += 1
print(f"annotation files of the base linked: {n}")
