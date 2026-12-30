#!/usr/bin/env python
"""The CPR LSR set of 2026-11-16 (774 genes of 190 HiFi genomes, bench/cpr_all_lsr_set.py) extended with the LSR genes
of the 6,435 GTDB r226 Patescibacteria species representatives (bench/cpr_gtdb_lsr_genes.py), dereplicated
together, aligned and with a preview tree (shuai 2026-11-17).

Steps (python bench/cpr_gtdb_lsr_tree.py <step> ... [--work W2] [--old W] [--threads 12]; env finddel):
  merge   genes.tsv = the rows of W/genes.tsv + one row per GTDB LSR gene (source = gtdb, genome = the accession,
          habitat empty, taxonomy from GTDB r226, no InDel / tRNA / LOOT information: those columns stay empty and
          in_indel = 0); lsr_all.faa = both protein sets.
  derep   mmseqs easy-cluster 0.95 identity / 0.8 coverage of both (the rule of the 2026-11-16 set) of lsr_all.faa.
          The representative of a cluster is a representative of the 2026-11-16 set when the cluster holds one (so
          the tips of the earlier tree keep their names), else the mmseqs representative. members.tsv, reps.faa,
          refs.faa, reps_allvsall.m8 (as in cpr_all_lsr_set.py).
  align   L-INS-i does not scale to thousands of sequences: the L-INS-i alignment of the 2026-11-16 tree
          (W/align.raw.aln, 533 CPR representatives + 76 references) is the backbone, the new representatives
          >= 350 aa are added with `mafft --add` (the backbone columns are kept, insertions of new sequences become
          new columns); backbone tips that are no longer representatives are removed. trimAl -gt 0.5, sequences
          filling < 50 % of the kept columns dropped, re-trimmed (the rule of cpr_all_lsr_set.py).
  tree    FastTreeMP -lg -gamma, midpoint root: preview.nwk, preview.rooted.nwk.
  tips    tips.tsv (cpr_all_lsr_set.step_tips).
  derep70 the tree set for IQ-TREE: the CPR tips of align.trim.aln clustered again at 70 % identity / 0.8 coverage
          (mmseqs easy-cluster, cov-mode 0); the representative is a tip of the 2026-11-16 tree when the cluster
          holds one. W2/t70/: members70.tsv (tip, rep70), align.faa (representatives + the references).
  align70 the rows of W2/align.raw2.aln (the `align` step, short sequences already dropped) of these tips, trimAl
          -gt 0.5 on the subset -> W2/t70/align.trim.aln (one alignment for both trees; L-INS-i of 4,000 sequences
          was not run).
"""
import argparse
import collections
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cpr_all_lsr_set as S  # noqa: E402

F = S.F


def step_merge(W2, W, T):
    old = S.tsv(f"{W}/genes.tsv")
    cols = list(old[0])
    gen = {r["accession"]: r for r in S.tsv(f"{W2}/gtdb_genomes.tsv")}
    seqs = S.fasta(f"{W}/lsr_all.faa")
    rows = list(old)
    n = 0
    for r in S.tsv(f"{W2}/gtdb_sr_genes.tsv"):
        if r["kind"] != "LSR":
            continue
        g = gen[r["genome"]]
        x = dict.fromkeys(cols, "")
        x.update(gene=r["gene"], source="gtdb", genome=r["genome"], tax_class=g["class"], tax_order=g["order"],
                 tax_family=g["family"], tax_genus=g["genus"], begin=r["begin"], end=r["end"], strand=r["strand"],
                 aa=r["aa"], pfam=r["pfam"], in_indel="0", n_records="0", unmatched_removed="0", at_tRNA="")
        rows.append(x)
        seqs[r["gene"]] = r["seq"]
        n += 1
    assert len(seqs) == len(rows)
    S.write_tsv(f"{W2}/genes.tsv", rows, cols)
    S.write_fa(f"{W2}/lsr_all.faa", seqs)
    print(f"genes.tsv: {len(old)} genes of the 2026-11-16 set + {n} GTDB LSR genes = {len(rows)}")


def step_derep(W2, W, T):
    refs = S.fasta(f"{W}/refs.faa")
    S.write_fa(f"{W2}/refs.faa", refs)
    S.sh(f"{S.MMSEQS} easy-cluster {W2}/lsr_all.faa {W2}/derep {W2}/tmp_mmseqs --min-seq-id 0.95 -c 0.8 --cov-mode 0 "
         f"--threads {T} -v 1 > {W2}/mmseqs_derep.log 2>&1 && rm -rf {W2}/tmp_mmseqs")
    allp = S.fasta(f"{W2}/lsr_all.faa")
    cl = collections.defaultdict(list)
    for line in open(f"{W2}/derep_cluster.tsv"):
        r, m = line.rstrip("\n").split("\t")
        cl[r].append(m)
    old_rep = set(S.fasta(f"{W}/reps.faa"))
    src = {r["gene"]: r["source"] for r in S.tsv(f"{W2}/genes.tsv")}
    rep_of, kinds = {}, collections.Counter()
    for r, ms in cl.items():
        o = sorted(m for m in ms if m in old_rep)
        rep = o[0] if o else r
        for m in ms:
            rep_of[m] = rep
        s = {"gtdb" if src[m] == "gtdb" else "hifi" for m in ms}
        kinds["both" if len(s) == 2 else s.pop()] += 1
    assert set(rep_of) == set(allp)
    S.write_tsv(f"{W2}/members.tsv", [dict(gene=g, rep=rep_of[g]) for g in allp])
    reps = sorted(set(rep_of.values()))
    S.write_fa(f"{W2}/reps.faa", {r: allp[r] for r in reps})
    S.write_fa(f"{W2}/reps_refs.faa", {**{r: allp[r] for r in reps}, **refs})
    S.sh(f"{S.MMSEQS} easy-search {W2}/reps_refs.faa {W2}/reps_refs.faa {W2}/reps_allvsall.m8 {W2}/tmp_mmseqs -s 7.5 "
         f"-e 1e-3 --max-seqs 5000 --threads {T} -v 1 --format-output query,target,fident,alnlen,qcov,tcov,evalue,bits "
         f"> {W2}/mmseqs_allvsall.log 2>&1 && rm -rf {W2}/tmp_mmseqs")
    print(f"{len(allp)} genes -> {len(reps)} representatives at 95 % identity / 0.8 coverage; clusters with only HiFi-set "
          f"genes {kinds['hifi']}, only GTDB genes {kinds['gtdb']}, both {kinds['both']}; representatives kept from the "
          f"2026-11-16 set {len(old_rep & set(reps))} of {len(old_rep)}; >= {S.MIN_AA} aa "
          f"{sum(len(allp[r]) >= S.MIN_AA for r in reps)}")


def step_align(W2, W, T):
    reps = S.fasta(f"{W2}/reps.faa")
    refs = S.fasta(f"{W2}/refs.faa")
    keep = {k: v for k, v in reps.items() if len(v) >= S.MIN_AA}
    back = {k: v for k, v in S.fasta(f"{W}/align.raw.aln").items() if k in keep or k in refs}
    new = {k: v for k, v in keep.items() if k not in back}
    S.write_fa(f"{W2}/backbone.aln", back)
    S.write_fa(f"{W2}/add.faa", new)
    print(f"alignment: backbone {len(back)} sequences of the L-INS-i alignment, {len(new)} new representatives added "
          f"(>= {S.MIN_AA} aa; {len(reps) - len(keep)} shorter representatives left out)", flush=True)
    S.sh(f"mafft --add {W2}/add.faa --thread {T} --quiet {W2}/backbone.aln > {W2}/align.raw.aln 2> {W2}/mafft.log")
    S.trim(f"{W2}/align.raw.aln", f"{W2}/align.trim0.aln")
    a = S.fasta(f"{W2}/align.trim0.aln")
    ncol = len(next(iter(a.values())))
    drop = [k for k, s in a.items() if sum(c != "-" for c in s) < 0.5 * ncol]
    open(f"{W2}/align_dropped.txt", "w").write("".join(f"{k}\n" for k in drop))
    raw = S.fasta(f"{W2}/align.raw.aln")
    S.write_fa(f"{W2}/align.raw2.aln", {k: v for k, v in raw.items() if k not in drop})
    S.trim(f"{W2}/align.raw2.aln", f"{W2}/align.trim.aln")
    b = S.fasta(f"{W2}/align.trim.aln")
    nc = len(next(iter(b.values())))
    print(f"trimAl -gt 0.5: {len(a)} sequences x {ncol} columns; dropped {len(drop)} (< 50 % of the columns, "
          f"{sum(k in back for k in drop)} of them backbone); re-trimmed: {len(b)} sequences x {nc} columns")


def step_tree(W2, W, T):
    S.step_tree(W2, T)


def step_tips(W2, W, T):
    S.step_tips(W2, T)


def step_derep70(W2, W, T):
    D = f"{W2}/t70"
    os.makedirs(D, exist_ok=True)
    refs = S.fasta(f"{W2}/refs.faa")
    allp = S.fasta(f"{W2}/reps.faa")
    tips = [k for k in S.fasta(f"{W2}/align.trim.aln") if k not in refs]
    S.write_fa(f"{D}/tips.faa", {k: allp[k] for k in tips})
    S.sh(f"{S.MMSEQS} easy-cluster {D}/tips.faa {D}/derep {D}/tmp_mmseqs --min-seq-id 0.7 -c 0.8 --cov-mode 0 "
         f"--threads {T} -v 1 > {D}/mmseqs_derep.log 2>&1 && rm -rf {D}/tmp_mmseqs")
    cl = collections.defaultdict(list)
    for line in open(f"{D}/derep_cluster.tsv"):
        r, m = line.rstrip("\n").split("\t")
        cl[r].append(m)
    old = set(S.fasta(f"{W}/align.trim.aln"))
    rows, reps = [], {}
    for r, ms in cl.items():
        o = sorted(m for m in ms if m in old)
        rep = o[0] if o else r
        reps[rep] = allp[rep]
        rows += [dict(tip=m, rep70=rep) for m in ms]
    S.write_tsv(f"{D}/members70.tsv", rows)
    S.write_fa(f"{D}/align.faa", {**reps, **{k: v for k, v in refs.items() if k in S.fasta(f"{W2}/align.trim.aln")}})
    n_old = sum(1 for k in tips if k in old)
    print(f"{len(tips)} CPR tips -> {len(reps)} representatives at 70 % identity / 0.8 coverage; the {n_old} tips of the "
          f"2026-11-16 tree fall in {len({r['rep70'] for r in rows if r['tip'] in old})} of them; "
          f"singletons {sum(len(m) == 1 for m in cl.values())}")


def step_align70(W2, W, T):
    D = f"{W2}/t70"
    keep = set(S.fasta(f"{D}/align.faa"))
    S.write_fa(f"{D}/align.raw.aln", {k: v for k, v in S.fasta(f"{W2}/align.raw2.aln").items() if k in keep})
    S.trim(f"{D}/align.raw.aln", f"{D}/align.trim.aln")
    b = S.fasta(f"{D}/align.trim.aln")
    nc = len(next(iter(b.values())))
    print(f"{len(b)} sequences x {nc} columns (trimAl -gt 0.5 of the subset); < 50 % of the columns: "
          f"{sum(1 for s in b.values() if sum(c != '-' for c in s) < 0.5 * nc)}")


STEPS = dict(derep70=step_derep70, align70=step_align70, merge=step_merge, derep=step_derep, align=step_align, tree=step_tree, tips=step_tips)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("steps", nargs="+")
    ap.add_argument("--work", default=f"{F}/cpr_all_lsr/2026-11-17_gtdb")
    ap.add_argument("--old", default=f"{F}/cpr_all_lsr/2026-11-16")
    ap.add_argument("--threads", type=int, default=12)
    a = ap.parse_args()
    for s in a.steps:
        print(f"== {s}", flush=True)
        STEPS[s](a.work, a.old, a.threads)
