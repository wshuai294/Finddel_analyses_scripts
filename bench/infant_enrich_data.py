#!/usr/bin/env python
"""KEGG / GO enrichment of the complete InDels of the infant gut genomes: proteins, protein families, annotation (shuai 2026-11-13).

Scope: dataset `human` of release/complete_indels_2026-11-11 = the 272 circular complete genomes of the run2 infant_* (NICU) and
asthma_* (TIPS) samples, both infant gut; records with FILTER PASS. The phage genomes of the same samples are not used.

Steps (each skipped when its output exists in <out dir>/work):
  prepare  1. genome genes: pyrodigal meta mode on every genome (the same gene caller and mode as the InDel sequences, which were
              called by `pyrodigal -p meta` in bench/metal_indel_data.py: <metal fig dir>/work/all_indels.faa).
           2. InDel genes: the proteins of all_indels.faa of the records in scope (DEL = removed sequence, INS = inserted sequence,
              REP = both sides). Only COMPLETE genes (partial=00) are cargo; a gene cut by the InDel edge is not used.
           3. protein families: mmseqs easy-cluster of genome + InDel proteins, identity >= 0.9, coverage >= 0.8 of both
              sequences. A family = one non-redundant gene (the same gene of one organism seen in several samples, the copies of
              one IS). Representatives renamed F0000001.. (reps.faa) and split into chunks (reps_<i>.faa) for eggNOG-mapper.
  kofam    KOfam (/shared/db/kegg/kofam/latest) on reps.faa with pyhmmer, adaptive thresholds (same rule as
           bench/metabolism_indel_data.py); one array task = every n-th KO.
  (eggNOG-mapper on reps_<i>.faa is run by scripts/run_infant_enrich_slurm.sh; output work/emapper_<i>.emapper.annotations)

Output in <out dir>/work: genome_genes.tsv, indel_genes.tsv, families.tsv (protein -> family), reps.faa, kofam_part_*.tsv.
usage: python bench/infant_enrich_data.py <out dir> prepare <threads> <n emapper chunks>     (env finddel; mmseqs of the eggnog env)
       python bench/infant_enrich_data.py <out dir> kofam <threads> <task> <n tasks>
"""
import collections
import csv
import multiprocessing
import os
import subprocess
import sys

OUT, STEP, CPU = sys.argv[1], sys.argv[2], int(sys.argv[3])
W = f"{OUT}/work"
os.makedirs(W, exist_ok=True)
ROOT = "/groups/banfield/projects/multienv/findel"
REL = f"{ROOT}/release/complete_indels_2026-11-11"
FAA = f"{ROOT}/bench/figures/metal_indels/work/all_indels.faa"
KOFAM = "/shared/db/kegg/kofam/latest"
MMSEQS = "/home/shuaiw/miniconda3/envs/eggnog/bin/mmseqs"
DATASET = "human"
# ENRICH_SCOPE=cpr (env; shuai 2026-11-13, Figure 3: KEGG BRITE enrichment of the CPR InDels): the genomes are the release
# genomes with host_group CPR, and the InDel genes are those of the record sides listed in <out dir>/events.csv
# (record_uid, side: the counted events of Figure 2 = INS / DEL sides >= 500 bp with a mobility gene inside, AF < 1,
# any FILTER; written by bench/fig3_cpr_data.py). Default "infant": the scope of the docstring, unchanged.
SCOPE = os.environ.get("ENRICH_SCOPE", "infant")
assert SCOPE in ("infant", "cpr")
csv.field_size_limit(10 ** 9)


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


def call_genes(g):
    """pyrodigal meta mode on one genome -> [(protein id, contig, start, end, strand, partial, aa)]"""
    import pyrodigal
    gf = pyrodigal.GeneFinder(meta=True)
    out, n = [], 0
    for name, seq in fasta(g["genome_fasta"]):
        for gene in gf.find_genes(seq.encode()):
            n += 1
            partial = ("1" if gene.partial_begin else "0") + ("1" if gene.partial_end else "0")
            out.append((f"{g['genome_id']}|g{n}", name.split()[0], gene.begin, gene.end, "+" if gene.strand == 1 else "-", partial, gene.translate().rstrip("*")))
    return g["genome_id"], out


def prepare(nchunk):
    genomes = [r for r in csv.DictReader(open(f"{REL}/genomes.tsv"), delimiter="\t") if r["dataset"] == DATASET]
    recs = {r["record_uid"]: r for r in csv.DictReader(open(f"{REL}/complete_indels_ge500bp.tsv"), delimiter="\t")
            if r["dataset"] == DATASET and r["filter"] == "PASS"}
    events = None
    if SCOPE == "cpr":
        events = {(r["record_uid"], r["side"]) for r in csv.DictReader(open(f"{OUT}/events.csv"))}
        genomes = [r for r in csv.DictReader(open(f"{REL}/genomes.tsv"), delimiter="\t") if r["host_group"] == "CPR"]
        uids = {u for u, _ in events}
        recs = {r["record_uid"]: r for r in csv.DictReader(open(f"{REL}/complete_indels_ge500bp.tsv"), delimiter="\t")
                if r["host_group"] == "CPR" and r["record_uid"] in uids}
        assert len(recs) == len(uids), "events.csv lists records that are not CPR records of the release"
    if not os.path.exists(f"{W}/all.faa"):
        with open(f"{W}/all.faa.tmp", "w") as fa, open(f"{W}/genome_genes.tsv", "w") as fg, open(f"{W}/indel_genes.tsv", "w") as fi:
            fg.write("protein\tgenome_id\tcontig\tindex\tstart\tend\tstrand\tpartial\taa\n")
            with multiprocessing.Pool(CPU) as pool:
                for gid, genes in pool.imap(call_genes, genomes):
                    assert len({x[1] for x in genes}) == 1, f"{gid}: more than one contig"
                    for i, (p, contig, s, e, strand, partial, aa) in enumerate(genes):
                        fg.write(f"{p}\t{gid}\t{contig}\t{i}\t{s}\t{e}\t{strand}\t{partial}\t{len(aa)}\n")
                        fa.write(f">{p}\n{aa}\n")
            fi.write("protein\trecord_uid\tside\tgenome_id\tstart\tend\tstrand\tpartial\taa\tused\n")
            for head, aa in fasta(FAA):
                f = head.split(" # ")
                seq = f[0].rsplit("_", 1)[0]
                uid, side = seq.rsplit("|", 1) if seq.count("|") == 2 else (seq, {"DEL": "removed", "INS": "inserted"}.get(recs.get(seq, {}).get("type"), ""))
                if uid not in recs or (events is not None and (uid, side) not in events):
                    continue
                partial = f[4].split("partial=")[1][:2]
                aa = aa.rstrip("*")
                used = int(partial == "00")
                fi.write(f"{f[0]}\t{uid}\t{side}\t{recs[uid]['genome_id']}\t{f[1]}\t{f[2]}\t{'+' if f[3].strip() == '1' else '-'}\t{partial}\t{len(aa)}\t{used}\n")
                if used:
                    fa.write(f">{f[0]}\n{aa}\n")
        os.rename(f"{W}/all.faa.tmp", f"{W}/all.faa")
    if not os.path.exists(f"{W}/families.tsv"):
        subprocess.run(f"{MMSEQS} easy-cluster {W}/all.faa {W}/mm {W}/mm_tmp --min-seq-id 0.9 -c 0.8 --cov-mode 0 --threads {CPU} -v 2 "
                       f"> {W}/mmseqs.log 2>&1 && rm -rf {W}/mm_tmp {W}/mm_all_seqs.fasta", shell=True, check=True)
        members = collections.defaultdict(list)
        for l in open(f"{W}/mm_cluster.tsv"):
            rep, mem = l.rstrip("\n").split("\t")
            members[rep].append(mem)
        fam = {rep: f"F{i + 1:07d}" for i, rep in enumerate(members)}
        with open(f"{W}/families.tsv.tmp", "w") as fo:
            fo.write("protein\tfamily\tis_representative\n")
            for rep, mems in members.items():
                for m in mems:
                    fo.write(f"{m}\t{fam[rep]}\t{int(m == rep)}\n")
        reps = [(fam[h.split()[0]], s) for h, s in fasta(f"{W}/mm_rep_seq.fasta")]
        assert len(reps) == len(fam)
        with open(f"{W}/reps.faa", "w") as fo:
            for n, s in reps:
                fo.write(f">{n}\n{s}\n")
        for i in range(nchunk):
            with open(f"{W}/reps_{i}.faa", "w") as fo:
                for n, s in reps[i::nchunk]:
                    fo.write(f">{n}\n{s}\n")
        os.rename(f"{W}/families.tsv.tmp", f"{W}/families.tsv")
        print(f"genomes {len(genomes)}, PASS records {len(recs)}, proteins {sum(len(m) for m in members.values())}, families {len(fam)}")


def kofam(task, ntask):
    import pyhmmer
    # ENRICH_KOFAM_FAA / ENRICH_KOFAM_TAG (env; bench/enrich_delta.py, 2026-11-16): the search of another protein
    # file than reps.faa (the representatives of the families a grown release adds), written as kofam_part_<tag>_*
    faa, tag = os.environ.get("ENRICH_KOFAM_FAA", f"{W}/reps.faa"), os.environ.get("ENRICH_KOFAM_TAG", "")
    out = f"{W}/kofam_part_{tag}{task}_of_{ntask}.tsv"
    if os.path.exists(out):
        return
    thr = {r["knum"]: (float(r["threshold"]), r["score_type"]) for r in csv.DictReader(open(f"{KOFAM}/metadata/ko_list"), delimiter="\t") if r["threshold"] != "-"}
    kos = set(sorted(thr)[task::ntask])
    name = lambda x: x.decode() if isinstance(x, bytes) else x
    with pyhmmer.easel.SequenceFile(faa, digital=True, alphabet=pyhmmer.easel.Alphabet.amino()) as sf:
        seqs = sf.read_block()
    with pyhmmer.plan7.HMMFile(f"{KOFAM}/hmm/kofam.all.hmm") as hf, open(out + ".tmp", "w") as fo:
        fo.write("protein\tko\tscore\tbest_domain_score\tevalue\tthreshold\tscore_type\n")
        for hits in pyhmmer.hmmsearch((h for h in hf if name(h.name) in kos), seqs, cpus=CPU, E=1e-3):
            ko = name(hits.query.name)
            t, st = thr[ko]
            for h in hits:
                dom = max((d.score for d in h.domains), default=0.0)
                if (h.score if st == "full" else dom) >= t:
                    fo.write(f"{name(h.name)}\t{ko}\t{h.score:.1f}\t{dom:.1f}\t{h.evalue:.2g}\t{t}\t{st}\n")
    os.rename(out + ".tmp", out)


if STEP == "prepare":
    prepare(int(sys.argv[4]))
elif STEP == "kofam":
    kofam(int(sys.argv[4]), int(sys.argv[5]))
else:
    sys.exit(f"unknown step {STEP}")
