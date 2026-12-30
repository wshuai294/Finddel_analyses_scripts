#!/usr/bin/env python
"""The host gene an InDel interrupts: the gene of the element-ABSENT haplotype that holds the insertion point
(shuai 2026-11-15: "给那 7,349 个被打断的基因做功能注释, 算各生境里落在基因内的观察值对期望值, 再找平行命中").

Records: release/complete_indels_2026-11-11 (complete INS / DEL / REP >= 500 bp), the genomes of the Figure 2 event
table (set survey / phage, depth >= 5x, AF < 1). Three forms:
  insertion   INS, and REP with < 50 bp removed: the reference IS the element-absent haplotype; the junction is the
              reference interval (vcf_pos, end]
  deletion    DEL: the reference carries the element, the element-absent haplotype = left flank + right flank
  replacement REP with >= 50 bp on both sides: neither allele is an empty site; listed, no target gene
Genes: pyrodigal (meta) on FL bp of the element-absent haplotype on each side of the junction (circular genomes: the
window wraps). target = the gene that holds the junction strictly inside (begin <= left base, end >= right base + 1;
with two such genes the one whose nearer end is farthest). An intergenic junction is `upstream` of a gene when that
gene's start codon is within UP bp and the junction lies on its 5' side. The element-absent form is the ancestral one
for an element with a transposase / recombinase; for a record without one the direction is not known (a deletion
inside a gene and an insertion into it give the same pair of haplotypes).
gene_disrupted_freq = the share of the population with the element at the site: AF for the insertion form, 1 - AF
for the deletion form.

Expectation: pyrodigal (meta) on every whole genome with a record: coding_fraction = share of the junction positions
inside a gene, upstream_fraction = share that is intergenic and within UP bp of a start codon, with the same rules.

stages (env finddel):
  python bench/indel_target_genes_data.py <out dir> prepare <threads>     targets.tsv, target_proteins.faa, genomes.tsv
  python bench/indel_target_genes_data.py <out dir> pfam <threads>        work/pfam.tsv   (Pfam 36, gathering cut-offs)
  python bench/indel_target_genes_data.py <out dir> kofam <threads>       work/kofam.tsv  (KOfam, adaptive thresholds)
  python bench/indel_target_genes_data.py <out dir> cluster <threads>     work/families.tsv (mmseqs2, 90 % identity, 80 % coverage)
eggNOG-mapper runs from scripts/run_indel_target_genes_slurm.sh.
"""
import collections
import csv
import os
import subprocess
import sys
from multiprocessing.pool import ThreadPool

OUT, STAGE = sys.argv[1], sys.argv[2]
CPU = int(sys.argv[3]) if len(sys.argv) > 3 else 8
W = f"{OUT}/work"
os.makedirs(W, exist_ok=True)
ROOT = "/groups/banfield/projects/multienv/findel"
REL = f"{ROOT}/release/complete_indels_2026-11-11"
HERE = os.path.dirname(os.path.abspath(__file__))
EVENTS = os.environ.get("EVENTS", f"{HERE}/figures/paper_final/fig2_indel_landscape/source_data/events_before_filter.csv")
MECH = f"{ROOT}/release/infant_indel_mechanism_2026-11-13/mechanism_records.tsv"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
KOFAM = "/shared/db/kegg/kofam/latest"
MMSEQS = "/home/shuaiw/miniconda3/envs/eggnog/bin/mmseqs"
FAA = f"{OUT}/target_proteins.faa"
FL, UP, SMALL = 8000, 150, 50
SETS = ("survey", "phage")
MOB_RANK = ["LSR", "tyrosine_recombinase", "small_serine_recombinase", "DDE_IS_transposase", "none"]
csv.field_size_limit(10 ** 9)


def tsv(fn, delim="\t"):
    return csv.DictReader(open(fn), delimiter=delim)


def name(x):
    return x.decode() if isinstance(x, bytes) else x


# ---------------------------------------------------------------- prepare
def fetch(fa, contig, a, b):
    """0-based half-open interval of a circular contig (wraps); a linear slice when the contig is short."""
    n = fa.get_reference_length(contig)
    if n < 2 * FL + 1000:
        return fa.fetch(contig, max(0, a), min(n, b)).upper()
    if a < 0:
        return (fa.fetch(contig, n + a, n) + fa.fetch(contig, 0, b)).upper()
    if b > n:
        return (fa.fetch(contig, a, n) + fa.fetch(contig, 0, b - n)).upper()
    return fa.fetch(contig, a, b).upper()


def call(x):
    """Genes of the element-absent window; the junction is the window interval (a, b] in 1-based bases: left base a,
    right base b + 1."""
    a, b = x["a"], x["b"]
    genes = [(g.begin, g.end, g.strand, int(g.partial_begin), int(g.partial_end), g.translate().rstrip("*"))
             for g in GF.find_genes(x["seq"].encode())]
    cover = [g for g in genes if g[0] <= a and g[1] >= b + 1]
    res = dict(location="intergenic", gene_strand="", gene_nt="", from_start_nt="", to_stop_nt="", gene_fraction="",
               zone="", gene_partial="", protein="", upstream_dist="", upstream_strand="", upstream_protein="")
    if cover:
        g = max(cover, key=lambda g: min(a - g[0] + 1, g[1] - b))
        glen = g[1] - g[0] + 1
        fs = (a - g[0] + 1) if g[2] == 1 else (g[1] - b)
        ts = glen - fs - (b - a)
        zone = "first_60nt" if fs <= 60 else ("last_60nt" if ts <= 60 else "internal")
        res.update(location="in_gene", gene_strand="+" if g[2] == 1 else "-", gene_nt=glen, from_start_nt=fs, to_stop_nt=ts,
                   gene_fraction=f"{fs / glen:.3f}", zone=zone, gene_partial=g[3] + g[4], protein=g[5])
    else:
        best = None
        for g in genes:                       # the junction on the 5' side of a start codon, at most UP bp away
            d = (g[0] - 1 - b) if g[2] == 1 else (a - g[1])
            if 0 <= d <= UP and (best is None or d < best[0]):
                best = (d, g)
        if best:
            res.update(location="upstream", upstream_dist=best[0], upstream_strand="+" if best[1][2] == 1 else "-",
                       upstream_protein=best[1][5])
    return res


def genome_stats(job):
    import numpy as np
    import pysam
    gid, fasta, contig = job
    seq = pysam.FastaFile(fasta).fetch(contig).upper()
    n = len(seq)
    inside = np.zeros(n + 2, dtype=bool)      # junction j (between base j and j + 1) strictly inside a gene
    up = np.zeros(n + 2, dtype=bool)          # junction j within UP bp on the 5' side of a start codon
    genes = GF.find_genes(seq.encode())
    coding = 0
    for g in genes:
        coding += g.end - g.begin + 1
        inside[g.begin:g.end] = True
        if g.strand == 1:
            up[max(1, g.begin - 1 - UP):g.begin] = True
        else:
            up[g.end:min(n, g.end + UP) + 1] = True
    return gid, n, len(genes), coding, int(inside[1:n + 1].sum()) / n, int((up & ~inside)[1:n + 1].sum()) / n


def prepare():
    global GF
    import pyrodigal
    import pysam
    GF = pyrodigal.GeneFinder(meta=True)      # one finder for every thread, as bench/release_ie_context.py
    limit = int(os.environ.get("LIMIT", 0))   # test: the first LIMIT records only
    ev = collections.defaultdict(dict)        # record -> side -> mobility gene; the record's set
    rset, hab = {}, {}
    for r in tsv(EVENTS, ","):
        if r["set"] in SETS:
            ev[r["record_uid"]][r["side"]] = r["mobility_gene"] or "none"
            rset[r["record_uid"]], hab[r["record_uid"]] = r["set"], r["habitat"]
    strain = {}
    if os.path.exists(MECH):
        for r in tsv(MECH):
            strain[r["record_uid"]] = r["reads"]
    fas, jobs, rows, genomes = {}, [], [], {}
    for r in tsv(f"{REL}/complete_indels_ge500bp.tsv"):
        uid = r["record_uid"]
        if uid not in rset or (limit and len(rows) >= limit):
            continue
        pos, end, rem, ins = int(r["vcf_pos"]), int(r["end"]), int(r["removed_bp"]), int(r["inserted_bp"])
        assert end - pos == rem, uid
        if r["type"] == "INS" or (r["type"] == "REP" and rem < SMALL):
            form, side = "insertion", "inserted"
        elif r["type"] == "DEL":
            form, side = "deletion", "removed"
        else:
            form, side = "replacement", ""
        mob = ev[uid].get(side, "") if side else min(ev[uid].values(), key=MOB_RANK.index)
        row = dict(record_uid=uid, set=rset[uid], habitat=hab[uid], dataset=r["dataset"], sample=r["sample"], genome_id=r["genome_id"],
                   host_group=r["host_group"], tax_phylum=r["tax_phylum"], tax_genus=r["tax_genus"], tax_species=r["tax_species"],
                   type=r["type"], form=form, vcf_pos=pos, end=end, removed_bp=rem, inserted_bp=ins,
                   element_bp=ins if form == "insertion" else rem, filter=r["filter"], support=r["support"], af=r["af"],
                   mobility_gene=mob, sv_class=r["sv_class"], strain_call=strain.get(uid, ""))
        af = float(r["af"])
        row["gene_disrupted_freq"] = "" if form == "replacement" else f"{af if form == 'insertion' else 1 - af:.3f}"
        genomes[r["genome_id"]] = (r["genome_id"], r["genome_fasta"], r["contig"])
        if form != "replacement":
            fa = fas.get(r["genome_fasta"]) or fas.setdefault(r["genome_fasta"], pysam.FastaFile(r["genome_fasta"]))
            left = fetch(fa, r["contig"], pos - FL, pos)
            if form == "insertion":           # the reference; the removed bases (< SMALL) are the junction interval
                seq, a, b = left + fetch(fa, r["contig"], pos, end + FL), len(left), len(left) + rem
            else:
                seq, a, b = left + fetch(fa, r["contig"], end, end + FL), len(left), len(left)
            jobs.append(dict(seq=seq, a=a, b=b))
        rows.append(row)
    print(f"records: {len(rows)}; with an element-absent haplotype: {len(jobs)}; genomes: {len(genomes)}", flush=True)
    with ThreadPool(CPU) as pool:
        called = iter(pool.map(call, jobs, chunksize=50))
        stats = pool.map(genome_stats, sorted(genomes.values()), chunksize=1)
    cols = list(rows[0]) + ["location", "gene_strand", "gene_nt", "from_start_nt", "to_stop_nt", "gene_fraction", "zone",
                            "gene_partial", "target_protein", "upstream_dist", "upstream_strand", "upstream_protein"]
    n = collections.Counter()
    with open(f"{OUT}/targets.tsv", "w") as fo, open(FAA, "w") as fp:
        fo.write("\t".join(cols) + "\n")
        for i, row in enumerate(rows, 1):
            if row["form"] == "replacement":
                res = dict(location="replacement")
            else:
                res = next(called)
            for k, tag in (("protein", "T"), ("upstream_protein", "U")):
                p = res.pop(k, "")
                pid = f"{tag}{i:05d}" if p else ""
                if p:
                    fp.write(f">{pid}\n{p}\n")
                row["target_protein" if tag == "T" else "upstream_protein"] = pid
            row.update(res)
            n[(row["set"], row["form"], row["location"])] += 1
            fo.write("\t".join(str(row.get(c, "")) for c in cols) + "\n")
    with open(f"{OUT}/genomes.tsv", "w") as fo:
        fo.write("genome_id\tgenome_length\tgenes\tcoding_bp\tcoding_fraction\tupstream_fraction\n")
        for g in stats:
            fo.write(f"{g[0]}\t{g[1]}\t{g[2]}\t{g[3]}\t{g[4]:.4f}\t{g[5]:.4f}\n")
    for k in sorted(n):
        print(*k, n[k], sep="\t")


# ---------------------------------------------------------------- annotation
def read_seqs():
    import pyhmmer
    with pyhmmer.easel.SequenceFile(FAA, digital=True, alphabet=pyhmmer.easel.Alphabet.amino()) as sf:
        return sf.read_block()


def pfam():
    import pyhmmer
    seqs = read_seqs()
    out = f"{W}/pfam.tsv"
    with pyhmmer.plan7.HMMFile(PFAM) as hf, open(out + ".tmp", "w") as fo:
        fo.write("protein\tpfam\taccession\tscore\tevalue\tenv_from\tenv_to\tdescription\n")
        for hits in pyhmmer.hmmsearch(hf, seqs, cpus=CPU, bit_cutoffs="gathering"):
            q = hits.query
            for h in hits:
                if h.included:
                    for d in h.domains:
                        if d.included:
                            fo.write(f"{name(h.name)}\t{name(q.name)}\t{name(q.accession)}\t{d.score:.1f}\t{d.i_evalue:.2g}\t"
                                     f"{d.env_from}\t{d.env_to}\t{name(q.description)}\n")
    os.rename(out + ".tmp", out)


def kofam():
    """The rule of bench/metabolism_indel_data.py: a KO when the score reaches the KO's own adaptive threshold."""
    import pyhmmer
    thr = {r["knum"]: (float(r["threshold"]), r["score_type"], r["definition"])
           for r in tsv(f"{KOFAM}/metadata/ko_list") if r["threshold"] != "-"}
    seqs = read_seqs()
    out = f"{W}/kofam.tsv"
    with pyhmmer.plan7.HMMFile(f"{KOFAM}/hmm/kofam.all.hmm") as hf, open(out + ".tmp", "w") as fo:
        fo.write("protein\tko\tscore\tbest_domain_score\tevalue\tthreshold\tscore_type\tdefinition\n")
        for hits in pyhmmer.hmmsearch((h for h in hf if name(h.name) in thr), seqs, cpus=CPU, E=1e-3):
            ko = name(hits.query.name)
            t, st, d = thr[ko]
            for h in hits:
                dom = max((x.score for x in h.domains), default=0.0)
                if (h.score if st == "full" else dom) >= t:
                    fo.write(f"{name(h.name)}\t{ko}\t{h.score:.1f}\t{dom:.1f}\t{h.evalue:.2g}\t{t}\t{st}\t{d}\n")
    os.rename(out + ".tmp", out)


def cluster():
    tmp = f"{W}/mmseqs_tmp"
    subprocess.run([MMSEQS, "easy-cluster", FAA, f"{W}/fam", tmp, "--min-seq-id", "0.9", "-c", "0.8", "--cov-mode", "0",
                    "--threads", str(CPU), "-v", "1"], check=True)
    subprocess.run(["rm", "-rf", tmp])
    with open(f"{W}/families.tsv", "w") as fo:
        fo.write("protein\tfamily\n")
        for line in open(f"{W}/fam_cluster.tsv"):
            rep, mem = line.split()
            fo.write(f"{mem}\tF_{rep}\n")


{"prepare": prepare, "pfam": pfam, "kofam": kofam, "cluster": cluster}[STAGE]()
print("done", STAGE)
