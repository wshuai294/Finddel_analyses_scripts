#!/usr/bin/env python
"""LSR-at-tRNA loci in the public Aspo deep-groundwater MAGs (PRJNA1023754) + the reference for its metatranscriptomes
(shuai 2026-11-22): the aspo arm of bench/lsr_rna_boundary_loci.py (same locus definition, columns, controls; imported, not
edited; twin of bench/lsr_rna_boundary_rice.py, whose stage_groups is reused).

Usage (env finddel; hmmsearch / aragorn from bakta_env, tRNAscan-SE and skani from /shared/software/bin):
  python bench/lsr_rna_boundary_aspo.py [--root A] [--threads 12] [--stages genomes,derep,loci,groups,bait,rrna]
Stages (resumable)
  genomes  A/genomes/<GCA_xxx.v>.fna.gz (823 MAGs; assemblies.tsv). Contig headers `>ENA|JAZDQA010000001|JAZDQA010000001.1 MAG:...`
           are REWRITTEN to the bare versioned accession (`JAZDQA010000001.1`, the field bowtie2 / pysam must see) in every
           FASTA built here; genome id = GCA accession.version. Taxonomy: NCBI scientific_name with the CPR_NAMES rule of
           lsr_rna_boundary_loci.py (Patescibacteria / unresolved for plain "bacterium" / other). -> genomes_table.tsv
  derep    skani triangle at GENOME level (each MAG = one genome), edge = ANI >= 98 and AF >= 50 % of the shorter genome;
           greedy, representative = higher contig N50, then more bases. -> derep/clusters.tsv, ref/rep_fa/<GCA>.fa. Reason: two
           near-identical genomes in one index give every read MAPQ 0 (MAPQ >= 20 gate).
  loci     lsr_rna_boundary_loci.main on the representatives (catalog patched, empty LOOT-baited list): loci.tsv, controls.tsv, ...
           (study = aspo, organism = scientific_name, baited_33 = 0).
  groups   same-locus groups (protein identity >= 0.95 and the same tRNA name) -> loci_groups.tsv
  bait     ref/bait_aspo.fna = WHOLE representative genomes with >= 1 locus; bowtie2 index of the same (ref/aspo_local/ref);
           tasks.tsv (run, reads dir, index prefix, bait fasta, bam dir, study) for the 3 runs of reads/runs.txt.
  rrna     rRNA genes of the baited genomes (Infernal cmsearch --rfam with the Rfam SSU bacteria / SSU eukarya / LSU bacteria / LSU
           archaea / 5S models, --cut_ga; plus the SSU bacteria model at E <= 1e-5 for archaeal SSU, which has no GA hit under
           that model; models = cpr_host_screen/2026-11-21/work/rrna.cm) AND every stretch of the baited genomes that shares a
           19-mer (1 mismatch) with the bbmap 16S / 18S / 23S / 5S consensus sequences (bbduk ktrim=N; the cmsearch calls alone
           left 83 % of the baited reads rRNA: partial / diverged rRNA, truncated operons) -> ref/rrna_intervals.tsv (contig,
           start, end, strand, type, caller, genome, masked; 1-based closed). ref/bait_aspo_masked.fna = the bait with every
           cmsearch interval +- 50 nt (k-mer runs exactly) masked to N
           (bbduk ignores k-mers with N, so rRNA reads are not baited); the bowtie2 index stays UNMASKED. An interval that
           overlaps a locus / control window (rel -300 .. +300 around b, or the CDS) is dropped from the mask
           (ref/rrna_dropped_overlaps.tsv). tasks.tsv then names the masked bait. Reason: ~67 % of the reads are rRNA.
Quant: python bench/lsr_rna_boundary_rice_quant.py --root A --study aspo --mode local ... (driver shared with the rice arm).
"""
import argparse
import collections
import gzip
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lsr_rna_boundary_loci as LC  # noqa: E402
import lsr_rna_boundary_rice as RC  # noqa: E402

A = "/groups/banfield/projects/multienv/findel/lsr_rna_boundary/2026-11-22_aspo"
SKANI = "/shared/software/bin/skani"


def read_gz_fasta(path):
    d, k = {}, None
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                k = line[1:].split()[0].split("|")[-1]      # ENA|X|X.1 -> X.1
                d[k] = []
            elif k:
                d[k].append(line.strip())
    return {k: "".join(v).upper() for k, v in d.items()}


def n50(lens):
    t, c = sum(lens), 0
    for x in sorted(lens, reverse=True):
        c += x
        if 2 * c >= t:
            return x
    return 0


def stage_genomes(root):
    out = f"{root}/genomes_table.tsv"
    if os.path.exists(out):
        return
    os.makedirs(f"{root}/derep/fa", exist_ok=True)
    rows = RC.tsv(f"{root}/genomes/assemblies.tsv")
    with open(out, "w") as o:
        o.write("genome\tscientific_name\ttax_class\tn_contigs\tbases\tn50\tfasta\n")
        for r in rows:
            g = f"{r['accession']}.{r['version']}"
            fa = f"{root}/genomes/{g}.fna.gz"
            if not os.path.exists(fa):
                continue
            seqs = read_gz_fasta(fa)
            ff = f"{root}/derep/fa/{g}.fa"
            with open(ff, "w") as w:
                for c, s in seqs.items():
                    w.write(f">{c}\n{s}\n")
            lens = [len(s) for s in seqs.values()]
            o.write(f"{g}\t{r['scientific_name']}\t{LC.tax_class(r['scientific_name'])}\t{len(lens)}\t{sum(lens)}\t{n50(lens)}\t{ff}\n")
    print("genomes", len(rows), flush=True)


def stage_derep(root, threads):
    cl = f"{root}/derep/clusters.tsv"
    if os.path.exists(cl):
        return
    os.makedirs(f"{root}/ref/rep_fa", exist_ok=True)
    rows = RC.tsv(f"{root}/genomes_table.tsv")
    lst = f"{root}/derep/list.txt"
    with open(lst, "w") as o:
        for r in rows:
            o.write(r["fasta"] + "\n")
    edges = f"{root}/derep/skani_edges.tsv"
    if not os.path.exists(edges):
        subprocess.run(f"{SKANI} triangle -l {lst} -E -t {threads} -c 100 -m 500 --min-af 30 -o {edges}", shell=True, check=True)
    bases = {r["genome"]: int(r["bases"]) for r in rows}
    nb = collections.defaultdict(dict)
    with open(edges) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ia, ir, iq = h.index("ANI"), h.index("Align_fraction_ref"), h.index("Align_fraction_query")
        rf, qf = h.index("Ref_file"), h.index("Query_file")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            a, b = os.path.basename(f[rf])[:-3], os.path.basename(f[qf])[:-3]
            if a == b:
                continue
            af = float(f[ir]) if bases[a] <= bases[b] else float(f[iq])
            if float(f[ia]) >= 98 and af >= 50:
                nb[a][b] = (float(f[ia]), af)
                nb[b][a] = (float(f[ia]), af)
    order = sorted(rows, key=lambda r: (-int(r["n50"]), -int(r["bases"]), r["genome"]))
    rep, aa = {}, {}
    for r in order:
        g = r["genome"]
        if g in rep:
            continue
        rep[g], aa[g] = g, ("", "")
        for m, v in nb.get(g, {}).items():
            if m not in rep:
                rep[m], aa[m] = g, v
    sz = collections.Counter(rep.values())
    with open(cl, "w") as o:
        o.write("genome\tscientific_name\ttax_class\tn_contigs\tbases\tn50\tis_rep\trep\tani_to_rep\taf_shorter_pct\tcluster_size\n")
        for r in order:
            g = r["genome"]
            o.write(f"{g}\t{r['scientific_name']}\t{r['tax_class']}\t{r['n_contigs']}\t{r['bases']}\t{r['n50']}\t{int(rep[g] == g)}\t"
                    f"{rep[g]}\t{aa[g][0]}\t{aa[g][1]}\t{sz[rep[g]]}\n")
    for g in {x for x in rep if rep[x] == x}:
        os.replace(f"{root}/derep/fa/{g}.fa", f"{root}/ref/rep_fa/{g}.fa")        # rep FASTA moves; non-reps stay in derep/fa
    print("derep:", len(rows), "genomes ->", len(sz), "representatives", flush=True)


def stage_loci(root, threads):
    if os.path.exists(f"{root}/loci.tsv"):
        return
    reps = [r for r in RC.tsv(f"{root}/derep/clusters.tsv") if r["is_rep"] == "1"]
    cat = [("aspo", r["genome"], f"{root}/ref/rep_fa/{r['genome']}.fa", r["scientific_name"]) for r in reps]
    os.makedirs(f"{root}/_stub/study/nz_groundwater/annot", exist_ok=True)
    with open(f"{root}/_stub/study/nz_groundwater/annot/loot_loci.tsv", "w") as o:
        o.write("genome\n")
    LC.L = f"{root}/_stub"
    LC.catalog = lambda: cat
    sys.argv = ["lsr_rna_boundary_loci.py", "--root", root, "--threads", str(threads)]
    LC.main()


def stage_bait(root, threads):
    os.makedirs(f"{root}/ref/aspo_local", exist_ok=True)
    gs = sorted(set(r["genome"] for r in RC.tsv(f"{root}/loci.tsv")))
    bait = f"{root}/ref/bait_aspo.fna"
    if not os.path.exists(bait):
        with open(bait, "w") as o:
            for g in gs:
                o.write(open(f"{root}/ref/rep_fa/{g}.fa").read())
    print(len(gs), "genomes in the bait", flush=True)
    idx = f"{root}/ref/aspo_local/ref"
    if not (os.path.exists(idx + ".1.bt2") or os.path.exists(idx + ".1.bt2l")):
        if not os.path.exists(idx + ".fna"):
            os.symlink(bait, idx + ".fna")
        subprocess.run(f"/shared/software/bin/bowtie2-build --threads {threads} {idx}.fna {idx} > {root}/logs/aspo_index.log 2>&1",
                       shell=True, check=True)
    write_tasks(root, f"{root}/ref/bait_aspo_masked.fna" if os.path.exists(f"{root}/ref/bait_aspo_masked.fna") else bait)


def write_tasks(root, bait):
    idx = f"{root}/ref/aspo_local/ref"
    with open(f"{root}/tasks.tsv", "w") as o:
        for r in open(f"{root}/reads/runs.txt").read().split():
            o.write(f"{r}\t{root}/reads/{r}\t{idx}\t{bait}\t{root}/bam\taspo\n")


RRNA_TYPE = {"SSU_rRNA_bacteria": "SSU", "SSU_rRNA_eukarya": "SSU", "LSU_rRNA_bacteria": "LSU", "LSU_rRNA_archaea": "LSU",
             "5S_rRNA": "5S"}
PAD = 50


def parse_tbl(path, caller):
    out = []
    for ln in open(path):
        if ln[0] == "#" or not ln.strip():
            continue
        f = ln.split()
        a, z = int(f[7]), int(f[8])
        out.append((f[0], min(a, z), max(a, z), f[9], RRNA_TYPE[f[2]], f"{caller}:{f[2]}"))
    return out


def stage_rrna(root, threads):
    d = f"{root}/ref/rrna"
    os.makedirs(d, exist_ok=True)
    bait = f"{root}/ref/bait_aspo.fna"
    env = "PATH=/shared/software/bin:$PATH"
    if not os.path.exists(f"{d}/ga.tbl"):
        if not os.path.exists(f"{d}/rrna.cm"):
            subprocess.run(f"cp /groups/banfield/projects/multienv/findel/cpr_host_screen/2026-11-21/work/rrna.cm {d}/rrna.cm", shell=True, check=True)
        subprocess.run(f"{env}; cd {d}; cmpress -F rrna.cm >/dev/null; cmsearch --rfam --cut_ga --nohmmonly --cpu {threads} --tblout ga.tbl -o /dev/null rrna.cm {bait}", shell=True, check=True)
    if not os.path.exists(f"{d}/ssu_E.tbl"):
        subprocess.run(f"{env}; cd {d}; cmfetch rrna.cm SSU_rRNA_bacteria > ssu.cm; cmsearch --rfam -E 1e-5 --cpu {threads} --tblout ssu_E.tbl -o /dev/null ssu.cm {bait}", shell=True, check=True)
    calls = parse_tbl(f"{d}/ga.tbl", "cmsearch_ga") + parse_tbl(f"{d}/ssu_E.tbl", "cmsearch_E1e-5")
    # k-mer arm: runs of N that bbduk ktrim=N puts into the (unmasked) bait
    if not os.path.exists(f"{d}/kmask.fna"):
        rs = "/shared/software/bbmap/39.01/resources"
        subprocess.run(f"{env}; bbduk.sh -Xmx8g threads={threads} in={bait} out={d}/kmask.fna "
                       f"ref={rs}/16S_consensus_sequence.fa,{rs}/23S_consensus_sequence.fa,{rs}/5S_consensus_sequence.fa,"
                       f"{rs}/18S_consensus_sequence.fa k=19 hdist=1 ktrim=N 2> {d}/kmask.log", shell=True, check=True)
    import re
    kcalls = []
    orig = LC.read_fasta(bait)
    cur, buf = None, []
    def flush():
        if cur is None:
            return
        q = "".join(buf).upper()
        o_ = orig[cur]
        for m in re.finditer("N+", q):
            a, z = m.start(), m.end()
            if o_[a:z].count("N") < z - a:
                kcalls.append((cur, a + 1, z, ".", "rRNA_kmer", "bbduk_consensus_k19_hd1"))
    for ln in open(f"{d}/kmask.fna"):
        if ln[0] == ">":
            flush()
            cur, buf = ln[1:].split()[0], []
        else:
            buf.append(ln.strip())
    flush()
    kcalls = sorted(set(kcalls))
    ncm = len(set(calls))
    calls = sorted(set(calls)) + kcalls
    # SSU_E hits that sit inside a GA call add nothing: keep every call, the mask is a union
    c2g = {}
    for r in RC.tsv(f"{root}/derep/clusters.tsv"):
        pass
    seqs = LC.read_fasta(bait)
    for g in {r["genome"] for r in RC.tsv(f"{root}/loci.tsv")}:
        for ln in open(f"{root}/ref/rep_fa/{g}.fa"):
            if ln[0] == ">":
                c2g[ln[1:].split()[0]] = g
    # protect locus / control windows
    prot = collections.defaultdict(list)
    for fn in ("loci.tsv", "controls.tsv"):
        for r in RC.tsv(f"{root}/{fn}"):
            b = int(r["b"])
            lo = min(b - 300, int(r["lsr_begin"]), int(r["lsr_end"]))
            hi = max(b + 300, int(r["lsr_begin"]), int(r["lsr_end"]))
            prot[r["contig"]].append((lo, hi, r["locus"]))
    keep, dropped = [], []
    for c, a, z, st, ty, cl in sorted(set(calls)):
        pad = 0 if ty == "rRNA_kmer" else PAD
        hit = [l for lo, hi, l in prot.get(c, []) if a - pad <= hi and z + pad >= lo]
        if hit:
            dropped.append((c, a, z, st, ty, cl, ",".join(hit)))
        else:
            keep.append((c, a, z, st, ty, cl))
    keepset = set(keep)
    with open(f"{root}/ref/rrna_intervals.tsv", "w") as o:
        o.write("contig\tstart\tend\tstrand\ttype\tcaller\tgenome\tmasked\n")
        for c, a, z, st, ty, cl in sorted(set(calls)):
            o.write(f"{c}\t{a}\t{z}\t{st}\t{ty}\t{cl}\t{c2g.get(c, '')}\t{int((c, a, z, st, ty, cl) in keepset)}\n")
    with open(f"{root}/ref/rrna_dropped_overlaps.tsv", "w") as o:
        o.write("contig\tstart\tend\tstrand\ttype\tcaller\toverlapping_loci_or_controls\n")
        for r in dropped:
            o.write("\t".join(map(str, r)) + "\n")
    by = collections.defaultdict(list)
    for c, a, z, st, ty, cl in keep:
        by[c].append((a, z, 0 if ty == "rRNA_kmer" else PAD))
    nmask = 0
    with open(f"{root}/ref/bait_aspo_masked.fna", "w") as o:
        for c, sq in seqs.items():
            if c in by:
                sq = list(sq)
                for a, z, pad in by[c]:
                    lo, hi = max(1, a - pad), min(len(sq), z + pad)
                    sq[lo - 1:hi] = "N" * (hi - lo + 1)
                sq = "".join(sq)
            o.write(f">{c}\n{sq}\n")
            nmask += sq.count("N")
    ng = len({c2g.get(c) for c, *_ in set(calls)})
    print(f"rrna: {ncm} cmsearch calls + {len(kcalls)} k-mer runs; {len(set(calls))} intervals ({collections.Counter(x[4] for x in set(calls))}) on {ng} genomes of {len(set(c2g.values()))}; "
          f"{len(dropped)} dropped (overlap a locus/control window); {nmask} N in the masked bait", flush=True)
    write_tasks(root, f"{root}/ref/bait_aspo_masked.fna")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=A)
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--stages", default="genomes,derep,loci,groups,bait,rrna")
    a = ap.parse_args()
    st = a.stages.split(",")
    if "genomes" in st:
        stage_genomes(a.root)
    if "derep" in st:
        stage_derep(a.root, a.threads)
    if "loci" in st:
        stage_loci(a.root, a.threads)
    if "groups" in st:
        RC.stage_groups(a.root)
    if "bait" in st:
        stage_bait(a.root, a.threads)
    if "rrna" in st:
        stage_rrna(a.root, a.threads)


if __name__ == "__main__":
    main()
