#!/usr/bin/env python
"""LSR-at-tRNA loci in the rice-field (RES) HiFi genomes + the reference for the RES metatranscriptomes (shuai 2026-11-22):
the rice arm of bench/lsr_rna_boundary_loci.py (same locus definition, same columns, same controls; imported, not edited).

Usage (env finddel; hmmsearch / aragorn from bakta_env, tRNAscan-SE from /shared/software/bin, skani from /shared/software/bin):
  python bench/lsr_rna_boundary_rice.py [--root OUT] [--threads 12] [--stages contigs,derep,loci,groups,bait,tasks]
  (each stage resumable: skipped when its output exists; --root default = the 2026-11-22_rice folder of the lsr_rna_boundary tree)
Stages
  contigs  every contig of the RES assemblies batch/rice/assemblies/*.circular.fa and *.linear500k.fa (hifiasm-meta; circular
           contigs and linear contigs >= 500 kb) + the 6 curated complete Saccharibacteria genomes curated_cpr/genomes/*.fasta
           -> contigs.tsv. EXCLUDED: every file of sample RES_22_07_11_W2_D1_B_MG_PACBIO (= RHA_A58, out of all analyses, shuai
           2026-11-21; none of the curated genomes derives from it: RHA_A19 / A82 / A145 / A148 / A167). Taxonomy (GTDB-Tk r232
           phylum): batch/rice/qc/gtdb (35 circles) + batch/rice/qc_linear500k/gtdb (all linear contigs) + release
           complete_indels_2026-11-20 genomes.tsv (tax_phylum); curated = Patescibacteria; anything else `unresolved`. CPR =
           phylum starting with Patescibacteri (Patescibacteriota r232, Patescibacteria r214).
  derep    ONE non-redundant reference. `skani triangle -i` over all contigs (each contig = one genome); edge = ANI >= 98 and
           aligned fraction >= 50 % of the SHORTER contig. Greedy clustering in priority order curated > circular > linear, then
           longer: the first unassigned contig is a representative and takes every unassigned contig that has an edge to it.
           Reason: two near-identical copies in one bowtie2 index give every read MAPQ 0 and the quant's MAPQ >= 20 gate would
           drop them all (the earlier digester / groundwater arm). -> derep/clusters.tsv (every contig: cluster, rep, ANI, AF),
           derep/skani_edges.tsv, ref/rep_fa/<rep>.fa (one FASTA per representative; genome id = contig id).
           Limit: a pair sharing < 50 % of the shorter contig (e.g. a shared element) stays as two entries; reads of the shared
           segment then map ambiguously there (MAPQ 0 at that segment only).
  loci     bench/lsr_rna_boundary_loci.py (imported; catalog / taxonomy / baited-list patched, nothing else) on the representatives
           only -> loci.tsv, controls.tsv, genes_locus_genomes.tsv, genomes.tsv, lsr_genes.tsv, per_genome/ (columns as the earlier
           arm; study = rice; organism = GTDB phylum; tax_class Patescibacteria / other / unresolved; baited_33 = 0).
  groups   loci that are still the same locus by sequence: LSR protein global identity >= 0.95 (edlib NW, length ratio >= 0.9)
           AND the same tRNA name -> loci_groups.tsv (locus, group, group_size). Count a group once.
  bait     ref/bait_rice.fna = WHOLE representative contigs that carry >= 1 locus (so that genome-wide expression context is
           baited too), bowtie2 index of the SAME file (ref/rice_local/ref), tasks.tsv.
tasks.tsv columns (as the earlier arm): run, reads dir, index prefix, bait fasta, bam dir, study. Lines 1-42 = the 2022 RES_RHZ
metatranscriptomes (2025 sequencing folder; RES_RHZ_22_07_14_D2_R1_MT, RES_RHZ_22_07_05_W1_R1_MT, RES_RHZ_22_06_09_W1_R1_MT first),
lines 43-90 = the 2021 RES_21 ones (2022 folder). Reads: <reads dir>/<run>_trim_clean.PE.{1,2}.fastq.gz (already adapter / quality
trimmed). All positions 1-based closed.
"""
import argparse
import collections
import csv
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lsr_rna_boundary_loci as LC  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
ROOTDEF = f"{F}/lsr_rna_boundary/2026-11-22_rice"
ASM = f"{F}/batch/rice/assemblies"
CUR = f"{F}/curated_cpr/genomes"
EXCLUDED = ("RES_22_07_11_W2_D1_B_MG_PACBIO",)
GTDB_FILES = [f"{F}/batch/rice/qc/gtdb/gtdbtk.all.summary.tsv", f"{F}/batch/rice/qc_linear500k/gtdb/gtdbtk.all.summary.tsv"]
RELEASE = f"{F}/release/complete_indels_2026-11-20/genomes.tsv"
SKANI = "/shared/software/bin/skani"
BT2 = "/shared/software/bin"
MT_2022 = "/groups/banfield/sequences/2025"
MT_2021 = "/groups/banfield/sequences/2022"
FIRST = ["RES_RHZ_22_07_14_D2_R1_MT", "RES_RHZ_22_07_05_W1_R1_MT", "RES_RHZ_22_06_09_W1_R1_MT"]


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def fai_contigs(fa):
    """[(contig, length)] from the .fai, else by reading the FASTA."""
    if os.path.exists(fa + ".fai"):
        return [(r.split("\t")[0], int(r.split("\t")[1])) for r in open(fa + ".fai")]
    return [(k, len(v)) for k, v in LC.read_fasta(fa).items()]


def phylum_of(classification):
    for x in classification.split(";"):
        if x.startswith("p__"):
            return x[3:]
    return ""


def taxonomy():
    tax = {}
    for p in GTDB_FILES:
        for r in tsv(p):
            ph = phylum_of(r["classification"])
            if ph:
                tax[r["user_genome"]] = ph
    for r in tsv(RELEASE):
        if r["contig"] not in tax and r["tax_phylum"]:
            tax[r["contig"]] = r["tax_phylum"]
    return tax


def is_cpr(phylum):
    return phylum.startswith("Patescibacteri")


# ------------------------------------------------------------------------------------------------ stage contigs
def stage_contigs(root):
    out = f"{root}/contigs.tsv"
    if os.path.exists(out):
        return
    tax = taxonomy()
    rows, skipped = [], collections.Counter()
    for fn in sorted(os.listdir(ASM)):
        if not (fn.endswith(".circular.fa") or fn.endswith(".linear500k.fa")):
            continue
        sample = fn.split(".")[0]
        if sample in EXCLUDED:
            skipped[sample] += 1
            continue
        kind = "circular" if ".circular." in fn else "linear"
        for c, n in fai_contigs(f"{ASM}/{fn}"):
            rows.append((c, kind, sample, f"{ASM}/{fn}", n, tax.get(c, "unresolved")))
    for fn in sorted(os.listdir(CUR)):
        if fn.endswith(".fasta"):
            for c, n in fai_contigs(f"{CUR}/{fn}"):
                rows.append((c, "curated", "RHA_" + fn.split("-RHA_")[1].split("__")[0],
                             f"{CUR}/{fn}", n, "Patescibacteria"))
    ids = collections.Counter(r[0] for r in rows)
    dup = [k for k, v in ids.items() if v > 1]
    if dup:
        sys.exit(f"duplicate contig ids {dup[:5]}")
    with open(out, "w") as o:
        o.write("contig\tkind\tsample\tfasta\tlength\tphylum\ttax_class\n")
        for r in rows:
            o.write("\t".join(map(str, r)) + f"\t{'Patescibacteria' if is_cpr(r[5]) else ('unresolved' if r[5] == 'unresolved' else 'other')}\n")
    print("contigs", len(rows), "excluded files", dict(skipped), flush=True)


# ------------------------------------------------------------------------------------------------ stage derep
def stage_derep(root, threads):
    d = f"{root}/derep"
    os.makedirs(d, exist_ok=True)
    os.makedirs(f"{root}/ref/rep_fa", exist_ok=True)
    cl = f"{d}/clusters.tsv"
    if os.path.exists(cl):
        return
    rows = tsv(f"{root}/contigs.tsv")
    allfa = f"{d}/all_contigs.fa"
    if not os.path.exists(allfa + ".done"):
        by_fa = collections.defaultdict(set)
        for r in rows:
            by_fa[r["fasta"]].add(r["contig"])
        with open(allfa, "w") as o:
            for fa, want in by_fa.items():
                for c, s in LC.read_fasta(fa).items():
                    if c in want:
                        o.write(f">{c}\n{s}\n")
        open(allfa + ".done", "w").close()
    edges = f"{d}/skani_edges.tsv"
    if not os.path.exists(edges):
        subprocess.run(f"{SKANI} triangle -i -E -t {threads} -c 100 -m 500 --min-af 30 -o {edges} {allfa}", shell=True, check=True)
    ln = {r["contig"]: int(r["length"]) for r in rows}
    nb = collections.defaultdict(dict)
    with open(edges) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ia, ir, iq = h.index("ANI"), h.index("Align_fraction_ref"), h.index("Align_fraction_query")
        nr, nq = h.index("Ref_name"), h.index("Query_name")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            a, b = f[nr].split()[0], f[nq].split()[0]
            if a == b:
                continue
            ani, afr, afq = float(f[ia]), float(f[ir]), float(f[iq])
            af_short = afr if ln[a] <= ln[b] else afq
            if ani >= 98 and af_short >= 50:
                nb[a][b] = (ani, af_short)
                nb[b][a] = (ani, af_short)
    prio = {"curated": 0, "circular": 1, "linear": 2}
    order = sorted(rows, key=lambda r: (prio[r["kind"]], -int(r["length"]), r["contig"]))
    rep_of, ani_af = {}, {}
    for r in order:
        c = r["contig"]
        if c in rep_of:
            continue
        rep_of[c] = c
        ani_af[c] = ("", "")
        for m, (ani, af) in nb.get(c, {}).items():
            if m not in rep_of:
                rep_of[m] = c
                ani_af[m] = (ani, af)
    sz = collections.Counter(rep_of.values())
    with open(cl, "w") as o:
        o.write("contig\tkind\tsample\tlength\tphylum\tis_rep\trep\tani_to_rep\taf_shorter_pct\tcluster_size\n")
        for r in order:
            c = r["contig"]
            o.write(f"{c}\t{r['kind']}\t{r['sample']}\t{r['length']}\t{r['phylum']}\t{int(rep_of[c] == c)}\t{rep_of[c]}\t"
                    f"{ani_af[c][0]}\t{ani_af[c][1]}\t{sz[rep_of[c]]}\n")
    reps = {c for c in rep_of if rep_of[c] == c}
    by_fa = collections.defaultdict(set)
    for r in rows:
        if r["contig"] in reps:
            by_fa[r["fasta"]].add(r["contig"])
    for fa, want in by_fa.items():
        for c, s in LC.read_fasta(fa).items():
            if c in want:
                with open(f"{root}/ref/rep_fa/{c}.fa", "w") as o:
                    o.write(f">{c}\n{s}\n")
    kinds = collections.Counter(r["kind"] for r in rows if r["contig"] in reps)
    print("derep:", len(rows), "contigs ->", len(reps), "representatives", dict(kinds), flush=True)


# ------------------------------------------------------------------------------------------------ stage loci
def stage_loci(root, threads):
    if os.path.exists(f"{root}/loci.tsv"):
        return
    reps = [r for r in tsv(f"{root}/derep/clusters.tsv") if r["is_rep"] == "1"]
    phylum = {r["contig"]: r["phylum"] for r in reps}
    cat = [("rice", r["contig"], f"{root}/ref/rep_fa/{r['contig']}.fa", phylum[r["contig"]]) for r in reps]
    # patches (the only differences to the earlier arm): the genome catalog, the taxonomy class from the GTDB phylum, and an
    # empty list of LOOT-baited genomes (a column of the shared output format that has no meaning here: baited_33 = 0)
    os.makedirs(f"{root}/_stub/study/nz_groundwater/annot", exist_ok=True)
    with open(f"{root}/_stub/study/nz_groundwater/annot/loot_loci.tsv", "w") as o:
        o.write("genome\n")
    LC.L = f"{root}/_stub"
    LC.catalog = lambda: cat
    LC.tax_class = lambda org: ("Patescibacteria" if is_cpr(org) else ("unresolved" if org in ("", "unresolved") else "other"))
    sys.argv = ["lsr_rna_boundary_loci.py", "--root", root, "--threads", str(threads)]
    LC.main()


# ------------------------------------------------------------------------------------------------ stage groups
def stage_groups(root):
    import edlib
    out = f"{root}/loci_groups.tsv"
    if os.path.exists(out):
        return
    loci = tsv(f"{root}/loci.tsv")
    prot = {}
    for r in loci:
        g = r["genome"]
        name = None
        for ln in open(f"{root}/per_genome/{g}.faa"):
            if ln[0] == ">":
                name = ln[1:].strip()
            elif name == r["gene"]:
                prot[r["locus"]] = ln.strip()
                break
    par = {r["locus"]: r["locus"] for r in loci}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    alpha = sorted(set("".join(prot.values())))
    add = [(a, a) for a in alpha]
    by_t = collections.defaultdict(list)
    for r in loci:
        by_t[r["trna_name"]].append(r["locus"])
    best = {}
    for t, ls in by_t.items():
        for i, a in enumerate(ls):
            for b in ls[i + 1:]:
                pa, pb = prot[a], prot[b]
                if min(len(pa), len(pb)) / max(len(pa), len(pb)) < 0.9:
                    continue
                ed = edlib.align(pa, pb, mode="NW", task="distance", additionalEqualities=add)["editDistance"]
                idt = 1 - ed / max(len(pa), len(pb))
                best[(a, b)] = idt
                if idt >= 0.95:
                    par[find(a)] = find(b)
    grp = collections.defaultdict(list)
    for r in loci:
        grp[find(r["locus"])].append(r["locus"])
    gid = {}
    for i, (k, v) in enumerate(sorted(grp.items(), key=lambda kv: kv[1][0]), 1):
        for x in v:
            gid[x] = (f"G{i:03d}", len(v))
    with open(out, "w") as o:
        o.write("locus\tgroup\tgroup_size\tgenome\ttrna_name\ttax_class\topen_frame\n")
        for r in loci:
            o.write(f"{r['locus']}\t{gid[r['locus']][0]}\t{gid[r['locus']][1]}\t{r['genome']}\t{r['trna_name']}\t{r['tax_class']}\t{r['open_frame']}\n")
    with open(f"{root}/loci_group_pairs.tsv", "w") as o:
        o.write("locus_a\tlocus_b\tprotein_identity\n")
        for (a, b), v in sorted(best.items()):
            if v >= 0.80:
                o.write(f"{a}\t{b}\t{v:.4f}\n")
    print("loci", len(loci), "independent groups", len(grp), flush=True)


# ------------------------------------------------------------------------------------------------ stage bait
def stage_bait(root, threads):
    os.makedirs(f"{root}/logs", exist_ok=True)
    os.makedirs(f"{root}/ref/rice_local", exist_ok=True)
    gs = sorted(set(r["genome"] for r in tsv(f"{root}/loci.tsv")))
    bait = f"{root}/ref/bait_rice.fna"
    if not os.path.exists(bait):
        with open(bait, "w") as o:
            for g in gs:
                o.write(open(f"{root}/ref/rep_fa/{g}.fa").read())
    print(len(gs), "genomes in the bait", flush=True)
    idx = f"{root}/ref/rice_local/ref"
    if not (os.path.exists(idx + ".1.bt2") or os.path.exists(idx + ".1.bt2l")):
        if not os.path.exists(idx + ".fna"):
            os.symlink(bait, idx + ".fna")
        subprocess.run(f"{BT2}/bowtie2-build --threads {threads} {idx}.fna {idx} > {root}/logs/rice_index.log 2>&1", shell=True,
                       check=True)
    runs = []
    for base, pat in ((MT_2022, "RES_RHZ_22_"), (MT_2021, "RES_21_")):
        rs = sorted(x for x in os.listdir(base) if x.startswith(pat) and x.endswith("_MT")
                    and os.path.exists(f"{base}/{x}/raw.d/{x}_trim_clean.PE.1.fastq.gz"))
        runs += [(base, x) for x in rs]
    r22 = [(b, x) for b, x in runs if b == MT_2022]
    r21 = [(b, x) for b, x in runs if b == MT_2021]
    r22 = [t for f in FIRST for t in r22 if t[1] == f] + [t for t in r22 if t[1] not in FIRST]
    with open(f"{root}/tasks.tsv", "w") as o:
        for b, x in r22 + r21:
            o.write(f"{x}\t{b}/{x}/raw.d\t{idx}\t{bait}\t{root}/bam\trice\n")
    print("tasks", len(r22), "(2022) +", len(r21), "(2021)", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=ROOTDEF)
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--stages", default="contigs,derep,loci,groups,bait,tasks")
    a = ap.parse_args()
    os.makedirs(a.root, exist_ok=True)
    st = a.stages.split(",")
    if "contigs" in st:
        stage_contigs(a.root)
    if "derep" in st:
        stage_derep(a.root, a.threads)
    if "loci" in st:
        stage_loci(a.root, a.threads)
    if "groups" in st:
        stage_groups(a.root)
    if "bait" in st or "tasks" in st:
        stage_bait(a.root, a.threads)


if __name__ == "__main__":
    main()
