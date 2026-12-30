#!/usr/bin/env python3
"""Dereplicate the complete circular genomes of the Madison activated-sludge time series (shuai 2026-11-13: "Madison
时间序列尤其重要"; plan step 4). Inputs: the genomes the public chain selected per time point (batch/sludge_madison/
manifest.tsv, 14 samples, and the sludge_2 rows of batch/sludge/manifest.tsv = 2021-08-19 SampleA of the same reactor).
Every genome is cut out of its sample's assembly, all pairs are compared with skani (triangle), and genomes are linked
when ANI >= 99 % and BOTH aligned fractions >= 90 %; a cluster is a connected component (single linkage). The
representative is the member with the highest CheckM2 completeness, then the lowest contamination, then the longest.

Writes under OUT (default /groups/banfield/projects/multienv/findel/madison_ts):
  all_genomes/<genome_id>.fa         every input genome
  skani_triangle.tsv                 skani triangle --sparse output
  clusters.tsv                       cluster  genome_id  sample  date  length  completeness  contamination  representative
                                     classification (one row per input genome)
  genomes.tsv                        genome_id  contig  length  fasta  phylum  classification  cluster  n_time_points
                                     (representatives; bench/curated_cpr_manifest.sh GENOMES= reads it)
  genomes/<genome_id>.fasta          the representatives
Usage: python bench/madison_ts_derep.py [OUT]   (login node: ~110 genomes, skani with 12 threads, minutes)
"""
import csv, os, re, subprocess, sys
from collections import defaultdict

B = "/groups/banfield/projects/multienv/findel/batch"
PUB = "/groups/banfield/projects/multienv/findel/public"
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = sys.argv[1] if len(sys.argv) > 1 else "/groups/banfield/projects/multienv/findel/madison_ts"
SKANI = "/shared/software/bin/skani"
ANI, AF = 99.0, 90.0


def rows(path, keep):
    with open(path) as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t") if keep(r)]


def sample_dates():
    """sample -> ISO date from the note column of bench/public_hifi/samples.tsv (RS_YYYY-MM-DD_SampleX)."""
    out = {}
    with open(f"{REPO}/bench/public_hifi/samples.tsv") as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("sample\t"):
                continue
            f = line.rstrip("\n").split("\t")
            m = re.search(r"(\d{4}-\d{2}-\d{2})_Sample([AB])", f[5])
            if m:
                out[f[0]] = f"{m.group(1)}_{m.group(2)}"
    out["sludge_2"] = "2021-08-19_A"          # SRR26424592, the time point run in the first public round
    return out


def checkm2(env, sample):
    q = {}
    with open(f"{PUB}/{env}/{sample}/checkM2/quality_report.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            q[r["Name"]] = (float(r["Completeness"]), float(r["Contamination"]))
    return q


def main():
    os.makedirs(f"{OUT}/all_genomes", exist_ok=True)
    os.makedirs(f"{OUT}/genomes", exist_ok=True)
    gen = rows(f"{B}/sludge_madison/manifest.tsv", lambda r: True) + \
        rows(f"{B}/sludge/manifest.tsv", lambda r: r["sample"] == "sludge_2")
    dates = sample_dates()
    envs = {"sludge_2": "sludge"}
    qual = {}
    for r in gen:
        s = r["sample"]
        if s not in qual:
            qual[s] = checkm2(envs.get(s, "sludge_madison"), s)
        fa = f"{OUT}/all_genomes/{r['genome_id']}.fa"
        if not (os.path.exists(fa) and os.path.getsize(fa) > 0):
            with open(fa, "w") as fh:
                subprocess.run(["samtools", "faidx", r["ref_fa"], r["contig"]], stdout=fh, check=True)
    tri = f"{OUT}/skani_triangle.tsv"
    lst = f"{OUT}/all_genomes.list"
    with open(lst, "w") as fh:
        for r in gen:
            fh.write(f"{OUT}/all_genomes/{r['genome_id']}.fa\n")
    subprocess.run([SKANI, "triangle", "-t", "12", "--sparse", "-l", lst, "-o", tri], check=True)

    # union-find over the edges that pass both thresholds
    parent = {r["genome_id"]: r["genome_id"] for r in gen}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    gid = lambda p: os.path.basename(p)[:-3]
    with open(tri) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if float(r["ANI"]) >= ANI and float(r["Align_fraction_ref"]) >= AF and float(r["Align_fraction_query"]) >= AF:
                a, b = find(gid(r["Ref_file"])), find(gid(r["Query_file"]))
                if a != b:
                    parent[a] = b
    members = defaultdict(list)
    for r in gen:
        members[find(r["genome_id"])].append(r)

    def key(r):
        c, k = qual[r["sample"]].get(r["contig"], (0.0, 100.0))
        return (-c, k, -int(r["length"]))
    clusters = sorted(members.values(), key=lambda m: (-len(m), sorted(key(r) for r in m)[0]))
    with open(f"{OUT}/clusters.tsv", "w") as ct, open(f"{OUT}/genomes.tsv", "w") as gt:
        ct.write("cluster\tgenome_id\tsample\tdate\tlength\tcompleteness\tcontamination\trepresentative\tclassification\n")
        gt.write("genome_id\tcontig\tlength\tfasta\tphylum\tclassification\tcluster\tn_time_points\n")
        for i, m in enumerate(clusters, 1):
            rep = min(m, key=key)
            for r in sorted(m, key=lambda r: dates[r["sample"]]):
                c, k = qual[r["sample"]].get(r["contig"], (float("nan"), float("nan")))
                ct.write(f"C{i:03d}\t{r['genome_id']}\t{r['sample']}\t{dates[r['sample']]}\t{r['length']}\t{c}\t{k}\t"
                         f"{'yes' if r is rep else 'no'}\t{r['classification']}\n")
            dst = f"{OUT}/genomes/{rep['genome_id']}.fasta"
            if not os.path.exists(dst):
                os.symlink(f"{OUT}/all_genomes/{rep['genome_id']}.fa", dst)
            gt.write(f"{rep['genome_id']}\t{rep['contig']}\t{rep['length']}\t{dst}\t{rep['phylum']}\t{rep['classification']}\t"
                     f"C{i:03d}\t{len({r['sample'] for r in m})}\n")
    n_multi = sum(len(m) > 1 for m in clusters)
    print(f"{len(gen)} genomes from {len(qual)} time points -> {len(clusters)} clusters ({n_multi} seen at >= 2 time points)")


if __name__ == "__main__":
    main()
