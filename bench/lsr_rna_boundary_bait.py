#!/usr/bin/env python
"""Bait FASTA + task list for scripts/run_lsr_rna_boundary_slurm.sh (shuai 2026-11-21).
Usage: python bench/lsr_rna_boundary_bait.py <OUT root of lsr_rna_boundary_loci.py>
Writes OUT/ref/bait_groundwater.fna and OUT/ref/bait_digester.fna (the WHOLE genomes of every MAG with >= 1 locus in
loci.tsv, so that genome-wide expression context is baited too) and OUT/tasks.tsv: one line per run =
run, reads dir, bowtie2 index prefix, bait fasta, bam dir, study (digester index = MAGs GCA_036987135.1 + GCA_036987155.1 + the complete PMX.108 genome GCF_047159735.1, built by
this script into OUT/ref/digester_local/; 11 runs: 6 groundwater + 5 digester).
"""
import gzip
import os
import sys

L = "/groups/banfield/projects/multienv/findel/loot_rna/2026-11-13"
out = sys.argv[1].rstrip("/")
os.makedirs(f"{out}/ref", exist_ok=True)
fp = {}
for ln in open(f"{L}/study/nz_groundwater/genomes.tsv"):
    g, f = ln.split()[:2]
    fp[g] = f
d = f"{L}/refs/kuroda_digester"
for f in os.listdir(d):
    if f.endswith("genomic.fna"):
        fp[f.split("_ASM")[0]] = f"{d}/{f}"
fp["GCF_047159735.1"] = "/groups/banfield/projects/multienv/findel/known_cpr_hosts/2026-11-21/genomes/GCF_047159735.1/genome.fna"
rows = [l.rstrip("\n").split("\t") for l in open(f"{out}/loci.tsv")]
h = rows[0]
gs = {"groundwater": set(), "digester": set()}
for r in rows[1:]:
    gs[r[h.index("study")]].add(r[h.index("genome")])
for st, genomes in gs.items():
    with open(f"{out}/ref/bait_{st}.fna", "w") as o:
        for g in sorted(genomes):
            op = gzip.open if fp[g].endswith(".gz") else open
            with op(fp[g], "rt") as fh:
                o.write(fh.read())
    print(st, len(genomes), "genomes in the bait")
import subprocess
os.makedirs(f"{out}/ref/digester_local", exist_ok=True)
if not os.path.exists(f"{out}/ref/digester_local/ref.1.bt2"):
    with open(f"{out}/ref/digester_local/ref.fna", "w") as o:
        for g in ("GCA_036987135.1", "GCA_036987155.1", "GCF_047159735.1"):
            o.write(open(fp[g]).read())
    subprocess.run(f"/shared/software/bin/bowtie2-build --threads 4 {out}/ref/digester_local/ref.fna {out}/ref/digester_local/ref > {out}/logs/digester_index.log", shell=True, check=True)
with open(f"{out}/tasks.tsv", "w") as o:
    for r in open(f"{L}/reads/nz_groundwater/runs.txt").read().split():
        o.write(f"{r}\t{L}/reads/nz_groundwater\t{L}/study/nz_groundwater/ref/ref\t{out}/ref/bait_groundwater.fna\t{out}/bam\tgroundwater\n")
    for r in ["DRR495853", "DRR495854", "DRR495855", "DRR495856", "DRR495857"]:
        o.write(f"{r}\t{L}/reads/kuroda_digester\t{out}/ref/digester_local/ref\t{out}/ref/bait_digester.fna\t{out}/bam_digester\tdigester\n")
