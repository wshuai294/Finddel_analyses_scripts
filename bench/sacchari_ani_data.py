#!/usr/bin/env python
"""Pairwise ANI and aligned fraction of the six curated Saccharibacteria A genomes (rice field, six metagenomes):
the source data of Fig2_supp_sacchari_ani. The figure is drawn by bench/plot_sacchari_ani.R, which reads only this CSV.

Every ordered pair of genomes is aligned (minimap2 -cx asm5 --eqx --secondary=no, query on reference); one row per
ordered pair; skani (dist --slow) is run beside it as a cross-check.

Why a whole-genome alignment and not skani / fastANI alone: the six genomes differ by 0 to 49 substitutions per
megabase (ANI 99.995 to 100 %), below what the k-mer tools resolve (skani prints 99.98 to 100.00, fastANI 99.91 to
100.00 for the same pairs); what differs between them are long indels, which the aligned fraction shows.

Definitions (both from the alignment of the query genome on the reference genome):
  ANI              identical columns / (identical + mismatch columns); gap columns are not counted
  aligned fraction query bases in an identical or mismatch column (union over the alignments) / query length

Genomes: the rows of curated_cpr/genomes.tsv whose contig is a PB (Saccharibacteria A) genome, and
curated_cpr/genomes_extra.tsv (Sacchari_10, saved 2026-12-27, no Finddel run). Sacchari_B (another genus) is not
in the table. Names: the rule of plot_rice_sacchari_indels.paper_name (Sacchari A1 .. A10).

Run (login node, seconds; minimap2 and skani on PATH or in $MINIMAP2 / $SKANI):
  python bench/sacchari_ani_data.py
  /home/shuaiw/miniconda3/envs/r_env/bin/Rscript bench/plot_sacchari_ani.R
"""
import argparse
import csv
import itertools
import os
import re
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
CUR = "/groups/banfield/projects/multienv/findel/curated_cpr"
OUTDIR = os.path.join(HERE, "figures/paper_final_v2/fig2_indel_landscape")
STEM = "Fig2_supp_sacchari_ani"
SRC = os.path.join(OUTDIR, "source_data", STEM + "_source_data.csv")
MINIMAP2 = os.environ.get("MINIMAP2", "minimap2")
SKANI = os.environ.get("SKANI", "skani")
MM2_ARGS = ["-cx", "asm5", "--eqx", "--secondary=no"]


def paper_name(gid):
    """Sacchari_1 -> Sacchari A1 (the rule of plot_rice_sacchari_indels.paper_name, shuai 2026-12-11)."""
    stem, _, k = gid.partition("_")
    return f"{stem} A{k}" if k.isdigit() else gid.replace("_", " ")


def genomes():
    out = []
    for tab in ("genomes.tsv", "genomes_extra.tsv"):
        with open(os.path.join(CUR, tab)) as fh:
            for g in csv.DictReader(fh, delimiter="\t"):
                if "PB_Saccharibacteria" in g["contig"]:
                    out.append(g)
    out.sort(key=lambda g: int(g["genome_id"].split("_")[1]))
    return out


def align(q, r):
    """Alignment of genome q on genome r: identical, mismatch, gap events, gap bases, query bases aligned (union)."""
    paf = subprocess.run([MINIMAP2] + MM2_ARGS + ["-t", "4", r["fasta"], q["fasta"]], capture_output=True, text=True,
                         check=True).stdout
    eq = mm = gaps = gapb = 0
    iv = []
    for line in paf.splitlines():
        f = line.split("\t")
        qs, qe, strand = int(f[2]), int(f[3]), f[4]
        cg = next(t for t in f[12:] if t.startswith("cg:Z:"))[5:]
        pos = qs if strand == "+" else qe          # the CIGAR runs along the reference: the query backwards on "-"
        step = 1 if strand == "+" else -1
        for n, op in re.findall(r"(\d+)([=XID])", cg):
            n = int(n)
            if op in "=X":
                eq, mm = (eq + n, mm) if op == "=" else (eq, mm + n)
                a, b = pos, pos + step * n
                iv.append((min(a, b), max(a, b)))
                pos = b
            else:
                gaps += 1
                gapb += n
                if op == "I":
                    pos += step * n
    iv.sort()
    aligned = end = 0
    for a, b in iv:
        if b > end:
            aligned += b - max(a, end)
            end = b
    return eq, mm, gaps, gapb, aligned


def build():
    gs = genomes()
    lst = SRC + ".skani_list.tmp"
    with open(lst, "w") as fh:
        fh.write("".join(g["fasta"] + "\n" for g in gs))
    sk = {}
    res = subprocess.run([SKANI, "dist", "--ql", lst, "--rl", lst, "--slow", "-t", "4", "-o", "/dev/stdout"],
                         capture_output=True, text=True, check=True).stdout
    os.remove(lst)
    for line in res.splitlines()[1:]:
        ref, qry, ani, af_ref, af_qry = line.split("\t")[:5]
        sk[(qry, ref)] = (ani, af_qry)
    ver = subprocess.run([MINIMAP2, "--version"], capture_output=True, text=True).stdout.strip()
    skver = subprocess.run([SKANI, "--version"], capture_output=True, text=True).stdout.strip().split()[-1]
    os.makedirs(os.path.dirname(SRC), exist_ok=True)
    cols = ["query_id", "query_name", "query_sample", "query_length_bp", "reference_id", "reference_name",
            "reference_sample", "reference_length_bp", "identical_bp", "mismatch_bp", "gap_events", "gap_bp",
            "query_aligned_bp", "ani_percent", "aligned_fraction_percent", "skani_ani_percent",
            "skani_aligned_fraction_query_percent", "method"]
    with open(SRC, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols)
        w.writeheader()
        for q, r in itertools.permutations(gs, 2):
            eq, mm, gaps, gapb, aligned = align(q, r)
            s = sk.get((q["fasta"], r["fasta"]), ("", ""))
            w.writerow(dict(
                query_id=q["genome_id"], query_name=paper_name(q["genome_id"]), query_sample=q["source_sample"],
                query_length_bp=q["length"], reference_id=r["genome_id"], reference_name=paper_name(r["genome_id"]),
                reference_sample=r["source_sample"], reference_length_bp=r["length"], identical_bp=eq, mismatch_bp=mm,
                gap_events=gaps, gap_bp=gapb, query_aligned_bp=aligned, ani_percent=f"{100 * eq / (eq + mm):.4f}",
                aligned_fraction_percent=f"{100 * aligned / int(q['length']):.2f}", skani_ani_percent=s[0],
                skani_aligned_fraction_query_percent=s[1],
                method=f"minimap2 {ver} {' '.join(MM2_ARGS)}; skani {skver} dist --slow"))
    print("source data:", SRC)


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    build()
