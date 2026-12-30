#!/usr/bin/env python
"""DefenseFinder on every genome of a complete-InDel release (whole genomes, not only the element proteins).

Why whole genomes: DefenseFinder (MacSyFinder) decides a system from the order of the genes on a replicon; proteins
cut out of an element lose the genes beyond the element boundary, so a system that crosses the boundary is truncated.
The inserted sequences (INS, the inserted side of REP) are not in the genome: for them the same tool is run on the
context proteins of bench/indel_mobility_gene_data.py (element + 5 kb flanks), sub-command `context`.

Sub-commands
  plan     split genomes.tsv into N chunks of about equal total length          -> <out>/chunks/chunk_XX.tsv
  chunk    genes of every genome of one chunk (pyrodigal), then `defense-finder run` -> <out>/chunk_XX/
  context  `defense-finder run` on the context proteins of a *_sides folder     -> <out>/context/

Gene prediction follows DefenseFinder's own rule for nucleotide input (pyrodigal trained on the replicon when it is
>= 100 kb, the meta mode below), with one addition: the genetic code. DefenseFinder always uses table 11, which
breaks the genes of a lineage that reads UGA as a sense codon. The table is chosen as GTDB-Tk chooses it: the coding
density under table 4 against table 11; table 4 when it is higher by more than 0.05 and above 0.7. Coding density
cannot tell table 4 (UGA = Trp) from table 25 (UGA = Gly), so a genome of class Gracilibacteria that takes the
alternative code is translated with table 25.

Protein ids are `<genome_id>_<n>` (gembase: the replicon is the id without its last `_` field), n = the gene's rank
along the genome. Coordinates in genes.tsv are 1-based closed.
"""
import argparse
import csv
import multiprocessing as mp
import os
import subprocess
import sys
import time

F = "/groups/banfield/projects/multienv/findel"
RELEASE_DEFAULT = f"{F}/release/complete_indels_2026-11-24"
SIDES_DEFAULT = f"{F}/release/indel_mobility_gene_2026-11-24_sides"
MODELS_DEFAULT = f"{F}/db/defense-finder-models_df3"
ENV_BIN = f"{F}/envs/defensefinder/bin"
SINGLE_MODE_MIN_LEN = 100000        # DefenseFinder's own limit between the meta mode and a trained model
ALT_CODE_MIN_GAIN = 0.05            # GTDB-Tk: coding density under table 4 minus table 11
ALT_CODE_MIN_DENSITY = 0.70
TABLE_25_CLASSES = {"Gracilibacteria"}


def read_fasta(path):
    name, seq, n = None, [], 0
    with open(path) as fh:
        for line in fh:
            if line[0] == ">":
                n += 1
                name = line[1:].split()[0]
            else:
                seq.append(line.strip())
    if n != 1:
        raise SystemExit(f"{path}: {n} sequences, one genome = one contig expected")
    return name, "".join(seq).upper()


def coding_density(genes, length):
    return sum(g.end - g.begin + 1 for g in genes) / length


def predict(row):
    """One genome -> (genome_id, info row, gene rows, protein fasta text)."""
    import io
    import pyrodigal
    gid, fasta, tax_class = row["genome_id"], row["genome_fasta"], row["tax_class"]
    contig, seq = read_fasta(fasta)
    seqb = seq.encode()
    if len(seq) < SINGLE_MODE_MIN_LEN:
        mode, table, d11, d4 = "meta", "", "", ""
        genes = pyrodigal.GeneFinder(meta=True).find_genes(seqb)
        table = ",".join(sorted({str(g.translation_table) for g in genes}))
    else:
        mode = "single"
        res = {}
        for t in (11, 4):
            gf = pyrodigal.GeneFinder()
            gf.train(seqb, translation_table=t)
            res[t] = gf.find_genes(seqb)
        d11, d4 = coding_density(res[11], len(seq)), coding_density(res[4], len(seq))
        if d4 - d11 > ALT_CODE_MIN_GAIN and d4 > ALT_CODE_MIN_DENSITY:
            if tax_class in TABLE_25_CLASSES:
                gf = pyrodigal.GeneFinder()
                gf.train(seqb, translation_table=25)
                genes, table = gf.find_genes(seqb), "25"
            else:
                genes, table = res[4], "4"
        else:
            genes, table = res[11], "11"
        d11, d4 = f"{d11:.4f}", f"{d4:.4f}"
    buf = io.StringIO()
    genes.write_translations(buf, gid, include_stop=False)
    rows = [(f"{gid}_{i}", gid, g.begin, g.end, "+" if g.strand == 1 else "-",
             int(g.partial_begin or g.partial_end), len(g.translate(include_stop=False)))
            for i, g in enumerate(genes, 1)]
    info = (gid, contig, len(seq), mode, table, d11, d4, len(rows))
    return gid, info, rows, buf.getvalue()


def defense_finder(faa, out, threads, models, log):
    """The tool as released: defense systems + anti-defense systems (-a), GA cutoffs, coverage 0.4, gembase.
    The raw MacSyFinder folders are not kept (one hmmsearch output per profile and run: ~40,000 files a chunk); the
    three DefenseFinder tables hold the systems, their genes and every profile hit above the GA cutoff."""
    cmd = (f"{ENV_BIN}/defense-finder run --db-type gembase -a -w {threads} --models-dir {models} "
           f"--skip-model-version-check -o {out} {faa}")
    print(cmd, flush=True)
    env = dict(os.environ, PATH=f"{ENV_BIN}:{os.environ['PATH']}")
    with open(log, "w") as fh:
        subprocess.run(cmd, shell=True, check=True, stdout=fh, stderr=subprocess.STDOUT, env=env)


def cmd_plan(a):
    rows = list(csv.DictReader(open(f"{a.release}/genomes.tsv"), delimiter="\t"))
    if a.genomes:
        keep = set(a.genomes.split(","))
        rows = [r for r in rows if r["genome_id"] in keep]
    rows.sort(key=lambda r: -int(r["genome_length"]))
    chunks, load = [[] for _ in range(a.n)], [0] * a.n
    for r in rows:                                    # longest first, into the lightest chunk
        i = load.index(min(load))
        chunks[i].append(r)
        load[i] += int(r["genome_length"])
    os.makedirs(f"{a.out}/chunks", exist_ok=True)
    for i, ch in enumerate(chunks):
        with open(f"{a.out}/chunks/chunk_{i:02d}.tsv", "w") as out:
            out.write("genome_id\tgenome_fasta\tgenome_length\ttax_class\n")
            for r in ch:
                out.write(f"{r['genome_id']}\t{r['genome_fasta']}\t{r['genome_length']}\t{r['tax_class']}\n")
        print(f"chunk_{i:02d}\t{len(ch)} genomes\t{load[i] / 1e6:.1f} Mb")
    print(f"{len(rows)} genomes in {a.n} chunks under {a.out}/chunks")


def cmd_chunk(a):
    W = f"{a.out}/chunk_{a.i:02d}"
    os.makedirs(W, exist_ok=True)
    rows = list(csv.DictReader(open(f"{a.out}/chunks/chunk_{a.i:02d}.tsv"), delimiter="\t"))
    t0 = time.time()
    faa = f"{W}/proteins.faa"
    if not os.path.exists(f"{W}/genes.done"):
        with mp.Pool(a.threads) as pool, open(faa, "w") as fo, open(f"{W}/genes.tsv", "w") as go, \
                open(f"{W}/genomes.tsv", "w") as io_:
            go.write("protein\tgenome_id\tstart\tend\tstrand\tpartial\taa_len\n")
            io_.write("genome_id\tcontig\tlength\tmode\ttranslation_table\tcoding_density_11\tcoding_density_4\tn_genes\n")
            for gid, info, genes, text in pool.imap(predict, rows):
                fo.write(text)
                io_.write("\t".join(map(str, info)) + "\n")
                for g in genes:
                    go.write("\t".join(map(str, g)) + "\n")
        open(f"{W}/genes.done", "w").close()
    print(f"genes of {len(rows)} genomes: {time.time() - t0:.0f} s", flush=True)
    t0 = time.time()
    defense_finder(faa, f"{W}/df", a.threads, a.models, f"{W}/defense_finder.log")
    print(f"defense-finder: {time.time() - t0:.0f} s", flush=True)
    open(f"{W}/done", "w").close()


def cmd_context(a):
    W = f"{a.out}/context"
    os.makedirs(W, exist_ok=True)
    faa = f"{W}/context_proteins.faa"                 # a copy: MacSyFinder writes its index beside the input
    subprocess.run(f"cp {a.sides}/context_proteins.faa {faa}", shell=True, check=True)
    t0 = time.time()
    defense_finder(faa, f"{W}/df", a.threads, a.models, f"{W}/defense_finder.log")
    print(f"defense-finder on the context proteins: {time.time() - t0:.0f} s", flush=True)
    open(f"{W}/done", "w").close()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True)
    p.add_argument("--models", default=MODELS_DEFAULT)
    p.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 1)))
    s = p.add_subparsers(dest="cmd", required=True)
    q = s.add_parser("plan")
    q.add_argument("--release", default=RELEASE_DEFAULT)
    q.add_argument("-n", type=int, default=20)
    q.add_argument("--genomes", default="", help="comma list of genome ids (a test)")
    q = s.add_parser("chunk")
    q.add_argument("-i", type=int, required=True)
    q = s.add_parser("context")
    q.add_argument("--sides", default=SIDES_DEFAULT)
    a = p.parse_args()
    {"plan": cmd_plan, "chunk": cmd_chunk, "context": cmd_context}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
