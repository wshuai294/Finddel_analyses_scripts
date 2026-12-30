#!/usr/bin/env python3
"""Which contigs of the sample assembly do a sample's CRISPR spacers match (bench only).

Input: spacers.tsv of bench/crispr_protospacer_walk.py prep (every distinct spacer of the sample's genomes, new and
old, with its arrays) and the sample's hifiasm assembly. Steps:
  1. blastn-short of the spacers against the assembly; a hit = the whole spacer aligned (query coverage >= 95 %) with
     <= 2 mismatches + gaps.
  2. Hits inside a CRISPR array are removed: the 20 nt beside the hit recur within 150 nt (the test of
     crispr_protospacer_walk.read_kind, applied to the contig).
  3. Every target contig: length, circular (_C) or not, hifiasm read depth (dp of the p_ctg GFA, matched by contig
     number), GTDB class of the contig (the per-contig GTDB-Tk run of the sample, GTDB/gtdbtk.*.summary.tsv), whether
     it is one of the host genomes of the spacers, and phage hallmark genes (pyrodigal + Pfam terminase / portal /
     capsid / tail HMMs, gathering cut-offs).
Writes into --out: spacer_contig_hits.tsv (one row per spacer x contig hit), target_contigs.tsv (one row per contig),
spacer_targets.tsv (one row per spacer: best target class).

--shuffle-seed N is the chance control: every spacer sequence is shuffled (its composition kept) before the search, so
the hits that remain are what the match rule returns for sequences that are no spacers.

Usage: python bench/crispr_spacer_contig_targets.py --sample hotspring_1 --spacers WALK/hotspring_1/spacers.tsv \
    --assembly A.fa --gfa A.p_ctg.noseq.gfa --gtdb-dir DIR/GTDB --out OUT --threads 12
"""
import argparse
import collections
import glob
import os
import re
import subprocess
import sys

import pandas as pd
import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from crispr_protospacer_walk import read_kind  # noqa: E402

HALLMARK = ("PF03354", "PF04466", "PF03237", "PF05876", "PF04860", "PF05133", "PF05065", "PF03864", "PF01510",
            "PF04233", "PF06199", "PF05125", "PF09693", "PF04098", "PF16677")


def write_spacers(labels_dir, sample, out):
    """spacers.tsv (spacer_id, seq, new, arrays) of one sample from the spacer_labels.tsv of its genomes: every distinct
    spacer sequence, new = seen under a label n<k> (the first step of crispr_protospacer_walk.py prep)."""
    spacers = {}
    for f in sorted(glob.glob(f"{labels_dir}/{sample}_*/spacer_labels.tsv")):
        g = os.path.basename(os.path.dirname(f))
        if not g[len(sample) + 1:].split("_")[0].isdigit():
            continue
        for r in pd.read_csv(f, sep="\t", keep_default_na=False).itertuples():
            sq = r.seq.upper()
            if len(sq) < 20 or set(sq) - set("ACGT"):
                continue
            d = spacers.setdefault(sq, dict(new=False, arrays=set()))
            d["new"] |= r.label.startswith("n")
            d["arrays"].add(r.array)
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out + ".tmp", "w") as fh:
        fh.write("spacer_id\tseq\tnew\tarrays\n")
        for i, (sq, d) in enumerate(sorted(spacers.items())):
            fh.write(f"s{i}\t{sq}\t{int(d['new'])}\t{','.join(sorted(d['arrays']))}\n")
    os.replace(out + ".tmp", out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--spacers", required=True)
    ap.add_argument("--labels-dir", help="the reads_all directory of the screen: when --spacers does not exist it is "
                    "written from the spacer_labels.tsv of the sample's genomes (the table of "
                    "crispr_protospacer_walk.py prep, without its scan of the raw reads)")
    ap.add_argument("--hits-only", action="store_true", help="stop after spacer_contig_hits.tsv and a spacer_targets.tsv "
                    "without target classes (what bench/crispr_spacer_linkage_fig_data.py reads); no --gfa / --gtdb-dir")
    ap.add_argument("--assembly", required=True)
    ap.add_argument("--gfa", default="")
    ap.add_argument("--gtdb-dir", default="")
    ap.add_argument("--hosts-dir", default="/groups/banfield/projects/multienv/findel/batch/hot_spring/genomes")
    ap.add_argument("--pfam", default="/shared/db/pfam/36/Pfam-A.hmm")
    ap.add_argument("--max-diff", type=int, default=2)
    ap.add_argument("--shuffle-seed", type=int, default=None, help="chance control: shuffle every spacer sequence")
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 4)))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    if not os.path.exists(a.spacers):
        write_spacers(a.labels_dir, a.sample, a.spacers)
    sp = pd.read_csv(a.spacers, sep="\t", keep_default_na=False)
    if a.shuffle_seed is not None:
        import random
        rng = random.Random(a.shuffle_seed)
        sp["seq"] = ["".join(rng.sample(x, len(x))) for x in sp.seq]
    if not len(sp):                                      # a sample without a spacer: empty tables, no search
        pd.DataFrame(columns=["spacer_id", "contig", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart",
                              "send", "evalue", "qlen", "diff", "kind", "new", "arrays"]).to_csv(
            f"{a.out}/spacer_contig_hits.tsv", sep="\t", index=False)
        pd.DataFrame(columns=["spacer_id", "seq", "new", "arrays"]).to_csv(f"{a.out}/spacer_targets.tsv", sep="\t", index=False)
        open(f"{a.out}/done", "w").write("no spacers\n")
        return
    q = f"{a.out}/spacers.fa"
    with open(q, "w") as fh:
        for r in sp.itertuples():
            fh.write(f">{r.spacer_id}\n{r.seq}\n")
    db = f"{a.out}/assembly_db"
    if not os.path.exists(db + ".ndb") and not os.path.exists(db + ".nal"):
        subprocess.run(["makeblastdb", "-in", a.assembly, "-dbtype", "nucl", "-out", db], check=True,
                       stdout=subprocess.DEVNULL)
    raw = f"{a.out}/blast.tsv"
    if not os.path.exists(raw + ".done"):
        subprocess.run(["blastn", "-task", "blastn-short", "-query", q, "-db", db, "-outfmt",
                        "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue qlen",
                        "-evalue", "1", "-max_target_seqs", "5000", "-num_threads", str(a.threads), "-out", raw],
                       check=True)
        open(raw + ".done", "w").close()
    cols = ["spacer_id", "contig", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send",
            "evalue", "qlen"]
    b = pd.read_csv(raw, sep="\t", names=cols)
    b["diff"] = b.mismatch + b.gapopen + (b.qlen - (b.qend - b.qstart + 1))
    b = b[(b.qend - b.qstart + 1 >= 0.95 * b.qlen) & (b["diff"] <= a.max_diff)].copy()
    fa = pysam.FastaFile(a.assembly)
    kinds = []
    for r in b.itertuples():
        s0, e0 = min(r.sstart, r.send) - 1, max(r.sstart, r.send)
        L = fa.get_reference_length(r.contig)
        w0, w1 = max(0, s0 - 200), min(L, e0 + 200)
        win = fa.fetch(r.contig, w0, w1).upper()
        kinds.append(read_kind(win, s0 - w0, e0 - w0))
    b["kind"] = kinds
    info = sp.set_index("spacer_id")
    b["new"] = b.spacer_id.map(info.new)
    b["arrays"] = b.spacer_id.map(info.arrays)
    b.to_csv(f"{a.out}/spacer_contig_hits.tsv", sep="\t", index=False)
    if a.hits_only:
        cols = ["spacer_id", "seq", "new", "arrays"]
        (sp[cols] if len(sp) else pd.DataFrame(columns=cols)).to_csv(f"{a.out}/spacer_targets.tsv", sep="\t", index=False)
        open(f"{a.out}/done", "w").write("hits only\n")
        return
    t = b[b.kind != "array"]
    # contig annotation
    dp = {}
    for line in open(a.gfa):
        if line.startswith("S"):
            f = line.split("\t")
            m = re.match(r"s\d+\.ctg0*(\d+)[lc]", f[1])
            d = [x for x in f if x.startswith("dp:f:")]
            if m and d:
                dp[int(m.group(1))] = float(d[0][5:])
    gt = {}
    for f in glob.glob(f"{a.gtdb_dir}/gtdbtk.*.summary.tsv"):
        for r in pd.read_csv(f, sep="\t", keep_default_na=False).itertuples():
            gt[r.user_genome] = r.classification
    hosts = {os.path.basename(p) for p in glob.glob(f"{a.hosts_dir}/{a.sample}_*")}
    contigs = sorted(set(t.contig))
    # hallmarks on the target contigs
    import pyhmmer
    import pyrodigal
    dec = lambda x: x.decode() if isinstance(x, bytes) else x
    hmm_path = f"{a.out}/hallmarks.hmm"
    if not os.path.exists(hmm_path):
        # written under a temporary name: a run that dies here must not leave an empty file that the next run trusts
        with pyhmmer.plan7.HMMFile(a.pfam) as hf, open(hmm_path + ".tmp", "wb") as out:
            for h in hf:
                if dec(h.accession or b"").split(".")[0] in HALLMARK:
                    h.write(out)
        os.replace(hmm_path + ".tmp", hmm_path)
    with pyhmmer.plan7.HMMFile(hmm_path) as hf:
        hmms = list(hf)
    alph = pyhmmer.easel.Alphabet.amino()
    finder = pyrodigal.GeneFinder(meta=True)
    prots, ngenes = [], collections.Counter()
    for c in contigs:
        for i, g in enumerate(finder.find_genes(fa.fetch(c).encode())):
            ngenes[c] += 1
            prots.append(pyhmmer.easel.TextSequence(name=f"{c}|{i}".encode(), sequence=g.translate().rstrip("*")).digitize(alph))
    marks = collections.defaultdict(set)
    if prots:
        for top in pyhmmer.hmmsearch(hmms, prots, cpus=a.threads, bit_cutoffs="gathering"):
            for h in top:
                if h.included:
                    marks[dec(h.name).split("|")[0]].add(dec(top.query.name))
    rows = []
    for c, s in t.groupby("contig"):
        n = int(c.split("_")[-2])
        tax = gt.get(c, "")
        rows.append(dict(contig=c, length=fa.get_reference_length(c), circular=int(c.endswith("_C")), depth=dp.get(n, ""),
                         host_genome=int(c in hosts), gtdb=tax, gtdb_domain=tax.split(";")[0].replace("d__", "") if tax else "",
                         hallmarks=",".join(sorted(marks.get(c, ()))), genes=ngenes[c],
                         spacers=s.spacer_id.nunique(), new_spacers=int(s.drop_duplicates("spacer_id").new.astype(int).sum()),
                         host_arrays=",".join(sorted({x.split("|")[0] for v in s.arrays for x in v.split(",") if x}))))
    # the columns are named even without a hit (the shuffled control usually has none)
    tc = pd.DataFrame(rows, columns=["contig", "length", "circular", "depth", "host_genome", "gtdb", "gtdb_domain",
                                     "hallmarks", "genes", "spacers", "new_spacers", "host_arrays"])

    def cls(r):
        if r.host_genome:
            return "own or other host genome"
        if r.hallmarks:
            return "phage (hallmark gene)"
        if r.gtdb_domain in ("Bacteria", "Archaea") and r.length >= 100000:
            return "cellular contig >= 100 kb"
        return "other contig"
    tc["class"] = tc.apply(cls, axis=1) if len(tc) else pd.Series(dtype=str)
    tc.sort_values("spacers", ascending=False).to_csv(f"{a.out}/target_contigs.tsv", sep="\t", index=False)
    order = ["phage (hallmark gene)", "other contig", "cellular contig >= 100 kb", "own or other host genome"]
    cls_of = dict(zip(tc.contig, tc["class"])) if len(tc) else {}
    best = {}
    for r in t.itertuples():
        c = cls_of[r.contig]
        if r.spacer_id not in best or order.index(c) < order.index(best[r.spacer_id][0]):
            best[r.spacer_id] = (c, r.contig)
    sp["target_class"] = sp.spacer_id.map(lambda x: best.get(x, ("no contig", ""))[0])
    sp["target_contig"] = sp.spacer_id.map(lambda x: best.get(x, ("", ""))[1])
    sp.to_csv(f"{a.out}/spacer_targets.tsv", sep="\t", index=False)
    print(f"{a.sample}: {len(sp)} spacers; array hits removed {int((b.kind == 'array').sum())}; "
          f"{t.spacer_id.nunique()} spacers match {len(contigs)} contigs")
    print(sp.groupby(["new", "target_class"]).size().unstack(fill_value=0).to_string())
    open(f"{a.out}/done", "w").close()


if __name__ == "__main__":
    main()
