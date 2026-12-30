"""PHROG annotation of phage proteins (phage InDel landscape, shuai 2026-11-12: "functions").

pyhmmer hmmsearch of the 38,880 PHROG profiles (db/phrog/pharokka_v1.11.0_databases/all_phrogs.h3m, binary HMMER3,
no GA cut-offs; README there) against a protein FASTA, E <= 1e-5 (pharokka's cut-off) with the database size fixed
to the 38,880 profiles, so the threshold is the same bit score whatever the size of the FASTA. One array
task takes the profiles with index % n == k, so n tasks cover the database; `merge` keeps the best hit per protein
(highest bit score) and attaches the PHROG annotation and category.

usage: python bench/phage_phrog_search.py search --faa F --out PREFIX [--part k/n] [--threads N]
       python bench/phage_phrog_search.py merge --out PREFIX            -> PREFIX.best.tsv   (env finddel)
"""
import argparse, csv, glob, os, sys

DB = "/groups/banfield/projects/multienv/findel/db/phrog/pharokka_v1.11.0_databases"
N_PROFILES = 38880
ap = argparse.ArgumentParser()
ap.add_argument("stage", choices=("search", "merge"))
ap.add_argument("--faa")
ap.add_argument("--out", required=True)
ap.add_argument("--part", default="0/1")
ap.add_argument("--evalue", type=float, default=1e-5)
ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 8)))
a = ap.parse_args()


def search():
    import pyhmmer
    k, n = (int(x) for x in a.part.split("/"))
    with pyhmmer.easel.SequenceFile(a.faa, digital=True, alphabet=pyhmmer.easel.Alphabet.amino()) as sf:
        seqs = sf.read_block()
    with pyhmmer.plan7.HMMFile(f"{DB}/all_phrogs.h3m") as hf:
        hmms = [h for i, h in enumerate(hf) if i % n == k]
    print(f"part {k}/{n}: {len(hmms)} profiles x {len(seqs)} proteins, {a.threads} threads", file=sys.stderr, flush=True)
    out = f"{a.out}.part{k}of{n}.tsv"
    nh = 0
    with open(out + ".tmp", "w") as fh:
        fh.write("protein\tphrog\tevalue\tscore\n")
        # Z is fixed to the number of profiles (the hmmscan convention: one protein against the profile database).
        # Without it the E-value scales with the number of proteins in the FASTA, so the InDel proteins (10k) and the
        # genome proteins (110k) would be held to different bit scores and could not be compared.
        for hits in pyhmmer.hmmsearch(hmms, seqs, cpus=a.threads, E=a.evalue, Z=N_PROFILES):
            q = hits.query.name
            q = q.decode() if isinstance(q, bytes) else q
            for h in hits:
                if h.included or h.evalue <= a.evalue:
                    nm = h.name.decode() if isinstance(h.name, bytes) else h.name
                    fh.write(f"{nm}\t{q}\t{h.evalue:.3g}\t{h.score:.1f}\n")
                    nh += 1
    os.replace(out + ".tmp", out)
    print(f"{nh} hits -> {out}", file=sys.stderr)


def merge():
    annot = {}
    for r in csv.reader(open(f"{DB}/phrog_annot_v4.tsv"), delimiter="\t"):
        r = [x.strip() for x in r]
        if r and r[0].isdigit():
            annot[f"phrog_{r[0]}"] = (r[2], r[3])
    best = {}
    parts = sorted(glob.glob(f"{a.out}.part*of*.tsv"))
    for p in parts:
        for r in csv.DictReader(open(p), delimiter="\t"):
            s = float(r["score"])
            if r["protein"] not in best or s > best[r["protein"]][0]:
                best[r["protein"]] = (s, r["phrog"], r["evalue"])
    with open(f"{a.out}.best.tsv", "w") as fh:
        fh.write("protein\tphrog\tevalue\tscore\tannot\tcategory\n")
        for prot in sorted(best):
            s, ph, ev = best[prot]
            an, cat = annot.get(ph, ("NA", "unknown function"))
            fh.write(f"{prot}\t{ph}\t{ev}\t{s}\t{an}\t{cat}\n")
    print(f"{len(parts)} parts, {len(best)} proteins with a PHROG -> {a.out}.best.tsv")


if __name__ == "__main__":
    {"search": search, "merge": merge}[a.stage]()
