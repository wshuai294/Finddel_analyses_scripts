#!/usr/bin/env python
"""Background reads for the HG002 low-AF dilution benchmark: HiFi-like reads drawn from the
reference sequence itself (a "reference strain" that carries no structural variant).

Mixing these with real HG002 reads at fraction f lowers every Tier1 event's AF to ~f (1/1) or
~f/2 (0/1) while the truth set stays valid. The background must never be real reads of another
sample: their own SVs, where shared with HG002, would not be diluted.

Error model = bench/simulate.py `mutate_hifi` (the one every simulated regression set uses);
read lengths drawn from an empirical file (one length per line, here the real HG002 reads).
Fragments with more than 1 % N (assembly gaps) are skipped and redrawn.

Usage: python bench/simulate_background.py --ref hs37d5.fa --contig 20 --depth 30 \
         --read-lengths lengths.txt --seed 1 --threads 14 --out bg.fq
"""
import argparse
import multiprocessing as mp
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from simulate import mutate_hifi, add_read_model_arg, set_read_model  # noqa: E402

import pysam  # noqa: E402

RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


_SEQ = None


def _init(ref, contig):
    global _SEQ
    _SEQ = pysam.FastaFile(ref).fetch(contig).upper()


def _worker(job):
    """One independent stream (its own seed) writing `bases` of reads to its own file."""
    contig, seed, part, bases, lens, max_n, out = job
    seq, L = _SEQ, len(_SEQ)
    rng = random.Random(f"background:{contig}:{seed}:{part}")
    made = n = skipped = 0
    with open(out, "w") as fq:
        while made < bases:
            rl = rng.choice(lens)
            if rl >= L:
                continue
            s = rng.randrange(0, L - rl)
            frag = seq[s:s + rl]
            if frag.count("N") > max_n * rl:
                skipped += 1
                continue
            r = mutate_hifi(frag, rng)
            if rng.random() < 0.5:
                r = r.translate(RC)[::-1]
            n += 1
            made += len(r)
            fq.write(f"@bg{part}_{n}\n{r}\n+\n{'~' * len(r)}\n")
    return n, made, skipped


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--contig", required=True)
    ap.add_argument("--depth", type=float, default=30)
    ap.add_argument("--read-lengths", required=True, help="one read length per line")
    ap.add_argument("--seed", type=int, default=1)
    add_read_model_arg(ap)
    ap.add_argument("--max-n", type=float, default=0.01, help="skip fragments with more N than this fraction")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    set_read_model(a.read_model)

    seq = pysam.FastaFile(a.ref).fetch(a.contig).upper()
    acgt = len(seq) - seq.count("N")     # depth is measured over the sequence reads can come from
    del seq
    lens = [int(x) for x in open(a.read_lengths) if x.strip()]
    total = int(a.depth * acgt)
    k = max(1, a.threads)
    jobs = [(a.contig, a.seed, p, total // k, lens, a.max_n, f"{a.out}.part{p}") for p in range(k)]
    with mp.Pool(k, initializer=_init, initargs=(a.ref, a.contig)) as pool:
        res = pool.map(_worker, jobs)
    with open(a.out, "w") as fh:
        for j in jobs:
            with open(j[-1]) as part:
                for line in part:
                    fh.write(line)
            os.remove(j[-1])
    n = sum(r[0] for r in res); made = sum(r[1] for r in res); skipped = sum(r[2] for r in res)
    print(f"{n} background reads, {made / acgt:.2f}x over {acgt} non-N bases of {a.contig} "
          f"({skipped} fragments redrawn for N, {k} independent streams)", file=sys.stderr)


if __name__ == "__main__":
    main()
