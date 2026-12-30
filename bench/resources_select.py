#!/usr/bin/env python
"""The real metagenomes of the resource measurement (controlled run, shuai 2026-12-19): 16 samples x 5 genomes.

The selection is made from the release table and the pools on disk alone (no runtime, no memory, no record count
of any earlier run is read), with a fixed seed:

  genomes   the release's circular genomes (release/complete_indels_<date>/genomes.tsv), without the datasets that
            are not metagenome genomes (phage, isolate, mock);
  samples   those whose raw reads can still be read (the pool's own source file, pool/pool.source; the reads of the
            run2 samples sat under /groups/banfield/projects/multienv/methylation, gone since 2026-12-14) and that
            hold at least 5 such genomes;
  16 samples  evenly spaced on the log10 of the pool's read volume (bases in pool.fa, from pool.fa.fai): the 16 targets
            are the 16 equal steps from the smallest to the largest eligible sample, each takes the nearest sample
            not yet taken;
  5 genomes per sample: random.Random(seed).sample of the sample's genomes in genome_id order.

Writes <out>/samples.tsv (the 16 samples: reads, bases, index size, reads file), <out>/eligible_samples.tsv (every
eligible sample, chosen or not) and <out>/manifest.tsv in the columns of a batch category manifest
(scripts/run_batch_nc_map_slurm.sh, scripts/run_batch_finddel_slurm.sh): ref_fa = the genome's own FASTA (it holds
exactly the manifest's contig, so the map wrapper cuts the same sequence as from the assembly), reads_fq = the
pool's source file, out_dir = <out>/genomes/<genome_id> (a new folder: the map is run again and timed).

Usage: python bench/resources_select.py --out /groups/banfield/projects/multienv/findel/bench/resources_2026-12-19
"""
import argparse
import math
import os
import random

import pandas as pd

ROOT = "/groups/banfield/projects/multienv/findel"
NOT_METAGENOME = ("phage", "isolate", "mock")


def pool_volume(fai):
    """(reads, bases) of a pool from its pool.fa.fai."""
    n = bases = 0
    with open(fai) as fh:
        for line in fh:
            n += 1
            bases += int(line.split("\t", 2)[1])
    return n, bases


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--release", default=f"{ROOT}/release/complete_indels_2026-12-13/genomes.tsv")
    ap.add_argument("--pools", default=f"{ROOT}/batch/pools")
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-samples", type=int, default=16)
    ap.add_argument("--n-genomes", type=int, default=5)
    ap.add_argument("--seed", type=int, default=20261219)
    a = ap.parse_args()

    g = pd.read_csv(a.release, sep="\t")
    g = g[~g["dataset"].isin(NOT_METAGENOME)].copy()
    g["category"] = g["genome_fasta"].str.extract(r"/batch/([^/]+)/genomes/")[0]
    assert g["category"].notna().all(), "a genome FASTA outside batch/<category>/genomes"

    rows = []
    for sample, sub in g.groupby("sample"):
        pool = f"{a.pools}/{sample}/pool"
        src = f"{pool}/pool.source"
        if not os.path.exists(src) or not os.path.exists(f"{pool}/pool.fa.mmi"):
            continue
        reads_fq = open(src).read().split("\t")[0].strip()
        ok = [r for r in sub.itertuples() if os.path.exists(r.genome_fasta + ".fai")
              and os.path.exists(f"{os.path.dirname(r.genome_fasta)}/{r.genome_id}.nc.bam")]
        rows.append(dict(sample=sample, datasets=",".join(sorted(sub["dataset"].unique())),
                         habitat=sub["habitat"].iloc[0], n_genomes=len(ok), reads_fq=reads_fq,
                         reads_readable=os.path.exists(reads_fq),
                         index_bytes=os.path.getsize(f"{pool}/pool.fa.mmi")))
    s = pd.DataFrame(rows)
    elig = s[s["reads_readable"] & (s["n_genomes"] >= a.n_genomes)].copy()
    vol = [pool_volume(f"{a.pools}/{x}/pool/pool.fa.fai") for x in elig["sample"]]
    elig["pool_reads"] = [v[0] for v in vol]
    elig["pool_bases"] = [v[1] for v in vol]
    elig = elig.sort_values(["pool_bases", "sample"]).reset_index(drop=True)
    assert len(elig) >= a.n_samples, f"only {len(elig)} eligible samples"

    lo, hi = math.log10(elig["pool_bases"].min()), math.log10(elig["pool_bases"].max())
    left = dict(zip(elig["sample"], elig["pool_bases"].map(math.log10)))
    chosen = []
    for k in range(a.n_samples):
        target = lo + (hi - lo) * k / (a.n_samples - 1)
        best = min(sorted(left), key=lambda x: abs(left[x] - target))
        chosen.append(best)
        del left[best]
    elig["chosen"] = elig["sample"].isin(chosen)

    rng = random.Random(a.seed)
    man = []
    for sample in elig.loc[elig["chosen"], "sample"]:
        sub = g[g["sample"] == sample].sort_values("genome_id")
        reads_fq = elig.loc[elig["sample"] == sample, "reads_fq"].iloc[0]
        for i in sorted(rng.sample(range(len(sub)), a.n_genomes)):
            r = sub.iloc[i]
            man.append(dict(category=r["category"], sample=sample, genome_id=r["genome_id"], contig=r["contig"],
                            length=r["genome_length"], phylum=r["tax_phylum"], classification=r["taxonomy"],
                            depth_est=r["depth_used"], ref_fa=r["genome_fasta"], reads_fq=reads_fq,
                            out_dir=f"{a.out}/genomes/{r['genome_id']}"))
    man = pd.DataFrame(man)
    for r in man.itertuples():      # the genome FASTA holds exactly the manifest's contig
        names = [x.split("\t")[0] for x in open(r.ref_fa + ".fai")]
        assert names == [r.contig], (r.genome_id, names, r.contig)

    os.makedirs(a.out, exist_ok=True)
    elig.to_csv(f"{a.out}/eligible_samples.tsv", sep="\t", index=False)
    elig[elig["chosen"]].drop(columns="chosen").to_csv(f"{a.out}/samples.tsv", sep="\t", index=False)
    man.to_csv(f"{a.out}/manifest.tsv", sep="\t", index=False)
    print(f"{len(s)} release samples with a pool, {int(s['reads_readable'].sum())} with readable reads, "
          f"{len(elig)} eligible (>= {a.n_genomes} genomes); {a.n_samples} chosen, {len(man)} genomes")
    show = elig[elig["chosen"]].assign(Gb=lambda d: (d["pool_bases"] / 1e9).round(1),
                                       index_GB=lambda d: (d["index_bytes"] / 1e9).round(1))
    print(show[["sample", "datasets", "n_genomes", "pool_reads", "Gb", "index_GB"]].to_string(index=False))


if __name__ == "__main__":
    main()
