"""Which run2 contigs does the batch run? Every contig with a GTDB phylum and at least --min-len bases.

run2 (`/home/shuaiw/borg/paper/run2/<sample>/`) classified every contig on its own with GTDB-Tk (user_genome =
the contig name, `<sample>_<n>_<C|L>`), so "has a phylum" is one regular expression on the classification
column. Two samples (asthma_7, soil_2) never got the joined `gtdbtk.all.summary.tsv`; their `classify/`
bac120 + ar53 summaries are read instead. The length floor is the one susan's GTDB input had (>= 100 kb;
shuai, 2026-09-22: "只要 >= 100 kb").

Per sample it writes, under <root>/<sample>/:
  contigs.txt        short names (the contig minus "<sample>_"), longest first = the SLURM array index
  contigs_meta.tsv   sample, contig, short, length, circular, phylum, classification
and <root>/contigs_all.tsv over every sample. Light enough for the login node (two small tables per sample).

usage: select_run2_contigs.py [--run2 DIR] [--root DIR] [--min-len 100000] [sample ...]
"""
from __future__ import annotations

import argparse
import os
import re
import sys

import pandas as pd

RUN2 = "/home/shuaiw/borg/paper/run2"
ROOT = "/groups/banfield/projects/multienv/findel/results/run2"
PHYLUM = re.compile(r"(p__[A-Za-z][^;]*)")


def gtdb_tables(sample_dir: str) -> list[str]:
    g = os.path.join(sample_dir, "GTDB")
    joined = os.path.join(g, "gtdbtk.all.summary.tsv")
    if os.path.exists(joined) and os.path.getsize(joined) > 0:
        return [joined]
    parts = [os.path.join(g, "classify", f"gtdbtk.{d}.summary.tsv") for d in ("bac120", "ar53")]
    return [p for p in parts if os.path.exists(p)]


def select_sample(sample: str, run2: str, min_len: int) -> pd.DataFrame:
    d = os.path.join(run2, sample)
    fai = os.path.join(d, f"{sample}.hifiasm.p_ctg.rename.fa.fai")
    tables = gtdb_tables(d)
    if not tables or not os.path.exists(fai):
        print(f"{sample}: no GTDB summary or no .fai, skipped", file=sys.stderr)
        return pd.DataFrame()
    tax = pd.concat(pd.read_csv(t, sep="\t", usecols=["user_genome", "classification"], dtype=str) for t in tables)
    tax = tax.drop_duplicates("user_genome")
    tax["phylum"] = tax.classification.str.extract(PHYLUM, expand=False)
    tax = tax[tax.phylum.notna()]
    lens = pd.read_csv(fai, sep="\t", header=None, usecols=[0, 1], names=["contig", "length"], dtype={0: str})
    df = tax.rename(columns={"user_genome": "contig"}).merge(lens, on="contig", how="inner")
    df = df[df.length >= min_len].copy()
    prefix = f"{sample}_"
    if not df.contig.str.startswith(prefix).all():
        bad = df.contig[~df.contig.str.startswith(prefix)].head(3).tolist()
        raise SystemExit(f"{sample}: contig names do not start with '{prefix}': {bad}")
    df["short"] = df.contig.str[len(prefix):]
    df["circular"] = df.contig.str.endswith("_C")
    df.insert(0, "sample", sample)
    df = df.sort_values(["length", "contig"], ascending=[False, True])
    return df[["sample", "contig", "short", "length", "circular", "phylum", "classification"]]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("samples", nargs="*", help="default: every directory under --run2")
    ap.add_argument("--run2", default=RUN2)
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--min-len", type=int, default=100000)
    a = ap.parse_args()
    samples = a.samples or sorted(s for s in os.listdir(a.run2) if os.path.isdir(os.path.join(a.run2, s)))
    frames = []
    print("sample\tn_contigs\tn_circular\tMb")
    for s in samples:
        df = select_sample(s, a.run2, a.min_len)
        out = os.path.join(a.root, s)
        os.makedirs(out, exist_ok=True)
        with open(os.path.join(out, "contigs.txt"), "w") as fh:
            for short in df.short if len(df) else []:
                fh.write(short + "\n")
        df.to_csv(os.path.join(out, "contigs_meta.tsv"), sep="\t", index=False)
        print(f"{s}\t{len(df)}\t{int(df.circular.sum()) if len(df) else 0}\t{df.length.sum() / 1e6 if len(df) else 0:.1f}")
        if len(df):
            frames.append(df)
    allc = pd.concat(frames) if frames else pd.DataFrame()
    allc.to_csv(os.path.join(a.root, "contigs_all.tsv"), sep="\t", index=False)
    print(f"TOTAL\t{len(allc)}\t{int(allc.circular.sum()) if len(allc) else 0}\t{allc.length.sum() / 1e6 if len(allc) else 0:.1f}",
          file=sys.stderr)
    print(f"wrote {os.path.join(a.root, 'contigs_all.tsv')} and <root>/<sample>/contigs.txt for {len(samples)} samples",
          file=sys.stderr)


if __name__ == "__main__":
    main()
