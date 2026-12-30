"""Which batch2 isolate contigs does Finddel run? Pure isolates, one per species (the deepest), contigs >= 100 kb at > 10x.

The isolates live in /home/shuaiw/borg/paper/isolation/batch2_results/<iso>/ (hifiasm `<iso>.hifiasm.p_ctg.rename.fa`,
pbmm2 `<iso>.align.bam`, GTDB-Tk and CheckM2 on the whole assembly). shuai, 2026-10-08: contigs >= 100 kb, depth > 10x,
pure isolates only (CheckM2 contamination < 5 %), and only the deepest isolate of every species.

Filters, in order, every dropped isolate / contig written to <root>/excluded.tsv with its reason:
  1. pure: checkM2/quality_report.tsv Contamination < --max-contam (an isolate without a report is excluded);
  2. one isolate per GTDB species (the `s__` name): the kept one has the highest estimated depth on its longest contig,
     ties broken by the isolate name; an isolate with an empty `s__` is its own species (not merged by genus);
  3. contig >= --min-len;
  4. depth > --min-depth, read from <iso>/<iso>_methylation4/mean_depth.csv (contig, depth, length; every contig of the
     assembly). scripts/run_run2_contig_slurm.sh re-measures the depth after map-filter (MIN_DEPTH) and skips a
     contig that falls below.

Writes, under <root>/:
  <iso>/contigs.txt       short names (contig minus "<iso>_"), longest first: the index the contig wrapper reads
  <iso>/contigs_meta.tsv  sample, contig, short, length, circular, depth_est, contamination, completeness, species,
                          phylum, classification (the columns bench/summarize_run2.py joins)
  contigs_all.tsv         every selected contig
  species_choice.tsv      every species: its pure isolates with chromosome depth, and the chosen one
  excluded.tsv            isolate / contig, reason
Light (three small tables per isolate); the login node is fine.

usage: select_isolate_contigs.py [--batch DIR] [--root DIR] [--max-contam 5] [--min-len 100000] [--min-depth 10]
"""
from __future__ import annotations

import argparse
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

BATCH = "/home/shuaiw/borg/paper/isolation/batch2_results"
ROOT = "/groups/banfield/projects/multienv/findel/results/isolates_batch2"


def _gtdb(d: str, iso: str) -> str:
    for dom in ("bac120", "ar53"):
        p = os.path.join(d, "GTDB", f"gtdbtk.{dom}.summary.tsv")
        if os.path.exists(p):
            t = pd.read_csv(p, sep="\t", dtype=str)
            if len(t):
                return str(t["classification"].iloc[0])
    return ""


def _checkm(d: str):
    p = os.path.join(d, "checkM2", "quality_report.tsv")
    if not os.path.exists(p):
        return None, None
    t = pd.read_csv(p, sep="\t")
    if not len(t):
        return None, None
    return float(t["Contamination"].iloc[0]), float(t["Completeness"].iloc[0])


def _rank(cls: str, prefix: str) -> str:
    for f in cls.split(";"):
        if f.startswith(prefix):
            return f[len(prefix):]
    return ""


def _depths(d: str, iso: str) -> pd.DataFrame:
    """Per contig: length and mean depth from <iso>_methylation4/mean_depth.csv (every contig of the assembly; shuai,
    2026-10-08: the depth is already there, no BAM reading)."""
    t = pd.read_csv(os.path.join(d, f"{iso}_methylation4", "mean_depth.csv"))
    return t.rename(columns={"depth": "depth_est"})[["contig", "length", "depth_est"]]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--batch", default=BATCH)
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--max-contam", type=float, default=5.0)
    ap.add_argument("--min-len", type=int, default=100_000)
    ap.add_argument("--min-depth", type=float, default=10.0)
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    isos = sorted(x for x in os.listdir(a.batch) if os.path.isdir(os.path.join(a.batch, x)))
    excluded, info = [], []
    for iso in isos:
        d = os.path.join(a.batch, iso)
        contam, compl = _checkm(d)
        if contam is None:
            excluded.append((iso, "", "no_checkm2_report"))
            continue
        if contam >= a.max_contam:
            excluded.append((iso, "", f"contamination_{contam}"))
            continue
        cls = _gtdb(d, iso)
        sp = _rank(cls, "s__")
        info.append(dict(sample=iso, contamination=contam, completeness=compl, classification=cls,
                         species=sp if sp else f"unnamed:{iso}", phylum=_rank(cls, "p__")))
    pure = pd.DataFrame(info)
    print(f"{len(isos)} isolates, {len(pure)} pure (contamination < {a.max_contam} %)", file=sys.stderr)

    with ThreadPoolExecutor(a.threads) as ex:
        dep = dict(zip(pure["sample"], ex.map(lambda s: _depths(os.path.join(a.batch, s), s), pure["sample"])))
    chrom = []
    for s in pure["sample"]:
        t = dep[s].sort_values("length", ascending=False).iloc[0]
        chrom.append((t["contig"], int(t["length"]), float(t["depth_est"])))
    pure["chrom"], pure["chrom_len"], pure["chrom_depth"] = zip(*chrom)

    pure = pure.sort_values(["species", "chrom_depth", "sample"], ascending=[True, False, True])
    pure["chosen"] = ~pure.duplicated("species")
    os.makedirs(a.root, exist_ok=True)
    pure.to_csv(os.path.join(a.root, "species_choice.tsv"), sep="\t", index=False)
    for s, sp in pure.loc[~pure["chosen"], ["sample", "species"]].itertuples(index=False):
        excluded.append((s, "", f"not_deepest_of_species:{sp}"))
    chosen = pure[pure["chosen"]]
    print(f"{chosen['species'].nunique()} species -> {len(chosen)} isolates "
          f"({chosen['species'].str.startswith('unnamed:').sum()} without a species name)", file=sys.stderr)

    allrows = []
    for r in chosen.itertuples(index=False):
        t = dep[r.sample].sort_values("length", ascending=False)
        keep = []
        for c in t.itertuples(index=False):
            if c.length < a.min_len:
                excluded.append((r.sample, c.contig, f"length_{c.length}"))
            elif c.depth_est <= a.min_depth:
                excluded.append((r.sample, c.contig, f"depth_est_{c.depth_est}"))
            else:
                keep.append(dict(sample=r.sample, contig=c.contig, short=c.contig[len(r.sample) + 1:],
                                 length=c.length, circular=c.contig.endswith("_C"), depth_est=c.depth_est,
                                 contamination=r.contamination, completeness=r.completeness, species=r.species,
                                 phylum=r.phylum, classification=r.classification))
        od = os.path.join(a.root, r.sample)
        os.makedirs(od, exist_ok=True)
        m = pd.DataFrame(keep, columns=["sample", "contig", "short", "length", "circular", "depth_est", "contamination",
                                        "completeness", "species", "phylum", "classification"])
        m.to_csv(os.path.join(od, "contigs_meta.tsv"), sep="\t", index=False)
        with open(os.path.join(od, "contigs.txt"), "w") as fh:
            fh.write("".join(f"{x}\n" for x in m["short"]))
        allrows.append(m)
    allc = pd.concat(allrows, ignore_index=True)
    allc.to_csv(os.path.join(a.root, "contigs_all.tsv"), sep="\t", index=False)
    pd.DataFrame(excluded, columns=["sample", "contig", "reason"]).to_csv(
        os.path.join(a.root, "excluded.tsv"), sep="\t", index=False)
    n_iso = allc["sample"].nunique()
    print(f"selected {len(allc)} contigs, {allc['length'].sum() / 1e6:.1f} Mb, on {n_iso} isolates "
          f"({len(chosen) - n_iso} chosen isolates have no contig passing length / depth)", file=sys.stderr)
    print(allc.groupby("phylum").agg(isolates=("sample", "nunique"), contigs=("contig", "size"),
                                     Mb=("length", lambda x: round(x.sum() / 1e6, 1))).to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()
