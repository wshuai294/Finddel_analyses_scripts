"""Choose the host, the relatives (by ANI bin) and the cross-species background of the strain-diversity set (strain_v1)
from the REAL HiFi isolates of batch2 (plan ~/.claude/plans/susan2-sprightly-bee.md, shuai 2026-10-10).

Why real isolates: every synthetic relative of the regression sets is a substitution-only or mutate()-diverged copy of the
host; a real strain differs by gene content (IS copies, prophages, plasmids, islands) and a real co-assembly collapses
and bubbles them. The isolates (/home/shuaiw/borg/paper/isolation/batch2_results) give, per species, dozens of pure
HiFi-sequenced strains with their own assembly, reads and BAM; their pairwise ANI (skani) places each at a measured
distance from the chosen host.

HQ isolate (the same rule as the survey): CheckM2 contamination < 5 % (species_choice.tsv lists only those), longest
contig circular (`_C`), chromosome depth >= --min-depth, chromosome >= --chrom-frac of the assembly.
Host: among the HQ isolates with chromosome depth >= --host-depth and no more than --host-max-contigs contigs (a clean
genome; the window is cut from its chromosome), the one whose relatives fill the most ANI bins (B1-B4 non-empty, then
the number of bins holding >= 2 isolates, then depth). The first version took the deepest isolate: sau's 516x isolate
has no relative within 99 % and kpn's 154x one none within 99.9 %, an outlier lineage says nothing about a gradient.
Relatives: every other HQ isolate of the species, binned by skani ANI to the host:
  B1 >= 99.9 (clonal), B2 [99.5, 99.9), B3 [99.0, 99.5), B4 [98.0, 99.0), B5 < 98.0.
Within a bin the isolates are ordered by chromosome depth (deepest first); the manifest lists ALL of them with their
depth, so the case builder can take the k-th for seed k and knows the largest relative depth ratio an isolate can give
(r_max = chrom_depth / --target-depth; the host is drawn to --target-depth, 20x, so r = 3 needs a 60x relative:
at 30x it needed 90x and almost no isolate has it). An empty bin is printed as empty, never faked.
Background: one HQ isolate per listed species (the deepest), whole genome at 10x.

Writes, under --out (default /groups/banfield/projects/multienv/findel/sim/strain_v1):
  ani_<sp>.tsv        skani triangle --sparse over the species' HQ assemblies (every pair, both aligned fractions)
  hq_<sp>.tsv         every HQ isolate of the species with depth / size / contig count / ANI and AF to the host / bin
  manifest_<sp>.tsv   role (host / rel / bg), bin, rank in bin, isolate, species, ani, af, chrom, chrom_len, chrom_depth,
                      r_max, n_contigs, asm_size, assembly, reads (<iso>.hifi.qc.fq.gz), bam (<iso>.align.bam)
and prints the bin occupancy table. skani runs on the whole assemblies (minutes for ~100 genomes at 8 threads).

usage: select_strain_sets.py --species sau --species kpn [--out DIR] [--threads 8]
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import iso_layout  # noqa: E402

# Paths come from the isolate layout (bench/iso_layout.py; default hifi = batch 2 PacBio, FINDDEL_ISO_LAYOUT=ont for Nanopore).
BATCH = iso_layout.LAYOUTS["hifi"].root                       # kept for importers; use iso_layout.current() for the live value
SPECIES_TABLE = iso_layout.LAYOUTS["hifi"].species_table
OUT = "/groups/banfield/projects/multienv/findel/sim/strain_v1"
SKANI = "/shared/software/bin/skani"

# code -> (GTDB species name, background species in order; the first is the same family / genus)
SPECIES = {
    "sau": ("Staphylococcus aureus",
            ["Staphylococcus epidermidis", "Mammaliicoccus sciuri", "Escherichia coli", "Streptococcus pneumoniae",
             "Haemophilus influenzae"]),
    "kpn": ("Klebsiella pneumoniae",
            ["Escherichia coli", "Salmonella enterica", "Streptococcus pneumoniae", "Xanthomonas campestris",
             "Haemophilus influenzae"]),
}
BINS = [("B1", 99.9, 1000.0), ("B2", 99.5, 99.9), ("B3", 99.0, 99.5), ("B4", 98.0, 99.0), ("B5", 0.0, 98.0)]


def bin_of(ani: float) -> str:
    for name, lo, hi in BINS:
        if lo <= ani < hi:
            return name
    return ""


def iso_paths(iso: str) -> dict:
    L = iso_layout.current()
    d = os.path.join(L.root, iso)
    return {"assembly": L.asm(iso),
            "reads": L.reads(iso),
            "bam": os.path.join(d, f"{iso}.align.bam"),
            "depth_csv": os.path.join(d, f"{iso}_methylation4", "mean_depth.csv")}


def asm_stats(iso: str) -> tuple[int, int]:
    """(assembly size, contig count) from the assembly's .fai."""
    fai = iso_paths(iso)["assembly"] + ".fai"
    n = size = 0
    with open(fai) as f:
        for line in f:
            size += int(line.split("\t")[1]); n += 1
    return size, n


def hq_isolates(table: pd.DataFrame, species: str, min_depth: float, chrom_frac: float) -> pd.DataFrame:
    t = table[table["species"] == species].copy()
    rows = []
    for _, r in t.iterrows():
        p = iso_paths(r["sample"])
        if not all(os.path.exists(p[k]) for k in ("assembly", "reads", "bam")) or not os.path.exists(p["assembly"] + ".fai"):
            continue
        size, n = asm_stats(r["sample"])
        rows.append({"isolate": r["sample"], "species": species, "chrom": r["chrom"], "chrom_len": int(r["chrom_len"]),
                     "chrom_depth": float(r["chrom_depth"]), "asm_size": size, "n_contigs": n,
                     "contamination": float(r["contamination"]), "completeness": float(r["completeness"])})
    h = pd.DataFrame(rows)
    if not len(h):
        return h
    ok = h["chrom"].str.endswith("_C") & (h["chrom_depth"] >= min_depth) & (h["chrom_len"] >= chrom_frac * h["asm_size"])
    return h[ok].sort_values("chrom_depth", ascending=False).reset_index(drop=True)


def run_skani(isolates: list[str], out_tsv: str, threads: int) -> pd.DataFrame:
    """skani triangle --sparse over the whole assemblies; cached in out_tsv."""
    if not os.path.exists(out_tsv):
        lst = out_tsv + ".list"
        with open(lst, "w") as f:
            for iso in isolates:
                f.write(iso_paths(iso)["assembly"] + "\n")
        subprocess.run([SKANI, "triangle", "-l", lst, "-t", str(threads), "--sparse", "--min-af", "50", "-o", out_tsv],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    a = pd.read_csv(out_tsv, sep="\t")
    a["iso_ref"] = a["Ref_file"].map(lambda p: os.path.basename(p).split(".")[0])
    a["iso_query"] = a["Query_file"].map(lambda p: os.path.basename(p).split(".")[0])
    return a


def ani_to(ani: pd.DataFrame, host: str) -> dict[str, tuple[float, float]]:
    """isolate -> (ANI, aligned fraction of the isolate) against the host, from either orientation of the sparse table."""
    out = {}
    for _, r in ani.iterrows():
        if r["iso_ref"] == host and r["iso_query"] != host:
            out[r["iso_query"]] = (float(r["ANI"]), float(r["Align_fraction_query"]))
        elif r["iso_query"] == host and r["iso_ref"] != host:
            out[r["iso_ref"]] = (float(r["ANI"]), float(r["Align_fraction_ref"]))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", action="append", required=True, choices=sorted(SPECIES), help="code, repeatable")
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--layout", choices=sorted(iso_layout.LAYOUTS), help="isolate layout (default: $FINDDEL_ISO_LAYOUT or hifi)")
    ap.add_argument("--table", default=None, help="species table (default: the layout's)")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--min-depth", type=float, default=20.0, help="HQ: chromosome depth")
    ap.add_argument("--chrom-frac", type=float, default=0.8, help="HQ: chromosome / assembly size")
    ap.add_argument("--host-depth", type=float, default=40.0, help="the host must have at least this chromosome depth (2 x --target-depth)")
    ap.add_argument("--host-max-contigs", type=int, default=3)
    ap.add_argument("--target-depth", type=float, default=20.0, help="host reads are drawn to this depth (r_max = depth / this)")
    ap.add_argument("--host", action="append", default=[], help="<code>=<isolate> to force a host")
    a = ap.parse_args()
    if a.layout:
        iso_layout.set_layout(a.layout)
    a.table = a.table or iso_layout.current().species_table
    os.makedirs(a.out, exist_ok=True)
    table = pd.read_csv(a.table, sep="\t", dtype=str)
    forced = dict(x.split("=", 1) for x in a.host)
    for code in a.species:
        sp, bg_species = SPECIES[code]
        hq = hq_isolates(table, sp, a.min_depth, a.chrom_frac)
        if len(hq) < 2:
            sys.exit(f"{code}: {len(hq)} HQ isolates, nothing to compare")
        ani = run_skani(list(hq["isolate"]), os.path.join(a.out, f"ani_{code}.tsv"), a.threads)
        if code in forced:
            host = forced[code]
        else:
            cand = hq[(hq["chrom_depth"] >= a.host_depth) & (hq["n_contigs"] <= a.host_max_contigs)]
            if not len(cand):
                sys.exit(f"{code}: no HQ isolate with depth >= {a.host_depth} and <= {a.host_max_contigs} contigs")
            host, cover = "", None
            for iso in cand["isolate"]:
                bins = [bin_of(v[0]) for v in ani_to(ani, iso).values()]
                counts = [bins.count(b) for b, _, _ in BINS[:4]]
                key = (sum(c > 0 for c in counts), sum(c >= 2 for c in counts), float(hq.set_index("isolate").loc[iso, "chrom_depth"]))
                if cover is None or key > cover:
                    host, cover = str(iso), key
            print(f"{code}: host {host} covers {cover[0]} of B1-B4 ({cover[1]} with >= 2 isolates) among {len(cand)} candidates")
        to_host = ani_to(ani, host)
        hq["ani"] = hq["isolate"].map(lambda i: to_host.get(i, (float("nan"), float("nan")))[0])
        hq["af"] = hq["isolate"].map(lambda i: to_host.get(i, (float("nan"), float("nan")))[1])
        hq["bin"] = hq["ani"].map(lambda x: "" if pd.isna(x) else bin_of(x))
        hq.loc[hq["isolate"] == host, "bin"] = "host"
        hq["r_max"] = (hq["chrom_depth"] / a.target_depth).round(2)
        hq.to_csv(os.path.join(a.out, f"hq_{code}.tsv"), sep="\t", index=False)
        rows = []
        hrow = hq[hq["isolate"] == host].iloc[0]
        rows.append({"species_code": code, "role": "host", "bin": "host", "rank": 0, **hrow.to_dict()})
        for name, _, _ in BINS:
            b = hq[hq["bin"] == name].sort_values("chrom_depth", ascending=False)
            for k, (_, r) in enumerate(b.iterrows(), 1):
                rows.append({"species_code": code, "role": "rel", "bin": name, "rank": k, **r.to_dict()})
        for k, bsp in enumerate(bg_species, 1):
            bh = hq_isolates(table, bsp, 10.0, a.chrom_frac)
            if not len(bh):
                print(f"{code}: background species {bsp}: no HQ isolate, skipped", file=sys.stderr)
                continue
            r = bh.iloc[0].to_dict()
            rows.append({"species_code": code, "role": "bg", "bin": f"bg{k}", "rank": k, "ani": float("nan"),
                         "af": float("nan"), "r_max": float("nan"), **r})
        m = pd.DataFrame(rows)
        for k, v in (("assembly", "assembly"), ("reads", "reads"), ("bam", "bam")):
            m[k] = m["isolate"].map(lambda i: iso_paths(i)[v])
        cols = ["species_code", "role", "bin", "rank", "isolate", "species", "ani", "af", "chrom", "chrom_len",
                "chrom_depth", "r_max", "n_contigs", "asm_size", "contamination", "completeness", "assembly", "reads", "bam"]
        m[cols].to_csv(os.path.join(a.out, f"manifest_{code}.tsv"), sep="\t", index=False)
        print(f"== {code} {sp}: {len(hq)} HQ isolates; host {host} chrom {hrow['chrom']} {hrow['chrom_len']:,} bp "
              f"{hrow['chrom_depth']:.0f}x, {hrow['n_contigs']} contigs, {hrow['asm_size']:,} bp assembly")
        for name, lo, hi in BINS:
            b = hq[hq["bin"] == name].sort_values("chrom_depth", ascending=False)
            deep = (b["r_max"] >= 3).sum()
            top = ", ".join(f"{r.isolate} {r.ani:.2f}% {r.chrom_depth:.0f}x" for r in b.head(4).itertuples())
            print(f"   {name} [{lo}, {hi}): {len(b):3d} isolates, {deep} with r_max >= 3   {top}")
        unb = hq[(hq["bin"] == "") & (hq["isolate"] != host)]
        if len(unb):
            print(f"   not compared to the host (skani AF < 50 %): {len(unb)}: {', '.join(unb['isolate'])}")


if __name__ == "__main__":
    main()
