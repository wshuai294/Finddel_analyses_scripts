#!/usr/bin/env python
"""The case list of the strain-diversity grid (strain_v1, plan ~/.claude/plans/susan2-sprightly-bee.md "Grid"), from
manifest_{sau,kpn}.tsv. bench/run_strain_grid.sh builds and runs it; this script only plans and reports.

Groups (per species):
  G1  identity gradient: B1-B5 x r {0.3, 1, 3} x F1 x bg0 x seeds 1-2. An empty bin is skipped; seed k takes the bin's
      rank-k isolate (rank 1 when the bin holds one isolate); an r the isolate cannot give (r > r_max = its
      chromosome depth / 20) is skipped.
  G2  assembly forms: {the bin nearest the 99.5 % bar that has isolates (kpn B3; sau B2, its B3 is empty), mix (= one
      relative of each of B2 / B3 / B4 the species has)} x r 1 x {F1, F2, F3} x bg {0, 1} x seeds 1-2.
  G3  background / controls: no relative x bg1 x {F1, F2, F3} x seeds 1-2; host only (no relative, bg0) F1 x seeds 1-2,
      each with its --af 0 arm (the host draw is seeded, so each seed's spiked cases have their own unedited arm).
  G4  the AF dimension (2026-10-12, plan a-1-6-5-dreamy-lovelace Step 1c): the 16 G2 mixtures at --af 0.1 x {F1, F2, F3};
      F1 in the competitive mapping mode (comp), F2 / F3 in the non-competitive single-contig mode (nc, the reads
      mapped to the analysis contigs alone, NONCOMP=1 of bench/run_strain_case.sh); case names carry `_af0.1`. The 32 AF 0.3 F2 / F3 cases of G2
      get a sibling row `<case>_nc` (mode nc, af 0.3; the case dir beside the original, made by run_strain_grid.sh from the
      original's inputs), so the mapping mode is measured at both AFs.
A case in two groups (kpn B3 r1 F1 bg0 is G1 and G2) is one case; `groups` lists both.

Writes <outroot>/manifest.tsv (group, case, species, bin, label, r, form, bg, seed, mixture, mixture_dir, case_dir,
status, af, mode: the two trailing columns since 2026-10-12, so positional readers of the first 13 keep working) and
<outroot>/mixtures.tsv (mixture, species, bins, r, bg, seed, forms, coassemble, asm_diff, af); status is read from each
case's STATUS (pending when absent). --list prints the counts and the case names, writes nothing.

usage: strain_grid.py --outroot DIR [--groups G1,G2,G3,G4|all] [--list]
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_strain_case as bsc  # noqa: E402

SPECIES = ["sau", "kpn"]
G1_R = [0.3, 1.0, 3.0]
SEEDS = [1, 2]
G2_BIN = {"kpn": "B3", "sau": "B2"}
FORMS = ["F1", "F2", "F3"]
AF_LOW = 0.1                              # G4's second allele fraction beside the grid's 0.3
NC_FORMS = ("F2", "F3")                   # the forms run in the non-competitive mapping mode (the F2 / F3 recall loss)
ALL_GROUPS = ("G1", "G2", "G3", "G4")


def rel_rmax(man: pd.DataFrame, b: str, seed: int):
    rows = man[(man.role == "rel") & (man.bin == b)].sort_values("rank")
    if len(rows) == 0:
        return None
    return float((rows.iloc[seed - 1] if len(rows) >= seed else rows.iloc[0]).r_max)


def plan(manifest_dir: str = bsc.MANIFEST_DIR, groups=("G1", "G2", "G3")) -> pd.DataFrame:
    rows = []

    def add(g, sp, bins, label, r, form, bg, seed, af0=False, af=bsc.AF_DEFAULT, mode="comp", nc_sibling=False):
        mix = bsc.mixture_name(sp, label, r, bg, seed, af)
        case = bsc.case_name(sp, label, r, form, bg, seed, af) + ("_af0" if af0 else "") + ("_nc" if nc_sibling else "")
        rows.append(dict(group=g, case=case, species=sp, bin=bins, label=label, r=r, form=form, bg=bg, seed=seed,
                         mixture=mix, af0=af0, af=af, mode=mode))

    for sp in SPECIES:
        man = bsc.load_manifest(sp, manifest_dir)
        if "G1" in groups:
            for b in ["B1", "B2", "B3", "B4", "B5"]:
                for seed in SEEDS:
                    rm = rel_rmax(man, b, seed)
                    if rm is None:
                        continue
                    for r in G1_R:
                        if r <= rm:
                            add("G1", sp, b, b, r, "F1", 0, seed)
        if "G2" in groups or "G4" in groups:
            mix_bins = [b for b in bsc.MIX_BINS if ((man.role == "rel") & (man.bin == b)).any()]
            for bins, label in ((G2_BIN[sp], G2_BIN[sp]), (",".join(mix_bins), "mix")):
                for seed in SEEDS:
                    if any(rel_rmax(man, b, seed) < 1.0 for b in bins.split(",")):
                        continue
                    for bg in (0, 1):
                        for form in FORMS:
                            if "G2" in groups:
                                add("G2", sp, bins, label, 1.0, form, bg, seed)
                            if "G4" in groups:
                                add("G4", sp, bins, label, 1.0, form, bg, seed, af=AF_LOW, mode="nc" if form in NC_FORMS else "comp")
                                if form in NC_FORMS:         # the AF 0.3 case's sibling in the nc mode
                                    add("G4", sp, bins, label, 1.0, form, bg, seed, mode="nc", nc_sibling=True)
        if "G3" in groups:
            for seed in SEEDS:
                for form in FORMS:
                    add("G3", sp, "none", "none", 0.0, form, 1, seed)
                add("G3", sp, "none", "none", 0.0, "F1", 0, seed)
                add("G3", sp, "none", "none", 0.0, "F1", 0, seed, af0=True)
    df = pd.DataFrame(rows)
    grp = df.groupby("case")["group"].agg(lambda x: ",".join(sorted(set(x))))
    df = df.drop_duplicates("case").copy()
    df["group"] = df["case"].map(grp)
    return df.reset_index(drop=True)


def mixtures(cases: pd.DataFrame) -> pd.DataFrame:
    out = []
    for mix, g in cases.groupby("mixture", sort=False):
        c = g.iloc[0]
        forms = sorted(set(g.form))
        out.append(dict(mixture=mix, species=c.species, bins=("mix" if c.label == "mix" else c.bin), r=c.r, bg=c.bg,
                        seed=c.seed, forms=",".join(forms), coassemble=int("F3" in forms), asm_diff=int(c.label != "none"), af=c.af))
    df = pd.DataFrame(out)
    if not len(df):
        return df
    # the AF 0.3 mixtures first: an AF != 0.3 mixture links the AF 0.3 mixture's artifacts, so it must be built after it
    df["_k"] = (df.af - bsc.AF_DEFAULT).abs() > 1e-6
    return df.sort_values(["_k", "mixture"], kind="stable").drop(columns="_k").reset_index(drop=True)


def case_status(cd: str) -> str:
    p = os.path.join(cd, "STATUS")
    if not os.path.exists(p):
        return "pending"
    return open(p).read().split()[0].split(":")[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outroot", required=True)
    ap.add_argument("--groups", default="all")
    ap.add_argument("--manifest-dir", default=bsc.MANIFEST_DIR)
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args()
    groups = ALL_GROUPS if a.groups == "all" else tuple(a.groups.split(","))
    df = plan(a.manifest_dir, groups)
    df["mixture_dir"] = [os.path.join(a.outroot, m) for m in df.mixture]
    df["case_dir"] = [os.path.join(a.outroot, m, c) for m, c in zip(df.mixture, df.case)]
    df["status"] = [case_status(c) for c in df.case_dir]
    mx = mixtures(df)
    if a.list:
        df["g1"] = df.group.str.split(",").str[0]
        print(df.groupby(["species", "g1"]).size().unstack(fill_value=0).to_string())
        print(f"cases {len(df)}  mixtures {len(mx)}  co-assemblies {int(mx.coassemble.sum())}  "
              f"by status: {dict(df.status.value_counts())}")
        for sp, g in df.groupby("species"):
            print(f"\n{sp}:")
            for _, r in g.iterrows():
                print(f"  {r.group:6s} {r.case}")
        return
    os.makedirs(a.outroot, exist_ok=True)
    cols = ["group", "case", "species", "bin", "label", "r", "form", "bg", "seed", "mixture", "mixture_dir", "case_dir", "status", "af", "mode"]
    df[cols].to_csv(os.path.join(a.outroot, "manifest.tsv"), sep="\t", index=False)
    mx.to_csv(os.path.join(a.outroot, "mixtures.tsv"), sep="\t", index=False)
    print(f"{len(df)} cases, {len(mx)} mixtures -> {a.outroot}/manifest.tsv, mixtures.tsv")


if __name__ == "__main__":
    main()
