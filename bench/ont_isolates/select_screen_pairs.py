#!/usr/bin/env python
"""Which Nanopore isolate pairs go on to the read stage (download, purity, truth, self screen), chosen from assemblies only.

The PacBio benchmark screened the reads of every candidate isolate (they were local) and chose the pairs afterwards.
The Nanopore isolates are public: reads are downloaded only for the isolates of the pairs chosen here, so that the
data volume stays that of the PacBio benchmark (shuai 2026-12-11).

Input: <out>/pairs_candidates.tsv of `select_isolate_pairs.py --layout ont --gather` (one row per ordered host / relative
pair with group = dev | heldout, bin, ok = collinearity >= 0.90, rank = the order inside species x bin by n10k then
n500) and ont_isolates/isolates_public.tsv (runs of each isolate).

Rule, per group x species x bin (bins B1-B4), walking the ok pairs by rank:
  - a pair whose reverse (relative as host) is already chosen in that species is skipped (the mirrored pair holds the
    same events with INS and DEL exchanged);
  - a host that already hosts a chosen pair of that species is skipped (hosts differ, so a false record of one host
    culture cannot repeat over the pairs);
  - stop at --per-bin pairs (default: dev 3, heldout 4; the PacBio grid took 3 per species x bin and lost 5 of 25 to the
    self screen, the fourth is the margin for that loss).
A second pass after the read stage (--failed-qc qc_isolates.tsv --groups dev): isolates that failed a read gate (host_ok
and rel_ok both False: mapped-read ratio < 0.99 on the QC reads) are removed BEFORE the walk and the same rule is
applied again, for the named groups only (the other group's file is left as it is); the isolates still to download go
to isolates_to_fetch_pass2.tsv.
Nothing here looks at any caller's output. The purity gate, the measured depths and the self screen decide
later which of these pairs are scored.

Writes <out>/pairs_screen_<group>.tsv, <out>/pairs_screen.tsv (both groups) and <out>/isolates_to_fetch.tsv
(isolate <TAB> runs, the list format of scripts/run_ont_fetch_slurm.sh; dev isolates first).
"""
from __future__ import annotations

import argparse

import pandas as pd

OUT = "/groups/banfield/projects/multienv/findel/sim/iso_pair_ont_v1"
PUBLIC = "/groups/banfield/projects/multienv/findel/ont_isolates/isolates_public.tsv"
BINS = ["B1", "B2", "B3", "B4"]


def choose(cand: pd.DataFrame, per_bin: dict[str, int]) -> pd.DataFrame:
    rows = []
    for (group, species), sub in cand[cand["ok"] & cand["bin"].isin(BINS)].groupby(["group", "species"], sort=True):
        hosts, taken = set(), set()
        for b in BINS:
            n = 0
            for r in sub[sub["bin"] == b].sort_values("rank").itertuples(index=False):
                if n >= per_bin[group]:
                    break
                if r.host in hosts or (r.rel, r.host) in taken:
                    continue
                hosts.add(r.host); taken.add((r.host, r.rel)); n += 1
                rows.append(r._asdict())
    return pd.DataFrame(rows, columns=list(cand.columns))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--public", default=PUBLIC)
    ap.add_argument("--per-bin-dev", type=int, default=3)
    ap.add_argument("--per-bin-heldout", type=int, default=4)
    ap.add_argument("--failed-qc", help="qc_isolates.tsv (bench/ont_isolates/qc_table.py): drop the isolates with host_ok and rel_ok False")
    ap.add_argument("--groups", default="dev,heldout", help="groups to (re)select, comma separated (default both)")
    a = ap.parse_args()
    cand = pd.read_csv(f"{a.out}/pairs_candidates.tsv", sep="\t", dtype={"host": str, "rel": str})
    groups = a.groups.split(",")
    have = set()
    if a.failed_qc:
        q = pd.read_csv(a.failed_qc, sep="\t", dtype={"isolate": str})
        bad = set(q[(q["host_ok"].astype(str) != "True") & (q["rel_ok"].astype(str) != "True")]["isolate"])
        have = set(q["isolate"])
        print(f"isolates removed for a failed read gate: {sorted(bad)}")
        cand = cand[~cand["host"].isin(bad) & ~cand["rel"].isin(bad)]
    sel = choose(cand[cand["group"].isin(groups)], {"dev": a.per_bin_dev, "heldout": a.per_bin_heldout})
    if set(groups) != {"dev", "heldout"}:
        old = pd.read_csv(f"{a.out}/pairs_screen.tsv", sep="\t", dtype={"host": str, "rel": str})
        sel = pd.concat([sel, old[~old["group"].isin(groups)]], ignore_index=True)
        sel["_g"] = sel["group"].map({"dev": 0, "heldout": 1})
        sel = sel.sort_values("_g", kind="stable").drop(columns="_g")
    sel.to_csv(f"{a.out}/pairs_screen.tsv", sep="\t", index=False)
    pub = pd.read_csv(a.public, sep="\t", dtype=str).set_index("isolate")
    lines, seen = [], set()
    for group in ("dev", "heldout"):
        g = sel[sel["group"] == group]
        if group in groups:
            g.to_csv(f"{a.out}/pairs_screen_{group}.tsv", sep="\t", index=False)
        for iso in list(g["host"]) + list(g["rel"]):
            if iso not in seen and iso not in have:
                seen.add(iso); lines.append(f"{iso}\t{pub.loc[iso, 'ont_runs']}\n")
    with open(f"{a.out}/isolates_to_fetch{'_pass2' if a.failed_qc else ''}.tsv", "w") as f:
        f.write("".join(lines))
    print(sel.groupby(["group", "species", "bin"]).agg(pairs=("host", "size"), n10k_min=("n10k", "min"), n10k_max=("n10k", "max"),
                                                    n500_min=("n500", "min"), n500_max=("n500", "max")).to_string())
    for group in ("dev", "heldout"):
        g = sel[sel["group"] == group]
        isos = set(g["host"]) | set(g["rel"])
        bases = pd.to_numeric(pub.loc[sorted(isos), "ont_bases"]).sum()
        print(f"{group}: {len(g)} pairs, {len(isos)} isolates, {bases / 1e9:.1f} Gb of public Nanopore bases")


if __name__ == "__main__":
    main()
