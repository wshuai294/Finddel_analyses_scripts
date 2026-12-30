#!/usr/bin/env python
"""Development / held-out split of the Nanopore isolates, BY ISOLATE (no held-out pair shares an isolate with a development pair).

Per species with >= 4 candidate isolates (candidate = the assembly gates of bench/select_isolate_pairs.py in the ont layout:
CheckM2 contamination < 1 %, completeness >= 95 %, circular chromosome, <= 10 contigs; the per-isolate CheckM2 files must
exist, else the isolate is not a candidate and the reason says so), a seeded split: random.Random(20261211).shuffle over the
SORTED isolate names; the first ceil(25 %) are `dev`, the rest `heldout`. Output: isolate, species, group
(default /groups/banfield/projects/multienv/findel/sim/iso_pair_ont_v1/isolate_groups.tsv). Species below 4 candidates get
no row. Run it after CheckM2 (scripts/run_ont_checkm2_slurm.sh) and bench/ont_isolates/prepare_public_isolates.py.
"""
from __future__ import annotations

import argparse
import math
import os
import random
import sys
from pathlib import Path

import pandas as pd

BENCH = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BENCH))
import iso_layout  # noqa: E402
import select_isolate_pairs as sip  # noqa: E402

SEED = 20261211
MIN_CAND = 4
DEV_FRACTION = 0.25


def split(isolates: list[str], seed: int = SEED, frac: float = DEV_FRACTION) -> dict[str, str]:
    names = sorted(isolates)
    random.Random(seed).shuffle(names)
    n_dev = math.ceil(frac * len(names))
    return {n: ("dev" if i < n_dev else "heldout") for i, n in enumerate(names)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", default=iso_layout.LAYOUTS["ont"].species_table)
    ap.add_argument("--out", default=f"{iso_layout.LAYOUTS['ont'].out_root}/isolate_groups.tsv")
    ap.add_argument("--min-candidates", type=int, default=MIN_CAND)
    a = ap.parse_args()
    iso_layout.set_layout("ont")
    t = pd.read_csv(a.table, sep="\t", dtype=str)
    rows = []
    for sp, g in t.groupby("species"):
        c = sip.add_flags(pd.DataFrame([sip.isolate_row(r) for _, r in g.iterrows()]))
        cand = list(c.loc[c["candidate"], "isolate"])
        print(f"{sp}: {len(g)} isolates, {len(cand)} candidates" + ("" if len(cand) >= a.min_candidates else "  (skipped)"))
        if len(cand) < a.min_candidates:
            continue
        for iso, grp in split(cand).items():
            rows.append((iso, sp, grp))
    out = pd.DataFrame(rows, columns=["isolate", "species", "group"]).sort_values(["species", "group", "isolate"])
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    out.to_csv(a.out, sep="\t", index=False)
    print(out.groupby(["species", "group"]).size().to_string())
    print("written", a.out)


if __name__ == "__main__":
    main()
