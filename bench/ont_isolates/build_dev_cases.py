#!/usr/bin/env python
"""Build the Nanopore DEVELOPMENT cases of the isolate-pair benchmark (ont layout; held-out pairs are never read here).

Pairs = the rows of <iso_pair_ont_v1>/pairs_screen_dev.tsv whose host is host_ok and whose relative is rel_ok in
<ont_isolates>/qc_isolates.tsv (bench/ont_isolates/qc_table.py); a dropped pair is listed with its reason. Cases per
pair: a = 0.1, 0.3 (seed 1) and a = 1.0, depth 30, no background (bench/build_pair_case.py, ont layout: the measured
chromosome depth of qc_isolates.tsv; an isolate missing there is an error). A pair whose isolates are not in the table yet
is reported as `qc pending` and built by a later call. Usage: build_dev_cases.py [--outroot DIR] [--dry-run]
"""
from __future__ import annotations

import argparse
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import iso_layout  # noqa: E402

iso_layout.set_layout("ont")
import build_pair_case as bpc  # noqa: E402

CASES = [(0.1, 30, 0, 1), (0.3, 30, 0, 1), (1.0, 30, 0, 1)]


def main() -> None:
    L = iso_layout.current()
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--outroot", default=f"{L.out_root}/cases_dev")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    dev = pd.read_csv(f"{L.out_root}/pairs_screen_dev.tsv", sep="\t", dtype=str)
    assert set(dev.group) == {"dev"}, "pairs_screen_dev.tsv holds a non-dev row"
    qc = pd.read_csv(bpc.ONT_QC_TABLE, sep="\t", dtype={"isolate": str}).set_index("isolate")
    pairs = bpc.load_pairs()
    built, dropped = [], []
    for _, r in dev.iterrows():
        why = []
        for role, iso, col in (("host", r.host, "host_ok"), ("rel", r.rel, "rel_ok")):
            if iso not in qc.index:
                why.append(f"{role} {iso}: qc pending (no reads_qc.done)")
            elif not qc.loc[iso, col]:
                why.append(f"{role} {iso}: {col} false (chrom_depth {qc.loc[iso, 'chrom_depth']}, ratio {qc.loc[iso, 'ratio']})")
        if why:
            dropped.append((r.host, r.rel, "; ".join(why)))
            continue
        code = bpc.default_code(r.species)
        for af, d, bg, s in CASES:
            if a.dry_run:
                continue
            rw = bpc.build_case(code, r.host, r.rel, af, d, bg, s, a.outroot, pairs)
            bpc.append_manifest(a.outroot, [rw])
        built.append((r.host, r.rel))
    print(f"pairs built {len(built)}: {built}")
    for h, rl, w in dropped:
        print(f"DROPPED {h}__{rl}: {w}")


if __name__ == "__main__":
    main()
