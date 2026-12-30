#!/usr/bin/env python
"""Build the Nanopore HELD-OUT cases of the isolate-pair benchmark (ont layout): the figure's cases and the self cases.

Refused until <iso_pair_ont_v1>/FREEZE exists (the file names the frozen commit; the held-out pairs run once, on that
code). Pairs = the rows of pairs_screen_heldout.tsv that pass the gates set BEFORE the tuning:
  reads     host_ok of the host and rel_ok of the relative in <ont_isolates>/qc_isolates.tsv (chromosome depth and
            mapped ratio, bench/ont_isolates/qc_table.py);
  purity    both isolates pass every bar of bench/isolate_purity.py EXCEPT the intermediate-frequency site density
            (`het`): on R10.4.1 that count is made of basecalling errors in strain-specific sequence contexts, also in
            its two-strand form, so the HiFi bar cannot be read on it (measured 2026-12-11,
            ladder/reports/ont_baseline_2026-12-11.md section 3). An isolate's own InDels are what the self case tests.
A dropped pair is written with its reason. Cases per pair = the figure's nine arms, as for PacBio: a = 0.1, 0.2, 0.3,
0.5 with seeds 1 and 2, and a = 1.0; depth 30, no background. Self cases = one per isolate of the kept pairs (host or
relative): its own reads on its own genome (bench/build_pair_case.py `build_self_case`), read by bench/self_screen.py.

Usage:
  build_heldout_cases.py --list                       write pairs_heldout_run.tsv / pairs_heldout_dropped.tsv /
                                                      isolates_heldout_self.tsv and print the counts
  build_heldout_cases.py --pair K --outroot DIR       build the nine cases of pair K (1-based row of pairs_heldout_run.tsv)
  build_heldout_cases.py --self K --outroot DIR       build the self case of isolate K (row of isolates_heldout_self.tsv)
One SLURM array task per K; the manifest is appended under a lock (build_pair_case.append_manifest).

A later selection (bench/ont_isolates/extend_heldout_pairs.py) is built with `--tag T` (or the environment variable
HELDOUT_TAG, which the SLURM wrapper passes on): the pairs are the rows of pairs_screen_heldout_T.tsv, the three
lists get the suffix _T, and the self list holds only the isolates that have no self case in the first selection
(isolates_heldout_self.tsv). Same gates, same cases.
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

FIGURE_CASES = [(af, 30, 0, s) for af in (0.1, 0.2, 0.3, 0.5) for s in (1, 2)] + [(1.0, 30, 0, 1)]
PURITY_NOT_READ = {"het"}                # the bar that cannot be read on R10.4.1 (docstring)


def select(root: str, sfx: str = "") -> tuple[pd.DataFrame, pd.DataFrame]:
    """(kept pairs, dropped pairs with `why`) of pairs_screen_heldout<sfx>.tsv."""
    held = pd.read_csv(f"{root}/pairs_screen_heldout{sfx}.tsv", sep="\t", dtype=str)
    assert set(held.group) == {"heldout"}, f"pairs_screen_heldout{sfx}.tsv holds a row of another group"
    qc = pd.read_csv(bpc.ONT_QC_TABLE, sep="\t", dtype={"isolate": str}).set_index("isolate")
    pur = pd.read_csv(f"{root}/purity_strand/purity_all.tsv", sep="\t", dtype={"isolate": str}).set_index("isolate")
    whys = []
    for r in held.itertuples():
        why = []
        for role, iso, col in (("host", r.host, "host_ok"), ("rel", r.rel, "rel_ok")):
            if iso not in qc.index:
                why.append(f"{role} {iso}: no reads qc")
            elif not qc.loc[iso, col]:
                why.append(f"{role} {iso}: {col} false (chrom_depth {qc.loc[iso, 'chrom_depth']}, ratio {qc.loc[iso, 'ratio']})")
            if iso not in pur.index:
                why.append(f"{role} {iso}: purity not measured")
            else:
                f = pur.loc[iso, "fails"]
                bad = {x for x in (f.split(",") if isinstance(f, str) else []) if x and x != "-"} - PURITY_NOT_READ   # "-" = none
                if bad:
                    why.append(f"{role} {iso}: purity fails {','.join(sorted(bad))}")
        if not os.path.exists(f"{root}/truth/{r.host}__{r.rel}/truth.tsv"):
            why.append("no truth")
        whys.append("; ".join(why))
    held["why"] = whys
    return held[held.why == ""].drop(columns="why").reset_index(drop=True), held[held.why != ""].reset_index(drop=True)


def main() -> None:
    L = iso_layout.current()
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--pair", type=int); ap.add_argument("--self", dest="self_k", type=int)
    ap.add_argument("--outroot")
    ap.add_argument("--tag", default=os.environ.get("HELDOUT_TAG", ""), help="a later selection (docstring)")
    a = ap.parse_args()
    root = L.out_root
    sfx = f"_{a.tag}" if a.tag else ""
    if not os.path.exists(f"{root}/FREEZE"):
        sys.exit(f"no {root}/FREEZE: the held-out pairs are built only for frozen code")
    if a.list:
        kept, dropped = select(root, sfx)
        kept.to_csv(f"{root}/pairs_heldout_run{sfx}.tsv", sep="\t", index=False)
        dropped.to_csv(f"{root}/pairs_heldout_dropped{sfx}.tsv", sep="\t", index=False)
        sp = dict(zip(list(kept.host) + list(kept.rel), list(kept.species) * 2))
        if sfx:                           # the isolates of the first selection have their self case already
            done = set(pd.read_csv(f"{root}/isolates_heldout_self.tsv", sep="\t", dtype=str).isolate)
            sp = {i: v for i, v in sp.items() if i not in done}
        isos = pd.DataFrame({"code": [bpc.default_code(sp[i]) for i in sorted(sp)], "isolate": sorted(sp)})
        isos.to_csv(f"{root}/isolates_heldout_self{sfx}.tsv", sep="\t", index=False)
        print(f"pairs kept {len(kept)} ({kept.species.value_counts().to_dict()}; bins {kept.bin.value_counts().to_dict()}), "
              f"dropped {len(dropped)}, isolates for the self cases {len(isos)}, cases {len(kept) * len(FIGURE_CASES)}")
        for r in dropped.itertuples():
            print(f"DROPPED {r.host}__{r.rel}: {r.why}")
        return
    if not a.outroot or (a.pair is None) == (a.self_k is None):
        ap.error("--outroot with ONE of --pair K / --self K")
    os.makedirs(a.outroot, exist_ok=True)
    if a.self_k is not None:
        r = pd.read_csv(f"{root}/isolates_heldout_self{sfx}.tsv", sep="\t", dtype=str).iloc[a.self_k - 1]
        rw = bpc.build_self_case(r.code, r.isolate, a.outroot)
        bpc.append_manifest(a.outroot, [rw]); print(rw["case_dir"])
        return
    r = pd.read_csv(f"{root}/pairs_heldout_run{sfx}.tsv", sep="\t", dtype=str).iloc[a.pair - 1]
    pairs = bpc.load_pairs()
    code = bpc.default_code(r.species)
    for af, d, bg, s in FIGURE_CASES:
        rw = bpc.build_case(code, r.host, r.rel, af, d, bg, s, a.outroot, pairs)
        bpc.append_manifest(a.outroot, [rw]); print(rw["case_dir"])


if __name__ == "__main__":
    main()
