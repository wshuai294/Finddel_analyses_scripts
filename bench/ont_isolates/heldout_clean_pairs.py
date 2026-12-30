#!/usr/bin/env python
"""The CLEAN held-out pairs of the Nanopore isolate-pair benchmark: both isolates' own cultures carry no InDel.

Reads the self cases <self root>/self_<code>_<iso>/all_s1 with bench/self_screen.py `screen_case` (the PacBio
reading, unchanged) and keeps a pair of pairs_heldout_run.tsv when BOTH its host and its relative are
`clean_headline`: the self run is DONE and holds no record of SVTYPE INS / DEL / REP with |SVLEN| >= 500 bp, any FILTER
(the criterion of the PacBio figure, sim/iso_pair_v1/self_screen_headline: the records the scorer would count on the
host). The rule was written before the self runs were read (2026-12-14, with the freeze).
Writes self_screen.tsv, self_records.tsv, pairs_heldout_clean.tsv (columns of pairs_heldout_run.tsv) and
pairs_heldout_unclean.tsv (+ `why`).
Usage: heldout_clean_pairs.py --self-root DIR [DIR ..] --out DIR [--pairs <iso_pair_ont_v1>/pairs_heldout_run.tsv ..]
A later selection (extend_heldout_pairs.py, build_heldout_cases.py --tag T) is read together with the first: every
self root and every pairs file is named, the tables hold all of them, and the column `selection` of the pair tables
says which file a pair comes from (`first`, or the tag T of pairs_heldout_run_T.tsv). An isolate has ONE self case
(the builder makes none for an isolate of the first selection), so the self roots do not overlap.
"""
from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from self_screen import screen_case  # noqa: E402

ROOT = "/groups/banfield/projects/multienv/findel/sim/iso_pair_ont_v1"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--self-root", required=True, nargs="+"); ap.add_argument("--out", required=True)
    ap.add_argument("--pairs", default=[f"{ROOT}/pairs_heldout_run.tsv"], nargs="+")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    rows, recs = [], []
    for root in a.self_root:
        for case in sorted(Path(root).glob("self_*/all_s1")):
            r, rc = screen_case(case)
            rows.append(r); recs += rc
    ss = pd.DataFrame(rows)
    assert not ss.isolate.duplicated().any(), f"an isolate has two self cases: {sorted(ss.isolate[ss.isolate.duplicated()])}"
    ss.to_csv(out / "self_screen.tsv", sep="\t", index=False)
    pd.DataFrame(recs).to_csv(out / "self_records.tsv", sep="\t", index=False)
    state = {r.isolate: ("clean" if r.clean_headline else
                         f"status {r.status}" if r.status != "DONE" else f"{r.n_headline} own INS / DEL / REP >= 500 bp")
             for r in ss.itertuples()}
    parts = []
    for p in a.pairs:
        d = pd.read_csv(p, sep="\t", dtype=str)
        m = re.fullmatch(r"pairs_heldout_run_(.+)\.tsv", os.path.basename(p))
        d["selection"] = m.group(1) if m else "first"
        parts.append(d)
    pairs = pd.concat(parts, ignore_index=True)
    assert not pairs.duplicated(["host", "rel"]).any(), "a pair is in two selections"
    why = []
    for r in pairs.itertuples():
        w = [f"{role} {iso}: {state.get(iso, 'no self case')}" for role, iso in (("host", r.host), ("rel", r.rel))
             if state.get(iso) != "clean"]
        why.append("; ".join(w))
    pairs["why"] = why
    clean = pairs[pairs.why == ""].drop(columns="why")
    clean.to_csv(out / "pairs_heldout_clean.tsv", sep="\t", index=False)
    pairs[pairs.why != ""].to_csv(out / "pairs_heldout_unclean.tsv", sep="\t", index=False)
    print(f"self cases {len(ss)}: DONE {int((ss.status == 'DONE').sum())}, clean_headline {int(ss.clean_headline.sum())}, "
          f"clean by the plan's stricter reading {int(ss.clean.sum())}")
    print(f"pairs {len(pairs)}: clean {len(clean)} ({clean.species.value_counts().to_dict()}; bins "
          f"{clean.bin.value_counts().to_dict()})")
    for r in pairs[pairs.why != ""].itertuples():
        print(f"UNCLEAN {r.host}__{r.rel}: {r.why}")


if __name__ == "__main__":
    main()
