#!/usr/bin/env python
"""More held-out pairs for the Nanopore isolate-pair benchmark: the selection walk of select_screen_pairs.py, continued.

Why: the first held-out selection (4 pairs per species x bin, 36 pairs) left 16 clean pairs after the read gate and the
self screen, below the 20 of the plan (shuai 2026-12-14: add isolates until 20 clean pairs). The code stays frozen; the
new pairs are chosen from the assemblies and from the gates' answers on the isolates, never from a caller's score.

Rule (the walk of select_screen_pairs.py: held-out candidates with ok = collinearity >= 0.90, per species x bin by rank):
  - a pair of the first selection is not chosen again (pairs_screen_heldout.tsv);
  - an isolate that already FAILED a gate set before the run is removed before the walk, because no pair with it can
    enter the figure: the read gate (host_ok and rel_ok False in qc_isolates.tsv), a purity bar other than `het`
    (purity_all.tsv; bench/ont_isolates/build_heldout_cases.py), the self screen (clean_headline False in
    self_screen.tsv: an own INS / DEL / REP >= 500 bp);
  - a host that hosts a CLEAN pair of the first selection is skipped, and so is the mirror of a clean pair (the two
    skip rules of the first walk, read on the pairs that are in the figure: a host of a pair that was dropped or is
    not clean hosts nothing there); hosts and mirrors chosen in this walk count as well;
  - up to --add pairs per species x bin (default 2).
Isolates without reads on disk go to the fetch list; they pass the same read gate, purity bars, truth and self screen
as the first selection, afterwards.

Writes <out>/pairs_screen_heldout_<tag>.tsv (the new pairs, the columns of pairs_screen_heldout.tsv),
<out>/isolates_to_fetch_<tag>.tsv (isolate <TAB> runs) and prints the table.
"""
from __future__ import annotations

import argparse

import pandas as pd

OUT = "/groups/banfield/projects/multienv/findel/sim/iso_pair_ont_v1"
ONT = "/groups/banfield/projects/multienv/findel/ont_isolates"
BINS = ["B1", "B2", "B3", "B4"]
PURITY_NOT_READ = {"het"}


def failed_isolates(qc_path: str, purity_path: str, screen_path: str) -> dict[str, str]:
    """isolate -> the gate it failed (read gate, purity bar, self screen)."""
    bad: dict[str, str] = {}
    q = pd.read_csv(qc_path, sep="\t", dtype={"isolate": str})
    for r in q[(q["host_ok"].astype(str) != "True") & (q["rel_ok"].astype(str) != "True")].itertuples():
        bad[r.isolate] = "read gate"
    p = pd.read_csv(purity_path, sep="\t", dtype={"isolate": str}, keep_default_na=False)
    for r in p.itertuples():
        f = {x for x in str(r.fails).split(",") if x and x != "-"} - PURITY_NOT_READ
        if f:
            bad.setdefault(r.isolate, "purity " + ",".join(sorted(f)))
    s = pd.read_csv(screen_path, sep="\t", dtype={"isolate": str})
    for r in s[s["clean_headline"].astype(str) != "True"].itertuples():
        bad.setdefault(r.isolate, f"self screen ({r.n_headline} own records)")
    return bad


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--tag", required=True, help="suffix of the files written, e.g. ext1")
    ap.add_argument("--add", type=int, default=2, help="new pairs per species x bin")
    ap.add_argument("--clean", required=True, help="pairs_heldout_clean.tsv of the first selection")
    ap.add_argument("--screen", required=True, help="self_screen.tsv of the first selection")
    ap.add_argument("--qc", default=f"{ONT}/qc_isolates.tsv")
    ap.add_argument("--purity", default=f"{OUT}/purity_strand/purity_all.tsv")
    ap.add_argument("--public", default=f"{ONT}/isolates_public.tsv")
    a = ap.parse_args()
    cand = pd.read_csv(f"{a.out}/pairs_candidates.tsv", sep="\t", dtype={"host": str, "rel": str})
    cand = cand[(cand["group"] == "heldout") & cand["ok"] & cand["bin"].isin(BINS)]
    first = pd.read_csv(f"{a.out}/pairs_screen_heldout.tsv", sep="\t", dtype={"host": str, "rel": str})
    chosen = set(zip(first.host, first.rel))
    clean = pd.read_csv(a.clean, sep="\t", dtype={"host": str, "rel": str})
    bad = failed_isolates(a.qc, a.purity, a.screen)
    print(f"isolates out for a failed gate ({len(bad)}): " + ", ".join(f"{k} [{v}]" for k, v in sorted(bad.items())))
    rows = []
    for species, sub in cand.groupby("species", sort=True):
        c = clean[clean.species == species]
        hosts, taken = set(c.host), set(zip(c.host, c.rel))
        for b in BINS:
            n = 0
            for r in sub[sub["bin"] == b].sort_values("rank").itertuples(index=False):
                if n >= a.add:
                    break
                if (r.host, r.rel) in chosen or r.host in bad or r.rel in bad:
                    continue
                if r.host in hosts or (r.rel, r.host) in taken:
                    continue
                hosts.add(r.host); taken.add((r.host, r.rel)); n += 1
                rows.append(r._asdict())
    new = pd.DataFrame(rows, columns=list(cand.columns))
    new.to_csv(f"{a.out}/pairs_screen_heldout_{a.tag}.tsv", sep="\t", index=False)
    have = set(pd.read_csv(a.qc, sep="\t", dtype={"isolate": str})["isolate"])
    pub = pd.read_csv(a.public, sep="\t", dtype=str).set_index("isolate")
    isos = sorted(set(new.host) | set(new.rel))
    fetch = [i for i in isos if i not in have]
    with open(f"{a.out}/isolates_to_fetch_{a.tag}.tsv", "w") as f:
        f.write("".join(f"{i}\t{pub.loc[i, 'ont_runs']}\n" for i in fetch))
    print(new[["species", "host", "rel", "ani", "bin", "n500", "n10k", "collinearity", "rank"]].to_string(index=False))
    print(f"{len(new)} new pairs ({new.species.value_counts().to_dict()}), {len(isos)} isolates, {len(fetch)} to fetch "
          f"({pd.to_numeric(pub.loc[fetch, 'ont_bases']).sum() / 1e9:.1f} Gb of public Nanopore bases)")


if __name__ == "__main__":
    main()
