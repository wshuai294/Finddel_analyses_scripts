#!/usr/bin/env python
"""Step 2b gather of the isolate-pair benchmark: which pure isolates are CLEAN (their own culture carries no InDel), and
the pair selection that needs both members pure and clean.

Reads every <cases>/self_<code>_<iso>/all_s1/ (bench/build_pair_case.py --self; the grid's pair_* dirs are ignored),
its STATUS and the VCF named by FINAL_VCF (finddel/vcf_out.py: INFO SVTYPE, SUPPORT = unique supporting reads, AF, SVLEN).
  n_complete      records of SVTYPE INS / DEL / REP / INV, any FILTER, LOWER_BOUND included, on the selected contigs
                  (contigs.txt: contigs >= 100 kb)
  n_bnd           BND records on the selected contigs
  n_bnd_internal  BND records with SUPPORT >= 3 whose POS is more than 5 kb from both ends of its contig (an unexplained
                  junction inside a clonal culture); a BND within 5 kb of a contig end is an assembly-end artefact
  clean           status DONE and n_complete == 0 and n_bnd_internal == 0 (the plan's criterion, D2 second half)
  n_headline      records of SVTYPE INS / DEL / REP with |SVLEN| >= 500 bp, any FILTER: the records the mixture scorer
                  (bench/summarize_pairs.py) would count as FALSE on the host, since INV / BND are reported beside the
                  headline and records under 500 bp are below the truth bar (shuai 2026-11-05: INS / DEL / REP only)
  clean_headline  status DONE and n_headline == 0
  --criterion plan (default) | headline: which clean column drives the pair selection. Both columns are always written;
                  the 2026-11-06 reading (117 self runs) had 49 clean by the plan and 98 by the headline, the difference
                  being phase-variable inversions (E. coli fim-type switches at AF 0.2-0.9) and internal BND junctions.
Writes self_screen.tsv (one row per isolate), self_records.tsv (one row per complete or internal-BND record, for the
audit), pairs_selected.tsv (per species and ANI bin the first pair of the candidates table, by rank, that is in
truth_pairs.txt with both members pure AND clean; a bin without one gets a `missing` row) and pairs_eligibility.tsv
(the species x bin count of eligible candidate pairs, also printed).
Usage: self_screen.py --cases <outroot> --purity purity_all.tsv --candidates pairs_candidates.tsv
                      --truth-pairs truth_pairs.txt --out DIR [--truth-root DIR]
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd

COMPLETE = {"INS", "DEL", "REP", "INV"}
HEADLINE = {"INS", "DEL", "REP"}
HEADLINE_MIN_SIZE = 500
MIN_BND_READS = 3
END_ZONE = 5000
PAIR_ROOT = "/groups/banfield/projects/multienv/findel/sim/iso_pair_v1"


def parse_info(s: str) -> dict:
    d = {}
    for kv in s.split(";"):
        k, _, v = kv.partition("=")
        d[k] = v
    return d


def read_lines(path: Path) -> list[str]:
    return path.read_text().splitlines() if path.exists() else []


def screen_case(case: Path) -> tuple[dict, list[dict]]:
    """One self case -> (row of self_screen.tsv without the purity columns, record rows)."""
    iso = case.parent.name.split("_", 2)[2]
    code = case.parent.name.split("_", 2)[1]
    st_lines = read_lines(case / "STATUS")
    st = st_lines[0].split()[0].split(":")[0] if st_lines else ""
    status = {"DONE": "DONE", "FAILED": "FAILED"}.get(st, "not_run")
    contigs = [c for c in read_lines(case / "contigs.txt") if c]
    lens = {}
    for ln in read_lines(case / "ref.fa.fai"):
        f = ln.split("\t"); lens[f[0]] = int(f[1])
    readme = {ln.split("\t")[0]: ln.split("\t")[1] for ln in read_lines(case / "README.tsv") if "\t" in ln}
    row = dict(isolate=iso, code=code, n_contigs=len(contigs), depth_used=readme.get("depth", ""), status=status,
               n_complete=0, n_headline=0, n_bnd=0, n_bnd_internal=0)
    recs = []
    vcf = None
    if status != "not_run":
        fv = read_lines(case / "FINAL_VCF")
        if fv:
            vcf = case / fv[0].strip()
    if vcf is not None and vcf.exists():
        sel = set(contigs)
        for ln in vcf.read_text().splitlines():
            if ln.startswith("#") or not ln.strip():
                continue
            f = ln.split("\t")
            chrom, pos, rid, info = f[0], int(f[1]), f[2], parse_info(f[7])
            if chrom not in sel:
                continue
            vt = info.get("SVTYPE", "")
            sup = int(info.get("SUPPORT", 0) or 0)
            base = dict(isolate=iso, code=code, contig=chrom, pos=pos, id=rid, type=vt,
                        size=info.get("SVLEN", info.get("INSLEN", "")), end=info.get("END", ""), support=sup,
                        af=info.get("AF", ""), filter=f[6], lower_bound=int("LOWER_BOUND" in info))
            if vt in COMPLETE:
                row["n_complete"] += 1; recs.append(base)
                try:
                    size = abs(int(float(base["size"])))
                except ValueError:
                    size = 0
                if vt in HEADLINE and size >= HEADLINE_MIN_SIZE:
                    row["n_headline"] += 1
            elif vt == "BND":
                row["n_bnd"] += 1
                clen = lens.get(chrom)
                inner = clen is not None and min(pos - 1, clen - pos) > END_ZONE
                if sup >= MIN_BND_READS and inner:
                    row["n_bnd_internal"] += 1; recs.append(base)
    row["clean"] = bool(status == "DONE" and row["n_complete"] == 0 and row["n_bnd_internal"] == 0)
    row["clean_headline"] = bool(status == "DONE" and row["n_headline"] == 0)
    return row, recs


def select_pairs(cand: pd.DataFrame, truth_pairs: pd.DataFrame, ok: set, truth_root: str):
    """-> (pairs_selected rows, eligibility table). ok = isolates that are pure AND clean."""
    tp = {(h, r): c for c, h, r in truth_pairs[["code", "host", "rel"]].itertuples(index=False)}
    c = cand.copy()
    c["code"] = [tp.get((h, r)) for h, r in zip(c.host, c.rel)]
    c["elig"] = [(h, r) in tp and h in ok and r in ok for h, r in zip(c.host, c.rel)]
    bins = sorted(c["bin"].unique())
    species = sorted(c.species.unique())
    def default_code(sp):    # as build_pair_case.default_code: genus initial + 2 letters of the epithet (Xanthomonas campestris -> xca)
        g, e = sp.split()[:2]
        return (g[0] + e[:2]).lower()
    code_of = {s: (c[(c.species == s) & c.code.notna()].code.iloc[0] if c[(c.species == s) & c.code.notna()].shape[0]
                   else default_code(s)) for s in species}
    sel, elig = [], []
    for s in species:
        for b in bins:
            sub = c[(c.species == s) & (c["bin"] == b)].sort_values("rank")
            e = sub[sub.elig]
            elig.append(dict(species=s, code=code_of[s], bin=b, n_candidates=len(sub),
                             n_in_truth=int(sub.code.notna().sum()), n_pure_clean_both=len(e)))
            if len(e):
                r = e.iloc[0]
                summ = Path(truth_root) / "truth" / f"{r.host}__{r.rel}" / "summary.tsv"
                nc = nc10 = ""
                if summ.exists():
                    t = pd.read_csv(summ, sep="\t").iloc[0]
                    nc, nc10 = int(t["n_core"]), int(t["n_ge10k_core"])
                sel.append(dict(species=s, code=code_of[s], bin=b, host=r.host, rel=r.rel, ani=r.ani, n500=r.n500, n10k=r.n10k,
                                n50k=r.n50k, rank=r["rank"], n_core=nc, n_core_10k=nc10))
            else:
                sel.append(dict(species=s, code=code_of[s], bin=b, host="missing", rel="missing", ani="", n500="", n10k="",
                                n50k="", rank="", n_core="", n_core_10k=""))
    return pd.DataFrame(sel), pd.DataFrame(elig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cases", required=True); ap.add_argument("--purity", required=True)
    ap.add_argument("--candidates", required=True); ap.add_argument("--truth-pairs", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--truth-root", default=PAIR_ROOT)
    ap.add_argument("--criterion", choices=["plan", "headline"], default="plan",
                    help="clean column that drives the pair selection (default plan = clean; headline = clean_headline)")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    pur = pd.read_csv(a.purity, sep="\t", dtype=str, keep_default_na=False).set_index("isolate")
    rows, recs = [], []
    for case in sorted(Path(a.cases).glob("self_*/all_s1")):
        r, rc = screen_case(case)
        p = pur.loc[r["isolate"]] if r["isolate"] in pur.index else None
        r["species"] = p["species"] if p is not None else ""
        r["pure"] = (p["pure"] == "True") if p is not None else False
        rows.append(r); recs += rc
    cols = ["isolate", "species", "code", "n_contigs", "depth_used", "status", "n_complete", "n_headline", "n_bnd",
            "n_bnd_internal", "clean", "clean_headline", "pure"]
    ss = pd.DataFrame(rows, columns=cols)
    ss.to_csv(out / "self_screen.tsv", sep="\t", index=False)
    rcols = ["isolate", "code", "contig", "pos", "id", "type", "size", "end", "support", "af", "filter", "lower_bound"]
    pd.DataFrame(recs, columns=rcols).to_csv(out / "self_records.tsv", sep="\t", index=False)
    clean_col = "clean" if a.criterion == "plan" else "clean_headline"
    ok = set(ss[ss[clean_col] & ss.pure].isolate)
    cand = pd.read_csv(a.candidates, sep="\t", dtype={"host": str, "rel": str})
    tp = pd.read_csv(a.truth_pairs, sep="\t", header=None, names=["code", "host", "rel"], dtype=str)
    sel, elig = select_pairs(cand, tp, ok, a.truth_root)
    sel.to_csv(out / "pairs_selected.tsv", sep="\t", index=False)
    elig.to_csv(out / "pairs_eligibility.tsv", sep="\t", index=False)
    print(f"self cases {len(ss)}: DONE {int((ss.status == 'DONE').sum())}, not_run {int((ss.status == 'not_run').sum())}, "
          f"FAILED {int((ss.status == 'FAILED').sum())}, clean (plan) {int(ss.clean.sum())}, clean_headline "
          f"{int(ss.clean_headline.sum())}; selection by {clean_col}: pure+clean {len(ok)}")
    print(f"candidate pairs pure+{clean_col} on both sides (in truth_pairs), species x bin:")
    print(elig.pivot(index="species", columns="bin", values="n_pure_clean_both").to_string())
    miss = sel[sel.host == "missing"]
    print(f"selected {len(sel) - len(miss)} pairs; missing {len(miss)}: " + ", ".join(f"{r.code}/{r.bin}" for r in miss.itertuples()))


if __name__ == "__main__":
    main()
