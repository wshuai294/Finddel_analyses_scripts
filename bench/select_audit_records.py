#!/usr/bin/env python
"""Step 1 of the audit-driven optimization round (CLAUDE.md): choose the records to audit BEFORE looking at any of
them, in three strata from the final VCFs of one run:
  longest  the N longest complete records (INS / DEL / REP with a full ALT: not LOWER_BOUND, DEL < 100 kb)
  random   N complete records drawn at random (seeded) from the rest
  warned   every record carrying a warning: FILTER WEAK_CLOSURE / LOW_IDENTITY / PARTNER_HOMOLOG, CLOSURE reentry_one,
           ALT_CONTIGS, HUB
Usage: python bench/select_audit_records.py --run-root RUN [--contigs contigs.txt] [--n 20] [--seed 1] [--max-warned 60]
       --out records.tsv
The list (contig, id, stratum, svtype, pos, end, size, filter) feeds bench/audit_records.py."""
import argparse
import glob
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from audit_records import load_vcf, event_size  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402

WARN_FILTERS = ("WEAK_CLOSURE", "LOW_IDENTITY", "PARTNER_HOMOLOG")


def complete(r):
    if r["svtype"] not in ("INS", "DEL", "REP") or r["lower_bound"] or r["alt"].startswith("<"):
        return False
    if r["svtype"] == "DEL" and r["end"] - r["pos"] + 1 >= 100000:
        return False
    return True


def warned(r):
    reasons = [f for f in WARN_FILTERS if f in r["filter"]]
    if r["closure"] == "reentry_one":
        reasons.append("reentry_one")
    if r["alt_contigs"]:
        reasons.append("ALT_CONTIGS")
    if r["info"].get("HUB"):
        reasons.append("HUB")
    return reasons


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-root", required=True)
    ap.add_argument("--contigs", default=None, help="one short contig name per line (default: every <run-root>/*/<contig>.finddel.vcf or .findel.vcf)")
    ap.add_argument("--n", type=int, default=20)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--max-warned", type=int, default=60, help="cap on the warned stratum (random subset, seeded)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.contigs:
        shorts = [l.strip() for l in open(a.contigs) if l.strip()]
    else:
        shorts = sorted({os.path.basename(os.path.dirname(p)) for pat in naming.vcf_globs(os.path.join(a.run_root, "*", "*"))
                                for p in glob.glob(pat)})
    allrecs = []
    for s in shorts:
        vcf = naming.find_vcf(os.path.join(a.run_root, s, s))
        if not os.path.exists(vcf):
            continue
        for r in load_vcf(vcf):
            r["short"] = s
            allrecs.append(r)
    comp = [r for r in allrecs if complete(r)]
    comp.sort(key=lambda r: -event_size(r))
    longest = comp[:a.n]
    chosen = {(r["short"], r["id"]) for r in longest}
    rng = random.Random(a.seed)
    rest = [r for r in comp if (r["short"], r["id"]) not in chosen]
    rnd = rng.sample(rest, min(a.n, len(rest)))
    chosen |= {(r["short"], r["id"]) for r in rnd}
    warn = [(r, warned(r)) for r in allrecs if (r["short"], r["id"]) not in chosen]
    warn = [(r, w) for r, w in warn if w]
    if len(warn) > a.max_warned:
        warn = rng.sample(warn, a.max_warned)
    with open(a.out, "w") as fh:
        fh.write("contig\tid\tstratum\tsvtype\tpos\tend\tsize\tfilter\n")
        for stratum, rows in (("longest", [(r, []) for r in longest]), ("random", [(r, []) for r in rnd]), ("warned", warn)):
            for r, w in rows:
                lab = stratum + ("(" + ",".join(w) + ")" if w else "")
                fh.write(f"{r['short']}\t{r['id']}\t{lab}\t{r['svtype']}\t{r['pos']}\t{r['end']}\t{event_size(r)}\t{r['filter']}\n")
    print(f"[select] {len(allrecs)} records on {len(shorts)} contigs, {len(comp)} complete; longest {len(longest)}, random {len(rnd)}, "
          f"warned {len(warn)} -> {a.out}")


if __name__ == "__main__":
    main()
