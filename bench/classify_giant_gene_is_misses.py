#!/usr/bin/env python3
"""Group the missed / incomplete events of bench/diagnose_giant_gene_is.py (diagnose_all_joined.tsv written by the report step, i.e. diagnose_all.tsv
joined with the scorer's events.tsv) into named mechanisms, by rules on Finddel's own outputs and the reads. Usage: classify_giant_gene_is_misses.py <diagnose_all.tsv> <events.tsv> [out_prefix]
Mechanisms (first match):
  R  repeat_stripped   >= 80 % of the carrier reads that show the event (clip / indel at the breakpoint) have a terminal alignment unit inside a repeat copy,
                       which finddel.signals._strip_repeat_ends (M27 / M28, `block_is_repeat`) strips: the read yields no clip signal at that breakpoint
  D  low_carrier       <= 3 carrier reads show the event (AF x depth): too few for min support 2 after Finddel's own filters
  T  is_tail_closure   a record exists at the site (partial: LOWER_BOUND / BND) but never became a complete INS / DEL: the IS tail does not close (IS family copies: tail MAPQ ~ 0-1)
  X  other             anything else (listed individually)
"""
import re
import sys

import pandas as pd

d = pd.read_csv(sys.argv[1], sep="\t").fillna("")
ev = pd.read_csv(sys.argv[2], sep="\t")
d = d.merge(ev[["case", "type", "start", "end", "complete", "any_record"]], on=["case", "type", "start", "end"]) if "complete" not in d else d


def mech(r):
    if r.complete == 1:
        return "found"
    if r.carrier_signal > 0 and r.carrier_repeat_stripped >= 0.8 * r.carrier_signal:
        return "R repeat_stripped"
    if r.carrier_signal <= 3:
        return "D low_carrier"
    if r.status == "partial":
        return "T is_tail_closure"
    return "X other"


d["mechanism"] = d.apply(mech, axis=1)
def rep(sh):
    return int(any(float(m.group(1)) >= 0.95 and int(m.group(2)) >= 400 for m in re.finditer(r":(\d\.\d+)x(\d+)@", sh)))
d["flank_repeat"] = d.self_hit.map(rep)
pre = sys.argv[3] if len(sys.argv) > 3 else None
pd.set_option("display.width", 220)
miss = d[d.complete == 0]
t = pd.crosstab(miss.mechanism, miss.stratum, margins=True)
print(t)
print(pd.crosstab([miss.stratum, miss.mechanism], miss.status))
print(d.groupby(["stratum", "flank_repeat"]).agg(events=("complete", "size"), found=("complete", "sum"), recall=("complete", "mean")))
d["stripped_all"] = ((d.carrier_signal > 0) & (d.carrier_repeat_stripped >= 0.8 * d.carrier_signal)).astype(int)
print(d.groupby(["stratum", "stripped_all"]).agg(events=("complete", "size"), found=("complete", "sum"), recall=("complete", "mean")))
print(miss[miss.mechanism == "X other"][["case", "type", "start", "size", "af", "stratum", "status", "carrier_cov", "carrier_signal", "carrier_repeat_stripped", "vcf"]].to_string())
if pre:
    d.to_csv(pre + "_classified.tsv", sep="\t", index=False)
    with open(pre + "_mechanisms.txt", "w") as fh:
        fh.write(t.to_string() + "\n\n" + pd.crosstab([miss.stratum, miss.mechanism], miss.status).to_string() + "\n\n"
                 + d.groupby(["stratum", "flank_repeat"]).agg(events=("complete", "size"), found=("complete", "sum"), recall=("complete", "mean")).to_string() + "\n\n"
                 + d.groupby(["stratum", "stripped_all"]).agg(events=("complete", "size"), found=("complete", "sum"), recall=("complete", "mean")).to_string() + "\n")
