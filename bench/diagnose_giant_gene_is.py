#!/usr/bin/env python3
"""Why was a simulated IS event missed? One diagnostic row per truth event of bench/run_giant_gene_is_sim.sh, from Finddel's own
outputs and the reads (nothing here changes a call).

Usage: python bench/diagnose_giant_gene_is.py <outroot> [--events <score>/events.tsv] [--all] [--out FILE]
  default: only events with complete == 0 (read from the scorer's events.tsv); --all keeps every event (for the comparison).
Columns (per event; breakpoints bp = [start] for INS, [start - 1, end] for DEL, in the new reference's coordinates):
  carrier_cov     reads of carrier cells (read name sim<n>_c<k>) whose primary alignment spans a breakpoint +- 5 bp or ends / starts at it
  carrier_signal  of those: reads with a clip >= 100 or an I / D >= 50 within 50 bp of a breakpoint (what a caller can see)
  carrier_repeat_stripped  of those: reads for which finddel.signals._strip_repeat_ends (the pipeline's own function, called read-only) strips
                  a terminal alignment unit as a repeat copy or finds every unit a repeat (no signal)
  sa_mapq         median MAPQ of the supplementary alignments of the clipped carrier reads (the clipped tail's own placement)
  n_sig_rows      rows of sim.signals.tsv within 100 bp of a breakpoint (after Finddel's own filters: identity, MAPQ, clip length)
  big_rows        rows of sim.big1k.tsv within 300 bp (type:support:status)
  log             bigevents.log / extend.log / refine.log lines naming a breakend within 300 bp
  refined         rows of sim.refined.tsv within 300 bp (type:support:status:graph_status:refine_status)
  vcf             records of sim.findel.vcf (any FILTER) within 300 bp
  win_mapq0       fraction of the reads overlapping the 1 kb window around the first breakpoint with MAPQ < 10
  self_hit        best NON-SELF placement of each 1 kb flank (500 bp each side of a breakpoint, event removed) in the reference, mappy asm20:
                  "identity@distance_kb" (or - when none): a second copy of the flank sequence = internal repeat
"""
from __future__ import annotations

import argparse
import os
import re
import statistics
import sys

import mappy
import pandas as pd
import pysam

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from finddel.pair import RefIndex          # read-only use of the pipeline's own repeat test (finddel/signals.py strips with it)
from finddel.signals import _strip_repeat_ends   # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf


def read_fa(p):
    name, seq = None, []
    for l in open(p):
        if l.startswith(">"):
            name = l[1:].split()[0]
        else:
            seq.append(l.strip())
    return name, "".join(seq).upper()


def tsv_rows(path, lo_hi, cols):
    out = []
    if not os.path.exists(path):
        return out
    df = pd.read_csv(path, sep="\t", dtype=str, low_memory=False)
    for r in df.itertuples():
        s, e = int(r.start), int(r.end)
        if any(lo - 300 <= s <= hi + 300 or lo - 300 <= e <= hi + 300 for lo, hi in lo_hi):
            out.append(":".join(str(getattr(r, c, "")) for c in cols))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outroot"); ap.add_argument("--events"); ap.add_argument("--all", action="store_true"); ap.add_argument("--out")
    a = ap.parse_args()
    root = a.outroot.rstrip("/")
    ev = pd.read_csv(a.events or os.path.join(root, "score", "events.tsv"), sep="\t")
    if not a.all:
        ev = ev[ev.complete == 0]
    rows = []
    for case, d in ev.groupby("case"):
        cd = os.path.join(root, case)
        name, ref = read_fa(os.path.join(cd, "ref.fa"))
        bam = pysam.AlignmentFile(os.path.join(cd, "sim.bam"))
        idx = mappy.Aligner(seq=ref, preset="asm20", best_n=5)
        rix = RefIndex(os.path.join(cd, "ref.fa"))
        truth = pd.read_csv(os.path.join(cd, "truth.tsv"), sep="\t", dtype={"cells": str})
        logs = []
        for f in ("bigevents.log", "extend.log", "refine.log"):
            p = os.path.join(cd, f)
            if os.path.exists(p):
                logs += [(f, l.rstrip("\n")) for l in open(p)]
        vcf = [l.rstrip("\n").split("\t") for l in open(find_vcf(os.path.join(cd, "sim"))) if not l.startswith("#")]
        for r in d.itertuples():
            tr = truth[(truth.start == r.start) & (truth.end == r.end) & (truth.type == r.type)].iloc[0]
            carriers = set(str(tr.cells).split(","))
            bps = [r.start] if r.type == "INS" else [r.start - 1, r.end]
            cov = sig = strip = 0; sa_m = []; mq0 = n_w = 0
            seen = set()
            for bp in bps:
                for al in bam.fetch(name, max(0, bp - 50), bp + 50):
                    if al.is_unmapped or al.is_secondary or al.is_supplementary:
                        continue
                    k = al.query_name.rsplit("_c", 1)[-1] if "_c" in al.query_name else None
                    if k not in carriers or (al.query_name, bp) in seen:
                        continue
                    seen.add((al.query_name, bp))
                    if not (al.reference_start <= bp + 5 and al.reference_end >= bp - 5):
                        continue
                    cov += 1
                    # signal near the breakpoint
                    pos = al.reference_start; has = False
                    for op, ln in al.cigartuples:
                        if op in (0, 7, 8):
                            pos += ln
                        elif op == 2:
                            if ln >= 50 and abs(pos - bp) <= 50 + ln:
                                has = True
                            pos += ln
                        elif op == 1:
                            if ln >= 50 and abs(pos - bp) <= 50:
                                has = True
                        elif op in (4, 5):
                            if ln >= 100 and (abs(pos - bp) <= 50):
                                has = True
                    if has:
                        sig += 1
                        # signals.py strips a terminal alignment unit that lies inside a repeat copy (M27 / M28): is this read's signal lost?
                        st_ = _strip_repeat_ends(list(al.cigartuples), al.reference_start, name, rix.block_is_repeat, 50)
                        if st_ is None or st_[2]:
                            strip += 1
                        if al.has_tag("SA"):
                            for sa in al.get_tag("SA").rstrip(";").split(";"):
                                sa_m.append(int(sa.split(",")[4]))
            for al in bam.fetch(name, max(0, bps[0] - 500), bps[0] + 500):
                if al.is_unmapped or al.is_secondary or al.is_supplementary:
                    continue
                n_w += 1; mq0 += al.mapping_quality < 10
            sigrows = []
            sp = os.path.join(cd, "sim.signals.tsv")
            sg = pd.read_csv(sp, sep="\t", usecols=["pos", "end", "kind", "read_id"], low_memory=False)
            for bp in bps:
                sigrows.append(int(((sg.pos - bp).abs() <= 100).sum()))
            lo_hi = [(b, b) for b in bps]
            big = tsv_rows(os.path.join(cd, "sim.big1k.tsv"), lo_hi, ["type", "support", "status"])
            refd = tsv_rows(os.path.join(cd, "sim.refined.tsv"), lo_hi, ["type", "support", "status", "graph_status", "refine_status"])
            loglines = []
            for f, l in logs:
                for m in re.finditer(name + r":(\d+)[LR]?", l):
                    if any(abs(int(m.group(1)) - b) <= 300 for b in bps):
                        loglines.append(f"{f[:3]}:" + l[:170]); break
            vrec = [f"{x[2]}@{x[1]}:{x[6]}" for x in vcf if any(abs(int(x[1]) - b) <= 300 for b in bps)]
            # self hits of the 500 bp flanks (the event itself removed): a second copy of the flank = an internal repeat
            flanks = [("L", r.start - 500, r.start), ("R", r.start, r.start + 500)] if r.type == "INS" else \
                     [("L", r.start - 1 - 500, r.start - 1), ("R", r.end, r.end + 500)]
            hits = []
            for lab, q0, q1 in flanks:
                q0 = max(0, q0); seq = ref[q0:q1]
                if len(seq) < 200:
                    continue
                best = None
                for h in idx.map(seq):
                    if abs(h.r_st - q0) < 100:
                        continue                  # the self placement
                    idn = h.mlen / max(1, h.blen)
                    if best is None or h.blen * idn > best[0]:
                        best = (h.blen * idn, idn, h.blen, abs(h.r_st - q0))
                hits.append(f"{lab}:" + ("-" if best is None else f"{best[1]:.3f}x{best[2]}@{best[3] / 1000:.1f}kb"))
            rows.append(dict(case=case, type=r.type, start=r.start, end=r.end, size=r.size, af=r.af, stratum=r.stratum, gene=r.gene, gene_aa=r.gene_aa,
                             rel_pos=r.rel_pos, status=r.status, carrier_cov=cov, carrier_signal=sig, carrier_repeat_stripped=strip,
                             sa_mapq=(statistics.median(sa_m) if sa_m else ""), n_sig_rows="/".join(map(str, sigrows)), big_rows="|".join(big),
                             refined="|".join(refd), vcf="|".join(vrec), win_mapq0=f"{mq0}/{n_w}", self_hit=",".join(hits), log=" || ".join(loglines)))
    out = pd.DataFrame(rows)
    p = a.out or os.path.join(root, "score", "diagnose_all.tsv" if a.all else "diagnose_missed.tsv")
    out.to_csv(p, sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
    print(out.drop(columns=["log"]).to_string())
    print("->", p)


if __name__ == "__main__":
    main()
