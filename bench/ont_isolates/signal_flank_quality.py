#!/usr/bin/env python
"""Do the large gaps and clips of host reads (spurious by construction) sit in stretches the basecaller did not read?
(isolate-pair benchmark, ONT R10.4.1; run it on cases of the arm `ont_open`, whose BAM holds every read.)

For every primary alignment at MAPQ >= 20: each CIGAR gap >= 50 bp (kind D / I) and each soft clip >= 200 bases that is not
at a contig end (kind S, the circular wrap), with the base qualities of the W (default 50) read bases on each side of the
junction (a gap: the aligned bases before and after it; a clip: the aligned bases next to it and the first clipped bases):
  flank_l, flank_r   mean predicted error 10^(-Q/10) of the W bases
  hq_l, hq_r         how many of the W bases have Phred >= 20
  inside             mean predicted error of the inserted bases (kind I)
  read_pred          mean predicted error of the read's aligned bases
label: `host` = a read of the host isolate on the host's own genome (no real event, apart from chimeras and adapters);
`rel_truth` = a read of the relative whose gap matches a truth event (type INS / DEL / REP, ends within 50 bp, size ratio >=
0.7; a clip: within 50 bp of a truth event's start or end); `rel_other` = the relative's other gaps and clips (unlabelled).

Writes <out>.tsv.gz (one row per gap / clip) and prints, per kind and label, the share whose two flanks both hold a majority
of confident bases (> W / 2 of Phred >= 20), overall and by the read's mean quality.
Usage: W=50 signal_flank_quality.py <out.tsv.gz> <case dir> [<case dir> ...]
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd
import pysam

PE = 10.0 ** (-np.arange(256) / 10.0)
W = int(os.environ.get("W", "50"))


def run(case: str) -> list:
    truth = pd.read_csv(os.path.join(case, "truth.tsv"), sep="\t")
    tv: dict = {}
    for t in truth.itertuples():
        tv.setdefault(t.contig, []).append((int(t.start), int(t.end), t.type, int(t.size)))
    rows = []
    with pysam.AlignmentFile(os.path.join(case, "sim.bam")) as af:
        clen = dict(zip(af.references, af.lengths))
        for r in af.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.query_qualities is None or r.mapping_quality < 20:
                continue
            Q = np.asarray(r.query_qualities, dtype=np.uint8)
            P = PE[Q]
            role = r.query_name.split("_", 1)[0]
            mp = float(P[r.query_alignment_start:r.query_alignment_end].mean())
            qp, rp = 0, r.reference_start
            cig = r.cigartuples
            for i, (op, n) in enumerate(cig):
                if op in (1, 2) and n >= 50:
                    q1 = qp + (n if op == 1 else 0)                    # first read base after the gap
                    s, e = (rp, rp) if op == 1 else (rp + 1, rp + n)
                    lab = "host" if role == "host" else "rel_other"
                    if role == "rel":
                        for (ts, te, tt, tz) in tv.get(r.reference_name, ()):
                            if tt in ("INS", "DEL", "REP") and abs(ts - s) <= 50 and abs(te - e) <= 50 and min(n, tz) / max(n, tz) >= 0.7:
                                lab = "rel_truth"
                                break
                    fl, fr = P[max(0, qp - W):qp], P[q1:q1 + W]
                    rows.append((case, r.query_name, lab, "I" if op == 1 else "D", n, mp, float(fl.mean()) if len(fl) else np.nan,
                                 float(fr.mean()) if len(fr) else np.nan, float(P[qp:qp + n].mean()) if op == 1 else np.nan,
                                 int((Q[max(0, qp - W):qp] >= 20).sum()), int((Q[q1:q1 + W] >= 20).sum())))
                if op == 4 and n >= 200:
                    left = (i == 0)
                    pos = r.reference_start if left else r.reference_end
                    if 100 <= pos <= clen[r.reference_name] - 100:
                        al = Q[qp + n:qp + n + W] if left else Q[max(0, qp - W):qp]       # the aligned bases next to the clip
                        cl = Q[qp + n - W:qp + n] if left else Q[qp:qp + W]               # the clipped bases next to them
                        lab = "host" if role == "host" else "rel_other"
                        if role == "rel":
                            for (ts, te, _tt, _tz) in tv.get(r.reference_name, ()):
                                if abs(ts - pos) <= 50 or abs(te - pos) <= 50:
                                    lab = "rel_truth"
                                    break
                        rows.append((case, r.query_name, lab, "S", n, mp, float(PE[al].mean()), float(PE[cl].mean()), np.nan,
                                     int((al >= 20).sum()), int((cl >= 20).sum())))
                if op in (0, 7, 8):
                    qp += n
                    rp += n
                elif op in (1, 4):
                    qp += n
                elif op in (2, 3):
                    rp += n
    return rows


def main() -> None:
    rows = []
    for c in sys.argv[2:]:
        rows += run(c)
        print(c, len(rows), flush=True)
    d = pd.DataFrame(rows, columns=["case", "read", "label", "kind", "size", "read_pred", "flank_l", "flank_r", "inside", "hq_l", "hq_r"])
    d.to_csv(sys.argv[1], sep="\t", index=False)
    d["read_q"] = -10 * np.log10(d.read_pred)
    d["ok"] = d[["hq_l", "hq_r"]].min(axis=1) > W / 2
    d["qbin"] = pd.cut(d.read_q, [0, 10, 13, 16, 19, 22, 60])
    for k in ("D", "I", "S"):
        x = d[d.kind == k]
        print(f"\n## {k}: n and share with a majority of confident bases in both flanks (W = {W})")
        print(x.groupby("label").ok.agg(n="size", share="mean").round(3).to_string())
        print(x[x.label != "rel_other"].groupby(["qbin", "label"], observed=True).ok.agg(n="size", share="mean").round(3).unstack().to_string())


if __name__ == "__main__":
    main()
