#!/usr/bin/env python
"""Which GIAB HG002 Tier1 events does the diluent genome (CHM13) also carry? Those leave the truth of the real-read
dilution benchmark (plan item A', 2026-10-03): mixing HG002 reads with CHM13 reads lowers an event's AF to the mixing
fraction only where CHM13 lacks it; where CHM13 carries it too the AF stays high and the event measures nothing.

Evidence per Tier1 event, from the diluent's reads mapped to the same reference (hs37d5):
  carriers   reads whose alignment writes the event: a CIGAR indel of the truth's type within 500 bp of the site whose
             size is within 0.7-1.43 of the truth's, or (for a deletion longer than --max-cigar) a split read whose
             two segments flank the site
  signals    reads clipped >= 300 bp within 500 bp of either breakpoint (an insertion longer than the read, an
             unsized junction)
  spanning   reads covering both breakpoints +- 200 bp with no indel >= 50 bp and no clip >= 200 bp inside the window
  asm        (optional) a call of the diluent ASSEMBLY against the reference (paftools call output, `--asm-calls`)
             of the same type within 500 bp and 0.7 size ratio
Verdict:   carried   carriers >= 1, or signals >= 2, or asm match with signals >= 1
           absent    carriers 0, signals <= 1, spanning >= --min-spanning
           untestable  everything else (too few diluent reads at the site; kept in the truth and listed)
Outputs (--out-prefix): .table.tsv (every event with its evidence), .truth.vcf.gz (+ .tbi; absent + untestable
events, FILTER / records otherwise verbatim), .bed (the Tier1 bed minus --exclude-pad around every carried event,
so a call at a carried site counts neither as TP nor FP), .summary.txt.

Usage: python bench/chm13_truth_filter.py --truth HG002_SVs_Tier1_v0.6.vcf.gz --bed tier1_chr20.bed --chrom 20 \
           --bam chm13.chr20.hs37d5.bam [--asm-calls chm13_vs_hs37d5.paftools.vcf] --out-prefix truth/chm13_diluted_chr20
"""
import argparse
import gzip
import re
import subprocess
from collections import Counter

import pysam

CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def truth_events(vcf_path, chrom):
    ev = []
    with pysam.VariantFile(vcf_path) as v:
        for r in v.fetch(chrom):
            if r.filter.keys() and "PASS" not in r.filter.keys():
                continue
            t = r.info.get("SVTYPE", "")
            svlen = r.info.get("SVLEN", None)
            if isinstance(svlen, (tuple, list)):
                svlen = svlen[0]
            if svlen is None:
                svlen = len(r.alts[0]) - len(r.ref)
            size = abs(int(svlen))
            if size < 50:
                continue
            end = r.stop if t == "DEL" else r.pos
            ev.append(dict(id=r.id, pos=r.pos, end=end, type=t, size=size, rec=str(r)))
    return ev


def read_signals(a, pos, end, t, size, max_cigar):
    """(carrier, signal, spanning) for one primary alignment at one event (1-based pos / end)."""
    rs, re_ = a.reference_start + 1, a.reference_end
    carrier = signal = False
    lo, hi = min(pos, end) - 500, max(pos, end) + 500
    # CIGAR walk
    rpos = rs
    cig = a.cigartuples or []
    big_inside = False
    clip_inside = False
    for i, (op, ln) in enumerate(cig):
        if op in (4, 5):                                   # clip
            at = rs if i == 0 else re_
            if ln >= 300 and lo <= at <= hi:
                signal = True
            if ln >= 200 and min(pos, end) - 200 <= at <= max(pos, end) + 200:
                clip_inside = True
            continue
        if op == 1:                                        # insertion
            if t == "INS" and ln >= 50 and abs(rpos - pos) <= 500 and 0.7 <= ln / size <= 1.43:
                carrier = True
            if ln >= 50 and min(pos, end) - 200 <= rpos <= max(pos, end) + 200:
                big_inside = True
        elif op in (2, 3):                                 # deletion
            if t == "DEL" and ln >= 50 and abs(rpos - pos) <= 500 and 0.7 <= ln / size <= 1.43:
                carrier = True
            if ln >= 50 and not (rpos + ln < min(pos, end) - 200 or rpos > max(pos, end) + 200):
                big_inside = True
            rpos += ln
        elif op in (0, 7, 8):
            rpos += ln
    # a split read flanking a long deletion
    if t == "DEL" and size > max_cigar and a.has_tag("SA"):
        for sa in a.get_tag("SA").split(";"):
            if not sa:
                continue
            f = sa.split(",")
            if f[0] != a.reference_name:
                continue
            spos = int(f[1])
            slen = sum(int(n) for n, op in CIG.findall(f[3]) if op in "MD=XN")
            send = spos + slen - 1
            # primary ends near pos and the supplementary starts near end, or the mirror
            if (abs(re_ - pos) <= 500 and abs(spos - (end + 1)) <= 500) or (abs(send - pos) <= 500 and abs(rs - (end + 1)) <= 500):
                carrier = True
    spanning = (rs <= min(pos, end) - 200 and re_ >= max(pos, end) + 200 and not big_inside and not clip_inside)
    return carrier, signal, spanning


def asm_calls(path):
    out = []
    if not path:
        return out
    op = gzip.open if path.endswith(".gz") else open
    for line in op(path, "rt"):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 5:
            continue
        ref, alt = f[3], f[4]
        d = len(alt) - len(ref)
        if abs(d) < 50:
            continue
        out.append((f[0], int(f[1]), "INS" if d > 0 else "DEL", abs(d)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--bed", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--bam", required=True, help="the diluent's reads mapped to the truth's reference")
    ap.add_argument("--asm-calls", help="paftools call VCF of the diluent assembly against the reference (optional)")
    ap.add_argument("--max-cigar", type=int, default=15000, help="deletions longer than this are looked for as split reads too")
    ap.add_argument("--min-spanning", type=int, default=5)
    ap.add_argument("--exclude-pad", type=int, default=1000)
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args()

    events = truth_events(a.truth, a.chrom)
    bam = pysam.AlignmentFile(a.bam)
    asm = [x for x in asm_calls(a.asm_calls) if x[0] == a.chrom]
    rows, verdicts = [], Counter()
    carried = []
    for e in events:
        pos, end, t, size = e["pos"], e["end"], e["type"], e["size"]
        nc = ns = nsp = 0
        for al in bam.fetch(a.chrom, max(0, min(pos, end) - 600), max(pos, end) + 600):
            if al.is_secondary or al.is_supplementary or al.is_unmapped:
                continue
            c, s, sp = read_signals(al, pos, end, t, size, a.max_cigar)
            nc += c; ns += s; nsp += sp
        am = any(ct == t and abs(ap_ - pos) <= 500 and 0.7 <= min(asz, size) / max(asz, size) for _, ap_, ct, asz in asm) if asm else None
        if nc >= 1 or ns >= 2 or (am and ns >= 1):
            v = "carried"
        elif nc == 0 and ns <= 1 and nsp >= a.min_spanning:
            v = "absent"
        else:
            v = "untestable"
        verdicts[v] += 1
        if v == "carried":
            carried.append((min(pos, end), max(pos, end)))
        rows.append((e["id"], pos, end, t, size, nc, ns, nsp, "" if am is None else int(am), v))
    with open(a.out_prefix + ".table.tsv", "w") as fh:
        fh.write("id\tpos\tend\ttype\tsize\tcarriers\tsignals\tspanning\tasm_match\tverdict\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    # the diluted truth VCF: header + the records not carried (bgzip + tabix via pysam)
    keep_ids = {r[0] for r in rows if r[9] != "carried"}
    plain = a.out_prefix + ".truth.vcf"
    with pysam.VariantFile(a.truth) as v, open(plain, "w") as out:
        out.write(str(v.header))
        for r in v.fetch(a.chrom):
            if r.id in keep_ids:
                out.write(str(r))
    pysam.tabix_compress(plain, plain + ".gz", force=True)
    pysam.tabix_index(plain + ".gz", preset="vcf", force=True)
    # the bed minus the carried sites
    ex = sorted((s - a.exclude_pad, e + a.exclude_pad) for s, e in carried)
    with open(a.out_prefix + ".bed", "w") as out:
        for line in open(a.bed):
            f = line.split("\t")
            if f[0] != a.chrom:
                continue
            segs = [(int(f[1]), int(f[2]))]
            for s, e in ex:
                nxt = []
                for bs, be in segs:
                    if e <= bs or s >= be:
                        nxt.append((bs, be))
                    else:
                        if bs < s:
                            nxt.append((bs, s))
                        if e < be:
                            nxt.append((e, be))
                segs = nxt
            for bs, be in segs:
                if be > bs:
                    out.write(f"{a.chrom}\t{bs}\t{be}\n")
    by_type = Counter((r[3], r[9]) for r in rows)
    with open(a.out_prefix + ".summary.txt", "w") as fh:
        fh.write(f"Tier1 {a.chrom}: {len(events)} events; verdicts {dict(verdicts)}\n")
        for k in sorted(by_type):
            fh.write(f"  {k[0]} {k[1]}: {by_type[k]}\n")
        fh.write(f"truth kept: {len(keep_ids)}; carried sites excluded from the bed: {len(carried)} (pad {a.exclude_pad})\n")
    print(open(a.out_prefix + ".summary.txt").read())


if __name__ == "__main__":
    main()
