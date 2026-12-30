#!/usr/bin/env python
"""Read-level check of one shared sequence block (an element) at both of its boundaries in one BAM.

    python bench/shared_block_read_check.py --bam X.bam --contig C --start S --end E --label NAME --out-prefix P
        [--min-flank 1500] [--identity 0.995] [--identity-loose 0.99] [--clip 200] [--clip-tol 30]
        [--depth-flank 5000] [--empty-frac 0.8] [--min-indel 50]

The BAM is a one-genome non-competitive mapping of ALL reads of one sample (minimap2 map-hifi, --secondary=no) on contig
C. The block is C:S-E (1-based closed). Only primary alignments (no 0x4 / 0x100 / 0x800) are used; supplementary parts are
used only through the SA tag of the primary alignment (empty-site reads drawn as a split alignment).

Read identity = 1 - NM / (M + I + D columns) with every single indel of >= --min-indel bp (the event gap of an empty-site
read) removed from both NM and the column count. Per boundary (left = S, right = E):
  spanning_995 / spanning_99 : the alignment covers >= --min-flank bp on each side of the boundary (>= 90 % of those
                               reference positions aligned, so a read with the block deleted does not count) at identity
                               >= --identity / --identity-loose. "Confirmed" = >= 2 spanning_995 reads at both boundaries.
  clip_flank / clip_block    : soft clip >= --clip bp within --clip-tol bp of the boundary. clip_flank = the read lies in
                               the flank and leaves the contig at the boundary (left boundary: right clip at S-1; right
                               boundary: left clip at E+1); clip_block = the read lies in the block and its other end
                               is another context (left boundary: left clip at S; right boundary: right clip at E).
Block level:
  empty_site                 : the alignment covers both flanks (>= --min-flank each, aligned) and carries a deletion of
                               >= --empty-frac of the block length inside the block (+- --min-flank / 15 bp slack); the
                               element is absent in that read. empty_site_split = the same drawn as a primary + SA part on
                               this contig (right clip at S-1 with an SA part starting at E+1, or the mirror).
  depth                      : median depth of the block and of --depth-flank bp of left / right flank, for primary reads at
                               identity >= --identity and for all primary reads.
  internal                   : reads that overlap the block by >= 500 bp but reach < 200 bp beyond either boundary (reads of
                               another genome that carry the block sequence, or reads ending inside the block).

Outputs: <P>.summary.tsv (long format: label, scope, metric, value), <P>.reads.tsv (one row per read with a class), all
coordinates 1-based closed (pysam values are 0-based and converted once, at the top of each loop).
"""
import argparse
import re
import statistics
import sys

import numpy as np
import pysam

SA_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def read_identity(aln, min_indel):
    """Identity 1 - NM/(M+I+D) with indel ops >= min_indel removed. Returns (identity, big_indels)."""
    m = i = d = 0
    big = []  # (ref_pos_0based_of_event, op, length)
    rpos = aln.reference_start
    removed = 0
    for op, ln in aln.cigartuples:
        if op in (0, 7, 8):
            m += ln
            rpos += ln
        elif op == 1:
            if ln >= min_indel:
                big.append((rpos, "I", ln))
                removed += ln
            else:
                i += ln
        elif op == 2:
            if ln >= min_indel:
                big.append((rpos, "D", ln))
                removed += ln
            else:
                d += ln
            rpos += ln
        elif op == 3:
            rpos += ln
    try:
        nm = aln.get_tag("NM")
    except KeyError:
        return None, big
    nm_adj = nm - removed
    cols = m + i + d
    if cols <= 0:
        return None, big
    return 1.0 - nm_adj / cols, big


def clips(aln):
    ct = aln.cigartuples
    l = ct[0][1] if ct[0][0] in (4, 5) else 0
    r = ct[-1][1] if ct[-1][0] in (4, 5) else 0
    return l, r


def sa_parts(aln, contig):
    """SA parts on this contig: (start1, end1, strand) 1-based closed."""
    out = []
    if not aln.has_tag("SA"):
        return out
    for part in aln.get_tag("SA").split(";"):
        if not part:
            continue
        f = part.split(",")
        if f[0] != contig:
            continue
        pos = int(f[1])
        span = sum(int(n) for n, o in SA_RE.findall(f[3]) if o in "MDN=X")
        out.append((pos, pos + span - 1, f[2]))
    return out


def window_cov(aln, lo, hi):
    """Aligned reference positions of aln inside [lo, hi) 0-based: count."""
    n = 0
    for a, b in aln.get_blocks():
        n += max(0, min(b, hi) - max(a, lo))
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--contig", required=True)
    ap.add_argument("--start", type=int, required=True, help="block start, 1-based")
    ap.add_argument("--end", type=int, required=True, help="block end, 1-based closed")
    ap.add_argument("--label", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--min-flank", type=int, default=1500)
    ap.add_argument("--identity", type=float, default=0.995)
    ap.add_argument("--identity-loose", type=float, default=0.99)
    ap.add_argument("--clip", type=int, default=200)
    ap.add_argument("--clip-tol", type=int, default=30)
    ap.add_argument("--depth-flank", type=int, default=5000)
    ap.add_argument("--empty-frac", type=float, default=0.8)
    ap.add_argument("--min-indel", type=int, default=50)
    a = ap.parse_args()

    S, E = a.start, a.end
    blen = E - S + 1
    bam = pysam.AlignmentFile(a.bam, "rb")
    clen = bam.get_reference_length(a.contig)
    F = a.min_flank
    lo = max(0, S - 1 - max(a.depth_flank, F) - 1000)
    hi = min(clen, E + max(a.depth_flank, F) + 1000)

    # depth arrays over [lo, hi) 0-based
    dep_hi = np.zeros(hi - lo, dtype=np.int32)
    dep_all = np.zeros(hi - lo, dtype=np.int32)
    M = {}  # metrics: (scope, metric) -> value
    from collections import Counter
    cnt = Counter()
    rows = []
    for aln in bam.fetch(a.contig, lo, hi):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        rs = aln.reference_start + 1          # 1-based first aligned base
        re_ = aln.reference_end               # 0-based exclusive == 1-based last aligned base
        ident, big = read_identity(aln, a.min_indel)
        cl, cr = clips(aln)
        blocks = aln.get_blocks()
        for x, y in blocks:
            x0, y0 = max(x, lo), min(y, hi)
            if y0 > x0:
                dep_all[x0 - lo:y0 - lo] += 1
                if ident is not None and ident >= a.identity:
                    dep_hi[x0 - lo:y0 - lo] += 1
        classes = []
        # boundary spanning: windows are 0-based half-open
        for side, B in (("left", S), ("right", E)):
            if side == "left":
                w_out = (B - 1 - F, B - 1)       # flank side: 1-based B-F .. B-1
                w_in = (B - 1, B - 1 + F)        # block side: B .. B+F-1
            else:
                w_in = (B - F, B)                # block side: B-F+1 .. B
                w_out = (B, B + F)               # flank side: B+1 .. B+F
            if w_out[0] < 0 or w_out[1] > clen:
                continue  # window runs off the contig (linear end)
            if side == "left":
                reach = rs <= w_out[0] + 1 and re_ >= w_in[1]
            else:
                reach = rs <= w_in[0] + 1 and re_ >= w_out[1]
            if reach:
                c_out = window_cov(aln, *w_out) / F
                c_in = window_cov(aln, *w_in) / F
                if c_out >= 0.9 and c_in >= 0.9 and ident is not None:
                    if ident >= a.identity:
                        classes.append(f"span_995_{side}")
                    if ident >= a.identity_loose:
                        classes.append(f"span_99_{side}")
        # clips at boundaries
        if cr >= a.clip and abs(re_ - (S - 1)) <= a.clip_tol:
            classes.append("clip_flank_left")
        if cl >= a.clip and abs(rs - S) <= a.clip_tol:
            classes.append("clip_block_left")
        if cl >= a.clip and abs(rs - (E + 1)) <= a.clip_tol:
            classes.append("clip_flank_right")
        if cr >= a.clip and abs(re_ - E) <= a.clip_tol:
            classes.append("clip_block_right")
        # empty site: both flanks covered and a big deletion inside the block
        if rs <= S - F and re_ >= E + F:
            for pos0, op, ln in big:
                if op == "D" and ln >= a.empty_frac * blen and pos0 + 1 >= S - 100 and pos0 + ln <= E + 100:
                    classes.append("empty_site" + ("" if (ident or 0) >= a.identity else "_lowid"))
                    break
        else:
            # split drawn as primary + SA on this contig
            for s1, e1, st in sa_parts(aln, a.contig):
                if st != ("-" if aln.is_reverse else "+"):
                    continue
                if cr >= a.clip and abs(re_ - (S - 1)) <= a.clip_tol and abs(s1 - (E + 1)) <= a.clip_tol + 50:
                    classes.append("empty_site_split")
                if cl >= a.clip and abs(rs - (E + 1)) <= a.clip_tol and abs(e1 - (S - 1)) <= a.clip_tol + 50:
                    classes.append("empty_site_split")
        # internal: overlaps block >= 500 and reaches < 200 bp beyond either boundary
        ov = window_cov(aln, S - 1, E)
        if ov >= 500 and rs > S - 200 and re_ < E + 200:
            classes.append("internal")
        for c in classes:
            cnt[c] += 1
        if classes:
            rows.append((aln.query_name, "-" if aln.is_reverse else "+", rs, re_, aln.query_length,
                         cl, cr, "NA" if ident is None else f"{ident:.5f}", aln.mapping_quality, ",".join(classes)))

    def med(arr, x0, x1):
        x0, x1 = max(x0, lo), min(x1, hi)
        seg = arr[x0 - lo:x1 - lo]
        return float(np.median(seg)) if len(seg) else float("nan")

    out = []
    def put(scope, metric, value):
        out.append((a.label, scope, metric, value))

    put("block", "contig", a.contig)
    put("block", "start", S)
    put("block", "end", E)
    put("block", "length", blen)
    put("block", "contig_length", clen)
    put("block", "distance_to_contig_start", S - 1)
    put("block", "distance_to_contig_end", clen - E)
    for side in ("left", "right"):
        for k in ("span_995", "span_99", "clip_flank", "clip_block"):
            key = f"{k}_{side}"
            put(side, k, cnt[key])
    for side in ("left", "right"):
        put(side, "confirmed_2reads_995", "yes" if cnt[f"span_995_{side}"] >= 2 else "no")
    put("block", "confirmed_both", "yes" if cnt["span_995_left"] >= 2 and cnt["span_995_right"] >= 2 else "no")
    put("block", "empty_site", cnt["empty_site"])
    put("block", "empty_site_lowid", cnt["empty_site_lowid"])
    put("block", "empty_site_split", cnt["empty_site_split"])
    put("block", "internal_reads", cnt["internal"])
    D = a.depth_flank
    for nm, arr in (("hi", dep_hi), ("all", dep_all)):
        put("block", f"depth_median_{nm}", med(arr, S - 1, E))
        put("left_flank", f"depth_median_{nm}", med(arr, S - 1 - D, S - 1) if S - 1 - D >= 0 else "NA")
        put("right_flank", f"depth_median_{nm}", med(arr, E, E + D) if E + D <= clen else "NA")
    # ratio of block to mean of flanks
    for nm, arr in (("hi", dep_hi), ("all", dep_all)):
        fl = [med(arr, S - 1 - D, S - 1) if S - 1 - D >= 0 else None, med(arr, E, E + D) if E + D <= clen else None]
        fl = [x for x in fl if x is not None]
        bm = med(arr, S - 1, E)
        put("block", f"block_over_flank_depth_{nm}", f"{bm / statistics.mean(fl):.2f}" if fl and statistics.mean(fl) > 0 else "NA")

    with open(a.out_prefix + ".summary.tsv", "w") as fh:
        fh.write("label\tscope\tmetric\tvalue\n")
        for r in out:
            fh.write("\t".join(str(x) for x in r) + "\n")
    with open(a.out_prefix + ".reads.tsv", "w") as fh:
        fh.write("read\tstrand\tref_start\tref_end\tread_len\tclip_left\tclip_right\tidentity\tmapq\tclasses\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    for r in out:
        print("\t".join(str(x) for x in r))


if __name__ == "__main__":
    sys.exit(main())
