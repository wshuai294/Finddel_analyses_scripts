#!/usr/bin/env python
"""Caller-free candidate scan of one contig for the curated truth set (results/mac_truth_v1).

No caller decides here; the scan only lists what the reads write, so that an event no caller reports can still
enter the candidate union:
  * CIGAR insertions / deletions >= --min-size in primary alignments (MAPQ >= --min-mapq);
  * split reads: a primary and a same-contig, same-strand supplementary (MAPQ >= --min-mapq both) that are
    consecutive on the read - a reference gap with no read gap is a deletion, a read gap with no reference gap an
    insertion (the read's own bases);
  * clip piles: >= --min-reads soft clips >= --min-clip at one side within --clip-tol (no hypothesis; written to
    <out>.clips.tsv so the truth builder can mark a site the reads point at but no hypothesis resolves).
Events of one type cluster when their positions lie within max(--pos-tol, 0.1 x size) and their sizes within
ratio 0.7 (single linkage); a cluster with >= --min-reads reads is one hypothesis: modal position, median size,
INS sequence = abpoa consensus of the members' inserts (>= 3 reads) or the median-length member's insert.

Coordinates: VCF 1-based, DEL POS = base before the deletion, END = last deleted base; INS POS = base before.
"""
import argparse
import collections
import re
import shutil
import statistics
import subprocess
import tempfile

import pysam

CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def query_span(cigar_str, strand):
    """(read start, read end) of an SA segment in the read's ORIGINAL orientation, and its reference length."""
    ops = [(int(n), o) for n, o in CIG.findall(cigar_str)]
    lead = ops[0][0] if ops[0][1] in "SH" else 0
    tail = ops[-1][0] if ops[-1][1] in "SH" else 0
    qlen = sum(n for n, o in ops if o in "MI=XSH")
    alen = sum(n for n, o in ops if o in "MI=X")
    rlen = sum(n for n, o in ops if o in "MD=XN")
    if strand == "+":
        return lead, lead + alen, rlen
    return tail, tail + alen, rlen  # reverse strand: the leading clip is the read's end


def scan(bam_path, contig, min_size, min_mapq, min_clip):
    bam = pysam.AlignmentFile(bam_path)
    ev, clips = [], []
    for a in bam.fetch(contig):
        if a.is_secondary or a.is_unmapped or a.mapping_quality < min_mapq:
            continue
        cig = a.cigartuples
        if a.is_supplementary is False:
            rp, qp = a.reference_start, 0
            for op, n in cig:
                if op in (0, 7, 8):
                    rp += n; qp += n
                elif op == 1:
                    if n >= min_size:
                        ev.append(("INS", rp, rp, n, a.query_sequence[qp:qp + n], a.query_name))
                    qp += n
                elif op in (2, 3):
                    if n >= min_size:
                        ev.append(("DEL", rp, rp + n, n, "", a.query_name))
                    rp += n
                elif op == 4:
                    qp += n
        for side, (op, n) in (("L", cig[0]), ("R", cig[-1])):
            if op in (4, 5) and n >= min_clip:
                clips.append((side, a.reference_start + 1 if side == "L" else a.reference_end, a.query_name))
        # split reads, read once from its primary
        if a.is_supplementary or not a.has_tag("SA"):
            continue
        strand = "-" if a.is_reverse else "+"
        segs = []
        q0, q1, _ = query_span(a.cigarstring, strand)
        segs.append((q0, q1, a.reference_start, a.reference_end, None))
        for s in a.get_tag("SA").rstrip(";").split(";"):
            rname, pos, st, cg, mq, _nm = s.split(",")
            if rname != contig or st != strand or int(mq) < min_mapq:
                continue
            sq0, sq1, rlen = query_span(cg, st)
            segs.append((sq0, sq1, int(pos) - 1, int(pos) - 1 + rlen, cg))
        if len(segs) < 2:
            continue
        # order by reference position along the read's direction (forward-strand frame on the reference)
        segs.sort(key=lambda x: x[2])
        fwd = a.get_forward_sequence()  # the read as sequenced; SA / CIGAR read coordinates are in this frame
        for (aq0, aq1, ar0, ar1, _), (bq0, bq1, br0, br1, _) in zip(segs, segs[1:]):
            # on the minus strand the segment lying further right on the reference comes EARLIER in the read
            qgap = bq0 - aq1 if strand == "+" else aq0 - bq1
            rgap = br0 - ar1
            if rgap >= min_size and -1000 < qgap < 50:  # read overlap = junction homology aligned twice
                k = max(0, -qgap)  # read bases aligned by both segments: the deletion ends k bases later
                ev.append(("DEL", ar1, br0 + k, rgap + k, "", a.query_name))
            elif qgap >= min_size and abs(rgap) < 50 and fwd:
                ins = fwd[aq1:bq0] if strand == "+" else _revcomp(fwd[bq1:aq0])
                ev.append(("INS", ar1, ar1, len(ins), ins, a.query_name))
    return ev, clips


def _revcomp(s):
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def cluster(ev, pos_tol):
    out = []
    for t in ("INS", "DEL"):
        xs = sorted([e for e in ev if e[0] == t], key=lambda e: e[1])
        parent = list(range(len(xs)))

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i
        for i in range(len(xs)):
            for j in range(i + 1, len(xs)):
                tol = max(pos_tol, 0.1 * max(xs[i][3], xs[j][3]))
                if xs[j][1] - xs[i][1] > tol:
                    break
                if min(xs[i][3], xs[j][3]) / max(xs[i][3], xs[j][3]) >= 0.7:
                    parent[find(i)] = find(j)
        groups = collections.defaultdict(list)
        for i, e in enumerate(xs):
            groups[find(i)].append(e)
        out.extend((t, g) for g in groups.values())
    return out


def abpoa(seqs):
    exe = shutil.which("abpoa")
    if exe is None or len(seqs) < 3:
        return None
    with tempfile.NamedTemporaryFile("w", suffix=".fa") as fh:
        for k, s in enumerate(seqs):
            fh.write(f">r{k}\n{s}\n")
        fh.flush()
        res = subprocess.run([exe, "-r", "0", "-a", "1", fh.name], capture_output=True, text=True)
    if res.returncode != 0:
        return None
    return "".join(l.strip() for l in res.stdout.splitlines() if l and not l.startswith(">")).upper() or None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("bam")
    ap.add_argument("--contig", required=True)
    ap.add_argument("--ref", required=True, help="FASTA holding the contig (faidx indexed)")
    ap.add_argument("--out", required=True, help="output VCF; clip piles go to <out>.clips.tsv")
    ap.add_argument("--min-size", type=int, default=50)
    ap.add_argument("--min-mapq", type=int, default=20)
    ap.add_argument("--min-reads", type=int, default=2)
    ap.add_argument("--min-clip", type=int, default=300)
    ap.add_argument("--clip-tol", type=int, default=20)
    ap.add_argument("--pos-tol", type=int, default=500)
    a = ap.parse_args()
    fa = pysam.FastaFile(a.ref)
    R = fa.fetch(a.contig)
    ev, clips = scan(a.bam, a.contig, a.min_size, a.min_mapq, a.min_clip)
    recs = []
    for t, g in cluster(ev, a.pos_tol):
        reads = sorted({e[5] for e in g})
        if len(reads) < a.min_reads:
            continue
        pos0 = collections.Counter(e[1] for e in g).most_common(1)[0][0]
        size = int(statistics.median(e[3] for e in g))
        if t == "DEL":
            p = pos0  # 0-based start of the gap = 1-based base before it
            recs.append((p, t, R[p - 1:p + size], R[p - 1], p + size, -size, len(reads), reads))
        else:
            inserts = [e[4] for e in g]
            seq = abpoa(inserts) or sorted(inserts, key=len)[len(inserts) // 2]
            recs.append((pos0, t, R[pos0 - 1], R[pos0 - 1] + seq, pos0, len(seq), len(reads), reads))
    recs.sort()
    with open(a.out, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##contig=<ID={a.contig},length={len(R)}>\n")
        fh.write("##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"type\">\n##INFO=<ID=END,Number=1,Type=Integer,Description=\"end\">\n")
        fh.write("##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"length\">\n##INFO=<ID=SUPPORT,Number=1,Type=Integer,Description=\"reads\">\n")
        fh.write("##INFO=<ID=READS,Number=1,Type=String,Description=\"read names\">\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for k, (p, t, ref, alt, end, svlen, n, reads) in enumerate(recs, 1):
            fh.write(f"{a.contig}\t{p}\traw_{t}_{k}\t{ref}\t{alt}\t.\tPASS\tSVTYPE={t};END={end};SVLEN={svlen};SUPPORT={n};READS={'|'.join(reads[:50])}\n")
    piles = collections.defaultdict(set)
    for side, pos, rn in clips:
        piles[(side, pos // a.clip_tol)].add(rn)
    with open(a.out + ".clips.tsv", "w") as fh:
        fh.write("side\tpos\treads\n")
        for (side, b), rs in sorted(piles.items(), key=lambda x: x[0][1]):
            if len(rs) >= a.min_reads:
                fh.write(f"{side}\t{b * a.clip_tol}\t{len(rs)}\n")
    print(f"{a.contig}: {len(ev)} read events -> {len(recs)} hypotheses; clip piles written")


if __name__ == "__main__":
    main()
