#!/usr/bin/env python
"""Read genotypes of the 90.6 kb element of pair L7 (Figure 5 supplement 2, panel c; shuai 2026-12-09: "check the genotypes. There
are three breakpoints in the element with two blocks. Does some reads support one block, some support two blocks?").

The element is two pieces, A (63,235 bp, an LSR at each end) and B (27,392 bp). The CPR contig holds flank | A | B | flank, the
Myxococcota genome flank | B | A | flank. Every read of a sample that touches the element on either reference (the read-check BAMs:
all reads of the sample mapped to ONE sequence, minimap2 map-hifi, no secondaries) is aligned again, whole, with mappy (map-hifi) to
SIX separate sequences: A and B (the CPR copy), the two CPR flanks and the two Myxococcota flanks (FLANK bp each, or to the contig
end). The hits of a read in read order give its path; an ADJACENCY is two consecutive hits that leave one segment at an end and enter
the next at an end (within TOL bp of the segment end, at most GAP bp of read between them). The census counts reads per adjacency:

  as assembled, CPR          cprL.end|A.start   A.end|B.start   B.end|cprR.start
  as assembled, Myxococcota  myxL.end|B.start   B.end|A.start   A.end|myxR.start
  one piece only             a flank joined to the "wrong" end of a piece (e.g. myxL.end|A.start = no B; B.end|myxR.start = no A; ...)
  empty site                 cprL.end|cprR.start, myxL.end|myxR.start
  circle                     a read with BOTH A.end|B.start and B.end|A.start is a circle or a tandem; each alone is only the
                             junction of one assembled arrangement

A read that ends inside a clip (>= CLIP bp unaligned) at a segment end is counted as "<end>|unaligned".
Output: <out>/l7_block_genotypes_reads.tsv (one row per read: sample, path, adjacencies) and _summary.tsv (reads per sample and
adjacency); the summary is printed.
usage (env finddel: pysam, mappy): python bench/l7_block_genotypes.py [--out DIR]
"""
import argparse, collections, os
import mappy, pysam

F = "/groups/banfield/projects/multienv/findel"
RC = f"{F}/cpr_host_screen/2026-11-27_read_check"
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--out", default=f"{F}/cpr_host_screen/L7_block_genotypes_2026-12-09")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
CPR, MYX = "madison_191009a_1315_L", "madison_210120a_177_C"
FLANK, TOL, GAP, CLIP, MINALN, MINID = 20000, 60, 100, 300, 500, 0.98
# 1-based closed coordinates (bench/fig5_supp2_host_pair_gene_maps_data.py: tracks.csv, pieces.csv)
CB0, CB1, CJ = 122456, 213082, 185690            # CPR block, last base of piece A (pieces overlap by 4 bp: B is taken from CJ + 1)
MB0, MB1 = 4528605, 4619231                      # Myxococcota block
fa = {r: pysam.FastaFile(f"{RC}/ref/{r}.fa") for r in (CPR, MYX)}
clen = fa[CPR].get_reference_length(CPR)
get = lambda r, s, e: fa[r].fetch(r, s - 1, e).upper()
SEG = {"A": get(CPR, CB0, CJ), "B": get(CPR, CJ + 1, CB1), "cprL": get(CPR, CB0 - FLANK, CB0 - 1), "cprR": get(CPR, CB1 + 1, min(clen, CB1 + FLANK)),
       "myxL": get(MYX, MB0 - FLANK, MB0 - 1), "myxR": get(MYX, MB1 + 1, MB1 + FLANK)}
lib = f"{a.out}/segments.fa"
with open(lib, "w") as fo:
    for n, s in SEG.items():
        fo.write(f">{n}\n{s}\n")
aligner = mappy.Aligner(lib, preset="map-hifi", best_n=10)
print({n: len(s) for n, s in SEG.items()})
BAMS = collections.defaultdict(list)
for fn in sorted(os.listdir(f"{RC}/bam")):
    if fn.endswith(".bam") and fn.split("__on__")[1][:-4] in (CPR, MYX):
        BAMS[fn.split("__on__")[0]].append((fn.split("__on__")[1][:-4], f"{RC}/bam/{fn}"))
REG = {CPR: (max(1, CB0 - 5000), min(clen, CB1 + 5000)), MYX: (MB0 - 5000, MB1 + 5000)}
EXPECT = {("A.end", "B.start"): "CPR arrangement: A | B (junction)", ("A.start", "cprL.end"): "CPR arrangement: left end (tRNA-Ala | A)",
          ("B.end", "cprR.start"): "CPR arrangement: right end (B | flank)", ("A.start", "B.end"): "Myxococcota arrangement: B | A (junction)",
          ("B.start", "myxL.end"): "Myxococcota arrangement: left end (flank | B)", ("A.end", "myxR.start"): "Myxococcota arrangement: right end (A | flank)",
          ("cprL.end", "cprR.start"): "CPR EMPTY SITE (no element)", ("myxL.end", "myxR.start"): "Myxococcota EMPTY SITE (no element)",
          ("A.end", "cprR.start"): "CPR flanks with A ONLY (no B)", ("B.start", "cprL.end"): "CPR flanks with B ONLY (no A)",
          ("A.start", "myxL.end"): "Myxococcota flanks with A ONLY (no B)", ("B.end", "myxR.start"): "Myxococcota flanks with B ONLY (no A)"}
rows, summ = [], collections.defaultdict(collections.Counter)
for sample, bams in BAMS.items():
    reads = {}
    for ref, bam in bams:
        with pysam.AlignmentFile(bam) as b:
            for x in b.fetch(ref, REG[ref][0] - 1, REG[ref][1]):
                if x.is_secondary or x.is_supplementary or x.query_sequence is None:
                    continue
                reads.setdefault(x.query_name, x.get_forward_sequence())
    for name, seq in reads.items():
        hits = [h for h in aligner.map(seq) if h.blen >= MINALN and h.mlen / h.blen >= MINID]
        hits.sort(key=lambda h: h.q_st)
        kept = []                                   # drop a hit contained in the read span of a longer one (a repeat copy)
        for h in sorted(hits, key=lambda h: -(h.q_en - h.q_st)):
            if not any(k.q_st - 30 <= h.q_st and h.q_en <= k.q_en + 30 for k in kept):
                kept.append(h)
        kept.sort(key=lambda h: h.q_st)
        if not kept:
            continue

        def ends(h):                                # (entry end, exit end) of the segment in read direction, None when inside the segment
            atS, atE = h.r_st <= TOL, h.r_en >= len(SEG[h.ctg]) - TOL
            st, en = (f"{h.ctg}.start" if atS else None), (f"{h.ctg}.end" if atE else None)
            return (st, en) if h.strand == 1 else (en, st)
        adj = []
        for h1, h2 in zip(kept, kept[1:]):
            x, y = ends(h1)[1], ends(h2)[0]
            if x and y and h2.q_st - h1.q_en <= GAP:
                adj.append(tuple(sorted((x, y))))
            else:
                adj.append(("other join", f"{h1.ctg}:{h1.r_st + 1 if h1.strand < 0 else h1.r_en}|{h2.ctg}:{h2.r_st + 1 if h2.strand > 0 else h2.r_en}"))
        first, last = kept[0], kept[-1]
        if first.q_st >= CLIP and ends(first)[0]:
            adj.append((ends(first)[0], "unaligned"))
        if len(seq) - last.q_en >= CLIP and ends(last)[1]:
            adj.append((ends(last)[1], "unaligned"))
        path = " > ".join(f"{h.ctg}{'+' if h.strand > 0 else '-'}:{h.r_st + 1}-{h.r_en}" for h in kept)
        segs = {h.ctg for h in kept}
        if not (segs & {"A", "B"}) and not adj:
            continue                                # a read of a flank only
        for k in set(adj):
            summ[sample][k] += 1
        if ("A.end", "B.start") in adj and ("A.start", "B.end") in adj:
            summ[sample][("CIRCLE OR TANDEM", "one read with A|B and B|A")] += 1
        summ[sample][("reads on the element", "")] += 1
        rows.append((sample, name, len(seq), path, "; ".join("|".join(k) for k in adj)))
with open(f"{a.out}/l7_block_genotypes_reads.tsv", "w") as fo:
    fo.write("sample\tread\tread_bp\tpath\tadjacencies\n")
    for r in rows:
        fo.write("\t".join(map(str, r)) + "\n")
with open(f"{a.out}/l7_block_genotypes_summary.tsv", "w") as fo:
    fo.write("sample\tadjacency\tmeaning\treads\n")
    for s in summ:
        print(f"\n== {s} (BAMs on: {', '.join(r for r, _ in BAMS[s])})")
        for k, n in sorted(summ[s].items(), key=lambda kv: (kv[0][0] == "other join", kv[0])):
            if k[0] == "other join":
                continue
            m = EXPECT.get(k, "") or ("NOT AN ASSEMBLED ADJACENCY" if "unaligned" not in k and k[1] and k[0] not in ("reads on the element", "CIRCLE OR TANDEM") else "")
            fo.write(f"{s}\t{'|'.join(k)}\t{m}\t{n}\n"); print(f"  {n:5d}  {'|'.join(k):28s} {m}")
        oj = sum(n for k, n in summ[s].items() if k[0] == "other join")
        fo.write(f"{s}\tother join\tjoins that are not end to end (see the reads table)\t{oj}\n"); print(f"  {oj:5d}  other joins (not end to end; reads table)")
print("\nwritten:", f"{a.out}/l7_block_genotypes_reads.tsv", f"{a.out}/l7_block_genotypes_summary.tsv")
