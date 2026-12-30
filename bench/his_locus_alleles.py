#!/usr/bin/env python
"""The two states of the histidine-operon locus of susan_1353_L (record findel_INS_42, 11,017 bp, LSR at tRNA-Leu) in the
reads of susan2 and susan (shuai 2026-11-23: "在susan2里找组氨酸那个位点的两种状态").

Reference (<dir>/ref.fa, every read of a sample mapped by <dir>/map.sh, minimap2 map-hifi --secondary=no -Y --eqx):
  host_empty     = host contig 431481-30000 .. 431481+30000 (the empty site, junction after 30000)
  host_inserted  = the same with the 11,017 bp insert after 30000 (insert 30001-41017)
  susan2 3043_L  = the susan2 contig of the locus: host left flank (99.97 %) + insert (99.89 %) + 859 bp of the host right
                   flank, then 11.1 kb found nowhere on the host contig (insert 85591-96609, host right 96610-97468)
  susan2 11910_L = the susan2 contig that starts at host 437710 (97.8 % over 220 kb: a relative)
  susan 91882_L  = the susan contig of the inserted allele (insert 2468-13484, host right 13485-14343)
A read is put in a state by the junction its alignments (primary and supplementary) cross continuously with >= FL bp on
both sides:
  EMPTY            host_empty across 30000|30001
  INS_LEFT         host_inserted across 30000|30001, or 3043_L across 85590|85591, or 91882_L across 2467|2468
  INS_RIGHT_HOST   host_inserted across 41017|41018 and on into the host right flank past its first 859 bp (41876)
  INS_RIGHT_ALT    3043_L across 96609 and on past 97468 into the 3043_L-only sequence
  INS_RIGHT_859    across the insert end but not past the 859 bp shared with the host (no side decided)
  EMPTY_RIGHT_HOST an EMPTY read that also runs past host_empty 30859 on the host right flank
Identity of an alignment = matches / (matches + mismatches + inserted + deleted bases) over the whole alignment.
Writes <dir>/<sample>.reads.tsv (one row per read x state) and prints the counts per state at identity >= 0.995 / 0.98.
usage (env finddel): python bench/his_locus_alleles.py <dir> <sample> [<sample> ...]
"""
import collections
import sys

import pysam

D = sys.argv[1]
FL = 1000
S2 = "CoronaMine_BoilerAditFilter_2500nm_15_12_2024_PB_3043_L"
S1 = "CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_91882_L"
# (state, reference, left point, right point): the alignment covers [left - FL, right + FL] (0-based, end-exclusive)
RULES = [("EMPTY", "host_empty", 30000, 30000),
         ("EMPTY_RIGHT_HOST", "host_empty", 30000, 30859),
         ("INS_LEFT", "host_inserted", 30000, 30000),
         ("INS_LEFT", S2, 85590, 85590),
         ("INS_LEFT", S1, 2467, 2467),
         ("INS_RIGHT_HOST", "host_inserted", 41017, 41876),
         ("INS_RIGHT_ALT", S2, 96609, 97468),
         ("INS_RIGHT_859", "host_inserted", 41017, 41017),
         ("INS_RIGHT_859", S2, 96609, 96609),
         ("INS_RIGHT_859", S1, 13484, 13484)]


def ident(a):
    m = x = g = 0
    for op, n in a.cigartuples:
        if op == 7:
            m += n
        elif op == 8:
            x += n
        elif op in (1, 2):
            g += n
    return m / max(1, m + x + g)


for s in sys.argv[2:]:
    hit = collections.defaultdict(dict)   # read -> state -> best identity
    for a in pysam.AlignmentFile(f"{D}/{s}.bam"):
        if a.is_unmapped or a.is_secondary:
            continue
        for st, ref, lp, rp in RULES:
            if a.reference_name == ref and a.reference_start <= lp - FL and a.reference_end >= rp + FL:
                i = ident(a)
                if i > hit[a.query_name].get(st, (0,))[0]:
                    hit[a.query_name][st] = (i, ref, a.reference_start + 1, a.reference_end, a.mapping_quality)
    with open(f"{D}/{s}.reads.tsv", "w") as fo:
        fo.write("read\tstate\tidentity\treference\tstart\tend\tmapq\n")
        for r, d in sorted(hit.items()):
            for st, (i, ref, b, e, q) in sorted(d.items()):
                fo.write(f"{r}\t{st}\t{i:.4f}\t{ref}\t{b}\t{e}\t{q}\n")
    print(f"== {s}: reads per state (identity >= 0.995 / >= 0.98 / any)")
    for st in dict.fromkeys(x[0] for x in RULES):
        v = [d[st][0] for d in hit.values() if st in d]
        print(f"  {st:17s} {sum(i >= 0.995 for i in v):4d} {sum(i >= 0.98 for i in v):4d} {len(v):4d}")
