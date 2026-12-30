"""Where do the transcripts over a LOOT RNA (Rfam RF03000) start and end? For every LOOT locus of a study, the 5' and 3'
end of every sense fragment (a read pair, both mates mapped, primary, MAPQ >= 20, identity >= 0.97) that touches
LOOT +- 30 nt, relative to LOOT's own 5' and 3' end (transcript direction; 0 = the end base itself, negative =
upstream). The strandedness of each run comes from <quant dir>/samples.tsv (bench/loot_rna_quant.py): in a forward
library read 1 is the sense mate and its 5' end is the fragment's 5' end, the 5' end of read 2 is the fragment's 3'
end; reverse libraries the other way round; unstranded runs are skipped.
writes <quant dir>/fragment_ends.tsv (sample, locus, start_vs_loot_5p, end_vs_loot_3p, length, pairs: identical
fragments of one run are one row with their count, PCR duplicates are not removed) and prints a summary per locus.
usage (env finddel): python bench/loot_rna_ends.py <study dir> [bam subdir=bam]"""
import collections, csv, glob, os, sys

import pysam

S = sys.argv[1].rstrip("/"); BAMDIR = sys.argv[2] if len(sys.argv) > 2 else "bam"
Q = f"{S}/quant" + ("" if BAMDIR == "bam" else "_" + BAMDIR)
MIN_ID = 0.97; FLANK = 600
lib = {r["sample"]: r["library"] for r in csv.DictReader(open(f"{Q}/samples.tsv"), delimiter="\t")}
loci = list(csv.DictReader(open(f"{S}/annot/loot_loci.tsv"), delimiter="\t"))


def ok(r):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.mapping_quality < 20: return False
    al = sum(e - s for s, e in r.get_blocks())
    return al > 0 and 1 - (r.get_tag("NM") if r.has_tag("NM") else 0) / al >= MIN_ID


rows = []; per = collections.defaultdict(collections.Counter)
for bam in sorted(glob.glob(f"{S}/{BAMDIR}/*.bam")):
    sample = os.path.basename(bam)[:-4]
    if lib.get(sample) not in ("forward", "reverse"): continue
    fwd = lib[sample] == "forward"; b = pysam.AlignmentFile(bam); have = set(b.references)
    for r in loci:
        c = r["contig"]; a, e, st = int(r["start"]), int(r["end"]), r["strand"]
        if c not in have: continue
        e5, e3 = (a, e) if st == "+" else (e, a); sgn = 1 if st == "+" else -1
        mates = {}
        for x in b.fetch(c, max(0, a - FLANK), e + FLANK):
            if not ok(x): continue
            r1minus = x.is_reverse != x.is_read2                      # the strand read 1 lies on
            if ("-" if (r1minus if fwd else not r1minus) else "+") != st: continue
            five_prime_pos = x.reference_end if x.is_reverse else x.reference_start + 1   # 1-based base of this mate's 5' end
            m = mates.setdefault(x.query_name, [None, None])
            if x.is_read1 == fwd: m[0] = (five_prime_pos - e5) * sgn    # the sense mate: fragment 5' end
            else: m[1] = (five_prime_pos - e3) * sgn                    # the antisense mate: fragment 3' end
        L = e - a + 1
        for v in mates.values():                                        # complete pairs that touch LOOT +- 30 nt
            if v[0] is not None and v[1] is not None and v[0] <= L + 30 and v[1] >= -(L + 30): per[(sample, r["locus"])][tuple(v)] += 1
for (sample, k), cn in sorted(per.items()):
    L = next(int(r["end"]) - int(r["start"]) + 1 for r in loci if r["locus"] == k)
    for (s5, e3), n in sorted(cn.items(), key=lambda t: -t[1]): rows.append([sample, k, s5, e3, L - s5 + e3, n])
with open(f"{Q}/fragment_ends.tsv", "w") as o:
    o.write("sample\tlocus\tstart_vs_loot_5p\tend_vs_loot_3p\tlength\tpairs\n")
    for r in rows: o.write("\t".join(map(str, r)) + "\n")

tot = collections.defaultdict(collections.Counter)
for sample, k, s5, e3, ln, n in rows: tot[k][(s5, e3)] += n
print("locus\tpairs\tdistinct\tstart within -25..+5 of LOOT's 5' end\tend inside LOOT's last 25 nt\tend +1..+30 behind LOOT\tend > +30 (read-through)\tmost frequent (start, end) x pairs")
for k, cn in sorted(tot.items(), key=lambda t: -sum(t[1].values())):
    n = sum(cn.values())
    f = lambda test: sum(v for (s5, e3), v in cn.items() if test(s5, e3))   # noqa: E731
    top = "; ".join(f"({s5:+d}, {e3:+d}) x{v}" for (s5, e3), v in cn.most_common(3))
    print(f"{k}\t{n}\t{len(cn)}\t{f(lambda s, e: -25 <= s <= 5)}\t{f(lambda s, e: -25 < e <= 0)}\t{f(lambda s, e: 0 < e <= 30)}\t{f(lambda s, e: e > 30)}\t{top}")
print("wrote", f"{Q}/fragment_ends.tsv")
