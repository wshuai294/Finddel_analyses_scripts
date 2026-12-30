#!/usr/bin/env python
"""RNA read-out at the boundary of LSR genes at tRNA 3' ends (shuai 2026-11-21). Input: loci.tsv / controls.tsv /
genes_locus_genomes.tsv of bench/lsr_rna_boundary_loci.py (definitions of b, rel, tlen, kinds there) and a directory of
BAMs (one per run, <run>.bam + index; paired reads).

Usage (env finddel):
  python bench/lsr_rna_boundary_quant.py --root /groups/banfield/projects/multienv/findel/lsr_rna_boundary/2026-11-21 \\
      --bam-dir <dir with *.bam> --mode end-to-end|local --study digester|groundwater --out <outdir> [--threads 6]
      [--library auto|forward|reverse] [--runs R1,R2] [--no-controls]
  end-to-end: the existing BAMs. groundwater end-to-end uses ONLY the 33 baited genomes (baited_33 = 1: the other genomes are
  not unbiased in those BAMs); digester: all loci. local: bowtie2 --local BAMs of scripts/run_lsr_rna_boundary_slurm.sh (all
  locus genomes are baited there); adds the soft-clip analysis (clips.tsv, clips.fa, clip_placement.tsv).

Definitions. Accepted read: primary, mapped, proper pair, MAPQ >= 20, identity >= 0.97 (1 - NM / aligned bases; soft clips are
not aligned bases). Fragment = a pair of which BOTH mates are accepted; its span = min start .. max end of the two mates (the
unsequenced gap between the mates is inside the span). Transcript strand: read-1 strand (read 1 as aligned, read 2 flipped);
library `forward` = transcript on the read-1 strand, `reverse` (dUTP) = opposite; auto = verified per run on the CDS of
all locus genomes (fraction of coverage on the read-1 strand that equals the gene strand: >= 0.8 forward, <= 0.2 reverse,
else `unstranded`, then no strand is called and every fragment is counted as sense). `sense` = transcript strand equals
the LSR (or control gene) strand, `anti` = opposite. rel = (x - b) * strand (rel <= 0 element side, 1 .. tlen = tRNA).
Counts per locus and run (and POOLED = sum of runs):
  frag_cds_sense/anti      fragments overlapping the LSR CDS up to rel -50 (from the gene's 5' end)
  frag_last200_sense/anti  fragments overlapping rel -199 .. 0
  frag_beyond200_sense/anti fragments overlapping rel 1 .. 200 (beyond b; the tRNA antisense for LSR loci)
  span_frag_sense / _anti  fragments whose span covers rel <= -19 and rel >= 20 (>= 20 nt on each side of b); `anti` = on the
                           tRNA strand (precursor tRNA with 3' trailer; strand-leak control)
  span_frag_sense_in_trna / _past_trna  of the sense ones: far end (rel hi) <= tlen / > tlen (tRNA 5' end); loci with tlen 0:
                           all counted past
  span_read_sense / _anti  same, but ONE READ's aligned blocks cover rel <= -19 .. >= 20 (the strict form: a pair spanning b
                           may only bridge it with its unsequenced gap)
  p3_<k> histogram (ends_hist.tsv): sense fragment far ends (hi) per rel in -150 .. 150
  depth_*                  mean read depth of the fragments' reads (sense / anti) in rel -199..0 and 1..200
  genome_median_cds_sense_depth  median over all genes of the genome of the mean sense depth (accepted reads)
Local mode additionally: per locus, accepted reads on the LSR strand whose alignment ends (rel of the last aligned base) within
3 nt of b with an outward soft clip >= 15 nt (`leaving`), and reads whose alignment starts within rel -2 .. 4 with an
element-side soft clip >= 15 (`arriving`, either strand, labelled). Clips are written in LSR-strand orientation to clips.fa
and placed on the same contig (edlib infix, <= 10 % edits, both orientations): `circle_like` = same orientation as the LSR
strand and the hit lies at rel -100000 .. -2000 (the other end of the element, upstream of the LSR; `leaving` uses the hit
start, `arriving` the hit end); `inverted_near_lsr_start` = opposite orientation within 3 kb of the LSR's 5' end;
`continuation` = same orientation, hit start at rel 1 +-5; else `other` / `unplaced`.
Outputs in --out: run_info.tsv, locus_counts.tsv, ends_hist.tsv, profile.tsv (loci with >= 5 pooled sense fragments, rel
-300 .. 300), summary.tsv / summary.txt, [clips.tsv, clips.fa, clip_placement.tsv].
"""
import argparse
import bisect
import collections
import csv
import gzip
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pysam

L = "/groups/banfield/projects/multienv/findel/loot_rna/2026-11-13"
MIN_ID, MIN_MAPQ, PAD = 0.97, 20, 1500
COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
CNT = ["frag_cds_sense", "frag_cds_anti", "frag_last200_sense", "frag_last200_anti", "frag_beyond200_sense",
       "frag_beyond200_anti", "span_frag_sense", "span_frag_anti", "span_frag_sense_in_trna", "span_frag_sense_past_trna",
       "span_read_sense", "span_read_anti", "n_frag_any_sense", "n_frag_any_anti"]


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    d, k = {}, None
    with op(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                k = line[1:].split()[0]
                d[k] = []
            elif k:
                d[k].append(line.strip())
    return {k: "".join(v).upper() for k, v in d.items()}


def fasta_paths():
    p = {}
    for ln in open(f"{L}/study/nz_groundwater/genomes.tsv"):
        g, f = ln.split()[:2]
        p[g] = f
    d = f"{L}/refs/kuroda_digester"
    for f in os.listdir(d):
        if f.endswith("genomic.fna"):
            p[f.split("_ASM")[0]] = f"{d}/{f}"
    p["GCF_047159735.1"] = ("/groups/banfield/projects/multienv/findel/known_cpr_hosts/2026-11-21/genomes/"
                            "GCF_047159735.1/genome.fna")
    return p


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def accepted(r):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or not r.is_proper_pair or r.mapping_quality < MIN_MAPQ:
        return None
    blocks = r.get_blocks()
    alen = sum(e - s for s, e in blocks)
    if alen == 0:
        return None
    nm = r.get_tag("NM") if r.has_tag("NM") else 0
    if 1 - nm / alen < MIN_ID:
        return None
    return blocks


# ---------------------------------------------------------------------------------------------------- one run
def run_one(task):
    bam, run, items, genes_by_genome, mode, library = task
    sf = pysam.AlignmentFile(bam)
    refs = set(sf.references)
    reflen = dict(zip(sf.references, sf.lengths))
    by_gc = collections.defaultdict(list)
    for it in items:
        by_gc[(it["genome"], it["contig"])].append(it)
    genomes = sorted(set(it["genome"] for it in items))
    depth_sums = [0.0, 0.0]            # coverage on read1 '+' / '-' row over genes of strand + / -: [same, opposite]
    res = {}                           # locus -> dict
    gmed = {}
    keep = {}                          # (genome, contig) -> reads in the regions
    for g in genomes:
        meds = []
        for c, glist in genes_by_genome[g].items():
            if c not in refs:
                continue
            n = reflen[c]
            st = [[], []]; en = [[], []]
            regs = [(max(1, min(int(it["lsr_begin"]), int(it["b"])) - PAD), max(int(it["lsr_end"]), int(it["b"])) + PAD)
                    for it in by_gc.get((g, c), [])]
            kept = []
            for r in sf.fetch(c):
                blocks = accepted(r)
                if blocks is None:
                    continue
                minus = r.is_reverse != r.is_read2
                row = 1 if minus else 0
                for s, e in blocks:
                    st[row].append(s); en[row].append(e)         # 0-based half-open
                if regs:
                    s1, e1 = r.reference_start + 1, r.reference_end
                    if any(s1 <= hi and lo <= e1 for lo, hi in regs):
                        ct = r.cigartuples
                        lc = ct[0][1] if ct[0][0] == 4 else 0
                        rcl = ct[-1][1] if ct[-1][0] == 4 else 0
                        seq = r.query_sequence if (mode == "local" and (lc >= 15 or rcl >= 15)) else None
                        kept.append((r.query_name, r.is_read2, minus, s1, e1, lc, rcl, [(s + 1, e) for s, e in blocks], seq))
            cov = []
            for row in (0, 1):
                d = np.bincount(np.asarray(st[row], dtype=np.int64), minlength=n + 1)[:n + 1] - \
                    np.bincount(np.asarray(en[row], dtype=np.int64), minlength=n + 1)[:n + 1]
                cov.append(np.cumsum(d[:n]).astype(np.float64))
            cum = [np.concatenate([[0.0], np.cumsum(x)]) for x in cov]
            for gene in glist:
                a, z, s = gene
                tot = [cum[row][z] - cum[row][a - 1] for row in (0, 1)]
                same = tot[0] if s == "+" else tot[1]
                depth_sums[0] += same; depth_sums[1] += tot[0] + tot[1] - same
                meds.append((a, z, s, tot[0] / (z - a + 1), tot[1] / (z - a + 1)))
            keep[(g, c)] = (kept, meds)
        gmed[g] = meds_all = [m for c in genes_by_genome[g] if (g, c) in keep for m in keep[(g, c)][1]]
    tot = depth_sums[0] + depth_sums[1]
    frac = depth_sums[0] / tot if tot > 0 else float("nan")
    if library == "auto":
        lib = "unstranded" if tot == 0 else "forward" if frac >= 0.8 else "reverse" if frac <= 0.2 else "unstranded"
    else:
        lib = library
    info = {"run": run, "library": lib, "cds_read1_strand_fraction": frac, "cds_coverage_bases": tot, "genomes": len(genomes)}

    genome_med = {}
    for g in genomes:
        v = []
        for a, z, s, d0, d1 in gmed[g]:
            # sense depth of a gene on strand s: transcript strand = s
            if lib == "forward" or lib == "unstranded":
                v.append(d0 if s == "+" else d1)
            else:
                v.append(d1 if s == "+" else d0)
        genome_med[g] = float(np.median(v)) if v else float("nan")

    clips, hist, prof = [], {}, {}
    for it in items:
        key = (it["genome"], it["contig"])
        if key not in keep:
            continue
        kept = keep[key][0]
        s1 = 1 if it["strand"] == "+" else -1
        b = int(it["b"]); tl = int(it["tlen"])
        gb = int(it["lsr_begin"]) if s1 == 1 else int(it["lsr_end"])
        gstart = (gb - b) * s1                              # rel of the gene's 5' end
        lo_reg, hi_reg = min(int(it["lsr_begin"]), b) - PAD, max(int(it["lsr_end"]), b) + PAD
        pair = collections.defaultdict(list)
        for rd in kept:
            if rd[4] >= lo_reg and rd[3] <= hi_reg:
                pair[rd[0]].append(rd)

        def rel(x):
            return (x - b) * s1

        def rrange(a, z):
            u, v = rel(a), rel(z)
            return (u, v) if u <= v else (v, u)

        def tstrand_sense(rd):
            minus = rd[2]
            if lib == "reverse":
                minus = not minus
            t = -1 if minus else 1
            return lib == "unstranded" or t == s1

        cnt = collections.Counter()
        dens = np.zeros((2, 601), np.float64)               # rel -300 .. 300: sense, anti
        h = collections.Counter()
        for name, rds in pair.items():
            for rd in rds:                                   # reads (clips and read-level spans)
                sense = tstrand_sense(rd)
                lo, hi = rrange(rd[3], rd[4])
                if lo <= -19 and hi >= 20:
                    cnt["span_read_sense" if sense else "span_read_anti"] += 1
                if mode == "local":
                    lcl, rcl = rd[5], rd[6]
                    out_c = rcl if s1 == 1 else lcl          # clip on the beyond-b side (right for +)
                    in_c = lcl if s1 == 1 else rcl           # clip on the element side
                    if rd[8]:
                        if sense and -3 <= hi <= 3 and out_c >= 15:
                            cs = rd[8][len(rd[8]) - rd[6]:] if s1 == 1 else rd[8][:rd[5]]
                            clips.append((it, name, "leaving", "sense", hi, len(cs), cs if s1 == 1 else rc(cs)))
                        if -2 <= lo <= 4 and in_c >= 15:
                            cs = rd[8][:rd[5]] if s1 == 1 else rd[8][len(rd[8]) - rd[6]:]
                            clips.append((it, name, "arriving", "sense" if sense else "anti", lo, len(cs),
                                          cs if s1 == 1 else rc(cs)))
            if len(rds) != 2 or rds[0][1] == rds[1][1]:
                continue
            fa, fz = min(r[3] for r in rds), max(r[4] for r in rds)
            lo, hi = rrange(fa, fz)
            sense = tstrand_sense(rds[0])
            k = "sense" if sense else "anti"
            if lo <= -50 and hi >= gstart:
                cnt["frag_cds_" + k] += 1
            if hi >= -199 and lo <= 0:
                cnt["frag_last200_" + k] += 1
            if hi >= 1 and lo <= 200:
                cnt["frag_beyond200_" + k] += 1
            if hi >= gstart and lo <= 200:
                cnt["n_frag_any_" + k] += 1
            if lo <= -19 and hi >= 20:
                cnt["span_frag_" + k] += 1
                if sense:
                    cnt["span_frag_sense_in_trna" if (tl > 0 and hi <= tl) else "span_frag_sense_past_trna"] += 1
            if sense and -150 <= hi <= 150:
                h[hi] += 1
            for rd in rds:
                for s, e in rd[7]:
                    u, v = rrange(s, e)
                    u, v = max(u, -300), min(v, 300)
                    if u <= v:
                        dens[0 if sense else 1, u + 300:v + 301] += 1
        row = dict(it)
        row["run"] = run
        row["library"] = lib
        for c in CNT:
            row[c] = cnt[c]
        row["depth_last200_sense"] = dens[0, 101:301].mean()
        row["depth_last200_anti"] = dens[1, 101:301].mean()
        row["depth_beyond200_sense"] = dens[0, 301:501].mean()
        row["depth_beyond200_anti"] = dens[1, 301:501].mean()
        row["genome_median_cds_sense_depth"] = genome_med[it["genome"]]
        res[it["locus"]] = row
        hist[it["locus"]] = dict(h)
        prof[it["locus"]] = dens
    return run, info, res, hist, prof, clips


# ---------------------------------------------------------------------------------------------------- clips
def place_clips(clips, outdir):
    import edlib
    fp = fasta_paths()
    cache = {}
    rows, seen = [], {}
    with open(f"{outdir}/clips.fa", "w") as fa, open(f"{outdir}/clips.tsv", "w") as ct:
        ct.write("locus\trun\tread\tclass\tstrand_vs_lsr\trel_edge\tclip_nt\tclip_seq\n")
        for it, name, cls, st, edge, n, seq in clips:
            fa.write(f">{it['locus']}|{it['run']}|{name}|{cls}|{st}|{edge}|{n}\n{seq}\n")
            ct.write(f"{it['locus']}\t{it['run']}\t{name}\t{cls}\t{st}\t{edge}\t{n}\t{seq}\n")
    with open(f"{outdir}/clip_placement.tsv", "w") as o:
        o.write("locus\tclass\tclip_seq\tn_reads\tstrand_vs_lsr\thit_rel_start\thit_rel_end\tedits\tn_hits\tplacement\n")
        agg = collections.Counter((c[0]["locus"], c[2], c[6]) for c in clips)
        first = {(c[0]["locus"], c[2], c[6]): c[0] for c in clips}
        for (loc, cls, seq), nreads in sorted(agg.items()):
            it = first[(loc, cls, seq)]
            g, c = it["genome"], it["contig"]
            if g not in cache:
                cache.clear()
                cache[g] = read_fasta(fp[g])
            ctg = cache[g][c]
            s1 = 1 if it["strand"] == "+" else -1
            b = int(it["b"])
            gb = int(it["lsr_begin"]) if s1 == 1 else int(it["lsr_end"])
            gstart = (gb - b) * s1
            k = max(1, int(0.1 * len(seq)))
            best = None
            for ori, q in (("same", seq), ("opposite", rc(seq))):
                # a clip in LSR-strand orientation: on + contigs it is the contig strand, on - contigs the reverse
                target = q if s1 == 1 else rc(q)
                r = edlib.align(target, ctg, mode="HW", task="locations", k=k)
                if r["editDistance"] >= 0 and (best is None or r["editDistance"] < best[0]):
                    best = (r["editDistance"], ori, r["locations"])
            if best is None:
                o.write(f"{loc}\t{cls}\t{seq}\t{nreads}\t\t\t\t\t0\tunplaced\n")
                continue
            ed, ori, locs = best
            a0, z0 = locs[0]
            ra, rz = (a0 + 1 - b) * s1, (z0 + 1 - b) * s1
            if s1 == -1:
                ra, rz = rz, ra
            lo_, hi_ = min(ra, rz), max(ra, rz)
            hs, he = (lo_, hi_)        # first / last base of the hit in LSR direction (hit lies on strand `ori`)
            edge = hs if cls == "leaving" else he
            if ori == "same" and -100000 <= edge <= -2000:
                pl = "circle_like"
            elif ori == "opposite" and abs(hs - gstart) <= 3000:
                pl = "inverted_near_lsr_start"
            elif ori == "same" and abs(hs - 1) <= 5:
                pl = "continuation"
            else:
                pl = "other"
            o.write(f"{loc}\t{cls}\t{seq}\t{nreads}\t{ori}\t{hs}\t{he}\t{ed}\t{len(locs)}\t{pl}\n")


# ---------------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--bam-dir", required=True)
    ap.add_argument("--mode", choices=["end-to-end", "local"], required=True)
    ap.add_argument("--study", choices=["digester", "groundwater"], required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--library", default="auto", choices=["auto", "forward", "reverse"])
    ap.add_argument("--runs", default="")
    ap.add_argument("--no-controls", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    loci = [r for r in tsv(f"{a.root}/loci.tsv") if r["study"] == a.study]
    ctrl = [] if a.no_controls else [r for r in tsv(f"{a.root}/controls.tsv") if r["study"] == a.study]
    elig = lambda r: (a.study == "digester" or a.mode == "local" or r["baited_33"] == "1")
    items = [r for r in loci + ctrl if elig(r)]
    genomes = set(r["genome"] for r in items)
    genes_by_genome = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in tsv(f"{a.root}/genes_locus_genomes.tsv"):
        if r["genome"] in genomes:
            genes_by_genome[r["genome"]][r["contig"]].append((int(r["begin"]), int(r["end"]), r["strand"]))
    runs = [x for x in a.runs.split(",") if x] or sorted(f[:-4] for f in os.listdir(a.bam_dir) if f.endswith(".bam"))
    print(f"{len(loci)} loci + {len(ctrl)} controls in the study, {len(items)} eligible in {len(genomes)} genomes, runs {runs}", flush=True)
    tasks = [(f"{a.bam_dir}/{r}.bam", r, items, {g: dict(v) for g, v in genes_by_genome.items()}, a.mode, a.library) for r in runs]
    results = []
    with ProcessPoolExecutor(min(a.threads, len(tasks))) as ex:
        for res in ex.map(run_one, tasks):
            results.append(res)
            print("done", res[0], res[1], flush=True)
    # tables
    cols = ["locus", "kind", "run", "library", "genome", "organism", "tax_class", "baited_33", "contig", "strand", "b", "tlen",
            "open_frame", "stop_position", "tail_nt", "contig_end_lt500"] + CNT + \
           ["depth_last200_sense", "depth_last200_anti", "depth_beyond200_sense", "depth_beyond200_anti",
            "genome_median_cds_sense_depth"]
    with open(f"{a.out}/run_info.tsv", "w") as o:
        o.write("run\tlibrary\tcds_read1_strand_fraction\tcds_coverage_bases\tgenomes\n")
        for run, info, *_ in results:
            o.write("\t".join(str(info[k]) for k in ["run", "library", "cds_read1_strand_fraction", "cds_coverage_bases", "genomes"]) + "\n")
    rows = [r for _, _, res, _, _, _ in results for r in res.values()]
    # pooled sums
    P = {}
    for run, info, res, hist, prof, clips in results:
        for loc, r in res.items():
            if loc not in P:
                P[loc] = dict(r, run="POOLED", library="pooled")
                for c in CNT + ["depth_last200_sense", "depth_last200_anti", "depth_beyond200_sense", "depth_beyond200_anti",
                                "genome_median_cds_sense_depth"]:
                    P[loc][c] = 0
            for c in CNT + ["depth_last200_sense", "depth_last200_anti", "depth_beyond200_sense", "depth_beyond200_anti",
                            "genome_median_cds_sense_depth"]:
                P[loc][c] += r[c]
    with open(f"{a.out}/locus_counts.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows + list(P.values()):
            o.write("\t".join(f"{r[c]:.4g}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
    with open(f"{a.out}/ends_hist.tsv", "w") as o:
        o.write("locus\trun\trel\tn_sense_fragment_3p_ends\n")
        pool_h = collections.defaultdict(collections.Counter)
        for run, info, res, hist, prof, clips in results:
            for loc, h in hist.items():
                for k, v in sorted(h.items()):
                    o.write(f"{loc}\t{run}\t{k}\t{v}\n")
                    pool_h[loc][k] += v
        for loc, h in pool_h.items():
            for k, v in sorted(h.items()):
                o.write(f"{loc}\tPOOLED\t{k}\t{v}\n")
    with open(f"{a.out}/profile.tsv", "w") as o:
        o.write("locus\trel\tsense_depth\tanti_depth\n")
        pd_ = {}
        for run, info, res, hist, prof, clips in results:
            for loc, d in prof.items():
                pd_[loc] = pd_.get(loc, 0) + d
        for loc, d in pd_.items():
            if loc.startswith("L") and P[loc]["n_frag_any_sense"] >= 5:
                for i in range(601):
                    o.write(f"{loc}\t{i - 300}\t{d[0, i]:.0f}\t{d[1, i]:.0f}\n")
    # summary by kind
    S = collections.OrderedDict()
    for kind in ("LSR_at_tRNA", "nonLSR_at_tRNA", "LSR_not_at_tRNA"):
        for sub in ("all", "open_frame", "closed_frame"):
            sel = [r for r in P.values() if r["kind"] == kind and (sub == "all" or (sub == "open_frame") == (r["open_frame"] == "1"))]
            if not sel:
                continue
            S[(kind, sub)] = {
                "n_loci": len(sel),
                "n_with_sense_fragment": sum(r["n_frag_any_sense"] > 0 for r in sel),
                "n_with_span_frag_sense": sum(r["span_frag_sense"] > 0 for r in sel),
                "n_with_span_read_sense": sum(r["span_read_sense"] > 0 for r in sel),
                "sum_last200_sense": sum(r["frag_last200_sense"] for r in sel),
                "sum_span_frag_sense": sum(r["span_frag_sense"] for r in sel),
                "sum_span_read_sense": sum(r["span_read_sense"] for r in sel),
                "sum_span_frag_sense_in_trna": sum(r["span_frag_sense_in_trna"] for r in sel),
                "sum_span_frag_sense_past_trna": sum(r["span_frag_sense_past_trna"] for r in sel),
                "sum_span_frag_anti": sum(r["span_frag_anti"] for r in sel),
                "sum_last200_anti": sum(r["frag_last200_anti"] for r in sel),
            }
    keys = ["n_loci", "n_with_sense_fragment", "n_with_span_frag_sense", "n_with_span_read_sense", "sum_last200_sense",
            "sum_span_frag_sense", "sum_span_read_sense", "sum_span_frag_sense_in_trna", "sum_span_frag_sense_past_trna",
            "sum_span_frag_anti", "sum_last200_anti"]
    with open(f"{a.out}/summary.tsv", "w") as o:
        o.write("kind\tsubset\t" + "\t".join(keys) + "\tspan_per_last200\n")
        for (k, s), v in S.items():
            ratio = v["sum_span_frag_sense"] / v["sum_last200_sense"] if v["sum_last200_sense"] else float("nan")
            o.write(f"{k}\t{s}\t" + "\t".join(str(v[x]) for x in keys) + f"\t{ratio:.4f}\n")
    with open(f"{a.out}/summary.txt", "w") as o:
        o.write(open(f"{a.out}/summary.tsv").read())
        o.write("\nrun_info\n" + open(f"{a.out}/run_info.tsv").read())
    print(open(f"{a.out}/summary.tsv").read())
    if a.mode == "local":
        # the locus dict of a clip has no run; place_clips writes it, so carry the run of the result it came from
        allc = [(dict(c[0], run=run),) + tuple(c[1:]) for run, info, res, hist, prof, clips in results for c in clips]
        place_clips(allc, a.out)
        print("clips", len(allc))


if __name__ == "__main__":
    main()
