"""Is the LOOT RNA (Rfam RF03000) transcribed? Strand-resolved RNA-seq coverage of every LOOT locus of one study
(bench/loot_rna_census.py -> <study dir>/annot/features.tsv, loot_loci.tsv; BAMs of scripts/run_loot_rna_map_slurm.sh).

Reads: primary alignments with identity >= MIN_ID (1 - NM / aligned bases); two tiers, MAPQ >= 20 ("q20") and every
read ("all"). A read's strand is taken from its pair: read 1 as aligned, read 2 flipped ("read-1 strand").
Library type per sample, from the CDS of the LOOT genomes (rRNA / ncRNA / tRNA excluded): the share of CDS bases whose
read-1 strand equals the gene strand -> forward (>= 0.8), reverse (<= 0.2, dUTP), else unstranded. In an unstranded
library sense = antisense = both strands together and no strand can be called.
Per feature (LOOT, the control RNAs, the LSR, the ORF downstream of LOOT) and sample:
  sense / antisense mean depth, the genome's median CDS depth (sense) and the ratio to it,
  the percentile of the sense depth among the genome's intergenic windows of the feature's length (both strands;
  intergenic = no CDS / tRNA / rRNA / ncRNA / LOOT; leaders and UTRs are inside, so the test is conservative).
Per LOOT and sample also the transcript shape: sense depth of the 100 bp upstream of LOOT's 5' end, of LOOT, of the gap
to the downstream ORF and of the ORF's first 200 bp, and the read pairs that cover >= 20 bp of LOOT and >= 20 bp of the ORF.
Calls per LOOT (q20): a sample is informative when the genome's median CDS depth is >= 1;
  transcribed    sense depth >= the 95th percentile of the intergenic windows in >= 2 informative samples (>= 1 when the study has one)
  expressed_low  sense depth > 0 in an informative sample, below that bar
  not_detected   no sense read in any informative sample
  no_information no informative sample
With several runs a pseudo-sample POOLED (per-base sum of the runs, same strandedness required) gets the same rows in
every table; its call (pooled_call: one "sample", same rule) and the deepest control RNA of the LOOT's genome in the
pool (pooled_top_control_rna) are extra columns of loot_calls.tsv. The per-sample call does not use POOLED.
loot_enrichment.tsv: per sample and for POOLED, the number of LOOT loci with a sense (antisense) read against the number
expected if a LOOT were an intergenic window of its genome (sum over loci of the fraction of the genome's intergenic
windows, either strand, with a read; Poisson-binomial tail). The test for genomes whose mRNA is not in the library.
writes <study dir>/quant/quant.tsv, loot_calls.tsv, samples.tsv, profiles.tsv (LOOT +- FLANK, per base, q20).
usage (env finddel): python bench/loot_rna_quant.py <study dir> [bam subdir=bam]"""
import collections, csv, glob, os, sys

import numpy as np
import pysam

S = sys.argv[1].rstrip("/"); BAMDIR = sys.argv[2] if len(sys.argv) > 2 else "bam"
MIN_ID = 0.97; FLANK = 2000
A = f"{S}/annot"; Q = f"{S}/quant" + ("" if BAMDIR == "bam" else "_" + BAMDIR); os.makedirs(Q, exist_ok=True)

feats = list(csv.DictReader(open(f"{A}/features.tsv"), delimiter="\t"))
for f in feats: f["start"] = int(f["start"]); f["end"] = int(f["end"])
loci = list(csv.DictReader(open(f"{A}/loot_loci.tsv"), delimiter="\t"))
clen = {}
k = None
for l in open(f"{A}/loot_genomes.fna"):
    if l[0] == ">": k = l[1:].split()[0]; clen[k] = 0
    else: clen[k] += len(l) - 1
c2g = {f["contig"]: f["genome"] for f in feats}
if os.path.exists(f"{S}/contig2genome.tsv"):                       # contigs without any feature (short ones) are in no row of feats
    c2g.update((c, g) for c, g in (l.split()[:2] for l in open(f"{S}/contig2genome.tsv")) if c in clen)
by_name = {(f["contig"], f["name"]): f for f in feats}

# what is measured: LOOT, control RNAs, and per locus the LSR and the downstream ORF
targets = [f for f in feats if f["type"] in ("LOOT", "ncRNA")]
role = {}
for r in loci:
    for col, lab in (("lsr", "LSR"), ("downstream_orf", "downstream_ORF")):
        if r[col]:
            f = by_name[(r["contig"], r[col].split(":")[0])]
            role.setdefault((f["contig"], f["name"]), []).append(f"{lab} of {r['locus']}")
            if f not in targets: targets.append(f)

# masks: CDS (per strand) and non-intergenic
cds_mask = {c: np.zeros((2, n), bool) for c, n in clen.items()}      # [0] = + strand genes, [1] = - strand genes
feat_mask = {c: np.zeros(n, bool) for c, n in clen.items()}
rna_mask = {c: np.zeros(n, bool) for c, n in clen.items()}
for f in feats:
    c = f["contig"]; a, b = f["start"] - 1, f["end"]
    feat_mask[c][a:b] = True
    if f["type"] == "CDS": cds_mask[c][0 if f["strand"] == "+" else 1, a:b] = True
    else: rna_mask[c][max(0, a - 50):b + 50] = True
cds_by_genome = collections.defaultdict(list)
for f in feats:
    if f["type"] == "CDS" and not rna_mask[f["contig"]][f["start"] - 1:f["end"]].any(): cds_by_genome[f["genome"]].append(f)


def intergenic_windows(g, L):
    """Start offsets (contig, start0) of windows of length L tiled (step L // 2) inside the genome's intergenic stretches."""
    out = []
    for c, n in clen.items():
        if c2g.get(c) != g: continue
        free = ~feat_mask[c]; i = 0
        while i < n:
            if not free[i]: i += 1; continue
            j = i
            while j < n and free[j]: j += 1
            for s in range(i, j - L + 1, max(1, L // 2)): out.append((c, s))
            i = j
    return out


def coverage(bam):
    """cov[tier][contig] = (2, n) int32: row 0 = read-1 strand '+', row 1 = '-'. Also pair spans per contig (q20)."""
    d = {t: {c: np.zeros((2, n + 1), np.int32) for c, n in clen.items()} for t in ("q20", "all")}
    spans = collections.defaultdict(dict)      # contig -> qname -> [strand, [blocks]]
    n_reads = collections.Counter()
    b = pysam.AlignmentFile(bam)
    have = set(b.references)
    for c in clen:
        if c not in have: continue
        for r in b.fetch(c):
            if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
            blocks = r.get_blocks(); alen = sum(e - s for s, e in blocks)
            if alen == 0 or 1 - (r.get_tag("NM") if r.has_tag("NM") else 0) / alen < MIN_ID: n_reads["low_identity"] += 1; continue
            minus = r.is_reverse != r.is_read2          # read-1 strand
            row = 1 if minus else 0
            tiers = ("q20", "all") if r.mapping_quality >= 20 else ("all",)
            for t in tiers:
                a = d[t][c]
                for s, e in blocks: a[row, s] += 1; a[row, e] -= 1
            n_reads[tiers[0]] += 1
            if tiers[0] == "q20":
                x = spans[c].setdefault(r.query_name, [row, []]); x[1].extend(blocks)
    for t in d:
        for c in d[t]: d[t][c] = np.cumsum(d[t][c][:, :-1], axis=1, dtype=np.int32)
    return d, spans, n_reads


def depth(cov, c, a, b, row):
    """Mean depth of 1-based closed [a, b] on read-1-strand row (None = both)."""
    a = max(1, a); b = min(clen[c], b)
    if b < a: return float("nan")
    x = cov[c][:, a - 1:b]
    return float(x.sum(axis=0).mean() if row is None else x[row].mean())


def measure(sample, cov, spans, lib):
    """Append the rows of one sample (or of the pooled pseudo-sample) to rows / shape / prof."""
    def rows_of(strand):
        """(sense row, antisense row) of the coverage arrays for a feature on `strand`."""
        if lib == "unstranded": return None, None
        s = 0 if strand == "+" else 1
        if lib == "reverse": s = 1 - s
        return s, 1 - s

    for tier in ("q20", "all"):
        cv = cov[tier]
        cds_med = {}; cds_expr = {}; inter = {}
        for g, fs in cds_by_genome.items():
            v = np.array([depth(cv, f["contig"], f["start"], f["end"], rows_of(f["strand"])[0]) for f in fs])
            cds_med[g] = float(np.median(v)); cds_expr[g] = float((v >= 1).mean())
        for f in targets:
            g = f["genome"]; c = f["contig"]; L = f["end"] - f["start"] + 1
            sr, ar = rows_of(f["strand"])
            sd = depth(cv, c, f["start"], f["end"], sr); ad = depth(cv, c, f["start"], f["end"], ar)
            key = (g, min(L, 2000))
            if key not in inter:
                w = intergenic_windows(g, key[1]); v = []
                for wc, ws in w:
                    x = cv[wc][:, ws:ws + key[1]]
                    v.extend([x.sum(axis=0).mean()] if lib == "unstranded" else [x[0].mean(), x[1].mean()])
                inter[key] = np.sort(np.array(v, float))
            bg = inter[key]
            pct = float(np.searchsorted(bg, sd, side="left") / len(bg) * 100) if len(bg) else float("nan")
            p95 = float(np.percentile(bg, 95)) if len(bg) else float("nan")
            rows.append([sample, tier, lib, g, c, f["type"], f["name"], ";".join(role.get((c, f["name"]), [])), f["start"], f["end"], f["strand"], L,
                         f"{sd:.2f}", f"{ad:.2f}", f"{cds_med[g]:.2f}", f"{cds_expr[g]:.3f}",
                         f"{sd / cds_med[g]:.2f}" if cds_med[g] > 0 else "NA", f"{pct:.1f}", f"{p95:.2f}", len(bg),
                         f"{float((bg > 0).mean()) if len(bg) else float('nan'):.4f}", f["note"]])
        if tier != "q20": continue
        for r in loci:
            c = r["contig"]; a, b, st = int(r["start"]), int(r["end"]), r["strand"]; sr, ar = rows_of(st)
            orf = by_name[(c, r["downstream_orf"].split(":")[0])] if r["downstream_orf"] else None
            if st == "+":
                up = depth(cv, c, a - 100, a - 1, sr)
                gap = depth(cv, c, b + 1, orf["start"] - 1, sr) if orf and orf["start"] - 1 > b else float("nan")
                o200 = depth(cv, c, orf["start"], min(orf["end"], orf["start"] + 199), sr) if orf else float("nan")
            else:
                up = depth(cv, c, b + 1, b + 100, sr)
                gap = depth(cv, c, orf["end"] + 1, a - 1, sr) if orf and orf["end"] + 1 < a else float("nan")
                o200 = depth(cv, c, max(orf["start"], orf["end"] - 199), orf["end"], sr) if orf else float("nan")
            link = 0
            if orf:
                for q, (row, blocks) in spans.get(c, {}).items():
                    if sr is not None and row != sr: continue
                    inl = sum(max(0, min(e, b) - max(s, a - 1)) for s, e in blocks)
                    ino = sum(max(0, min(e, orf["end"]) - max(s, orf["start"] - 1)) for s, e in blocks)
                    if inl >= 20 and ino >= 20: link += 1
            shape.append([sample, r["locus"], r["genome"], f"{up:.2f}", f"{depth(cv, c, a, b, sr):.2f}", f"{gap:.2f}", f"{o200:.2f}", link])
            for p in range(max(1, a - FLANK), min(clen[c], b + FLANK) + 1):
                x = cv[c][:, p - 1]
                prof.append((sample, r["locus"], c, p, int(x.sum()) if sr is None else int(x[sr]), 0 if sr is None else int(x[ar])))


bams = sorted(glob.glob(f"{S}/{BAMDIR}/*.bam"))
if not bams: sys.exit(f"no BAM in {S}/{BAMDIR}")
rows = []; srows = []; prof = []; shape = []; pooled = None; libs = set()
for bam in bams:
    sample = os.path.basename(bam)[:-4]
    cov, spans, n_reads = coverage(bam)
    # library type
    same = opp = 0
    for c in clen:
        x = cov["q20"][c]; m = cds_mask[c] & ~rna_mask[c]
        same += int(x[0][m[0]].sum() + x[1][m[1]].sum()); opp += int(x[1][m[0]].sum() + x[0][m[1]].sum())
    frac = same / (same + opp) if same + opp else float("nan")
    lib = "forward" if frac >= 0.8 else "reverse" if frac <= 0.2 else "unstranded"
    srows.append([sample, n_reads["q20"], n_reads["all"] , n_reads["low_identity"], f"{frac:.3f}", lib])
    print(f"{sample}: reads q20 {n_reads['q20']}, lower MAPQ {n_reads['all']}, dropped (identity) {n_reads['low_identity']}; "
          f"CDS bases on the read-1 strand {frac:.3f} -> {lib}")

    measure(sample, cov, spans, lib); libs.add(lib)
    if len(bams) > 1:                                   # the pooled pseudo-sample: per-base sum over the runs
        sp = {c: {(sample, q): v for q, v in d.items()} for c, d in spans.items()}
        if pooled is None: pooled = [cov, sp]
        else:
            for t in cov:
                for c in cov[t]: pooled[0][t][c] += cov[t][c]
            for c, d in sp.items(): pooled[1].setdefault(c, {}).update(d)
if pooled and len(libs) == 1: measure("POOLED", pooled[0], pooled[1], libs.pop())
elif pooled: print("libraries of different strandedness: no POOLED rows")

with open(f"{Q}/samples.tsv", "w") as o:
    o.write("sample\treads_q20\treads_lower_mapq\treads_dropped_identity\tcds_read1_strand_fraction\tlibrary\n")
    for r in srows: o.write("\t".join(map(str, r)) + "\n")
hdr = ["sample", "tier", "library", "genome", "contig", "type", "name", "role", "start", "end", "strand", "length", "sense_depth", "antisense_depth",
       "genome_cds_median_depth", "genome_cds_fraction_expressed", "ratio_to_cds_median", "intergenic_percentile", "intergenic_p95", "intergenic_windows", "intergenic_fraction_with_reads", "note"]
with open(f"{Q}/quant.tsv", "w") as o:
    o.write("\t".join(hdr) + "\n")
    for r in rows: o.write("\t".join(map(str, r)) + "\n")
with open(f"{Q}/loot_shape.tsv", "w") as o:
    o.write("sample\tlocus\tgenome\tsense_upstream100\tsense_loot\tsense_gap\tsense_orf_first200\tpairs_loot_and_orf\n")
    for r in shape: o.write("\t".join(map(str, r)) + "\n")
with open(f"{Q}/profiles.tsv", "w") as o:
    o.write("sample\tlocus\tcontig\tpos\tsense\tantisense\n")
    for r in prof: o.write("\t".join(map(str, r)) + "\n")

# calls
one = len(bams) == 1
with open(f"{Q}/loot_calls.tsv", "w") as o:
    o.write("locus\tgenome\tcontig\tstart\tend\tstrand\tscore\tsamples\tinformative_samples\tsamples_above_p95\tsamples_with_sense_reads\t"
            "max_sense_depth\tmax_ratio_to_cds_median\tmedian_ratio_to_cds_median\tcall\tpooled_sense_depth\tpooled_antisense_depth\t"
            "pooled_cds_median_depth\tpooled_cds_fraction_expressed\tpooled_intergenic_percentile\tpooled_intergenic_p95\tpooled_call\t"
            "pooled_top_control_rna\n")
    tally = collections.Counter()
    for r in loci:
        rs = [x for x in rows if x[1] == "q20" and x[5] == "LOOT" and x[6] == r["locus"] and x[0] != "POOLED"]
        pl = [x for x in rows if x[1] == "q20" and x[5] == "LOOT" and x[6] == r["locus"] and x[0] == ("POOLED" if not one else x[0])]
        ctl = sorted(((float(x[12]), x[6]) for x in rows if x[1] == "q20" and x[5] == "ncRNA" and x[3] == r["genome"]
                      and x[0] == (pl[0][0] if pl else None)), reverse=True)
        if pl:
            x = pl[0]; psd, pmed = float(x[12]), float(x[14])
            pcall = ("no_information" if pmed < 1 else "transcribed" if psd > 0 and psd >= float(x[18]) else "expressed_low" if psd > 0 else "not_detected")
            pcols = [x[12], x[13], x[14], x[15], x[17], x[18], pcall, f"{ctl[0][1]}:{ctl[0][0]:.1f}" if ctl else "none"]
        else: pcols = ["NA"] * 7 + ["none"]
        inf = [x for x in rs if float(x[14]) >= 1]
        above = [x for x in inf if float(x[12]) > 0 and float(x[12]) >= float(x[18])]
        pos = [x for x in inf if float(x[12]) > 0]
        ratios = [float(x[12]) / float(x[14]) for x in inf]
        call = ("no_information" if not inf else "transcribed" if len(above) >= (1 if one else 2) else "expressed_low" if pos else "not_detected")
        tally[call] += 1
        o.write("\t".join(map(str, [r["locus"], r["genome"], r["contig"], r["start"], r["end"], r["strand"], r["score"], len(rs), len(inf), len(above), len(pos),
                                    max((float(x[12]) for x in rs), default=0), f"{max(ratios):.2f}" if ratios else "NA",
                                    f"{float(np.median(ratios)):.2f}" if ratios else "NA", call] + pcols)) + "\n")
print("LOOT calls:", dict(tally))


def tail(ps, k):
    """P(X >= k) for a sum of independent Bernoulli(p_i) (Poisson-binomial), by dynamic programming."""
    d = np.zeros(len(ps) + 1); d[0] = 1.0
    for p in ps: d[1:] = d[1:] * (1 - p) + d[:-1] * p; d[0] *= 1 - p
    return float(d[k:].sum())


# enrichment: are LOOT loci covered more often than intergenic windows of the same genome and length? Usable where the
# genomes' mRNA is not in the library (median CDS depth 0, every call no_information). Per sample and for POOLED.
with open(f"{Q}/loot_enrichment.tsv", "w") as o:
    o.write("sample\tstrand\tloci\tloci_with_reads\texpected_from_intergenic_windows\tfold\tp_poisson_binomial\n")
    for sample in [x[0] for x in srows] + (["POOLED"] if any(x[0] == "POOLED" for x in rows) else []):
        rs = [x for x in rows if x[0] == sample and x[1] == "q20" and x[5] == "LOOT" and x[20] != "nan"]
        ps = [float(x[20]) for x in rs]
        for lab, col in (("sense", 12), ("antisense", 13)):
            k = sum(float(x[col]) > 0 for x in rs); e = sum(ps)
            o.write(f"{sample}\t{lab}\t{len(rs)}\t{k}\t{e:.2f}\t{k / e if e else float('nan'):.1f}\t{tail(ps, k):.3g}\n")
            if sample == "POOLED" or len(srows) == 1:
                print(f"{sample}: {k}/{len(rs)} LOOT loci with {lab} reads, {e:.2f} expected from intergenic windows, P = {tail(ps, k):.3g}")
print("wrote", Q)
