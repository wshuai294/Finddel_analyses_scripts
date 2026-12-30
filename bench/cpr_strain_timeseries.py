#!/usr/bin/env python
"""Strain-level time series of CPR species: SNV allele frequencies, replicate noise floor, read linkage.

Interpreter: /home/shuaiw/miniconda3/envs/sv_bench/bin/python (pysam 0.24, numpy, pandas, scipy).

Question answered: when the fraction of a mobile element changes between dates, did the SAME strain gain / lose the
element, or did the species' strain composition change?  This script provides the strain side.

Sub-commands (run in this order; all write below <root>/strain/ unless --out-dir)
  pileup   per sample x genome: base counts A/C/G/T per position (npz) + read identity statistics
  snv      polymorphic positions per genome (snv_sites.tsv) and per-sample allele frequencies (snv_freq.tsv.gz)
  strain   strain_summary / strain_distance / strain_replicate_baseline / strain_replicate_percentiles / strain_events
  linkage  read-level linkage between element state (census_reads.tsv.gz) and SNV alleles on the same reads

Conventions: positions in every output are 1-based closed; pysam 0-based values get +1 once, at extraction
(pileup arrays are indexed 0-based internally, array index i = position i + 1).  A "read" in the pileup statistics
is one alignment record (primary or supplementary) of at least 1 kb on the reference span; secondary alignments
are never used.  Sample names are madison_YYMMDD + letter (the letter is the replicate sample of that date).
"""
import argparse
import gzip
import itertools
import json
import multiprocessing as mp
import os
import re
import sys
import time
from datetime import datetime

import numpy as np
import pandas as pd
import pysam
from scipy.special import gammaln
from scipy.stats import pearsonr

ROOT = "/groups/banfield/projects/multienv/findel/cpr_lsr_timeseries/2026-11-24"
COA = "/groups/banfield/projects/multienv/findel/cpr_host_coabundance/2026-11-24"
BASES = "ACGT"
# ASCII -> 0..3 for A C G T (either case), 4 otherwise
LUT = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(BASES):
    LUT[ord(_b)] = _i
    LUT[ord(_b.lower())] = _i
MIN_SEG = 1000          # aligned reference span of a record, bp
MIN_BQ = 20
MIN_DEPTH_SITE = 5      # depth at a position for a sample to enter the SNV tables


# ----------------------------------------------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------------------------------------------
def parse_sample(s):
    m = re.fullmatch(r"madison_(\d{6})([a-z]?)", s)
    if not m:
        raise ValueError("cannot parse sample name %r" % s)
    return datetime.strptime(m.group(1), "%y%m%d"), m.group(1), m.group(2)


def load_species(coa):
    sp = pd.read_csv(os.path.join(coa, "refs", "species.tsv"), sep="\t")
    sp["is_cpr"] = sp["is_cpr"].astype(str).str.lower().eq("true")
    return sp


def load_depth(coa):
    return pd.read_csv(os.path.join(coa, "depth_matrix.tsv"), sep="\t", index_col=0)


def fisher_exact(table):
    """Two-sided Fisher exact test of a 2 x 2 table, same definition as scipy.stats.fisher_exact (sum of the
    probabilities of all tables not more likely than the observed one); about 50x faster for the small counts here.
    Returns (None, p)."""
    (a, b), (c, d) = table
    r1, c1, n = a + b, a + c, a + b + c + d
    x = np.arange(max(0, c1 - (c + d)), min(r1, c1) + 1)
    lp = (gammaln(r1 + 1) + gammaln(n - r1 + 1) + gammaln(c1 + 1) + gammaln(n - c1 + 1) - gammaln(n + 1)
          - gammaln(x + 1) - gammaln(r1 - x + 1) - gammaln(c1 - x + 1) - gammaln(n - r1 - c1 + x + 1))
    lo = lp[a - x[0]]
    return None, float(min(1.0, np.exp(lp[lp <= lo + 1e-7]).sum()))


def record_bases(read):
    """Aligned bases of one record: (ref positions 0-based int64, base codes uint8 0..3/4, quality uint8).
    Soft / hard clips and insertions are skipped; deletions give no base."""
    seq = read.query_sequence
    if seq is None:
        return None
    q = read.query_qualities
    codes = LUT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    quals = np.asarray(q, dtype=np.uint8) if q is not None else np.full(len(codes), 40, dtype=np.uint8)
    rp = read.reference_start
    qp = 0
    rpl, qpl = [], []
    for op, ln in read.cigartuples:
        if op in (0, 7, 8):       # M = X
            rpl.append((rp, rp + ln))
            qpl.append((qp, qp + ln))
            rp += ln
            qp += ln
        elif op in (1, 4):        # I, S
            qp += ln
        elif op in (2, 3):        # D, N
            rp += ln
        # H (5), P (6): nothing in the stored sequence
    if not rpl:
        return None
    rpos = np.concatenate([np.arange(a, b, dtype=np.int64) for a, b in rpl])
    qidx = np.concatenate([np.arange(a, b, dtype=np.int64) for a, b in qpl])
    return rpos, codes[qidx], quals[qidx]


def eligible(read):
    return (not read.is_unmapped and not read.is_secondary and read.reference_length is not None
            and read.reference_length >= MIN_SEG and read.cigartuples is not None)


def identity(read):
    try:
        return 1.0 - float(read.get_tag("de"))
    except KeyError:
        return np.nan


# ----------------------------------------------------------------------------------------------------------------
# pileup
# ----------------------------------------------------------------------------------------------------------------
def pileup_task(args):
    bam, sample, genome, glen, identity_min, out = args
    t0 = time.time()
    counts = np.zeros(glen * 4, dtype=np.int64)
    idents = []
    n_used = 0
    chunk_r, chunk_c, nchunk = [], [], 0
    with pysam.AlignmentFile(bam, "rb") as bf:
        for rd in bf.fetch(genome):
            if not eligible(rd):
                continue
            idn = identity(rd)
            idents.append(idn)
            if not (idn >= identity_min):
                continue
            rb = record_bases(rd)
            if rb is None:
                continue
            rpos, code, qual = rb
            ok = (code < 4) & (qual >= MIN_BQ) & (rpos < glen)
            chunk_r.append(rpos[ok])
            chunk_c.append(code[ok])
            n_used += 1
            nchunk += 1
            if nchunk >= 400:
                counts += np.bincount(np.concatenate(chunk_r) * 4 + np.concatenate(chunk_c), minlength=glen * 4)
                chunk_r, chunk_c, nchunk = [], [], 0
    if chunk_r:
        counts += np.bincount(np.concatenate(chunk_r) * 4 + np.concatenate(chunk_c), minlength=glen * 4)
    counts = np.minimum(counts.reshape(glen, 4), 65535).astype(np.uint16)
    ids = np.asarray(idents, dtype=float)
    ids = ids[~np.isnan(ids)]
    stats = dict(sample=sample, genome=genome, n_reads=len(idents), n_reads_used=n_used,
                 read_id_median=float(np.median(ids)) if len(ids) else np.nan,
                 read_id_p10=float(np.percentile(ids, 10)) if len(ids) else np.nan,
                 share_ge_0999=float(np.mean(ids >= 0.999)) if len(ids) else np.nan,
                 share_ge_099=float(np.mean(ids >= 0.99)) if len(ids) else np.nan,
                 mean_pileup_depth=float(counts.sum() / glen))
    np.savez_compressed(out, counts=counts, stats=json.dumps(stats))
    return stats, time.time() - t0


def cmd_pileup(a):
    sp = load_species(a.coa)
    dm = load_depth(a.coa)
    cpr = sp[sp.is_cpr].set_index("representative")
    if a.genomes:
        cpr = cpr.loc[[g for g in a.genomes.split(",")]]
    samples = [s for s in dm.columns if (not a.samples or s in a.samples.split(","))]
    pdir = os.path.join(a.out_dir, "pileup")
    os.makedirs(pdir, exist_ok=True)
    tasks = []
    skipped = 0
    for s in samples:
        bam = os.path.join(a.map_dir, "%s.%s" % (s, a.bam_suffix))
        if not os.path.exists(bam):
            print("missing BAM, skipping sample", bam, file=sys.stderr)
            continue
        with pysam.AlignmentFile(bam, "rb") as bf:
            refs = set(bf.references)
        for g in cpr.index:
            if g not in dm.index or dm.loc[g, s] < a.min_depth or g not in refs:
                skipped += 1
                continue
            out = os.path.join(pdir, "%s__%s.npz" % (s, g))
            if os.path.exists(out) and not a.force:
                continue
            tasks.append((bam, s, g, int(cpr.loc[g, "genome_length"]), a.identity, out))
    print("pileup: %d tasks (%d sample x genome pairs below --min-depth or absent)" % (len(tasks), skipped))
    t0 = time.time()
    with mp.Pool(a.threads) as pool:
        for k, (st, dt) in enumerate(pool.imap_unordered(pileup_task, tasks), 1):
            if k % 10 == 0 or k == len(tasks):
                print("  %d / %d done (%.0f s)" % (k, len(tasks), time.time() - t0), flush=True)
    write_read_stats(a.out_dir)
    print("pileup done in %.0f s" % (time.time() - t0))


def write_read_stats(out_dir):
    rows = []
    for f in sorted(os.listdir(os.path.join(out_dir, "pileup"))):
        if f.endswith(".npz"):
            rows.append(json.loads(str(np.load(os.path.join(out_dir, "pileup", f))["stats"])))
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "read_identity.tsv"), sep="\t", index=False)


def pileup_files(out_dir):
    """{genome: {sample: path}}"""
    d = {}
    pdir = os.path.join(out_dir, "pileup")
    for f in sorted(os.listdir(pdir)):
        if f.endswith(".npz"):
            s, g = f[:-4].split("__", 1)
            d.setdefault(g, {})[s] = os.path.join(pdir, f)
    return d


# ----------------------------------------------------------------------------------------------------------------
# snv
# ----------------------------------------------------------------------------------------------------------------
def snv_task(args):
    genome, files, ref_seq, out_dir = args
    samples = sorted(files)
    cnt = np.stack([np.load(files[s])["counts"] for s in samples]).astype(np.int32)    # (S, L, 4)
    L = cnt.shape[1]
    pooled = cnt.sum(0)                                                                  # (L, 4)
    depth = pooled.sum(1)
    pos_depth = depth[depth > 0]
    med = float(np.median(pos_depth)) if len(pos_depth) else 0.0
    ref = LUT[np.frombuffer(ref_seq.upper().encode("ascii"), dtype=np.uint8)]           # 0..3 or 4
    srt = np.sort(pooled, axis=1)
    second = srt[:, 2]
    crit1 = (second >= 4) & (second >= 0.05 * np.maximum(depth, 1))
    sdepth = cnt.sum(2)                                                                  # (S, L)
    maj = cnt.argmax(2)
    refc = np.where(ref < 4, ref, 0)
    crit2 = ((maj != refc[None, :]) & (sdepth >= 5) & (ref[None, :] < 4)).any(0)
    keep = (crit1 | crit2) & (ref < 4) & (depth <= 3 * med) & (depth > 0)
    idx = np.nonzero(keep)[0]
    n_excl_depth = int(((crit1 | crit2) & (depth > 3 * med)).sum())
    sites, freq = [], []
    for i in idx:
        nonref = pooled[i].copy()
        nonref[ref[i]] = -1
        alt = int(nonref.argmax())
        sites.append((genome, i + 1, BASES[ref[i]], BASES[alt], *pooled[i].tolist(), int(depth[i]),
                      "pooled" if crit1[i] else "majority_in_sample"))
        for k, s in enumerate(samples):
            d = int(sdepth[k, i])
            if d >= MIN_DEPTH_SITE:
                ac = int(cnt[k, i, alt])
                freq.append((genome, i + 1, s, d, ac, ac / d))
    return genome, sites, freq, dict(genome=genome, length=L, n_samples=len(samples), median_pooled_depth=med,
                                     n_snv=len(idx), n_excluded_high_depth=n_excl_depth)


def cmd_snv(a):
    pf = pileup_files(a.out_dir)
    fa = pysam.FastaFile(os.path.join(a.coa, "refs", "reference.fa"))
    tasks = [(g, f, fa.fetch(g), a.out_dir) for g, f in pf.items()]
    sites, freq, summ = [], [], []
    with mp.Pool(min(a.threads, max(1, len(tasks)))) as pool:
        for g, s, f, sm in pool.imap_unordered(snv_task, tasks):
            sites += s
            freq += f
            summ.append(sm)
    sdf = pd.DataFrame(sites, columns=["genome", "pos", "ref", "alt", "cnt_A", "cnt_C", "cnt_G", "cnt_T",
                                       "pooled_depth", "reason"]).sort_values(["genome", "pos"])
    sdf.to_csv(os.path.join(a.out_dir, "snv_sites.tsv"), sep="\t", index=False)
    fdf = pd.DataFrame(freq, columns=["genome", "pos", "sample", "depth", "alt_count", "alt_freq"])
    fdf = fdf.sort_values(["genome", "pos", "sample"])
    fdf.to_csv(os.path.join(a.out_dir, "snv_freq.tsv.gz"), sep="\t", index=False, float_format="%.5f")
    pd.DataFrame(summ).sort_values("genome").to_csv(os.path.join(a.out_dir, "snv_genome_summary.tsv"),
                                                   sep="\t", index=False)
    # 50 kb window distribution of SNV sites
    wrows = []
    for g, d in sdf.groupby("genome"):
        L = int(next(x["length"] for x in summ if x["genome"] == g))
        w = (d.pos.values - 1) // 50000
        for k in range((L - 1) // 50000 + 1):
            wrows.append((g, k * 50000 + 1, min((k + 1) * 50000, L), int((w == k).sum())))
    pd.DataFrame(wrows, columns=["genome", "start", "end", "n_snv"]).to_csv(
        os.path.join(a.out_dir, "snv_windows_50kb.tsv"), sep="\t", index=False)
    print("snv: %d sites in %d genomes" % (len(sdf), sdf.genome.nunique()))
    print(pd.DataFrame(summ).to_string())


# ----------------------------------------------------------------------------------------------------------------
# strain
# ----------------------------------------------------------------------------------------------------------------
def switch_stats(c1, d1, c2, d2):
    """Per-site majority switch between two alt-count / depth vectors (sites already filtered to depth >= 5 in both).
    Switch = alt_freq < 0.5 in one, > 0.5 in the other, Fisher exact P < 0.01.  Returns boolean vector."""
    f1, f2 = c1 / d1, c2 / d2
    cand = ((f1 < 0.5) & (f2 > 0.5)) | ((f1 > 0.5) & (f2 < 0.5))
    sw = np.zeros(len(f1), dtype=bool)
    for i in np.nonzero(cand)[0]:
        p = fisher_exact([[c1[i], d1[i] - c1[i]], [c2[i], d2[i] - c2[i]]])[1]
        sw[i] = p < 0.01
    return sw


def pair_stats(c1, d1, c2, d2):
    m = (d1 >= MIN_DEPTH_SITE) & (d2 >= MIN_DEPTH_SITE)
    n = int(m.sum())
    if n == 0:
        return dict(n_shared=0, mean_abs_diff=np.nan, pearson_r=np.nan, n_switch=0, share_switch=np.nan)
    c1, d1, c2, d2 = c1[m], d1[m], c2[m], d2[m]
    f1, f2 = c1 / d1, c2 / d2
    r = np.nan
    if n >= 3 and f1.std() > 0 and f2.std() > 0:
        r = float(pearsonr(f1, f2)[0])
    sw = switch_stats(c1, d1, c2, d2)
    return dict(n_shared=n, mean_abs_diff=float(np.abs(f1 - f2).mean()), pearson_r=r, n_switch=int(sw.sum()),
                share_switch=float(sw.mean()))


def strain_genome(args):
    genome, fdf, readstats, glen, min_depth = args
    # matrices sites x samples
    samples = sorted(fdf["sample"].unique())
    pos = np.sort(fdf.pos.unique())
    pidx = {p: i for i, p in enumerate(pos)}
    S = len(samples)
    D = np.zeros((len(pos), S), dtype=np.int64)
    C = np.zeros((len(pos), S), dtype=np.int64)
    sidx = {s: i for i, s in enumerate(samples)}
    ii = fdf.pos.map(pidx).values
    jj = fdf["sample"].map(sidx).values
    D[ii, jj] = fdf.depth.values
    C[ii, jj] = fdf.alt_count.values
    summ, dist = [], []
    for s in samples:
        j = sidx[s]
        m = D[:, j] >= MIN_DEPTH_SITE
        n = int(m.sum())
        f = C[m, j] / D[m, j]
        dd = D[m, j]
        pi = float(np.mean(2 * f * (1 - f) * dd / (dd - 1))) if n else np.nan
        nmaj = int((f > 0.5).sum())
        row = dict(genome=genome, sample=s, n_snv_sites_covered=n,
                   mean_alt_freq=float(f.mean()) if n else np.nan,
                   n_alt_majority=nmaj, share_alt_majority=nmaj / n if n else np.nan,
                   consensus_div_per_mb=nmaj / glen * 1e6, nucleotide_diversity=pi)
        row.update(readstats.get(s, {}))
        summ.append(row)
    for s1, s2 in itertools.combinations(samples, 2):
        d1, d2 = parse_sample(s1), parse_sample(s2)
        st = pair_stats(C[:, sidx[s1]], D[:, sidx[s1]], C[:, sidx[s2]], D[:, sidx[s2]])
        dist.append(dict(genome=genome, sample1=s1, sample2=s2, **st,
                         replicate_pair=bool(d1[1] == d2[1] and d1[2] != d2[2]),
                         days_between=abs((d1[0] - d2[0]).days)))
    # consecutive-date steps, replicates pooled
    dates = {}
    for s in samples:
        dates.setdefault(parse_sample(s)[1], []).append(s)
    ev = []
    dl = sorted(dates)
    for da, db in zip(dl[:-1], dl[1:]):
        ca = sum(C[:, sidx[s]] * (D[:, sidx[s]] >= MIN_DEPTH_SITE) for s in dates[da])
        dA = sum(D[:, sidx[s]] * (D[:, sidx[s]] >= MIN_DEPTH_SITE) for s in dates[da])
        cb = sum(C[:, sidx[s]] * (D[:, sidx[s]] >= MIN_DEPTH_SITE) for s in dates[db])
        dB = sum(D[:, sidx[s]] * (D[:, sidx[s]] >= MIN_DEPTH_SITE) for s in dates[db])
        st = pair_stats(ca, dA, cb, dB)
        ev.append(dict(genome=genome, date1=da, date2=db, samples1=",".join(dates[da]), samples2=",".join(dates[db]),
                       days_between=abs((parse_sample("madison_" + da)[0] - parse_sample("madison_" + db)[0]).days),
                       n_sites_compared=st["n_shared"], n_switch=st["n_switch"], share_switch=st["share_switch"],
                       mean_abs_diff=st["mean_abs_diff"]))
    return summ, dist, ev


def cmd_strain(a):
    fdf = pd.read_csv(os.path.join(a.out_dir, "snv_freq.tsv.gz"), sep="\t")
    sp = load_species(a.coa).set_index("representative")
    rs = pd.read_csv(os.path.join(a.out_dir, "read_identity.tsv"), sep="\t")
    rs_keep = ["n_reads", "n_reads_used", "read_id_median", "read_id_p10", "share_ge_0999", "share_ge_099"]
    rsd = {}
    for _, r in rs.iterrows():
        rsd.setdefault(r.genome, {})[r["sample"]] = {k: r[k] for k in rs_keep}
    # genomes with pileup but no SNV: still summarised? they have no sites; skipped here
    tasks = [(g, d, rsd.get(g, {}), int(sp.loc[g, "genome_length"]), a.min_depth) for g, d in fdf.groupby("genome")]
    summ, dist, ev = [], [], []
    with mp.Pool(min(a.threads, max(1, len(tasks)))) as pool:
        for s, d, e in pool.imap_unordered(strain_genome, tasks):
            summ += s
            dist += d
            ev += e
    out = a.out_dir
    sdf = pd.DataFrame(summ)
    # genome depth column
    dm = load_depth(a.coa)
    sdf["genome_depth"] = [dm.loc[g, s] for g, s in zip(sdf.genome, sdf["sample"])]
    sdf = sdf.sort_values(["genome", "sample"])
    sdf.to_csv(os.path.join(out, "strain_summary.tsv"), sep="\t", index=False, float_format="%.5g")
    ddf = pd.DataFrame(dist).sort_values(["genome", "sample1", "sample2"])
    ddf.to_csv(os.path.join(out, "strain_distance.tsv"), sep="\t", index=False, float_format="%.5g")

    # replicate baseline
    rows = []
    for g, d in ddf.groupby("genome"):
        rep, btw = d[d.replicate_pair], d[~d.replicate_pair]
        bm, bs = btw.mean_abs_diff.median(), btw.share_switch.median()
        for _, r in rep.iterrows():
            rows.append(dict(genome=g, sample1=r.sample1, sample2=r.sample2, n_shared=r.n_shared,
                             rep_mean_abs_diff=r.mean_abs_diff, rep_share_switch=r.share_switch,
                             between_n_pairs=len(btw), between_median_mean_abs_diff=bm,
                             between_median_share_switch=bs,
                             ratio_abs_diff=bm / r.mean_abs_diff if r.mean_abs_diff > 0 else np.nan))
    pd.DataFrame(rows).to_csv(os.path.join(out, "strain_replicate_baseline.tsv"), sep="\t", index=False,
                              float_format="%.5g")
    prow = []
    for cls, d in (("replicate", ddf[ddf.replicate_pair]), ("between_date", ddf[~ddf.replicate_pair])):
        for met in ("mean_abs_diff", "share_switch"):
            v = d[met].dropna().values
            prow.append(dict(pair_class=cls, metric=met, n_pairs=len(v),
                             **{"p%d" % q: float(np.percentile(v, q)) if len(v) else np.nan for q in (50, 90, 95, 99)}))
    pdf = pd.DataFrame(prow)
    pdf.to_csv(os.path.join(out, "strain_replicate_percentiles.tsv"), sep="\t", index=False, float_format="%.5g")
    overall_rep99 = float(pdf[(pdf.pair_class == "replicate") & (pdf.metric == "share_switch")].p99.iloc[0])

    # events
    edf = pd.DataFrame(ev)
    thr, note = [], []
    for g in edf.genome:
        rv = ddf[(ddf.genome == g) & ddf.replicate_pair].share_switch.dropna().values
        if len(rv):
            thr.append(float(np.percentile(rv, 99)))
            note.append("genome replicate pairs (n=%d)" % len(rv))
        else:
            thr.append(overall_rep99)
            note.append("no replicate pair for this genome: overall replicate p99")
    edf["replicate_p99_share"] = thr
    edf["threshold_source"] = note
    edf["strain_shift"] = (edf.share_switch > 0.05) & (edf.share_switch > edf.replicate_p99_share)
    edf = edf.sort_values(["genome", "date1"])
    edf.to_csv(os.path.join(out, "strain_events.tsv"), sep="\t", index=False, float_format="%.5g")
    print("strain: %d genome x sample rows, %d pairs, %d steps (%d strain_shift)" %
          (len(sdf), len(ddf), len(edf), int(edf.strain_shift.sum())))
    print(pdf.to_string())


# ----------------------------------------------------------------------------------------------------------------
# linkage
# ----------------------------------------------------------------------------------------------------------------
def linkage_sample_task(args):
    """Per sample: collect alleles at SNV sites for the census reads of every eligible site."""
    sample, bam, jobs, snv_by_genome, flank = args
    # jobs: list of (site_id, genome, start, end, {read: state})
    out = []
    with pysam.AlignmentFile(bam, "rb") as bf:
        refs = set(bf.references)
        for site_id, genome, start, end, rstate in jobs:
            if genome not in refs:
                continue
            w0, w1 = max(0, start - 1 - flank), end + flank          # 0-based half-open window
            sp = snv_by_genome.get(genome)
            snvpos = sp["pos0"] if sp is not None else np.zeros(0, dtype=np.int64)
            lo, hi = np.searchsorted(snvpos, w0), np.searchsorted(snvpos, w1)
            wsnv = snvpos[lo:hi]
            nw = w1 - w0
            cov = {"present": np.zeros(nw + 1, dtype=np.int32), "absent": np.zeros(nw + 1, dtype=np.int32)}
            reads = {}
            for rd in bf.fetch(genome, w0, w1):
                if rd.is_unmapped or rd.is_secondary or rd.query_name not in rstate or rd.cigartuples is None:
                    continue
                st = rstate[rd.query_name]
                ov = min(rd.reference_end, w1) - max(rd.reference_start, w0)
                e = reads.setdefault(rd.query_name, dict(state=st, ov=-1, ident=np.nan, alleles={}))
                if ov > e["ov"]:
                    e["ov"], e["ident"] = ov, identity(rd)
                a0, a1 = max(rd.reference_start, w0) - w0, min(rd.reference_end, w1) - w0
                cov[st][a0:a1] += 1
                if len(wsnv):
                    rb = record_bases(rd)
                    if rb is None:
                        continue
                    rpos, code, qual = rb
                    k = np.searchsorted(rpos, wsnv)
                    k = np.minimum(k, len(rpos) - 1)
                    hit = (rpos[k] == wsnv) & (qual[k] >= MIN_BQ) & (code[k] < 4)
                    for p, c in zip(wsnv[hit], code[k][hit]):
                        e["alleles"][int(p)] = int(c)
            out.append((site_id, genome, sample, reads, wsnv, w0, nw, start, end, cov))
    return out


def linkage_verdict(n_fixed, n_tested, n_snv_window, id_diff, flank_ok):
    if n_fixed >= 2 or (n_fixed >= 1 and id_diff is not None and id_diff >= 0.002):
        return "different_background"
    if n_fixed == 0 and (n_tested >= 5 or (n_snv_window == 0 and flank_ok)):
        return "same_background"
    return "undetermined"


def tabulate(reads, wsnv, snv_info, min_n=3):
    """reads: {name: dict(state, alleles{pos0: code}, ident)} -> per-SNV rows and summary numbers."""
    rows = []
    for p in wsnv:
        ref_c, alt_c = snv_info[int(p)]
        cnt = {"present": [0, 0], "absent": [0, 0]}      # [alt, ref]
        for e in reads.values():
            c = e["alleles"].get(int(p))
            if c == alt_c:
                cnt[e["state"]][0] += 1
            elif c == ref_c:
                cnt[e["state"]][1] += 1
        np_, na_ = sum(cnt["present"]), sum(cnt["absent"])
        if np_ < min_n or na_ < min_n:
            continue
        pv = fisher_exact([cnt["present"], cnt["absent"]])[1]
        fp, fa = cnt["present"][0] / np_, cnt["absent"][0] / na_
        rows.append(dict(pos=int(p) + 1, ref=BASES[ref_c], alt=BASES[alt_c],
                         present_alt=cnt["present"][0], present_ref=cnt["present"][1],
                         absent_alt=cnt["absent"][0], absent_ref=cnt["absent"][1],
                         freq_present=fp, freq_absent=fa, freq_diff=fp - fa, fisher_p=pv,
                         fixed_diff=bool(abs(fp - fa) >= 0.8 and pv < 0.01)))
    return rows


def summarize(reads, wsnv, snv_info, cov, nw, start, end, w0):
    rows = tabulate(reads, wsnv, snv_info)
    idp = [e["ident"] for e in reads.values() if e["state"] == "present" and not np.isnan(e["ident"])]
    ida = [e["ident"] for e in reads.values() if e["state"] == "absent" and not np.isnan(e["ident"])]
    mp_, ma_ = (float(np.mean(idp)) if idp else np.nan), (float(np.mean(ida)) if ida else np.nan)
    idd = abs(mp_ - ma_) if not (np.isnan(mp_) or np.isnan(ma_)) else None
    both = (cov["present"] >= 3) & (cov["absent"] >= 3)
    both[max(0, start - 1 - w0):max(0, end - w0)] = False       # the element itself is not flank
    flank_bp = int(both[:nw].sum())
    n_fixed = sum(r["fixed_diff"] for r in rows)
    verdict = linkage_verdict(n_fixed, len(rows), len(wsnv), idd, flank_bp >= 10000)
    return rows, dict(n_present=sum(e["state"] == "present" for e in reads.values()),
                      n_absent=sum(e["state"] == "absent" for e in reads.values()),
                      n_snv_in_window=len(wsnv), n_snv_tested=len(rows), n_snv_fixed_diff=int(n_fixed),
                      mean_identity_present=mp_, mean_identity_absent=ma_,
                      identity_diff=idd if idd is not None else np.nan,
                      flank_bp_both_ge3=flank_bp, verdict=verdict)


def cmd_linkage(a):
    census_p = a.census or os.path.join(a.root, "census_reads.tsv.gz")
    if not os.path.exists(census_p):
        census_p = os.path.join(a.root, "test", "census_reads.tsv.gz")
    sites_p = a.sites or os.path.join(a.root, "sites.tsv")
    if not os.path.exists(sites_p):
        sites_p = os.path.join(a.root, "test", "sites.tsv")
    print("linkage: census", census_p, "sites", sites_p)
    cen = pd.read_csv(census_p, sep="\t", dtype=str)
    cen = cen[cen.state.isin(["present", "absent"])]
    sites = pd.read_csv(sites_p, sep="\t", dtype={"site_id": str})
    gcol = "genome_id" if "genome_id" in sites.columns else "genome"
    scol = "start" if "start" in sites.columns else "begin"
    sites = sites.drop_duplicates("site_id").set_index("site_id")
    snv = pd.read_csv(os.path.join(a.out_dir, "snv_sites.tsv"), sep="\t")
    snv_by_genome, snv_info = {}, {}
    for g, d in snv.groupby("genome"):
        d = d.sort_values("pos")
        snv_by_genome[g] = dict(pos0=d.pos.values.astype(np.int64) - 1)
        snv_info[g] = {int(p) - 1: (BASES.index(r), BASES.index(al)) for p, r, al in zip(d.pos, d.ref, d.alt)}
    # eligible sites
    elig = []
    for sid, d in cen.groupby("site_id"):
        ns = d.state.value_counts()
        if ns.get("present", 0) >= 3 and ns.get("absent", 0) >= 3:
            if sid not in sites.index:
                print("site %s absent from sites.tsv, skipped" % sid, file=sys.stderr)
                continue
            elig.append(sid)
    print("linkage: %d sites with >= 3 present and >= 3 absent reads of %d" % (len(elig), cen.site_id.nunique()))
    jobs = {}
    for sid in elig:
        d = cen[cen.site_id == sid]
        r = sites.loc[sid]
        for smp, ds in d.groupby("sample"):
            jobs.setdefault(smp, []).append((sid, r[gcol], int(r[scol]), int(r["end"]),
                                             dict(zip(ds.read, ds.state))))
    targs = []
    for smp, jl in jobs.items():
        bam = os.path.join(a.map_dir, "%s.%s" % (smp, a.bam_suffix))
        if os.path.exists(bam):
            targs.append((smp, bam, jl, snv_by_genome, a.flank))
        else:
            print("missing BAM", bam, file=sys.stderr)
    per_site = {}
    t0 = time.time()
    with mp.Pool(min(a.threads, max(1, len(targs)))) as pool:
        for res in pool.imap_unordered(linkage_sample_task, targs):
            for item in res:
                per_site.setdefault(item[0], []).append(item)
    srows, bysample, snv_rows = [], [], []
    for sid in elig:
        items = per_site.get(sid, [])
        if not items:
            continue
        genome = items[0][1]
        pooled, wsnv, start, end, w0, nw = {}, items[0][4], items[0][7], items[0][8], items[0][5], items[0][6]
        cov = {"present": np.zeros(nw + 1, dtype=np.int32), "absent": np.zeros(nw + 1, dtype=np.int32)}
        for _, g, smp, reads, ws, _w0, _nw, _s, _e, c in items:
            for rn, e in reads.items():
                pooled[(smp, rn)] = e
            for k in cov:
                cov[k] += c[k]
            rows, sm = summarize(reads, ws, snv_info.get(genome, {}), c, nw, start, end, w0)
            if sm["n_present"] >= 3 and sm["n_absent"] >= 3:
                bysample.append(dict(site_id=sid, genome=genome, sample=smp, **sm))
        rows, sm = summarize(pooled, wsnv, snv_info.get(genome, {}), cov, nw, start, end, w0)
        srows.append(dict(site_id=sid, genome=genome, start=start, end=end, **sm))
        for r in rows:
            snv_rows.append(dict(site_id=sid, genome=genome, **r))
    out = a.out_dir
    cols = ["site_id", "genome", "start", "end", "n_present", "n_absent", "n_snv_in_window", "n_snv_tested",
            "n_snv_fixed_diff", "mean_identity_present", "mean_identity_absent", "identity_diff",
            "flank_bp_both_ge3", "verdict"]
    pd.DataFrame(srows, columns=cols).to_csv(os.path.join(out, "linkage_sites.tsv"), sep="\t", index=False,
                                             float_format="%.5g")
    pd.DataFrame(bysample).to_csv(os.path.join(out, "linkage_sites_by_sample.tsv"), sep="\t", index=False,
                                  float_format="%.5g")
    pd.DataFrame(snv_rows).to_csv(os.path.join(out, "linkage_snvs.tsv.gz"), sep="\t", index=False,
                                  float_format="%.5g")
    sdf = pd.DataFrame(srows, columns=cols)
    print("linkage: %d sites in %.0f s; verdicts %s" % (len(sdf), time.time() - t0,
                                                         sdf.verdict.value_counts().to_dict() if len(sdf) else {}))


# ----------------------------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["pileup", "snv", "strain", "linkage"])
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--coa", default=COA, help="cpr_host_coabundance run dir (species.tsv, depth_matrix.tsv, reference.fa)")
    ap.add_argument("--map-dir", default=None, help="default <root>/map")
    ap.add_argument("--bam-suffix", default="cpr.bam")
    ap.add_argument("--out-dir", default=None, help="default <root>/strain")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--identity", type=float, default=0.97, help="pileup: min whole-alignment identity (1 - de)")
    ap.add_argument("--min-depth", type=float, default=3.0, help="min genome depth of a sample x genome pair")
    ap.add_argument("--genomes", default=None, help="pileup: comma list (default all CPR)")
    ap.add_argument("--samples", default=None, help="pileup: comma list (default all)")
    ap.add_argument("--force", action="store_true", help="pileup: recompute existing npz")
    ap.add_argument("--census", default=None, help="linkage: census_reads.tsv.gz (default <root>/census_reads.tsv.gz)")
    ap.add_argument("--sites", default=None, help="linkage: sites.tsv (default <root>/sites.tsv)")
    ap.add_argument("--flank", type=int, default=10000, help="linkage: SNV window either side of the site")
    a = ap.parse_args()
    a.map_dir = a.map_dir or os.path.join(a.root, "map")
    a.out_dir = a.out_dir or os.path.join(a.root, "strain")
    os.makedirs(a.out_dir, exist_ok=True)
    {"pileup": cmd_pileup, "snv": cmd_snv, "strain": cmd_strain, "linkage": cmd_linkage}[a.cmd](a)


if __name__ == "__main__":
    main()
