#!/usr/bin/env python
"""Read-level purity screen of one isolate (iso_pair_v1 step 2a): the gate in front of every other step.

Why: an "isolate" that is not one clone is a small metagenome: a second strain, a contaminating species or a lost
sequence would make the host-vs-relative InDels of the isolate-pair benchmark (plan isolate-pair-benchmark.md, step 2a)
unknowable, and every Finddel record on it unanswerable. A pure culture's reads agree with its own assembly everywhere
except at sequencing errors and a few clonal-variation loci, so the isolate's own HiFi reads (<iso>.align.bam, aligned
to <iso>.hifiasm.p_ctg.rename.fa) are tested before anything else. Everything is measured on primaries (-F 0x900) of
contigs >= 100 kb, 2 kb at EVERY contig end excluded (circular included: a read spanning the origin of a circular
contig is soft-clipped at both contig ends, a mapping artefact; second pass, see clip measurement below). Metrics (one row
of purity.tsv, `pass` = 2, details beside it). BARS (second pass, read from the 134-isolate first pass; `--gather`
applies them):
 1. identity: per primary the gap-compressed identity 1 - de (fallback 1 - NM / aligned query length); identity_hist.tsv
    at 0.001 steps, median, fraction < 0.99. SECOND MODE rule: histogram smoothed by a 5-bin moving average; main mode =
    its maximum; a second mode is a local maximum (strictly highest within +-3 bins) at identity < 0.995 and at least
    0.005 below the main mode, whose raw reads within +-0.005 are >= 2 % of all reads, and the smoothed minimum between it
    and the main mode is <= 0.5 x its height (a dip, so a mere shoulder or tail is no mode).
    BAR: second_mode == False. frac_below_0.99 is a continuous unimodal spread 0.012-0.057 that follows the species
    (X. campestris median 0.048, S. aureus 0.019) and second_mode is False for all 134: identity is NOT a purity signal
    by fraction, frac_below_0.99 stays informational.
 2. intermediate-frequency SNVs: sites with depth >= 20 (bases of quality >= 10 on reads of MAPQ >= 20) where the most
    frequent non-reference base has frequency >= 0.10 and >= 5 reads, outside repeats (>= 500 bp at >= 95 % identity by
    `minimap2 -DP -c -x asm20` of the assembly against itself, both intervals of every off-diagonal hit masked) and the
    end zones. het_per_mb = sites / (unmasked, non-excluded bp of contigs >= 100 kb) x 1e6. Counted with
    pysam AlignmentFile.count_coverage (C counting loop, numpy afterwards, no per-column Python; chosen by design, not
    benchmarked against pileup() / mpileup: the whole 2.8 Mb, 44x test isolate takes 216 s at 4 threads, 0.5 GB RSS).
    BAR: het_per_mb < 2 (first pass: 113 isolates at 0, 19 in 0.25-2, none in 2-12, then 12.0 and 29.9: a gap).
 3. depth uniformity: the same per-base counts summed in 10 kb windows of the chromosome (longest contig, end zones
    excluded); fraction of windows outside 0.5-2.0 x the chromosome window median. Per-contig median depth is listed in
    contigs.tsv (plasmids / phage contigs listed, not judged). BAR: depth_windows_outside < 0.02 (2 isolates above).
 4. unmapped_frac = 1 - ratio of <iso>.align.count.csv, BAR < 0.01 (all first-pass isolates below).
    clipped_frac = primaries with a soft clip >= 1 kb outside the 2 kb end zones, over all analysed primaries.
    CLIP MEASUREMENT (second pass, soft clips >= 1 kb of primaries, distance of the clipped end to the nearest contig
    end; SRR32364748 E. coli, chromosome circular 4.77 Mb, 23390 primaries: 0-2 kb 105, 2-10 kb 0, > 10 kb 326;
    ERR10854454 K. pneumoniae, circular 5.36 Mb, 28263 primaries: 0-2 kb 12, 2-10 kb 13, > 10 kb 43; the linear
    plasmid contigs: 6 and 1). The origin-spanning artefact is real (24 % of the E. coli clips) but does not dominate;
    the rest sit in the contig interior, are spread out (no 1 kb bin with >= 5 clipped ends in the E. coli chromosome,
    two such bins in the K. pneumoniae one) and 319 / 326 and 50 / 56 of them carry an SA tag, MAPQ median 60: chimeric
    (split) reads of the library at 1-2 % of reads, not missing sequence and not a heterogeneity hot spot. So the
    clip FRACTION is a library property (E. coli / C. jejuni ~0.014, K. pneumoniae ~0.004) and no purity signal: it stays
    informational. The purity-relevant form is the CLUSTER: clip_hotspots = number of 1 kb bins with >= 5 interior
    clipped ends (clip_hotspots.tsv lists them with the distance to the nearest host-vs-relative truth InDel of the
    isolate's pairs, truth/<iso>__*/truth.tsv); reported and listed by --gather, not a bar (real within-culture
    heterogeneity is to be seen, not hidden).
 5. species test (second pass; the first pass called plasmids "other species"): GTDB species of the assembly
    (gtdbtk.bac120.summary.tsv, species_check uses results/isolates_batch2/species_choice.tsv `species`). A sketch
    database of the 1,528 HQ assemblies is built once (`skani sketch -l list -o purity/skani_db -t 8`); every contig >=
    100 kb is searched (`skani search -d skani_db`, --min-af 50) and the isolate's own assembly is dropped from the hits.
    Hits count at ANI >= 95 and aligned fraction of the QUERY >= 50 %. Verdict per contig (species_check.tsv: isolate
    contig len best_hit_iso best_hit_species ani af_query verdict, best = highest ANI x af_query): `ok` when any hit is
    an isolate of the assembly's own species (a shared plasmid or the species' chromosome); `other_species` when the
    hits are all isolates of a different species; `orphan` when no other isolate covers >= 50 % at ANI >= 95 (origin
    unknown). other_species_suspect_contigs = contigs with verdict other_species or orphan. BAR: none.
LAYOUTS (bench/iso_layout.py; `--layout hifi|ont` or $FINDDEL_ISO_LAYOUT; default hifi = the PacBio batch 2 paths and
behaviour above, byte-identical). In the `ont` layout (public Nanopore isolates, complete public assemblies) the script reads
<root>/<iso>/<iso>.align.bam (reads_qc.py output: the accepted runs' reads >= 1 kb on the own assembly), the assembly
<iso>.asm.rename.fa and, for the unmapped fraction, <iso>.align.count.csv beside them (NaN when it is absent); the read file
itself is not opened in either layout. No bar is changed. What has no meaning without the HiFi side files is reported NA in
the ont layout: item 5 (species test: the skani sketch database holds the HiFi assemblies, there is no ONT database and no
GTDB table, so species, other_species_suspect_contigs and species_check.tsv columns are NA unless `--skani-db` and
`--species-table` are given) and the clip-hot-spot distances to truth InDels (no ONT truth folder: -1). There are no
hifiasm alternate contigs in this script's tests, so nothing else is gated. The reference of the self-hit repeat mask,
the identity, het-site and depth tests run unchanged. `--gather` does not count NA as a failure of the species bar.
STRAND-RESOLVED HET SITES (ont layout only; hifi output is unchanged). Mechanism: R10.4.1 basecalling errors are context
specific (DNA methylation motifs, e.g. CT[C]TG in N23-2536) and arise on one strand only, whereas a variant carried by a
sub-population of cells is sequenced from both strands. Measured on 63 ONT isolates: het_per_mb 3 to 1185 (median 116),
so every isolate fails the bar; on six isolates 82-99 % of the sites carry the alternative allele on ONE strand
(N23-2536: 5,623 sites, 61 % in CT[C]TG, 295 / 300 sampled sites one-strand); the exception AJ1 (17 / 300 one-strand, no
motif) is real heterogeneity. So in the ont layout each het site (today's rule, unchanged) gets the alt count and the depth
on forward-strand and on reverse-strand reads (same read and base filters), and strand_class: `untestable` when either
strand has depth < 8 (the weaker strand cannot show an allele of frequency >= 0.10 reliably); else `two_strand` when
the alt frequency of the weaker strand is >= 20 % of that of the stronger strand (a real allele has similar frequency on
both strands, an error motif has ~0 on one; the 20 % is a ratio against the site's own other strand, not a tuned absolute
threshold); else `one_strand`. purity.tsv gains (after the old columns) het_sites_two_strand, het_per_mb_two_strand
(same denominator as het_per_mb), het_sites_one_strand, het_sites_untestable. `--gather` in the ont layout applies the
het bar to het_per_mb_two_strand. The bar value (< 2) is UNCHANGED and still to be re-read from the ONT two-strand
distribution.
Usage: isolate_purity.py --isolate ISO --out DIR [--threads 4] [--root batch2_results] [--layout hifi|ont]
       isolate_purity.py --gather DIR        (concatenate the pass-2 purity.tsv, print the quantiles, write purity_all.tsv with the `pure` column at the
                                              bars above, the pure count per species and the failures)
All positions in detail files are 1-based.
"""
from __future__ import annotations

import argparse
import glob
import os
import subprocess
import sys
import tempfile
import time

import numpy as np
import pandas as pd
import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import iso_layout  # noqa: E402

ROOT = iso_layout.LAYOUTS["hifi"].root  # "/home/shuaiw/borg/paper/isolation/batch2_results"; kept for importers
MIN_CONTIG = 100_000
END_ZONE = 2_000
BIN = 0.001
SKANI = "/shared/software/bin/skani"
PASS = 2
SPECIES_TABLE = iso_layout.LAYOUTS["hifi"].species_table
SKANI_DB = "/groups/banfield/projects/multienv/findel/sim/iso_pair_v1/purity/skani_db"
TRUTH = "/groups/banfield/projects/multienv/findel/sim/iso_pair_v1/truth"
SP_ANI, SP_AF = 95.0, 0.50
HOT_N = 5
PLASMID_MAX = 300_000


# ---------------------------------------------------------------- pure functions
def read_identity(r) -> float | None:
    """Gap-compressed identity from the de tag, else 1 - NM / aligned query length."""
    if r.has_tag("de"):
        return 1.0 - float(r.get_tag("de"))
    if r.has_tag("NM") and r.query_alignment_length > 0:
        return 1.0 - float(r.get_tag("NM")) / r.query_alignment_length
    return None


def touches_end(start0: int, end0: int, clen: int, margin: int = END_ZONE) -> bool:
    """Alignment [start0, end0) lies within `margin` of either end of the contig (circular contigs too: a read spanning
    the origin is clipped at both contig ends, a mapping artefact)."""
    return start0 < margin or end0 > clen - margin


def clip_ends(r, min_clip: int = 1000) -> list:
    """0-based reference positions of the soft-clipped ends (clip >= min_clip) of an alignment."""
    ct = r.cigartuples or []
    if not ct:
        return []
    left = ct[0][1] if ct[0][0] == 4 else (ct[1][1] if len(ct) > 1 and ct[0][0] == 5 and ct[1][0] == 4 else 0)
    right = ct[-1][1] if ct[-1][0] == 4 else (ct[-2][1] if len(ct) > 1 and ct[-1][0] == 5 and ct[-2][0] == 4 else 0)
    out = []
    if left >= min_clip:
        out.append(r.reference_start)
    if right >= min_clip:
        out.append(r.reference_end)
    return out


def has_long_clip(r, min_clip: int = 1000) -> bool:
    return bool(clip_ends(r, min_clip))


def identity_hist(ids) -> np.ndarray:
    """Counts per 0.001 bin over [0, 1]; bin i = [i*0.001, (i+1)*0.001), identity 1.0 in the last bin."""
    n = int(round(1 / BIN))
    h = np.zeros(n, dtype=np.int64)
    if len(ids):
        idx = np.clip((np.asarray(ids) / BIN).astype(int), 0, n - 1)
        h += np.bincount(idx, minlength=n)
    return h


def second_mode(hist: np.ndarray, max_ident: float = 0.995, min_frac: float = 0.02, dip: float = 0.5) -> bool:
    """See the module docstring: smoothed local maximum below max_ident, >= 0.005 below the main mode, >= min_frac of
    reads within +-0.005, with a dip (smoothed minimum between it and the main mode <= dip x its height)."""
    hist = np.asarray(hist, dtype=float)
    tot = hist.sum()
    if tot <= 0:
        return False
    sm = np.convolve(hist, np.ones(5) / 5, mode="same")
    main = int(np.argmax(sm))
    w = int(round(0.005 / BIN))
    hi = int(round(max_ident / BIN))
    for i in range(3, min(hi, len(sm) - 3)):
        if abs(i - main) < w:
            continue
        if sm[i] <= 0 or sm[i] < sm[i - 3:i + 4].max():
            continue
        if sm[i] == sm[i - 3:i + 4].max() and (sm[i - 3:i] >= sm[i]).any():
            continue  # plateau: take its first bin only
        if hist[max(0, i - w):i + w + 1].sum() / tot < min_frac:
            continue
        lo, up = sorted((i, main))
        if sm[lo:up + 1].min() <= dip * sm[i]:
            return True
    return False


def window_outside_fraction(depth: np.ndarray, win: int = 10_000, lo: float = 0.5, hi: float = 2.0) -> float:
    """Fraction of complete `win` windows whose summed depth/win lies outside lo-hi x the median window depth."""
    n = len(depth) // win
    if n == 0:
        return float("nan")
    m = depth[:n * win].reshape(n, win).mean(axis=1)
    med = np.median(m)
    if med <= 0:
        return 1.0
    return float(((m < lo * med) | (m > hi * med)).mean())


STRAND_MIN_DEPTH = 8
STRAND_MIN_RATIO = 0.20


def strand_class(alt_f: int, dep_f: int, alt_r: int, dep_r: int) -> str:
    """two_strand / one_strand / untestable (module docstring, STRAND-RESOLVED HET SITES)."""
    if dep_f < STRAND_MIN_DEPTH or dep_r < STRAND_MIN_DEPTH:
        return "untestable"
    ff, fr = alt_f / dep_f, alt_r / dep_r
    return "two_strand" if min(ff, fr) >= STRAND_MIN_RATIO * max(ff, fr) else "one_strand"


def merge_intervals(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


# ---------------------------------------------------------------- data steps
def repeat_mask(asm: str, threads: int, tmp: str) -> dict[str, list]:
    """Intervals (0-based half-open) of off-diagonal self-hits >= 500 bp at >= 0.95 identity, both sides."""
    paf = os.path.join(tmp, "self.paf")
    with open(paf, "w") as fh:
        subprocess.run(["minimap2", "-DP", "-c", "-x", "asm20", "-t", str(threads), asm, asm], stdout=fh,
                       stderr=subprocess.DEVNULL, check=True)
    iv: dict[str, list] = {}
    for ln in open(paf):
        f = ln.split("\t")
        qn, qs, qe, strand, tn, ts, te, nm, alen = f[0], int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), int(f[9]), int(f[10])
        if alen < 500 or nm / alen < 0.95:
            continue
        if qn == tn and strand == "+" and abs(qs - ts) < 50 and abs(qe - te) < 50:
            continue  # the diagonal
        iv.setdefault(qn, []).append((qs, qe))
        iv.setdefault(tn, []).append((ts, te))
    return {k: merge_intervals(v) for k, v in iv.items()}


def gtdb_species(root: str, iso: str) -> str:
    p = os.path.join(root, iso, "GTDB", "gtdbtk.bac120.summary.tsv")
    if not os.path.exists(p):
        return "NA"
    d = pd.read_csv(p, sep="\t")
    sp = []
    for c in d["classification"]:
        s = [x for x in str(c).split(";") if x.startswith("s__")]
        sp.append(s[0][3:] if s else "NA")
    return ";".join(sorted(set(sp)))


def species_check(iso: str, asm: str, contigs: list, db: str, sp_of: dict, threads: int, tmp: str) -> pd.DataFrame:
    """Per-contig species test against the sketch database of all HQ isolate assemblies (module docstring, item 5)."""
    fa = pysam.FastaFile(asm)
    mine = sp_of.get(iso, "NA")
    rows = []
    for c in contigs:
        qp = os.path.join(tmp, "q.fa")
        with open(qp, "w") as fh:
            fh.write(f">{c}\n{fa.fetch(c)}\n")
        o = subprocess.run([SKANI, "search", "-d", db, "-q", qp, "-t", str(threads), "--min-af", "50"],
                           capture_output=True, text=True, check=True)
        hits = []
        for ln in o.stdout.strip().split("\n"):
            f = ln.split("\t")
            if len(f) < 7 or f[0] == "Ref_file":
                continue
            hi = os.path.basename(f[0]).split(".")[0]
            ani, afq = float(f[2]), float(f[4]) / 100
            if hi != iso and ani >= SP_ANI and afq >= SP_AF:
                hits.append((ani * afq, hi, ani, afq))
        hits.sort(reverse=True)
        if not hits:
            verdict, best = "orphan", ("-", "-", float("nan"), 0.0)
        else:
            b = hits[0]
            best = (b[1], sp_of.get(b[1], "NA"), b[2], b[3])
            verdict = "ok" if any(sp_of.get(h[1], "NA") == mine for h in hits) else "other_species"
        rows.append((iso, c, len(fa.fetch(c)), best[0], best[1], best[2], best[3], verdict))
    return pd.DataFrame(rows, columns=["isolate", "contig", "len", "best_hit_iso", "best_hit_species", "ani", "af_query", "verdict"])


def truth_sites(iso: str) -> list:
    """(contig, start, end) of every host-vs-relative truth InDel of the isolate's pairs (1-based)."""
    sites = []
    truth = TRUTH if iso_layout.current().name == "hifi" else os.path.join(iso_layout.current().out_root, "truth")
    for f in glob.glob(os.path.join(truth, f"{iso}__*", "truth.tsv")):
        t = pd.read_csv(f, sep="\t", usecols=["contig", "start", "end"])
        sites += list(t.itertuples(index=False, name=None))
    return sites


def screen(iso: str, out: str, threads: int, root: str, skani_db: str | None = SKANI_DB,
           species_table: str | None = SPECIES_TABLE) -> None:
    t0 = time.time()
    lay = iso_layout.current()
    d = os.path.join(root, iso)
    bam = os.path.join(d, f"{iso}.align.bam")
    asm = lay.asm(iso) if root == lay.root else os.path.join(d, lay.asm_pattern.format(iso=iso))
    do_species = skani_db is not None and species_table is not None and os.path.exists(species_table)
    odir = os.path.join(out, iso)
    os.makedirs(odir, exist_ok=True)
    if os.path.exists(os.path.join(odir, "purity.tsv")):
        os.remove(os.path.join(odir, "purity.tsv"))  # a rerun never leaves a stale row
    af = pysam.AlignmentFile(bam, "rb", threads=threads)
    lens = dict(zip(af.references, af.lengths))
    contigs = sorted([c for c, l in lens.items() if l >= MIN_CONTIG], key=lambda c: -lens[c])
    chrom = contigs[0]
    circ = {c: c.endswith("_C") for c in contigs}
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR", "/tmp")) as tmp:
        mask = repeat_mask(asm, threads, tmp)
        if do_species:
            sp_of = dict(pd.read_csv(species_table, sep="\t", usecols=["sample", "species"]).values)
            spc = species_check(iso, asm, contigs, skani_db, sp_of, threads, tmp)
        else:  # ont layout without a sketch database / species table: the species test is NA
            spc = pd.DataFrame([(iso, c, lens[c], "NA", "NA", float("nan"), float("nan"), "NA") for c in contigs],
                               columns=["isolate", "contig", "len", "best_hit_iso", "best_hit_species", "ani", "af_query", "verdict"])
    ids: list[float] = []
    n_prim = n_clip = 0
    clip_pos: list = []
    het_rows = []
    strand_on = lay.name == "ont"
    masked_bp = 0
    callable_bp = 0
    contig_rows = []
    chrom_depth = None
    for c in contigs:
        L = lens[c]
        lo, hi = END_ZONE, L - END_ZONE
        for r in af.fetch(c):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            if touches_end(r.reference_start, r.reference_end, L):
                continue
            n_prim += 1
            x = read_identity(r)
            if x is not None:
                ids.append(x)
            ce = [p for p in clip_ends(r) if END_ZONE <= p <= L - END_ZONE]
            if ce:
                n_clip += 1
                clip_pos += [(c, p) for p in ce]
        # per-base counts (quality >= 10; primaries with MAPQ >= 20)
        a, cc, g, t = af.count_coverage(c, quality_threshold=10,
                                        read_callback=lambda r: (not r.is_unmapped and not r.is_secondary and
                                                                  not r.is_supplementary and r.mapping_quality >= 20))
        cnt = np.vstack([np.asarray(x, dtype=np.int64) for x in (a, cc, g, t)])
        depth = cnt.sum(axis=0)
        keep = np.zeros(L, dtype=bool)
        keep[lo:hi] = True
        mk = np.zeros(L, dtype=bool)
        for s, e in mask.get(c, []):
            mk[s:e] = True
        analysed = keep & ~mk
        masked_bp += int((keep & mk).sum())
        callable_bp += int(analysed.sum())
        ref = np.frombuffer(pysam.FastaFile(asm).fetch(c).upper().encode(), dtype=np.uint8)
        refidx = np.full(L, -1)
        for k, b in enumerate(b"ACGT"):
            refidx[ref == b] = k
        alt = cnt.copy()
        ok = refidx >= 0
        alt[refidx[ok], np.nonzero(ok)[0]] = 0
        am = alt.argmax(axis=0)
        ac = alt.max(axis=0)
        sel = analysed & ok & (depth >= 20) & (ac >= 5) & (ac >= 0.10 * np.maximum(depth, 1))
        sites = np.nonzero(sel)[0]
        if strand_on and len(sites):
            sc = []
            for rev in (False, True):  # same filters as the total count, one strand each
                x = af.count_coverage(c, quality_threshold=10,
                                      read_callback=lambda r, rev=rev: (not r.is_unmapped and not r.is_secondary and
                                                                        not r.is_supplementary and r.mapping_quality >= 20 and
                                                                        r.is_reverse == rev))
                sc.append(np.vstack([np.asarray(y, dtype=np.int64) for y in x]))
        for p in sites:
            row_h = (c, int(p) + 1, "ACGT"[refidx[p]], int(depth[p]), "ACGT"[am[p]], int(ac[p]), round(ac[p] / depth[p], 4))
            if strand_on:
                (af_, df_), (ar_, dr_) = [(int(m[am[p], p]), int(m[:, p].sum())) for m in sc]
                row_h += (af_, df_, ar_, dr_, strand_class(af_, df_, ar_, dr_))
            het_rows.append(row_h)
        contig_rows.append((c, L, circ[c], float(np.median(depth[lo:hi]))))
        if c == chrom:
            chrom_depth = depth[lo:hi]
    hist = identity_hist(ids)
    pd.DataFrame({"bin_start": np.round(np.arange(len(hist)) * BIN, 3), "n": hist}).to_csv(
        os.path.join(odir, "identity_hist.tsv"), sep="\t", index=False)
    het_cols = ["contig", "pos", "ref", "depth", "alt", "alt_count", "alt_freq"]
    if strand_on:
        het_cols += ["alt_fwd", "depth_fwd", "alt_rev", "depth_rev", "strand_class"]
    het_df = pd.DataFrame(het_rows, columns=het_cols)
    het_df.to_csv(os.path.join(odir, "het_sites.tsv"), sep="\t", index=False)
    cd = pd.DataFrame(contig_rows, columns=["contig", "length", "circular", "depth_median"])
    cd["plasmid_like"] = cd.circular & (cd.length < PLASMID_MAX)
    cd = cd.merge(spc[["contig", "best_hit_iso", "best_hit_species", "ani", "af_query", "verdict"]], on="contig", how="left")
    cd.to_csv(os.path.join(odir, "contigs.tsv"), sep="\t", index=False)
    spc.to_csv(os.path.join(odir, "species_check.tsv"), sep="\t", index=False)
    # clip hot spots: 1 kb bins (1-based start) holding >= HOT_N interior clipped ends, with the distance to the nearest truth InDel
    cp = pd.DataFrame(clip_pos, columns=["contig", "pos0"])
    hot = []
    if len(cp):
        cp["bin"] = cp.pos0 // 1000
        g = cp.groupby(["contig", "bin"]).size().reset_index(name="n_clipped_ends")
        ts = truth_sites(iso)
        for r in g[g.n_clipped_ends >= HOT_N].itertuples():
            st, en = r.bin * 1000 + 1, r.bin * 1000 + 1000
            dist = [max(ts_ - en, st - te, 0) for tc, ts_, te in ts if tc == r.contig]
            hot.append((r.contig, st, en, r.n_clipped_ends, min(dist) if dist else -1))
    pd.DataFrame(hot, columns=["contig", "start", "end", "n_clipped_ends", "dist_to_nearest_truth_indel"]).to_csv(
        os.path.join(odir, "clip_hotspots.tsv"), sep="\t", index=False)
    suspect = spc.contig[spc.verdict != "ok"]
    cpath = os.path.join(d, f"{iso}.align.count.csv")
    cnt_csv = pd.read_csv(cpath) if (lay.has_map_ratio or os.path.exists(cpath)) else None
    row = dict(
        isolate=iso, **{"pass": PASS}, species=gtdb_species(root, iso) if lay.has_gtdb else "NA", n_contigs_ge100k=len(contigs), chrom=chrom, chrom_len=lens[chrom],
        chrom_depth_median=float(np.median(chrom_depth)), n_primaries=n_prim,
        identity_median=float(np.median(ids)) if ids else float("nan"),
        frac_below_0_99=float((np.asarray(ids) < 0.99).mean()) if ids else float("nan"),
        second_mode=bool(second_mode(hist)), het_sites=len(het_rows), het_per_mb=len(het_rows) / max(callable_bp, 1) * 1e6,
        masked_bp=masked_bp, depth_windows_outside=window_outside_fraction(chrom_depth),
        unmapped_frac=float(1 - cnt_csv["ratio"].iloc[0]) if cnt_csv is not None else float("nan"), clipped_frac=n_clip / max(n_prim, 1),
        clip_hotspots=len(hot), other_species_suspect_contigs=("NA" if not do_species else (";".join(suspect) or "-")), wall_s=round(time.time() - t0, 1))
    if strand_on:
        vc = het_df.strand_class.value_counts()
        row["het_sites_two_strand"] = int(vc.get("two_strand", 0))
        row["het_per_mb_two_strand"] = row["het_sites_two_strand"] / max(callable_bp, 1) * 1e6
        row["het_sites_one_strand"] = int(vc.get("one_strand", 0))
        row["het_sites_untestable"] = int(vc.get("untestable", 0))
    pd.DataFrame([row]).to_csv(os.path.join(odir, "purity.tsv"), sep="\t", index=False)
    print(pd.DataFrame([row]).T.to_string())


def gather(out: str) -> None:
    fs = sorted(glob.glob(os.path.join(out, "*", "purity.tsv")))
    d = pd.concat([pd.read_csv(f, sep="\t") for f in fs], ignore_index=True)
    if "pass" not in d.columns:
        sys.exit("no pass-2 rows (column `pass`)")
    d = d[d["pass"] == PASS].reset_index(drop=True)
    # pandas reads the text "NA" (the ont layout's species and species-test value) as a missing value: put the text back,
    # so that NA is not counted as a failed species test and the per-species table keeps its rows
    for col in ("species", "other_species_suspect_contigs"):
        d[col] = d[col].fillna("NA")
    d["second_mode"] = d.second_mode.astype(bool)
    het_col = "het_per_mb"
    if iso_layout.current().name == "ont":
        if "het_per_mb_two_strand" in d.columns:
            het_col = "het_per_mb_two_strand"
        else:
            print("WARNING: ont layout but no het_per_mb_two_strand column: the het bar uses het_per_mb")
    fail = {
        "second_mode": d.second_mode,
        "het": ~(d[het_col] < 2),
        "depth_windows": ~(d.depth_windows_outside < 0.02),
        "unmapped": ~(d.unmapped_frac < 0.01),
        "other_species": ~d.other_species_suspect_contigs.isin(["-", "NA"]),
    }
    d["pure"] = ~pd.concat(fail, axis=1).any(axis=1)
    d["fails"] = pd.concat(fail, axis=1).apply(lambda r: ",".join(k for k, v in r.items() if v) or "-", axis=1)
    d.to_csv(os.path.join(out, "purity_all.tsv"), sep="\t", index=False)
    print(f"{len(d)} isolates (pass {PASS}); pure = {int(d.pure.sum())} (bars: second_mode False, {het_col} < 2, "
          f"depth_windows_outside < 0.02, unmapped_frac < 0.01, no other_species / orphan contig)")
    q = [0, .05, .25, .5, .75, .95, 1]
    cols = ["identity_median", "frac_below_0_99", "het_per_mb"] + (["het_per_mb_two_strand"] if het_col != "het_per_mb" else []) + ["depth_windows_outside", "unmapped_frac", "clipped_frac",
            "clip_hotspots", "chrom_depth_median", "wall_s"]
    print(d[cols].quantile(q).T.rename(columns=lambda x: f"q{x}").to_string())
    sp = d.groupby("species").agg(n=("pure", "size"), pure=("pure", "sum"))
    print(sp.sort_values("n", ascending=False).to_string())
    print("failures by reason:", {k: int(v.sum()) for k, v in fail.items()})
    print(d[~d.pure][["isolate", "species", "fails", "het_per_mb", "depth_windows_outside", "other_species_suspect_contigs"]].to_string(index=False))
    print("isolates with clip hot spots:", ", ".join(d.isolate[d.clip_hotspots > 0]) or "-")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--isolate")
    ap.add_argument("--out")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--layout", choices=sorted(iso_layout.LAYOUTS), help="isolate layout (default: $FINDDEL_ISO_LAYOUT or hifi)")
    ap.add_argument("--root", default=None, help="default: the layout's root")
    ap.add_argument("--skani-db", default=None, help="default: the HiFi sketch database in the hifi layout, none (species test NA) in ont")
    ap.add_argument("--species-table", default=None, help="default: the layout's table in hifi, none in ont")
    ap.add_argument("--gather", metavar="DIR")
    a = ap.parse_args()
    if a.layout:
        iso_layout.set_layout(a.layout)
    L = iso_layout.current()
    hifi = L.name == "hifi"
    a.root = a.root or L.root
    a.skani_db = a.skani_db or (SKANI_DB if hifi else None)
    a.species_table = a.species_table or (L.species_table if hifi else None)
    if a.gather:
        gather(a.gather)
    elif a.isolate and a.out:
        screen(a.isolate, a.out, a.threads, a.root, a.skani_db, a.species_table)
    else:
        ap.error("--isolate and --out, or --gather DIR")


if __name__ == "__main__":
    main()
