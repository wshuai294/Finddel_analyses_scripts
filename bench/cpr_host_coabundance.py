#!/usr/bin/env python
"""CPR host co-abundance in the madison activated-sludge time series (14 metagenomes).

Question: does the abundance of a CPR organism co-vary with Microthrix (which shares the 27.1 kb F1 element with a
Saccharimonadia genome) more than with the other community members, and which genome carries the element per sample.

Sub-commands (all positions 1-based closed in tables and arguments, pysam 0-based values converted once):
  refs        dereplicate the madison genomes (skani, ANI >= 95 and AF >= 50 both ways), reference.fa / species.tsv / .mmi
  map         one sample: minimap2 map-hifi --secondary=no against the reference, depth table, windows, targets BAM
  junctions   occupied / empty site counts of the shared elements from map/*.targets.bam
  stats       abundance matrix, CLR, Spearman of every CPR species with every non-CPR species, rank of Microthrix

Run with the sv_bench python (pandas, scipy, pysam); minimap2 / samtools from the finddel env are put on PATH here.
Output root: /groups/banfield/projects/multienv/findel/cpr_host_coabundance/2026-11-24/
"""
import argparse
import itertools
import os
import subprocess
import sys

import numpy as np
import pandas as pd

ROOT = "/groups/banfield/projects/multienv/findel/cpr_host_coabundance/2026-11-24"
GENOMES = "/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-20/genomes.tsv"
SAMPLE_DIR = "/groups/banfield/projects/multienv/findel/public/sludge_madison"
SKANI = "/shared/software/bin/skani"
FINDDEL_BIN = "/home/shuaiw/miniconda3/envs/finddel/bin"
WIN = 1000
CUTOFFS = (0.95, 0.97, 0.99)
MAIN_CUT = 0.97
MIN_ALN_FRAC = 0.70

# preferred representatives (shared element carriers)
PREFERRED = ["madison_200702a_252_C", "madison_191009a_106_C", "madison_210120a_413_C", "madison_200212a_1370_C"]
MICROTHRIX_REP = "madison_200702a_252_C"
# loci: name, genome (must be a representative), start, end (1-based closed): the F1 element and the 6.6 kb module
LOCI = [
    ("F1_microthrix", "madison_200702a_252_C", 4103077, 4130216),
    ("F1_DAISWL01", "madison_191009a_106_C", 522948, 550087),
    ("F1_CAZWBG01", "madison_210120a_413_C", 440132, 467230),
    ("mod6.6_microthrix", "madison_200702a_252_C", 543761, 550348),
    ("mod6.6_HKSTAS42", "madison_200212a_1370_C", 182190, 188775),
]
FLANK_MIN = 500        # aligned bases required on each side of a junction
FLANK_WIN = 600        # window in which they are counted
END_TOL = 50           # empty site: flanks join within this of the element ends
JUNC_ID = 0.97


def sh(cmd, **kw):
    print("+", cmd, file=sys.stderr, flush=True)
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash", **kw)


def env_path():
    os.environ["PATH"] = FINDDEL_BIN + ":" + os.environ.get("PATH", "")


# ------------------------------------------------------------------------------------------------ refs
def cmd_refs(a):
    env_path()
    out = f"{a.root}/refs"
    os.makedirs(out, exist_ok=True)
    g = pd.read_csv(GENOMES, sep="\t", dtype=str).fillna("")
    g = g[g["sample"].str.startswith("madison_")].reset_index(drop=True)
    g["genome_length"] = g["genome_length"].astype(int)
    assert len(g) > 0
    lst = f"{out}/genome_list.txt"
    open(lst, "w").write("".join(f + "\n" for f in g.genome_fasta))
    sh(f"{SKANI} triangle -l {lst} -t {a.threads} -E --min-af 50 -o {out}/skani_triangle.tsv 2> {out}/skani.log")
    path2id = dict(zip(g.genome_fasta, g.genome_id))
    par = {x: x for x in g.genome_id}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    nlink = 0
    for l in list(open(f"{out}/skani_triangle.tsv"))[1:]:
        f = l.rstrip("\n").split("\t")
        x, y = path2id[f[0]], path2id[f[1]]
        ani, af1, af2 = float(f[2]), float(f[3]), float(f[4])
        if ani >= 95 and af1 >= 50 and af2 >= 50:
            par[find(x)] = find(y)
            nlink += 1
    g["cluster_root"] = [find(x) for x in g.genome_id]
    rows, reps = [], {}
    for root, d in g.groupby("cluster_root", sort=False):
        ids = list(d.genome_id)
        pref = [p for p in PREFERRED if p in ids]
        rep = pref[0] if pref else d.sort_values("genome_length", ascending=False).genome_id.iloc[0]
        r = d[d.genome_id == rep].iloc[0]
        cpr = r.tax_phylum in ("Patescibacteriota", "p__Patescibacteria", "Patescibacteria")
        reps[rep] = r
        rows.append(dict(species=rep, n_members=len(ids), members=",".join(ids), representative=rep,
                         genome_length=int(r.genome_length), tax_phylum=r.tax_phylum, tax_class=r.tax_class,
                         tax_genus=r.tax_genus, tax_species=r.tax_species, taxonomy=r.taxonomy, is_cpr=cpr,
                         contigs_in_fasta=sum(1 for ln in open(r.genome_fasta) if ln[0] == ">")))
    sp = pd.DataFrame(rows).sort_values(["is_cpr", "representative"], ascending=[False, True])
    sp.insert(0, "cluster", range(1, len(sp) + 1))
    sp.to_csv(f"{out}/species.tsv", sep="\t", index=False)
    with open(f"{out}/reference.fa", "w") as fo:
        for rep in sp.representative:
            r = reps[rep]
            n = 0
            for ln in open(r.genome_fasta):
                if ln[0] == ">":
                    n += 1
                    if n > 1:
                        sys.exit(f"{rep}: more than one contig")
                    fo.write(f">{rep}\n")
                else:
                    fo.write(ln)
    sh(f"minimap2 -x map-hifi -t {a.threads} -d {out}/reference.mmi {out}/reference.fa 2> {out}/minimap2_index.log")
    sh(f"samtools faidx {out}/reference.fa")
    print(f"genomes {len(g)} links {nlink} species {len(sp)} CPR {int(sp.is_cpr.sum())} non-CPR {int((~sp.is_cpr).sum())}")
    print("multi-contig representatives:", int((sp.contigs_in_fasta != 1).sum()))
    for p in PREFERRED:
        print(p, "-> representative of", sp[sp.members.str.split(",").apply(lambda m: p in m)].representative.iloc[0])


# ------------------------------------------------------------------------------------------------ map
def _windows_add(arr, s, e):
    """add the overlap (bp) of [s, e) to the 1 kb windows of arr (float array)"""
    w0, w1 = s // WIN, (e - 1) // WIN
    if w0 == w1:
        arr[w0] += e - s
        return
    arr[w0] += (w0 + 1) * WIN - s
    arr[w1] += e - w1 * WIN
    if w1 - w0 > 1:
        arr[w0 + 1:w1] += WIN


def cmd_map(a):
    import pysam
    env_path()
    S = a.sample
    mapdir = a.map_dir or f"{a.root}/map"
    os.makedirs(mapdir, exist_ok=True)
    done = f"{mapdir}/{S}.done"
    if os.path.exists(done):
        print("done already:", S)
        return
    reads = a.reads or f"{SAMPLE_DIR}/{S}/{S}.hifi.qc.HR.fq.gz"
    assert os.path.exists(reads), reads
    bam = f"{mapdir}/{S}.full.bam"
    mmi = f"{a.root}/refs/reference.mmi"
    T = a.threads
    st = max(1, T // 3)
    sh(f"set -o pipefail; minimap2 -ax map-hifi --secondary=no -t {T} {mmi} {reads} 2> {mapdir}/{S}.minimap2.log "
       f"| samtools sort -l 1 -@ {st} -m 2G -T {mapdir}/{S}.sorttmp -o {bam} -")
    sh(f"samtools index -@ {st} {bam}")
    sp = pd.read_csv(f"{a.root}/refs/species.tsv", sep="\t")
    with pysam.AlignmentFile(bam, "rb", threads=st) as bf:
        names, lens = list(bf.references), list(bf.lengths)
        nw = {n: (l + WIN - 1) // WIN for n, l in zip(names, lens)}
        bases = {c: {n: np.zeros(nw[n]) for n in names} for c in CUTOFFS}
        nread = {c: dict.fromkeys(names, 0) for c in CUTOFFS}
        abase = {c: dict.fromkeys(names, 0) for c in CUTOFFS}
        total_reads = total_bases = 0
        for r in bf.fetch(until_eof=True):
            if r.flag & 0x900:
                continue
            total_reads += 1
            total_bases += r.query_length or 0
            if r.flag & 0x4:
                continue
            ql = r.query_length
            if not ql or r.query_alignment_length < MIN_ALN_FRAC * ql:
                continue
            de = r.get_tag("de") if r.has_tag("de") else 1.0
            ident = 1.0 - de
            n = r.reference_name
            for c in CUTOFFS:
                if ident >= c:
                    nread[c][n] += 1
                    abase[c][n] += r.query_alignment_length
                    _windows_add(bases[c][n], r.reference_start, r.reference_end)
    rows, wrows = [], []
    for n, l in zip(names, lens):
        wl = np.full(nw[n], float(WIN))
        wl[-1] = l - (nw[n] - 1) * WIN
        for c in CUTOFFS:
            d = bases[c][n] / wl
            lo, hi = np.percentile(d, 10), np.percentile(d, 90)
            core = d[(d >= lo) & (d <= hi)]
            rows.append(dict(sample=S, genome=n, min_identity=c, n_primary=nread[c][n], aligned_bases=abase[c][n],
                             genome_depth=float(core.mean()), mean_depth_all=float(d.mean()),
                             frac_windows_ge1=float((d >= 1).mean()), total_reads=total_reads,
                             total_bases=total_bases))
        wrows.append(pd.DataFrame({"sample": S, "genome": n, "window_start": np.arange(nw[n]) * WIN + 1,
                                   "window_end": np.minimum(np.arange(1, nw[n] + 1) * WIN, l),
                                   **{f"depth_id{int(c * 100)}": np.round(bases[c][n] / wl, 3) for c in CUTOFFS}}))
    pd.DataFrame(rows).to_csv(f"{mapdir}/{S}.depth.tsv", sep="\t", index=False)
    pd.concat(wrows).to_csv(f"{mapdir}/{S}.windows.tsv.gz", sep="\t", index=False)
    targets = [t for t in PREFERRED if t in names]
    sh(f"samtools view -b -o {mapdir}/{S}.targets.bam {bam} {' '.join(targets)}")
    sh(f"samtools index {mapdir}/{S}.targets.bam")
    if a.keep_cpr:                                    # every CPR representative, for bench/cpr_lsr_timeseries.py
        cpr = [n for n in sp.loc[sp.is_cpr.astype(str) == "True", "representative"] if n in names]
        sh(f"samtools view -b -o {mapdir}/{S}.cpr.bam {bam} {' '.join(cpr)}")
        sh(f"samtools index {mapdir}/{S}.cpr.bam")
    os.remove(bam)
    os.remove(bam + ".bai")
    open(done, "w").write("done\n")
    print(f"{S}: reads {total_reads} bases {total_bases}")


# ------------------------------------------------------------------------------------------------ junctions
def _ovl(blocks, lo, hi):
    return sum(max(0, min(e, hi) - max(s, lo)) for s, e in blocks)


def _qspan(r):
    """query interval of an alignment in read-forward orientation (hard clips counted)"""
    c = r.cigartuples
    qlen = sum(n for op, n in c if op in (0, 1, 4, 5, 7, 8))
    lead = c[0][1] if c[0][0] in (4, 5) else 0
    trail = c[-1][1] if c[-1][0] in (4, 5) else 0
    return (trail, qlen - lead) if r.is_reverse else (lead, qlen - trail)


def _ident(r):
    return 1.0 - r.get_tag("de") if r.has_tag("de") else 0.0


def junctions_for(bam_path, sample, loci, names_in_bam):
    import pysam
    rows = []
    with pysam.AlignmentFile(bam_path, "rb") as bf:
        for name, genome, s1, e1 in loci:
            if genome not in names_in_bam:
                continue
            L, E = s1 - 1, e1  # 0-based half-open element [L, E); flank bases are < L and >= E
            occ_l, occ_r, empty, internal = set(), set(), set(), set()
            per_read = {}
            flank_b = 0
            int_b = 0
            for r in bf.fetch(genome, max(0, L - 6000), E + 6000):
                if r.flag & 0x4:
                    continue
                blocks = r.get_blocks()
                ident = _ident(r)
                if not (r.flag & 0x900) and ident >= JUNC_ID:
                    flank_b += _ovl(blocks, L - 5000, L) + _ovl(blocks, E, E + 5000)
                    int_b += _ovl(blocks, L, E)
                if ident < JUNC_ID:
                    continue
                if r.reference_start >= L and r.reference_end <= E:
                    internal.add(r.query_name)
                    continue
                lf = _ovl(blocks, L - FLANK_WIN, L) >= FLANK_MIN
                rf = _ovl(blocks, E, E + FLANK_WIN) >= FLANK_MIN
                if lf and _ovl(blocks, L, L + FLANK_WIN) >= FLANK_MIN:
                    occ_l.add(r.query_name)
                if rf and _ovl(blocks, E - FLANK_WIN, E) >= FLANK_MIN:
                    occ_r.add(r.query_name)
                # empty site, one alignment: a deletion that joins the flanks
                pos = r.reference_start
                for op, n in r.cigartuples:
                    if op in (0, 7, 8, 3):
                        pos += n
                    elif op == 2:
                        if abs(pos - L) <= END_TOL and abs(pos + n - E) <= END_TOL and lf and rf:
                            empty.add(r.query_name)
                        pos += n
                # candidates for the split-alignment pair test
                if (lf and abs(r.reference_end - L) <= END_TOL) or (rf and abs(r.reference_start - E) <= END_TOL):
                    per_read.setdefault(r.query_name, []).append(
                        (r.is_reverse, r.reference_start, r.reference_end, _qspan(r), blocks))
            for q, al in per_read.items():
                for x, y in itertools.permutations(al, 2):
                    if x[0] != y[0]:
                        continue
                    # x = left-flank alignment ending at the element start, y = right-flank alignment starting at its end
                    if not (abs(x[2] - L) <= END_TOL and _ovl(x[4], L - FLANK_WIN, L) >= FLANK_MIN):
                        continue
                    if not (abs(y[1] - E) <= END_TOL and _ovl(y[4], E, E + FLANK_WIN) >= FLANK_MIN):
                        continue
                    gap = (y[3][0] - x[3][1]) if not x[0] else (x[3][0] - y[3][1])
                    if abs(gap) <= 100:
                        empty.add(q)
            rows.append(dict(sample=sample, locus=name, genome=genome, element_start=s1, element_end=e1,
                             element_len=e1 - s1 + 1, left_occupied=len(occ_l), right_occupied=len(occ_r),
                             empty=len(empty), element_internal_reads=len(internal),
                             element_internal_depth=round(int_b / (E - L), 2),
                             flank_depth=round(flank_b / 10000, 2)))
    return rows


def _samples(a, mapdir):
    if a.samples:
        return a.samples
    return sorted(f[:-5] for f in os.listdir(mapdir) if f.endswith(".done"))


def cmd_junctions(a):
    import pysam
    env_path()
    mapdir = a.map_dir or f"{a.root}/map"
    outdir = a.out_dir or a.root
    sp = pd.read_csv(f"{a.root}/refs/species.tsv", sep="\t")
    reps = set(sp.representative)
    loci = []
    for l in LOCI:
        if l[1] in reps:
            loci.append(l)
        else:
            print(f"locus {l[0]}: {l[1]} is not a representative, skipped", file=sys.stderr)
    rows = []
    for S in _samples(a, mapdir):
        b = f"{mapdir}/{S}.targets.bam"
        with pysam.AlignmentFile(b, "rb") as bf:
            names = set(bf.references)
        rows += junctions_for(b, S, loci, names)
    os.makedirs(outdir, exist_ok=True)
    pd.DataFrame(rows).to_csv(f"{outdir}/junctions.tsv", sep="\t", index=False)
    print(f"junctions.tsv: {len(rows)} rows")


# ------------------------------------------------------------------------------------------------ stats
def cmd_stats(a):
    from scipy.stats import spearmanr
    mapdir = a.map_dir or f"{a.root}/map"
    outdir = a.out_dir or a.root
    os.makedirs(outdir, exist_ok=True)
    sp = pd.read_csv(f"{a.root}/refs/species.tsv", sep="\t").fillna("")
    samples = _samples(a, mapdir)
    d = pd.concat([pd.read_csv(f"{mapdir}/{S}.depth.tsv", sep="\t") for S in samples])
    d = d[np.isclose(d.min_identity, a.identity)]
    gb = d.drop_duplicates("sample").set_index("sample").total_bases / 1e9
    depth = d.pivot(index="genome", columns="sample", values="genome_depth").reindex(sp.representative)[samples]
    ab = depth / gb.reindex(samples).values  # depth per Gb of sample reads
    pc = a.pseudo
    lg = np.log(ab + pc)
    clr = lg - lg.mean(axis=0)
    ab.to_csv(f"{outdir}/abundance_matrix.tsv", sep="\t")
    depth.to_csv(f"{outdir}/depth_matrix.tsv", sep="\t")
    clr.to_csv(f"{outdir}/abundance_clr_matrix.tsv", sep="\t")
    date = {s: s[:len("madison_YYMMDD")] for s in samples}
    ab10 = ab.T.groupby(date).mean().T
    clr10 = clr.T.groupby(date).mean().T
    n14, n10 = len(samples), ab10.shape[1]
    prev = (depth >= 1).sum(axis=1)
    iscpr = dict(zip(sp.representative, sp.is_cpr))
    label = {r.representative: f"{r.tax_genus or r.tax_class or r.tax_phylum} {r.tax_species}".strip()
             for r in sp.itertuples()}

    def rho(x, y):
        if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
            return np.nan
        return float(spearmanr(x, y).statistic)
    cpr = [g for g in sp.representative if iscpr[g]]
    part = [g for g in sp.representative if not iscpr[g]]
    pr = []
    for c in cpr:
        for p in part:
            pr.append(dict(cpr=c, partner=p, cpr_label=label[c], partner_label=label[p], n14=n14, n10=n10,
                           rho14_abundance=rho(ab.loc[c].values, ab.loc[p].values),
                           rho14_clr=rho(clr.loc[c].values, clr.loc[p].values),
                           rho10_abundance=rho(ab10.loc[c].values, ab10.loc[p].values),
                           rho10_clr=rho(clr10.loc[c].values, clr10.loc[p].values),
                           cpr_n_samples_ge1x=int(prev[c]), partner_n_samples_ge1x=int(prev[p]),
                           cpr_low_prevalence=bool(prev[c] < 4), partner_low_prevalence=bool(prev[p] < 4)))
    pr = pd.DataFrame(pr)
    pr.to_csv(f"{outdir}/coabundance_pairs.tsv", sep="\t", index=False)
    rk = []
    for c in cpr:
        row = dict(cpr=c, cpr_label=label[c], n14=n14, n10=n10, cpr_n_samples_ge1x=int(prev[c]),
                   low_prevalence=bool(prev[c] < 4))
        sub = pr[pr.cpr == c]
        for form in ("rho14_abundance", "rho14_clr", "rho10_abundance", "rho10_clr"):
            v = sub.dropna(subset=[form])
            m = v[v.partner == MICROTHRIX_REP]
            row[f"n_partners_{form}"] = len(v)
            if len(m) == 0 or len(v) == 0:
                row.update({f"microthrix_{form}": np.nan, f"rank_{form}": np.nan, f"P_{form}": np.nan,
                            f"min_P_{form}": np.nan, f"best_partner_{form}": "", f"best_rho_{form}": np.nan})
                continue
            rm = float(m[form].iloc[0])
            best = v.loc[v[form].idxmax()]
            row[f"microthrix_{form}"] = rm
            row[f"rank_{form}"] = int((v[form] > rm).sum()) + 1
            row[f"P_{form}"] = float((v[form] >= rm).sum() / len(v))
            row[f"min_P_{form}"] = 1.0 / len(v)
            row[f"best_partner_{form}"] = f"{best.partner} ({best.partner_label})"
            row[f"best_rho_{form}"] = float(best[form])
        rk.append(row)
    pd.DataFrame(rk).to_csv(f"{outdir}/coabundance_rank.tsv", sep="\t", index=False)
    with open(f"{outdir}/stats_notes.txt", "w") as f:
        f.write(f"samples n={n14}, dates n={n10} (replicates a/b averaged); identity cutoff {a.identity}\n"
                f"abundance = genome depth (mean of 1 kb windows between p10 and p90) per Gb of sample reads\n"
                f"CLR pseudo count = {pc:.4g} (depth per Gb, fixed; roughly one read of a 1x genome in 10 Gb); CLR over all {len(sp)} species\n"
                f"10-date forms: replicate-averaged abundance (CLR: replicate-averaged CLR)\n"
                f"empirical P = (partners with rho >= rho of Microthrix) / partners, Microthrix included; "
                f"P cannot go below 1/partners = {1 / max(1, len(part)):.4f}\n"
                f"low_prevalence = depth >= 1 in fewer than 4 samples\n"
                f"no multiple-testing correction; numbers are listed only\n")
    print(f"stats: {len(cpr)} CPR x {len(part)} non-CPR, n={n14}/{n10}, pseudo count {pc:.4g}")


# ------------------------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=ROOT)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("refs")
    p.add_argument("--threads", type=int, default=8)
    p = sub.add_parser("map")
    p.add_argument("--sample", required=True)
    p.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 1)))
    p.add_argument("--reads", help="fastq(.gz) instead of the sample's reads (test)")
    p.add_argument("--map-dir", help="output folder instead of <root>/map (test)")
    p.add_argument("--keep-cpr", action="store_true", help="also keep <sample>.cpr.bam = the reads of every CPR representative")
    for n in ("junctions", "stats"):
        p = sub.add_parser(n)
        p.add_argument("--map-dir")
        p.add_argument("--out-dir")
        p.add_argument("--samples", nargs="*")
        if n == "stats":
            p.add_argument("--identity", type=float, default=MAIN_CUT)
            p.add_argument("--pseudo", type=float, default=0.01, help="CLR pseudo count (depth per Gb)")
    a = ap.parse_args()
    {"refs": cmd_refs, "map": cmd_map, "junctions": cmd_junctions, "stats": cmd_stats}[a.cmd](a)


if __name__ == "__main__":
    main()
