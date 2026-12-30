"""Phage-satellite screen, step 6: helper and activity evidence for every satellite call (plan 2026-11-09).
Confirmatory only, never required (rubric 4): absence is "not found", not a negative.

For every row of calls.tsv whose call starts with "satellite" (the unproven tier included):
  att site      the longest exact direct repeat (<= 60 bp, >= 8 bp) between the element's first bases and the
                reference right after the element (DEL: ref[end+1..]; INS / REP: ref after POS) and between the
                reference before the element and the element's last bases: the attL / attR repeat of an integrase
                element. Needs the genome FASTA (batch run.tsv ref_fa; susan_nc / susan2_nc / curated genomes
                from their run folders); empty when none is known (run2 legacy).
  tRNA          tRNAscan-SE on element +- 1 kb flank: a tRNA at a boundary is the classic PICI / PICJI att site.
  circle reads  probe = last 2 kb + first 2 kb of the element (the excised circle's junction); reads = the BAM reads
                within 3 kb of the site plus the site's recruited reads (<gid>.extended.recruited.fa, tag sites=);
                minimap2 map-hifi; a read is a circle read when one alignment covers probe 1,500..2,500 (the
                junction +- 500 bp) at >= 0.95 identity. Counts and read names are reported; depth is never used.
  helper phage  (a) geNomad proviruses of the carrier genome: the run's annotate output holds only the element, so
                `genomad end-to-end` runs on the whole genome once per carrier (genomad/<gid>/); the nearest provirus
                to the element and its distance; (b) free phages of the same sample: batch/phage/manifest.tsv rows of
                that sample with length (a jumbo phage > 200 kb is the PICJI-type helper candidate).
Outputs: <root>/evidence.tsv (one row per element) and <root>/evidence/<element>/ (probe, reads, PAF, tRNA).
usage: python bench/satellite_screen/helper_evidence.py [--root DIR] [--skip-genomad] [--threads 8]   (env finddel)
"""
import argparse, collections, csv, glob, os, re, subprocess, sys
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf

DEFAULT_ROOT = "/groups/banfield/projects/multienv/findel/satellites/2026-11-09"
DEFAULT_CALLS = "satellite,satellite_helper_composite,satellite_with_cargo,satellite_like_unproven"


def parse_args(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=DEFAULT_ROOT)
    ap.add_argument("--skip-genomad", action="store_true")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--calls", default=DEFAULT_CALLS)
    return ap.parse_args(argv)


# the functions below read the settings from `a` and `S`; a script that imports this module (phage_inside_screen.py)
# sets them with configure(), the command line sets them in the __main__ block
a = argparse.Namespace(root=DEFAULT_ROOT, skip_genomad=True, threads=8, calls=DEFAULT_CALLS)
S = DEFAULT_ROOT


def configure(root=DEFAULT_ROOT, threads=8, skip_genomad=True):
    global a, S
    a = argparse.Namespace(root=root, skip_genomad=skip_genomad, threads=threads, calls=DEFAULT_CALLS)
    S = root
R = "/groups/banfield/projects/multienv/findel"
BATCH = f"{R}/batch/runs/2026-11-05_a2a5675"
MINIMAP = "minimap2"; SAMTOOLS = "samtools"; TRNASCAN = "/shared/software/bin/tRNAscan-SE"
GENOMAD = "/shared/software/bin/genomad"; GENOMAD_DB = "/shared/db/genomad/latest/db"


def read_fasta(path):
    seqs, k = {}, None
    for line in open(path):
        if line[0] == ">":
            k = line[1:].split()[0]; seqs[k] = []
        else:
            seqs[k].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def genome_of(row):
    """(genome FASTA, BAM, recruited.fa, contig name) of the element's carrier, or Nones."""
    s, gid = row["set"], row["genome_id"]
    if s in ("CPR", "DPANN", "human"):
        d = f"{BATCH}/{s}/{gid}"
        ref = None
        for r in csv.DictReader(open(f"{d}/run.tsv"), delimiter="\t"):
            ref = r["ref_fa"]; bam = r.get("bam", ""); break
        return ref, (bam if bam and os.path.exists(bam) else f"{R}/batch/{s}/genomes/{gid}/{gid}.nc.bam"), \
            f"{d}/{gid}.extended.recruited.fa"
    if s == "phage":
        d = f"{R}/batch/runs/2026-11-06_a900177/phage/{gid}"
        for r in csv.DictReader(open(f"{d}/run.tsv"), delimiter="\t"):
            return r["ref_fa"], r.get("bam", ""), f"{d}/{gid}.extended.recruited.fa"
    if s in ("susan_nc", "susan2_nc"):
        # the reference is the whole CoronaMine assembly (VCF ##reference); the carrier contig is cut out once into
        # <root>/genomad/<gid>/<gid>.fa for geNomad and the att test; the BAM is the sample-wide one-genome BAM
        base = f"{R}/results/susan_nc/circular/{gid}" if s == "susan_nc" else f"{R}/results/susan2_nc/targets/{gid}"
        vcf = find_vcf(f"{base}/{gid}")
        asm = next((l.split("=", 1)[1].strip() for l in open(vcf) if l.startswith("##reference=")), None) if os.path.exists(vcf) else None
        ref = f"{S}/genomad/{gid}/{gid}.fa"
        if asm and os.path.exists(asm) and not os.path.exists(ref):
            os.makedirs(os.path.dirname(ref), exist_ok=True)
            subprocess.run(f"{SAMTOOLS} faidx {asm} {row['contig']} > {ref} && {SAMTOOLS} faidx {ref}", shell=True)
        bam = next(iter(glob.glob(f"{base}/*.bam") + glob.glob(f"{os.path.dirname(os.path.dirname(base))}/*.nc.bam")), None)
        return (ref if os.path.exists(ref) else None), bam, f"{base}/{gid}.extended.recruited.fa"
    if s.startswith("curated"):
        # genomes.tsv maps Sacchari_x to its FASTA; the sample folders carry the _MG_PACBIO suffix the record ids drop
        ref = next((r["fasta"] for r in csv.DictReader(open(f"{R}/curated_cpr/genomes.tsv"), delimiter="\t") if r["genome_id"] == gid), None)
        smp = row["sample"] if os.path.isdir(f"{R}/curated_cpr/bams/{gid}/{row['sample']}") else row["sample"] + "_MG_PACBIO"
        bam = f"{R}/curated_cpr/bams/{gid}/{smp}/{gid}.nc.bam"
        tag = "2026-11-06_50c1fe7_xs" if s == "curated_xs" else "2026-11-07_ms1"
        rec = f"{R}/curated_cpr/runs/{tag}/{gid}/{smp}/{smp}.extended.recruited.fa"
        return (ref if ref and os.path.exists(ref) else None), (bam if os.path.exists(bam) else None), rec
    return None, None, None


def longest_direct_repeat(x, y, maxk=60, mink=8):
    """longest k with x[:k] == y[:k]."""
    k = 0
    while k < min(len(x), len(y), maxk) and x[k] == y[k]:
        k += 1
    return k if k >= mink else 0


def att_repeats(seq, ref, contig, pos, end, svtype, mink=8):
    """direct repeat between the element start and the reference right of it, and between the reference left of it
    and the element end (DEL: element = ref[pos+1..end]; INS / REP: inserted after POS, REP replaces pos+1..end).
    mink = the shortest repeat reported (8 = the att test; 2 lets a caller read a target-site duplication)."""
    import pysam
    fa = pysam.FastaFile(ref)
    L = fa.get_reference_length(contig)
    if svtype == "DEL":
        right = fa.fetch(contig, end, min(L, end + 60))            # ref after the element
        left = fa.fetch(contig, max(0, pos - 60), pos)              # ref before it (POS is the anchor base)
    else:
        right = fa.fetch(contig, end if svtype == "REP" else pos, min(L, (end if svtype == "REP" else pos) + 60))
        left = fa.fetch(contig, max(0, pos - 60), pos)
    k1 = longest_direct_repeat(seq.upper(), right.upper(), mink=mink)        # element start == right flank: attR copy
    k2 = longest_direct_repeat(seq[::-1].upper(), left[::-1].upper(), mink=mink)  # element end == left flank
    return k1, k2


def trna_scan(seq, outdir):
    p = f"{outdir}/trna.fa"; o = f"{outdir}/trna.out"
    open(p, "w").write(f">el\n{seq}\n")
    if not os.path.exists(o):
        subprocess.run(f"{TRNASCAN} -B -q -b {o} {p} > /dev/null 2>&1 || {TRNASCAN} -G -q -b {o} {p} > /dev/null 2>&1", shell=True)
    hits = []
    if os.path.exists(o):
        for line in open(o):
            f = line.split("\t")
            if len(f) > 5 and f[0].strip() == "el":
                # -b writes BED: name = el.tRNA2-LeuTAA, column 5 = score x 10 (it was printed as the type until
                # 2026-11-12; the evidence.tsv of 2026-11-09 carries that score in trna_at_edge)
                hits.append((int(f[1]), int(f[2]), f"{f[3].rsplit('-', 1)[-1]}({int(f[4]) / 10:g})"))
    return hits


def circle_reads(seq, row, bam, recruited, outdir, margin=500, k=None, need_left=None, need_right=None):
    """reads spanning the element's circular junction (last 2 kb + first 2 kb). margin = the bases a read must cover
    on each side of the junction (500; a caller with elements shorter than 2 kb passes a smaller one). An element
    whose end repeats a flank (direct repeat r) has a circle junction that equals the reference junction over r
    bases: such a caller passes need_left / need_right = r + margin (and a probe half-length k that holds them), so
    a read counts only when it crosses the whole repeat (phage_inside_screen.py, 2026-11-12)."""
    k = k or min(2000, len(seq) // 2)
    need_left, need_right = need_left or margin, need_right or margin
    probe = seq[-k:] + seq[:k]
    open(f"{outdir}/probe.fa", "w").write(f">circle_junction k={k}\n{probe}\n")
    reads = f"{outdir}/reads.fa"
    n_src = 0
    with open(reads, "w") as fh:
        if bam and os.path.exists(bam):
            pos, end = int(row["pos"]), int(row["end"])
            lo, hi = max(1, pos - 3000), end + 3000
            out = subprocess.run(f"{SAMTOOLS} view -F 0x904 {bam} {row['contig']}:{lo}-{hi} | cut -f1,10", shell=True,
                                 capture_output=True, text=True).stdout
            seen = set()
            for line in out.splitlines():
                nm, sq = line.split("\t")
                if nm not in seen:
                    seen.add(nm); fh.write(f">{nm}\n{sq}\n"); n_src += 1
        if recruited and os.path.exists(recruited):
            site = f"{row['contig']}:{row['pos']}-"
            keep = False
            for line in open(recruited):
                if line[0] == ">":
                    keep = site in line
                    if keep:
                        fh.write(line.split()[0] + "\n"); n_src += 1
                elif keep:
                    fh.write(line)
    if n_src == 0:
        return 0, 0, ""
    paf = f"{outdir}/reads_vs_probe.paf"
    subprocess.run(f"{MINIMAP} -x map-hifi -c -t {a.threads} {outdir}/probe.fa {reads} > {paf} 2> /dev/null", shell=True)
    spanning = set()
    for line in open(paf):
        f = line.split("\t")
        ts, te, match, blen = int(f[7]), int(f[8]), int(f[9]), int(f[10])
        if ts <= k - need_left and te >= k + need_right and blen and match / blen >= 0.95:
            spanning.add(f[0])
    return n_src, len(spanning), ";".join(sorted(spanning)[:20])


def genomad_proviruses(ref, gid, outdir):
    """geNomad proviruses of the whole carrier genome (once per genome)."""
    g = f"{S}/genomad/{gid}"
    os.makedirs(g, exist_ok=True)
    stem = os.path.basename(ref).rsplit(".", 1)[0]
    tsv = f"{g}/{stem}_find_proviruses/{stem}_provirus.tsv"
    if not os.path.exists(tsv) and not a.skip_genomad:
        subprocess.run(f"SINGULARITYENV_PREPEND_PATH=/opt/conda/bin APPTAINERENV_PREPEND_PATH=/opt/conda/bin {GENOMAD} end-to-end --cleanup --threads {a.threads} {ref} {g} {GENOMAD_DB} > {g}/genomad.log 2>&1", shell=True)
    pro = []
    if os.path.exists(tsv):
        for r in csv.DictReader(open(tsv), delimiter="\t"):
            pro.append((r["source_seq"], int(r["start"]), int(r["end"]), r.get("taxonomy", ""), r.get("length", "")))
    return pro


def sample_phages(sample):
    p = f"{R}/batch/phage/manifest.tsv"
    if not sample or not os.path.exists(p):
        return []
    return [(r["genome_id"], int(r["length"])) for r in csv.DictReader(open(p), delimiter="\t") if r["sample"] == sample]


def main():
    want = set(a.calls.split(","))
    rows = [r for r in csv.DictReader(open(f"{S}/calls.tsv"), delimiter="\t") if r["call"] in want]
    seqs = read_fasta(f"{S}/elements/elements.fna")
    out = []
    for r in rows:
        eid = r["element"]; seq = seqs[eid]
        d = f"{S}/evidence/{eid}"; os.makedirs(d, exist_ok=True)
        ref, bam, rec = genome_of(r)
        pos = int(r["pos"])
        end = int(r["end"]) if r.get("end") else (pos + int(r["size"]) if r["svtype"] == "DEL" else pos)
        r["end"] = str(end)
        att = ("", "")
        if ref and os.path.exists(ref):
            try:
                att = att_repeats(seq, ref, r["contig"], pos, end, r["svtype"])
            except Exception as e:  # a contig name the genome FASTA does not carry (legacy sets)
                att = ("", f"err:{e}")
        trna = trna_scan(seq, d)
        trna_edge = [t for t in trna if min(t[0], t[1]) <= 1500 or max(t[0], t[1]) >= len(seq) - 1500]
        n_src, n_circ, names = circle_reads(seq, r, bam, rec, d)
        pro, near = [], ""
        if ref and os.path.exists(ref) and r["set"] in ("CPR", "DPANN", "human", "curated_xs", "curated_own", "susan_nc", "susan2_nc"):
            pro = genomad_proviruses(ref, r["genome_id"] or os.path.basename(ref), d)
            # distance 0 = the provirus call overlaps the element (geNomad sees a satellite or a composite as a provirus)
            cand = [(0 if (s <= end and e >= pos) else min(abs(s - end), abs(e - pos)), s, e, ln)
                    for c, s, e, tax, ln in pro if c == r["contig"]]
            if cand:
                dmin, s, e, ln = min(cand)
                if dmin == 0:
                    inside = min(e, end) - max(s, pos) + 1
                    near = f"{s}-{e} ({ln} bp) overlaps the element ({inside} bp of {end - pos} inside)"
                else:
                    near = f"{s}-{e} ({ln} bp) at {dmin} bp"
        ph = sample_phages(r["sample"])
        jumbo = [p for p in ph if p[1] > 200000]
        out.append(dict(element=eid, set=r["set"], genome_id=r["genome_id"], sample=r["sample"], sv_id=r["sv_id"],
                        call=r["call"], family=r["family"], size=r["size"],
                        att_repeat_start_vs_right=att[0], att_repeat_left_vs_end=att[1],
                        trna_in_element=len(trna), trna_at_edge=";".join(f"{s}-{e}:{t}" for s, e, t in trna_edge),
                        reads_tested=n_src, circle_reads=n_circ, circle_read_names=names,
                        proviruses_in_genome=len(pro), nearest_provirus=near,
                        sample_phages=len(ph), sample_jumbo_phages=";".join(f"{g}:{l}" for g, l in jumbo)))
        print(eid, r["set"], r["genome_id"], r["sv_id"], r["call"], r["family"], "att", att, "tRNA", len(trna), "circle",
              f"{n_circ}/{n_src}", "provirus", near or "-", "jumbo", len(jumbo), file=sys.stderr, flush=True)
    cols = list(out[0].keys())
    with open(f"{S}/evidence.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in out:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"{len(out)} elements written to {S}/evidence.tsv")


if __name__ == "__main__":
    a = parse_args()
    S = a.root
    main()
