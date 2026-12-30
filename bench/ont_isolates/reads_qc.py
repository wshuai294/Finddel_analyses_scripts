#!/usr/bin/env python
"""Read QC of the Nanopore runs of ONE public isolate against the isolate's own complete assembly (isolate-pair
benchmark, ONT layout; bench/iso_layout.py `ont`).

Why per run: a sample may hold several ENA runs of different chemistry (old R9.4.1: about 5-8 % error; R10.4.1 sup:
about 1 %) and ENA does not record it. scripts/run_ont_fetch_slurm.sh therefore keeps one file per run
(<ROOT>/<iso>/raw/<run>.fastq.gz); this script measures every run and only the runs named by `--accept` enter the QC
file. NO threshold decides acceptance inside the script.

Steps (one isolate; `reads_qc.py ISO --runs R1,R2 [--accept RUN[,RUN]|all] [--threads 12]`):
 1. per run: `minimap2 -ax lr:hq --secondary=no -Y` on <iso>.asm.rename.fa -> raw/<run>.own.bam (+ .bai), sorted.
 2. per run: raw/<run>.readstats.tsv.gz, one row per read (primary record; every read of the run, mapped or not).
    columns: name, length, mean_q, mapped (0/1), aligned_frac, id_finddel, id_gapcomp, id_sub, matches, mismatches,
    ins_events, ins_bases, del_events, del_bases, indel1_events, hp1_events. Unmapped reads: NA after `mapped`.
      length      read length (bases of the query, soft clips included).
      mean_q      mean base quality as a Phred value from the mean ERROR PROBABILITY: -10 log10(mean(10^(-Q/10))), not the
                  mean of the Q characters.
      aligned_frac  query bases of the primary alignment (M + I) / read length.
      id_finddel  finddel.signals.read_identity(record): (columns - mismatches - small indel bases) / columns with
                  columns = M + I + D of the alignment's I / D operations < 50 bp and the operations >= 50 bp (the InDel
                  events themselves) out of numerator and denominator. The pipeline's own number (called, not re-implemented).
      id_gapcomp  gap-compressed identity: matches / (matches + mismatches + insertion events + deletion events), each
                  gap counts as ONE difference.
      id_sub      substitution-only identity: matches / (matches + mismatches).
      mismatches  NM - inserted bases - deleted bases (minimap2 writes M, not =/X); matches = M columns - mismatches.
      indel1_events  insertion + deletion events of length 1; hp1_events = those lying in a homopolymer run of >= 4
                  bases of the REFERENCE: a 1 bp deletion of reference base p when the run of identical reference bases
                  containing p is >= 4; a 1 bp insertion of base b when the reference bases equal to b that are
                  contiguous with the insertion point (left and right of it) number >= 4.
 3. <iso>/reads_qc.tsv, one row per run: n_reads, bases, N50, median length, median Q (median of mean_q), ratio, mapped
    base fraction, per identity median / p10 / mode (0.001 bins, bin centre; mapped reads >= 1 kb), hp share of the indel
    events (sum hp1_events / sum (ins_events + del_events), mapped reads >= 1 kb) and chromosome depth.
      ratio = primary-mapped reads / reads of the run (the PacBio <iso>.align.count.csv definition: map_read_count =
      samtools view -c -F 0x904 of the isolate's BAM, raw_read_count = reads of the qc fastq, ratio = their quotient; for
      the PacBio files the two counts differ from a re-count by <= 1 read).
      chrom_depth = (reference span of every non-secondary alignment record on the chromosome contig, `chrom` of
      isolates_public.tsv) / its length.
 4. only with `--accept` (without it the script stops after step 3, measurement only): the QC file
    <iso>/<iso>.ont.qc.fq.gz = reads >= 1,000 bp of the accepted runs, concatenated; <iso>/<iso>.align.bam (+ .bai) = the
    mapped primary and supplementary records of those reads on the own assembly, merged from the per-run BAMs (reads
    are not mapped twice); <iso>/<iso>.align.count.csv (map_read_count, raw_read_count, ratio) over the QC file;
    <iso>/reads_qc.done.
    NO quality filter and NO adapter trimming is applied to the reads: the callers must cope with the reads as published;
    only the 1 kb length cut.
 5. `reads_qc.py --gather` writes <ont_isolates>/reads_qc_all.tsv (every run of every isolate with a reads_qc.tsv, with
    study, isolate, species).
Idempotent per step (an existing BAM / readstats file of a run is reused unless --force); reads_qc.done stops step 4.
All positions are 1-based where reported (none are reported here).
"""
from __future__ import annotations

import argparse
import glob
import gzip
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import pysam

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, REPO)
from finddel.signals import read_identity as finddel_read_identity  # noqa: E402

FINDDEL = "/groups/banfield/projects/multienv/findel"
OROOT = f"{FINDDEL}/ont_isolates"
ROOT = f"{OROOT}/iso"
TABLE = f"{OROOT}/isolates_public.tsv"
BIN_DIR = "/home/shuaiw/miniconda3/envs/finddel/bin"
SEQKIT = "/shared/software/bin/seqkit"
MIN_LEN = 1000
CHUNK = 1_000_000
HP_MIN = 4
_REF: dict = {}
_ASM: str | None = None

COLS = ["name", "length", "mean_q", "mapped", "aligned_frac", "id_finddel", "id_gapcomp", "id_sub", "matches",
        "mismatches", "ins_events", "ins_bases", "del_events", "del_bases", "indel1_events", "hp1_events"]


def mean_phred(qual) -> float:
    """Phred value of the mean error probability."""
    if qual is None or len(qual) == 0:
        return float("nan")
    q = np.asarray(qual, dtype=np.float64)
    return float(-10.0 * np.log10(np.mean(10.0 ** (-q / 10.0))))


def run_len(seq: str, i: int, step: int) -> int:
    """Length of the run of seq[i]'s base from position i in direction step (including i)."""
    b = seq[i]
    n, j = 0, i
    while 0 <= j < len(seq) and seq[j] == b:
        n += 1
        j += step
    return n


def read_row(r: pysam.AlignedSegment, ref: str | None) -> tuple:
    """One readstats row of a primary record (see the module docstring)."""
    qual = r.query_qualities
    seq_len = r.query_length if not r.is_unmapped else len(r.query_sequence or "")
    base = (r.query_name, seq_len, round(mean_phred(qual), 3), 0 if r.is_unmapped else 1)
    if r.is_unmapped or not r.cigartuples:
        return base + (None,) * (len(COLS) - 4)
    m = ib = db = ie = de = hp = one = 0
    rpos, qpos = r.reference_start, 0
    seq = r.query_sequence
    for op, n in r.cigartuples:
        if op in (0, 7, 8):          # M = X
            m += n; rpos += n; qpos += n
        elif op == 1:                # I
            ie += 1; ib += n
            if n == 1 and ref is not None:
                one += 1
                b = seq[qpos]
                left = run_len(ref, rpos - 1, -1) if rpos - 1 >= 0 and ref[rpos - 1] == b else 0
                right = run_len(ref, rpos, 1) if rpos < len(ref) and ref[rpos] == b else 0
                hp += (left + right) >= HP_MIN
            qpos += n
        elif op == 2:                # D
            de += 1; db += n
            if n == 1 and ref is not None:
                one += 1
                hp += (run_len(ref, rpos, 1) + run_len(ref, rpos, -1) - 1) >= HP_MIN
            rpos += n
        elif op == 4:                # S
            qpos += n
    nm = r.get_tag("NM") if r.has_tag("NM") else None
    if nm is None:
        return base + (r.query_alignment_length / seq_len, None, None, None, None, None, ie, ib, de, db, one, hp)
    mism = max(nm - ib - db, 0)
    match = m - mism
    idf = finddel_read_identity(r)
    gc = match / (match + mism + ie + de) if (match + mism + ie + de) else None
    sub = match / (match + mism) if (match + mism) else None
    aligned = (m + ib) / seq_len
    return base + (round(aligned, 5), idf, None if gc is None else round(gc, 5), None if sub is None else round(sub, 5),
                   match, mism, ie, ib, de, db, one, hp)


def _worker(task):
    bam, contig, start, end, count_depth = task
    ref = _REF.get(contig)
    if ref is None:
        ref = pysam.FastaFile(_ASM).fetch(contig).upper()
        _REF.clear()
        _REF[contig] = ref
    rows, span = [], 0
    with pysam.AlignmentFile(bam, "rb") as af:
        for r in af.fetch(contig, start, end):
            if r.reference_start < start or r.is_secondary:
                continue
            if count_depth:
                span += r.reference_end - r.reference_start
            if r.is_supplementary:
                continue
            rows.append(read_row(r, ref))
    return rows, span


def readstats(bam: str, asm: str, chrom: str, threads: int, out: str) -> tuple[pd.DataFrame, int]:
    """Readstats table of one run BAM (written to `out`) and the reference span on `chrom`."""
    global _ASM
    _ASM = asm
    with pysam.AlignmentFile(bam, "rb") as af:
        refs = list(zip(af.references, af.lengths))
        unm = [read_row(r, None) for r in af.fetch("*") if not r.is_secondary and not r.is_supplementary]
    tasks = [(bam, c, s, min(s + CHUNK, L), c == chrom) for c, L in refs for s in range(0, L, CHUNK)]
    rows, span = list(unm), 0
    with ProcessPoolExecutor(threads) as ex:
        for rr, sp in ex.map(_worker, tasks):
            rows += rr
            span += sp
    d = pd.DataFrame(rows, columns=COLS)
    d.to_csv(out + ".tmp", sep="\t", index=False, compression="gzip")
    os.replace(out + ".tmp", out)
    return d, span


def n50(x: np.ndarray) -> int:
    x = np.sort(x)[::-1]
    return int(x[np.searchsorted(np.cumsum(x), x.sum() / 2)]) if len(x) else 0


def mode_of(v: np.ndarray, bin_: float = 0.001) -> float:
    if len(v) == 0:
        return float("nan")
    h = np.bincount(np.clip((v / bin_).astype(int), 0, int(round(1 / bin_)) - 1), minlength=int(round(1 / bin_)))
    return round((int(np.argmax(h)) + 0.5) * bin_, 4)


def summary_row(run: str, d: pd.DataFrame, span: int, chrom_len: int) -> dict:
    n = len(d)
    bases = int(d.length.sum())
    mp = d[d["mapped"] == 1]
    row = dict(run=run, n_reads=n, bases=bases, n50=n50(d.length.values), median_len=float(d.length.median()),
               median_q=round(float(d.mean_q.median()), 2), ratio=round(len(mp) / max(n, 1), 5),
               mapped_base_frac=round(float((mp.aligned_frac * mp.length).sum() / max(bases, 1)), 5))
    ge = mp[mp.length >= MIN_LEN]
    for k in ("id_finddel", "id_gapcomp", "id_sub"):
        v = ge[k].dropna().values.astype(float)
        row[f"{k}_median"] = round(float(np.median(v)), 5) if len(v) else float("nan")
        row[f"{k}_p10"] = round(float(np.percentile(v, 10)), 5) if len(v) else float("nan")
        row[f"{k}_mode"] = mode_of(v)
    ev = (ge.ins_events + ge.del_events).sum()
    row["hp_share_indel"] = round(float(ge.hp1_events.sum() / ev), 5) if ev else float("nan")
    row["hp_share_indel1"] = round(float(ge.hp1_events.sum() / ge.indel1_events.sum()), 5) if ge.indel1_events.sum() else float("nan")
    row["n_reads_ge1kb_mapped"] = len(ge)
    row["chrom_depth"] = round(span / chrom_len, 2)
    return row


def sh(cmd: str) -> None:
    subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)


def map_run(fq: str, asm: str, bam: str, threads: int) -> None:
    mm = f"{BIN_DIR}/minimap2"
    tmp = bam + ".sorttmp"
    sh(f"{mm} -ax lr:hq --secondary=no -Y -t {threads} {asm} {fq} | {BIN_DIR}/samtools sort -@ 4 -T {tmp} -o {bam}.tmp - "
       f"&& mv {bam}.tmp {bam} && {BIN_DIR}/samtools index -@ 4 {bam}")


def count_fq(fq: str) -> int:
    o = subprocess.run([SEQKIT, "stats", "-T", fq], capture_output=True, text=True, check=True).stdout.split("\n")[1].split("\t")
    return int(o[3])


def accept_step(iso: str, runs: list, accepted: list, threads: int, root: str) -> None:
    d = os.path.join(root, iso)
    raw = os.path.join(d, "raw")
    qc = os.path.join(d, f"{iso}.ont.qc.fq.gz")
    bam = os.path.join(d, f"{iso}.align.bam")
    parts = []
    for r in accepted:
        p = os.path.join(raw, f"{r}.ge1kb.fq.gz")
        sh(f"{SEQKIT} seq -m {MIN_LEN} -j {threads} {raw}/{r}.fastq.gz -o {p}")
        parts.append(p)
    sh(f"cat {' '.join(parts)} > {qc}.tmp && mv {qc}.tmp {qc}")
    for p in parts:
        os.remove(p)
    flt = []
    for r in accepted:
        f = os.path.join(raw, f"{r}.ge1kb.bam")
        sh(f"{BIN_DIR}/samtools view -@ {threads} -b -F 4 -e 'qlen>={MIN_LEN}' -o {f} {raw}/{r}.own.bam")
        flt.append(f)
    if len(flt) == 1:
        shutil.move(flt[0], bam + ".tmp")
    else:
        sh(f"{BIN_DIR}/samtools merge -@ {threads} -f {bam}.tmp {' '.join(flt)}")
        for f in flt:
            os.remove(f)
    os.replace(bam + ".tmp", bam)
    sh(f"{BIN_DIR}/samtools index -@ {threads} {bam}")
    nmap = int(subprocess.run([f"{BIN_DIR}/samtools", "view", "-c", "-F", "0x904", bam], capture_output=True, text=True, check=True).stdout)
    nraw = count_fq(qc)
    with open(os.path.join(d, f"{iso}.align.count.csv"), "w") as fh:
        fh.write(f"map_read_count,raw_read_count,ratio\n{nmap},{nraw},{nmap / nraw}\n")
    with open(os.path.join(d, "reads_qc.done"), "w") as fh:
        fh.write(f"accepted {','.join(accepted)} of {','.join(runs)} {time.strftime('%F %T')}\n")


def gather(root: str = ROOT) -> None:
    tab = pd.read_csv(TABLE, sep="\t").set_index("isolate")
    out = []
    for f in sorted(glob.glob(os.path.join(root, "*", "reads_qc.tsv"))):
        iso = os.path.basename(os.path.dirname(f))
        d = pd.read_csv(f, sep="\t")
        d.insert(0, "isolate", iso)
        d.insert(0, "study", tab.study.get(iso, "NA"))
        d.insert(3, "species", tab.species.get(iso, "NA"))
        out.append(d)
    if not out:
        sys.exit("no reads_qc.tsv found")
    o = pd.concat(out, ignore_index=True)
    o.to_csv(os.path.join(OROOT, "reads_qc_all.tsv"), sep="\t", index=False)
    print(f"{len(o)} runs of {o.isolate.nunique()} isolates -> {OROOT}/reads_qc_all.tsv")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("isolate", nargs="?")
    ap.add_argument("--runs", help="comma / semicolon separated ENA runs (default: every raw/*.fastq.gz)")
    ap.add_argument("--accept", help="RUN[,RUN...] or `all`: runs that enter the QC file (absent: measurement only)")
    ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 4)))
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--force", action="store_true", help="redo mapping and readstats of the runs")
    ap.add_argument("--gather", action="store_true")
    a = ap.parse_args()
    if a.gather:
        gather(a.root)
        return
    if not a.isolate:
        ap.error("isolate (or --gather)")
    iso, d = a.isolate, os.path.join(a.root, a.isolate)
    raw = os.path.join(d, "raw")
    asm = os.path.join(d, f"{iso}.asm.rename.fa")
    if os.path.exists(os.path.join(d, "reads_qc.done")) and not a.force:
        print("already done (reads_qc.done)")
        return
    tab = pd.read_csv(TABLE, sep="\t").set_index("isolate")
    chrom, chrom_len = tab.loc[iso, "chrom"], int(tab.loc[iso, "chrom_len"])
    runs = (a.runs.replace(";", ",").split(",") if a.runs else
            sorted(os.path.basename(f)[:-9] for f in glob.glob(os.path.join(raw, "*.fastq.gz")) if ".ge1kb." not in f))
    accepted = runs if a.accept == "all" else (a.accept.split(",") if a.accept else [])
    bad = [r for r in accepted if r not in runs]
    if bad:
        sys.exit(f"--accept names runs not in the list: {bad}")
    rows = []
    for r in runs:
        t0 = time.time()
        bam, rs = os.path.join(raw, f"{r}.own.bam"), os.path.join(raw, f"{r}.readstats.tsv.gz")
        if a.force or not os.path.exists(bam + ".bai"):
            map_run(os.path.join(raw, f"{r}.fastq.gz"), asm, bam, a.threads)
        print(f"{r}: mapped {time.time() - t0:.0f} s", flush=True)
        if a.force or not os.path.exists(rs):
            dd, span = readstats(bam, asm, chrom, a.threads, rs)
            with open(rs + ".span", "w") as fh:
                fh.write(str(span))
        else:
            dd, span = pd.read_csv(rs, sep="\t"), int(open(rs + ".span").read())
        rows.append(summary_row(r, dd, span, chrom_len))
        print(f"{r}: readstats {time.time() - t0:.0f} s total", flush=True)
    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(d, "reads_qc.tsv"), sep="\t", index=False)
    print(s.T.to_string())
    if accepted:
        accept_step(iso, runs, accepted, a.threads, a.root)
        print("accepted:", ",".join(accepted))


if __name__ == "__main__":
    main()
