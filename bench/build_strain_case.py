#!/usr/bin/env python
"""Build one MIXTURE of the strain-diversity set (strain_v1) and its CASE directories (plan
~/.claude/plans/susan2-sprightly-bee.md, steps 2-3; shuai 2026-10-10).

A mixture is (species, bin set, r, background 0|1, seed). Everything is REAL HiFi reads of the batch2 isolates
(manifests of bench/select_strain_sets.py); the only synthetic parts are the spiked junctions of
bench/simulate_spikein.py and the mixing proportions.

Host. A --win-len window of the host isolate's chromosome starting at --win-start (away from the origin), N-free,
written as contig `host_win`. Host reads = the isolate's PRIMARY reads (align.bam, -F 0x900) overlapping the
window, full sequences, subsampled to --host-depth by a seeded hash of the read name, remapped to host_win with
minimap2 map-hifi -Y --MD. A read that runs past the window keeps its overhang as a soft clip (an artificial contig
end, like the 1 Mb fragments of the stress sets; the --af 0 arm carries the same ends).

Events. bench/simulate_spikein.py on that window BAM (AF --af, its default event list INS 3 / 8 / 20 / 40 kb +
DEL 2 / 8 / 20 kb), unchanged: --ref = host_win + the donor chromosomes, --donor-bam = one BAM merging the donor
isolates' primaries on their chromosomes (samtools merge unions the @SQ dictionaries; the spike-in fetches each
donor by contig name, so a merged BAM is all it needs), --donors = the NOVEL donor's chromosome (NOVEL_DONOR: a
species in no mixture of this host, sau <- Salmonella enterica, kpn <- Mammaliicoccus sciuri, so it stays novel at
bg 1) and, when the mixture has a relative, the chromosome of its FIRST relative (one INS donor the relative carries
at its own locus: in F2 / F3 its sequence is assembled on another reference contig). truth.tsv donor_in_mixture
tells the two apart. No --ref-contigs: the spike-in writes [host] + --ref-contigs, so passing host_win there writes it twice;
its uniqueness test runs against host_win alone (a relative segment is "novel" when the window holds no copy of it;
its homolog may lie in the host chromosome outside the window, which no host read of the mixture covers).
The --af 0 arm (spike_af0/) is the same host read set unedited.

Relatives. For each bin of the set, the isolate of rank = seed (the manifest orders a bin by chromosome depth), rank
1 when the bin holds a single isolate; an empty bin is an error, never faked (`mix` = B2 + B3 + B4 keeps the bins
the species has). README.tsv records the read identity of the host's window reads on host_win and of a 2,000-read
sample of each relative's reads on its own assembly (median, p25, fraction below 0.995): the sau host's own reads
sit at the analysis bar (22 % below 0.995), a property of the data, not of the strain. Whole-genome reads from
<iso>.hifi.qc.fq.gz subsampled by FRACTION r x host_depth / chrom_depth with a hash of (role, isolate, seed, name):
the draws for r = 0.3 / 1 / 3 are nested subsets of one permutation (paired across r). Names prefixed `rel<k>_`.
Background (--bg 1): the manifest's five bg isolates at --bg-depth (10x) each, prefixed `bg<k>_`. Any relative / bg
read the spike-in used as donor material (carriers.tsv `read` and `sources`) is dropped from its pool: its bases
are in the host's carriers already. Host reads (the spike-in's reads.fq: edited carriers, untouched reads and the
donor reads it generated) are prefixed `host_`.

Outputs in <outroot>/mix_<sp>_<bins>_r<r>_bg<b>_s<seed>/:
  host_win.fa(.fai)    F1 reference (the window alone)
  ref_f2.fa(.fai)      F2: host_win + every relative's whole assembly + (bg 1) every bg assembly, names unchanged
  host_win.bam         the window BAM handed to the spike-in;   spike/ and spike_af0/  its two outputs
  reads.fq             the mixture: host_ (edited) + rel<k>_ + bg<k>_
  reads_unedited.fq    the same with the --af 0 host reads (co-assembly input; the af0 case's reads)
  sources.tsv          read, role (host | donor | rel | bg), isolate, bin, ani
  truth.tsv            spike-in truth + donor_isolate, donor_kind (novel | relative), donor_in_mixture (0 | 1)
  contigs.txt          host_win
  README.tsv           key, value: every parameter, isolate, fraction and the realised depths
  --coassemble:  coasm/asm.p_ctg.gfa -> coasm/coasm.fa (hifiasm_meta -t --threads on reads_unedited.fq, /usr/bin/time
                 -v in coasm/time.txt), lift.paf (minimap2 -cx asm5 coasm.fa host_win.fa), truth_lift.tsv (truth +
                 lift_contig, lift_start, lift_end, lift_class liftable | unliftable | absent, lift_strand, lift_seq),
                 truth_f3.tsv (the liftable rows in co-assembly coordinates, evaluate.py-ready), lift_contigs.tsv
                 (contig, length, window bases as primary / secondary alignment, in_f3), contigs_f3.txt (contigs
                 receiving >= --f3-min-bases of the window as primary alignment)
  --asm-diff:    rel_diff_<k>.tsv per relative (contig, start, end, type INS | DEL | unaligned_boundary, size):
                 minimap2 -cx asm5 --cs host_win.fa <relative assembly> | sort | paftools.js call -l 50 -L 50, plus the
                 host_win blocks >= 50 bp no alignment of the relative covers (start / end = the block's two boundaries)
  <case>/        one directory per form (--forms F1,F2,F3): symlinks reads.fq, ref.fa(.fai), contigs.txt, truth.tsv,
                 sources.tsv, README.tsv (F3: truth.tsv -> truth_f3.tsv, truth_lift.tsv beside it). A mixture with no
                 relative and bg 0 also gets <case>_af0 (the unedited arm: reads_unedited.fq, an empty truth).
Case name `<sp>_<bins>_r<r>_<F1|F2|F3>_bg<b>_s<seed>`; bins = none | B1..B5 | mix (= B2,B3,B4) | e.g. B2B4. An AF other
than 0.3 (--af 0.1, since 2026-10-12) appends `_af<af>` to the mixture and case names; such a mixture symlinks the
AF-independent artifacts (AF_INDEPENDENT: host window, donors, spike_af0, reads_unedited, ref_f2, rel_diff*, coasm, lift)
of the AF 0.3 mixture, which must exist, and builds its own spike/ (the same seed = the same event layout and positions),
truth, reads, sources, README and lifted truth; it gets no --af 0 arm (that arm is the AF 0.3 mixture's).

Coordinates 1-based closed as everywhere in Finddel (INS start = end = base before the insertion); PAF / paftools
0-based half-open values get +1 once, here.

usage: build_strain_case.py --species sau --bins B2 --r 1 --bg 0 --seed 1 --outroot DIR [--forms F1,F2]
       [--coassemble] [--asm-diff] [--threads 8]
"""
from __future__ import annotations

import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

MANIFEST_DIR = "/groups/banfield/projects/multienv/findel/sim/strain_v1"
HIFIASM_META = "/shared/software/bin/hifiasm_meta"
BENCH = Path(__file__).resolve().parent
RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")
MIX_BINS = ["B2", "B3", "B4"]
# the NOVEL insertion donor: a species in no mixture of the host species (not a relative, not in its background list),
# so its segments stay novel at bg 1 too (coordinator 2026-10-10): taken from the OTHER species' background rows
NOVEL_DONOR = {"sau": ("kpn", "Salmonella enterica"), "kpn": ("sau", "Mammaliicoccus sciuri")}


def rc(s: str) -> str:
    return s.translate(RC)[::-1]


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def run(cmd: str, **kw) -> None:
    log(cmd if len(cmd) < 400 else cmd[:400] + " ...")
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash", **kw)


# ---------------------------------------------------------------------------------------------------------- sampling
def hash_unit(key: str, name: str) -> float:
    """A uniform number in [0, 1) fixed by (key, read name): the read's place in the permutation of its stream."""
    h = hashlib.sha1(f"{key}\t{name}".encode()).digest()
    return int.from_bytes(h[:8], "big") / 2.0 ** 64


def keep_read(key: str, name: str, fraction: float) -> bool:
    """Seeded fraction subsampling: the draws at fractions f1 < f2 of one key are nested (paired across r)."""
    return hash_unit(key, name) < fraction


def stream_key(role: str, isolate: str, seed: int) -> str:
    return f"strain_v1:{role}:{isolate}:{seed}"


def fastq_records(path: str):
    """(name, seq, qual) of a fastq (.gz decompressed by pigz / zcat); the name is the first word of the header."""
    if path.endswith(".gz"):
        dec = "pigz" if shutil.which("pigz") else "zcat"
        proc = subprocess.Popen([dec, "-dc", path], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
        fh = proc.stdout
    else:
        proc, fh = None, open(path)
    try:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline().rstrip("\n"); fh.readline(); q = fh.readline().rstrip("\n")
            yield h[1:].split()[0], s, q
    finally:
        fh.close()
        if proc is not None:
            proc.wait()


def subsample_fastq(path, fraction, key, prefix, exclude=frozenset()):
    """Yield (prefixed name, original name, seq, qual) of the reads kept at `fraction` (a read named in `exclude` is
    skipped AFTER the draw, so the draw stays paired across fractions)."""
    for name, s, q in fastq_records(path):
        if keep_read(key, name, fraction) and name not in exclude:
            yield prefix + name, name, s, q


def write_fq(fh, name, seq, qual=None):
    fh.write(f"@{name}\n{seq}\n+\n{qual if qual else '~' * len(seq)}\n")


def read_sources(path: str) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def role_of(name: str) -> str:
    """host | rel<k> | bg<k> from a mixture read name (its prefix)."""
    m = re.match(r"^(host|rel\d+|bg\d+)_", name)
    return m.group(1) if m else "unknown"


# ---------------------------------------------------------------------------------------------------------- PAF / lift
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


class PafRec:
    __slots__ = ("qname", "qlen", "qs", "qe", "strand", "tname", "tlen", "ts", "te", "nmatch", "blen", "mapq", "tp", "cigar")

    def __init__(self, f):
        self.qname, self.qlen, self.qs, self.qe = f[0], int(f[1]), int(f[2]), int(f[3])
        self.strand, self.tname, self.tlen, self.ts, self.te = f[4], f[5], int(f[6]), int(f[7]), int(f[8])
        self.nmatch, self.blen, self.mapq = int(f[9]), int(f[10]), int(f[11])
        tags = dict(t.split(":", 2)[0::2] for t in f[12:] if t.count(":") >= 2)
        self.tp = tags.get("tp", "P")
        self.cigar = [(int(n), op) for n, op in CIG.findall(tags.get("cg", ""))]

    def ops(self):
        """(op, length, q0, q1, t0, t1): the query interval [q0, q1) (forward query coordinates) and target interval
        [t0, t1) of every CIGAR operation; a D has q0 == q1 at the query position between its two flanking bases."""
        t = self.ts
        q = self.qs if self.strand == "+" else self.qe
        for n, op in self.cigar:
            cq = n if op in "MI=X" else 0
            ct = n if op in "MDN=X" else 0
            if self.strand == "+":
                q0, q1 = q, q + cq; q += cq
            else:
                q0, q1 = q - cq, q; q -= cq
            yield op, n, q0, q1, t, t + ct
            t += ct

    def t_of(self, x: int):
        """0-based target position of the 0-based query base x, None when x is unaligned (an I or outside)."""
        if not (self.qs <= x < self.qe):
            return None
        for op, n, q0, q1, t0, t1 in self.ops():
            if op in "M=X" and q0 <= x < q1:
                return t0 + (x - q0) if self.strand == "+" else t0 + (q1 - 1 - x)
        return None

    def q_of(self, t: int):
        """0-based query position of the 0-based target base t, None when t is unaligned (a D or outside)."""
        if not (self.ts <= t < self.te):
            return None
        for op, n, q0, q1, t0, t1 in self.ops():
            if op in "M=X" and t0 <= t < t1:
                return q0 + (t - t0) if self.strand == "+" else q1 - 1 - (t - t0)
        return None

    def big_indel_in(self, a: int, b: int, min_indel: int) -> bool:
        """Is there an I or D >= min_indel touching the query interval [a, b)?"""
        for op, n, q0, q1, t0, t1 in self.ops():
            if op in "ID" and n >= min_indel:
                if op == "D" and a <= q0 <= b:
                    return True
                if op == "I" and q0 < b and a < q1:
                    return True
        return False


def read_paf(path: str):
    out = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 12:
            out.append(PafRec(f))
    return out


def lift_event(recs, start: int, end: int, typ: str, flank: int = 1000, min_indel: int = 50):
    """Lift one truth event from host_win onto the co-assembly. start / end 1-based (INS: start = end = base before;
    DEL: [start, end] deleted). Liftable = ONE primary alignment covers the 1 kb of host on each side of the site and
    everything between, contiguously (no I / D >= min_indel there). Returns (class, contig, lstart, lend, strand)."""
    p = start if typ == "INS" else start - 1                 # 1-based base before the event
    e = end if typ != "INS" else start                       # 1-based last base the event touches (INS: = p)
    a, b = p - flank, e + flank                              # 0-based query span [a, b): host p-flank+1 .. e+flank
    prim = [r for r in recs if r.tp == "P"]
    touch_l = [r for r in prim if r.qs < p and r.qe > p - flank]
    touch_r = [r for r in prim if r.qs < e + flank and r.qe > e]
    if not touch_l and not touch_r:
        return "absent", "", "", "", ""
    full = [r for r in prim if r.qs <= a and r.qe >= b and not r.big_indel_in(a, b, min_indel)]
    if not full:
        names = sorted({r.tname for r in touch_l + touch_r})
        return "unliftable", "|".join(names), "", "", ""
    r = max(full, key=lambda x: x.qe - x.qs)
    T = lambda x1: (None if r.t_of(x1 - 1) is None else r.t_of(x1 - 1) + 1)   # 1-based host -> 1-based target
    if typ == "INS":
        pos = T(p) if r.strand == "+" else T(p + 1)
        if pos is None:
            return "unliftable", r.tname, "", "", ""
        return "liftable", r.tname, pos, pos, r.strand
    ts, te = T(start), T(end)
    if ts is None or te is None:
        return "unliftable", r.tname, "", "", ""
    lo, hi = (ts, te) if r.strand == "+" else (te, ts)
    return "liftable", r.tname, lo, hi, r.strand


def lift_truth(truth: pd.DataFrame, recs, flank=1000, min_indel=50) -> pd.DataFrame:
    """truth + lift_contig, lift_start, lift_end, lift_class, lift_strand, lift_seq (an INS sequence reverse-
    complemented on a minus-strand lift)."""
    t = truth.copy()
    cols = {k: [] for k in ("lift_contig", "lift_start", "lift_end", "lift_class", "lift_strand", "lift_seq")}
    for _, row in t.iterrows():
        cl, ctg, ls, le, st = lift_event(recs, int(row["start"]), int(row["end"]), str(row["type"]), flank, min_indel)
        seq = row.get("seq", "")
        seq = "" if not isinstance(seq, str) else seq
        cols["lift_contig"].append(ctg); cols["lift_start"].append(ls); cols["lift_end"].append(le)
        cols["lift_class"].append(cl); cols["lift_strand"].append(st)
        cols["lift_seq"].append(rc(seq) if (st == "-" and seq) else seq)
    for k, v in cols.items():
        t[k] = v
    return t


def truth_in_lift_coords(tl: pd.DataFrame) -> pd.DataFrame:
    """The liftable rows written in co-assembly coordinates (evaluate.py reads contig / start / end / size / seq)."""
    t = tl[tl["lift_class"] == "liftable"].copy()
    t["host_contig"], t["host_start"], t["host_end"] = t["contig"], t["start"], t["end"]
    t["contig"] = t["lift_contig"]
    t["start"] = t["lift_start"].astype(int)
    t["end"] = t["lift_end"].astype(int)
    t["seq"] = t["lift_seq"]
    dl = t["type"] == "DEL"
    t.loc[dl, "size"] = t.loc[dl, "end"] - t.loc[dl, "start"] + 1
    return t


def coasm_origin(recs, fai: str, isos: dict) -> pd.DataFrame:
    """Per co-assembly contig: the source isolate (target contig names begin with `<isolate>_`) holding most of its
    aligned bases, that fraction of the contig, the alignment identity there, and the runner-up isolate."""
    lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}
    acc = {}
    for r in recs:
        iso = r.tname.split("_")[0]
        d = acc.setdefault(r.qname, {}).setdefault(iso, [0, 0, 0])
        d[0] += r.qe - r.qs
        d[1] += r.nmatch
        d[2] += r.blen
    rows = []
    for c, L in lens.items():
        ranked = sorted(acc.get(c, {}).items(), key=lambda kv: -kv[1][0])
        b = ranked[0] if ranked else ("", [0, 0, 1])
        s2 = ranked[1] if len(ranked) > 1 else ("", [0, 0, 1])
        rows.append(dict(contig=c, length=L, best_isolate=b[0], best_role=isos.get(b[0], ""), best_frac=round(b[1][0] / L, 4),
                         best_identity=round(b[1][1] / max(1, b[1][2]), 4), second_isolate=s2[0],
                         second_role=isos.get(s2[0], ""), second_frac=round(s2[1][0] / L, 4)))
    return pd.DataFrame(rows).sort_values("length", ascending=False)


def window_bases_by_contig(recs) -> pd.DataFrame:
    """Per target contig: query (window) bases aligned to it as primary and as secondary alignments."""
    rows = {}
    for r in recs:
        d = rows.setdefault(r.tname, {"contig": r.tname, "length": r.tlen, "win_bases_primary": 0, "win_bases_secondary": 0})
        d["win_bases_primary" if r.tp == "P" else "win_bases_secondary"] += r.qe - r.qs
    cols = ["contig", "length", "win_bases_primary", "win_bases_secondary"]
    return pd.DataFrame(list(rows.values()), columns=cols).sort_values("win_bases_primary", ascending=False)


# ---------------------------------------------------------------------------------------------------------- asm diff
def parse_paftools_call(lines):
    """paftools.js call V lines (0-based half-open target intervals) -> rows contig, start, end, type, size
    (1-based: an INS at the base before it, start = end; a DEL [start, end] deleted)."""
    out = []
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if not f or f[0] != "V" or len(f) < 8:
            continue
        ctg, s0, e0, ref, alt = f[1], int(f[2]), int(f[3]), f[6], f[7]
        if ref == "-" and alt != "-":
            out.append((ctg, s0, s0, "INS", len(alt)))
        elif alt == "-" and ref != "-":
            out.append((ctg, s0 + 1, e0, "DEL", e0 - s0))
    return out


def unaligned_blocks(recs, tname: str, tlen: int, min_len: int = 50):
    """host_win blocks (target of host_win-as-reference PAFs) covered by no alignment: (contig, start, end,
    'unaligned_boundary', size), 1-based closed."""
    iv = sorted((r.ts, r.te) for r in recs if r.tname == tname)
    out, cur = [], 0
    for s, e in iv:
        if s - cur >= min_len:
            out.append((tname, cur + 1, s, "unaligned_boundary", s - cur))
        cur = max(cur, e)
    if tlen - cur >= min_len:
        out.append((tname, cur + 1, tlen, "unaligned_boundary", tlen - cur))
    return out


# ---------------------------------------------------------------------------------------------------------- mixture
def load_manifest(sp: str, root: str = MANIFEST_DIR) -> pd.DataFrame:
    return pd.read_csv(os.path.join(root, f"manifest_{sp}.tsv"), sep="\t")


def parse_bins(s: str) -> tuple[list[str], str]:
    s = s.strip()
    if s in ("", "none"):
        return [], "none"
    if s == "mix":
        return list(MIX_BINS), "mix"
    bins = [b for b in re.split(r"[,+]", s) if b]
    return bins, ("mix" if bins == MIX_BINS else "".join(bins))


def fmt_r(r: float) -> str:
    return f"{r:g}"


AF_DEFAULT = 0.3


def af_suffix(af: float) -> str:
    """'' at the grid's default AF 0.3 (every name made before 2026-10-12 unchanged), '_af<af>' otherwise."""
    return "" if af is None or abs(float(af) - AF_DEFAULT) < 1e-6 else f"_af{float(af):g}"


def mixture_name(sp, label, r, bg, seed, af=AF_DEFAULT) -> str:
    return f"mix_{sp}_{label}_r{fmt_r(r)}_bg{bg}_s{seed}" + af_suffix(af)


def case_name(sp, label, r, form, bg, seed, af=AF_DEFAULT) -> str:
    return f"{sp}_{label}_r{fmt_r(r)}_{form}_bg{bg}_s{seed}" + af_suffix(af)


# The artifacts of a mixture that do not depend on the spike-in AF: an AF != 0.3 mixture symlinks them from the AF 0.3
# mixture and builds only spike/, truth.tsv, reads.fq, sources.tsv, README.tsv and the lifted truth itself. The
# co-assembly is shared on purpose: one reference for both AFs (the few donor reads AF 0.3 dropped from the relative pool
# do not change what the co-assembly stands for).
AF_INDEPENDENT = ["host_win.fa", "host_win.fa.fai", "host_win.bam", "host_win.bam.bai", "host_win_reads.fq", "donors.bam",
                  "donors.bam.bai", "spike_ref.fa", "spike_ref.fa.fai", "spike_af0", "spike_af0.log", "reads_unedited.fq",
                  "ref_f2.fa", "ref_f2.fa.fai", "coasm", "lift.paf"]
AF_INDEPENDENT_GLOBS = ["rel_diff_*.tsv", "rel_diff_*.paf", "rel_diff_*.call", "rel_diff2_*"]


def link_af_independent(mix: Path, base: Path) -> list[str]:
    """Symlink the AF-independent artifacts of `base` (the AF 0.3 mixture, which must be built) into `mix`; returns
    the names linked. A name already present in `mix` is left alone."""
    if not (base / "spike" / "truth.tsv").exists():
        raise SystemExit(f"{mix.name}: the AF {AF_DEFAULT:g} mixture {base} is not built (no spike/truth.tsv); build it first")
    names = [n for n in AF_INDEPENDENT if (base / n).exists()]
    for g in AF_INDEPENDENT_GLOBS:
        names += [p.name for p in base.glob(g)]
    linked = []
    for n in sorted(set(names)):
        dst = mix / n
        if dst.exists() or dst.is_symlink():
            continue
        dst.symlink_to((base / n).resolve())
        linked.append(n)
    return linked


def write_fasta(path, records):
    with open(path, "w") as fh:
        for name, s in records:
            fh.write(f">{name}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")
    run(f"samtools faidx {path}")


def fasta_records(path):
    import pysam
    fa = pysam.FastaFile(path)
    for n in fa.references:
        yield n, fa.fetch(n)


def donor_bam_cache(row, cache: Path, threads: int) -> Path:
    """The isolate's primaries on its chromosome, tags but NM dropped (the kinetics arrays are most of the BAM)."""
    cache.mkdir(parents=True, exist_ok=True)
    out = cache / f"{row['isolate']}.{row['chrom']}.primary.bam"
    if not (out.exists() and Path(str(out) + ".bai").exists()):
        tmp = str(out) + ".tmp"
        run(f"samtools view -@ {threads} -b -F 0x904 --keep-tag NM -o {tmp} {row['bam']} {row['chrom']} && mv {tmp} {out}")
        run(f"samtools index {out}")
    return out


ID_SAMPLE = 2000


def rel_for(man: pd.DataFrame, sp: str, b: str, seed: int):
    """The relative of bin `b` for seed k: the bin's rank-k isolate, rank 1 when the bin holds one isolate (seed 2 is then
    the same strain with another host draw and another spike-in); an empty bin is an error, never faked."""
    rows = man[(man.role == "rel") & (man.bin == b)].sort_values("rank")
    if len(rows) == 0:
        raise SystemExit(f"{sp} bin {b}: no isolate (an empty bin stays empty)")
    if len(rows) < seed and len(rows) > 1:
        raise SystemExit(f"{sp} bin {b}: {len(rows)} isolates, seed {seed} has no rank-{seed} isolate")
    return rows.iloc[seed - 1] if len(rows) >= seed else rows.iloc[0]


def novel_donor(sp: str, manifest_dir: str = MANIFEST_DIR):
    other, species = NOVEL_DONOR[sp]
    m = load_manifest(other, manifest_dir)
    rows = m[(m.role == "bg") & (m.species == species)]
    if len(rows) != 1:
        raise SystemExit(f"novel donor {species}: {len(rows)} rows in manifest_{other}.tsv")
    return rows.iloc[0]


def alignment_identities(bam_path: str, fetch: bool = True) -> list:
    """read_identity (finddel.signals: event gaps >= 50 bp excluded) of every primary alignment of a BAM."""
    import pysam
    sys.path.insert(0, str(BENCH.parent))
    sys.path.insert(0, str(BENCH))
    import _naming as naming
    naming.alias_legacy_package()   # a snapshot from before the rename
    from finddel.signals import read_identity
    out = []
    with pysam.AlignmentFile(bam_path, check_sq=False) as fh:
        for x in (fh.fetch() if fetch else fh):
            if x.is_unmapped or x.is_secondary or x.is_supplementary:
                continue
            i = read_identity(x)
            if i is not None:
                out.append(i)
    return out


def identity_stats(prefix: str, ids: list) -> list:
    """README rows: median, p25 and fraction below the 0.995 analysis bar of a read set's alignment identities."""
    import numpy as np
    if not ids:
        return [(f"{prefix}_id_n", 0)]
    v = np.array(ids)
    return [(f"{prefix}_id_n", len(v)), (f"{prefix}_id_median", round(float(np.median(v)), 5)),
            (f"{prefix}_id_p25", round(float(np.quantile(v, 0.25)), 5)), (f"{prefix}_id_frac_below_0.995", round(float((v < 0.995).mean()), 4))]


def carrier_names(carriers_tsv: str) -> set:
    """Every read name the spike-in used: the edited / generated reads and every source read of a fill."""
    names = set()
    if not os.path.exists(carriers_tsv):
        return names
    c = pd.read_csv(carriers_tsv, sep="\t", dtype=str, keep_default_na=False)
    for nm, src in zip(c["read"], c["sources"]):
        names.add(nm)
        names.update(x for x in src.split(";") if x)
    return names


def build_mixture(a) -> Path:
    man = load_manifest(a.species, a.manifest_dir)
    bins, label = parse_bins(a.bins)
    r = 0.0 if not bins else a.r
    mix = Path(a.outroot) / mixture_name(a.species, label, r, a.bg, a.seed, a.af)
    mix.mkdir(parents=True, exist_ok=True)
    if af_suffix(a.af):
        linked = link_af_independent(mix, Path(a.outroot) / mixture_name(a.species, label, r, a.bg, a.seed))
        log(f"AF {a.af:g} mixture: {len(linked)} AF-independent artifacts linked from the AF {AF_DEFAULT:g} mixture")
    host = man[man.role == "host"].iloc[0]
    a.host_isolate = host.isolate
    if label == "mix":   # one relative of each of B2 / B3 / B4 the species has (sau has no B3 isolate)
        bins = [b for b in bins if ((man.role == "rel") & (man.bin == b)).any()]
    rels = [rel_for(man, a.species, b, a.seed) for b in bins]
    bgs = man[man.role == "bg"].sort_values("rank")
    readme = [("species", a.species), ("bins", ",".join(bins) or "none"), ("label", label), ("r", fmt_r(r)), ("bg", a.bg),
              ("seed", a.seed), ("af", a.af), ("host_depth_target", a.host_depth), ("bg_depth", a.bg_depth),
              ("win_start", a.win_start), ("win_len", a.win_len), ("host_isolate", host.isolate), ("host_chrom", host.chrom),
              ("host_chrom_depth", host.chrom_depth), ("code", BENCH.parent.as_posix())]

    # --- host window FASTA + window BAM
    import pysam
    hfa = pysam.FastaFile(host.assembly)
    ws, we = a.win_start, a.win_start + a.win_len - 1
    if we > hfa.get_reference_length(host.chrom):
        raise SystemExit(f"window {ws}-{we} runs past {host.chrom}")
    win = hfa.fetch(host.chrom, ws - 1, we).upper()
    if "N" in win:
        raise SystemExit(f"window {host.chrom}:{ws}-{we} holds N: choose another --win-start")
    if not (mix / "host_win.fa.fai").exists():
        write_fasta(mix / "host_win.fa", [("host_win", win)])
    hkey = stream_key("host", host.isolate, a.seed)
    hfrac = a.host_depth / float(host.chrom_depth)
    if not (mix / "host_win.bam.bai").exists():
        n_in = n_kept = 0
        with open(mix / "host_win_reads.fq", "w") as fq:
            bam = pysam.AlignmentFile(host.bam)
            for rd in bam.fetch(host.chrom, ws - 1, we):
                if rd.is_secondary or rd.is_supplementary or rd.is_unmapped or rd.query_sequence is None:
                    continue
                n_in += 1
                if not keep_read(hkey, rd.query_name, hfrac):
                    continue
                s = rd.query_sequence
                write_fq(fq, rd.query_name, rc(s) if rd.is_reverse else s)
                n_kept += 1
        log(f"host window: {n_in} primaries overlap {host.chrom}:{ws}-{we}, {n_kept} kept at fraction {hfrac:.4f}")
        run(f"minimap2 -ax map-hifi -Y --MD -t {a.threads} {mix}/host_win.fa {mix}/host_win_reads.fq 2>/dev/null "
            f"| samtools sort -@ 4 -o {mix}/host_win.bam - && samtools index {mix}/host_win.bam")
    hb = pysam.AlignmentFile(str(mix / "host_win.bam"))
    prim_bases = sum(x.query_alignment_length for x in hb.fetch("host_win") if not (x.is_secondary or x.is_supplementary))
    readme += [("host_fraction", round(hfrac, 5)), ("host_win_depth_aligned", round(prim_bases / a.win_len, 2))]

    hid = alignment_identities(str(mix / "host_win.bam"))
    readme += identity_stats("host", hid)

    # --- donors + spike-in (edited arm and the unedited --af 0 arm)
    donor_rows = [novel_donor(a.species, a.manifest_dir)] + ([rels[0]] if rels else [])
    donors = [d.chrom for d in donor_rows]
    if not (mix / "spike_ref.fa.fai").exists():
        recs = [("host_win", win)] + [(d.chrom, pysam.FastaFile(d.assembly).fetch(d.chrom)) for d in donor_rows]
        write_fasta(mix / "spike_ref.fa", recs)
    cache = Path(a.cache_dir) if a.cache_dir else Path(a.outroot) / "_cache"
    dbams = [donor_bam_cache(d, cache, a.threads) for d in donor_rows]
    if not (mix / "donors.bam.bai").exists():
        if len(dbams) == 1:
            run(f"ln -sf {dbams[0]} {mix}/donors.bam && samtools index {mix}/donors.bam")
        else:
            run(f"samtools merge -f -@ {a.threads} {mix}/donors.bam {' '.join(map(str, dbams))} && samtools index {mix}/donors.bam")
    sim = f"{sys.executable} {BENCH}/simulate_spikein.py --bam {mix}/host_win.bam --contig host_win --ref {mix}/spike_ref.fa " \
          f"--donor-bam {mix}/donors.bam --donors {','.join(donors)} --seed {a.seed}"
    if not (mix / "spike" / "truth.tsv").exists():
        run(f"{sim} --af {a.af} --out {mix}/spike > {mix}/spike.log 2>&1")
    if not (mix / "spike_af0" / "reads.fq").exists():
        run(f"{sim} --af 0 --out {mix}/spike_af0 > {mix}/spike_af0.log 2>&1")
    readme += [("donors", ",".join(donors)), ("donor_isolates", ",".join(d.isolate for d in donor_rows)),
               ("rel_isolates", ",".join(d.isolate for d in rels)), ("rel_ranks", ",".join(str(int(d["rank"])) for d in rels))]

    # --- truth with donor kind
    truth = pd.read_csv(mix / "spike" / "truth.tsv", sep="\t", dtype={"seq": str}, keep_default_na=False)
    iso_of = {d.chrom: d.isolate for d in donor_rows}
    rel_chroms = {d.chrom for d in rels}
    mix_isos = {d.isolate for d in rels} | ({b.isolate for _, b in bgs.iterrows()} if a.bg else set())
    truth["donor_isolate"] = [iso_of.get(d, "") for d in truth["donor"]]
    truth["donor_kind"] = ["" if not d else ("relative" if d in rel_chroms else "novel") for d in truth["donor"]]
    # True: the inserted sequence also exists in a genome of the mixture (the relative's own locus; assembled on another
    # contig of the F2 / F3 reference); False: novel to the whole mixture
    truth["donor_in_mixture"] = [("" if not d else iso_of.get(d, "") in mix_isos) for d in truth["donor"]]
    truth.to_csv(mix / "truth.tsv", sep="\t", index=False)

    # --- reads.fq / reads_unedited.fq / sources.tsv
    used = carrier_names(str(mix / "spike" / "carriers.tsv"))
    donor_names = {}                                         # donor-derived read -> donor isolate
    c = pd.read_csv(mix / "spike" / "carriers.tsv", sep="\t", dtype=str, keep_default_na=False)
    for nm, role, src in zip(c["read"], c["role"], c["sources"]):
        if role.startswith("donor_"):
            donor_names[nm] = iso_of.get(src.split(";")[0], "")
    want_unedited = a.coassemble or (not rels and not a.bg)
    if not (mix / "sources.tsv").exists():
        src_rows = []
        fq = open(mix / "reads.fq.tmp", "w")
        n_host = 0
        for name, s, q in fastq_records(str(mix / "spike" / "reads.fq")):
            base = name[:-4] if name.endswith("/spk") else name
            role = "donor" if base in donor_names else "host"
            iso = donor_names[base] if role == "donor" else host.isolate
            write_fq(fq, "host_" + name, s, q)
            src_rows.append(("host_" + name, role, iso, "host" if role == "host" else "donor", "100" if role == "host" else ""))
            n_host += len(s)
        depth_rows = [("host_bases", n_host)]
        others = [(f"rel{k}", "rel", rw, a.r * a.host_depth / float(rw.chrom_depth)) for k, rw in enumerate(rels, 1)]
        if a.bg:
            others += [(f"bg{int(rw['rank'])}", "bg", rw, a.bg_depth / float(rw.chrom_depth)) for _, rw in bgs.iterrows()]
        for prefix, role, rw, frac in others:
            if frac > 1:
                raise SystemExit(f"{prefix} {rw.isolate}: fraction {frac:.3f} > 1 ({rw.chrom_depth}x chromosome)")
            key = stream_key(role, rw.isolate, a.seed)
            n_b = n_r = n_ex = 0
            idfq = open(mix / f"{prefix}_idsample.fq", "w") if role == "rel" else None
            for name, s, q in fastq_records(rw.reads):
                if not keep_read(key, name, frac):
                    continue
                if name in used:
                    n_ex += 1
                    continue
                pn = f"{prefix}_{name}"
                write_fq(fq, pn, s, q)
                src_rows.append((pn, role, rw.isolate, rw["bin"], f"{rw.ani:g}" if role == "rel" else ""))
                n_b += len(s); n_r += 1
                if idfq is not None and n_r <= ID_SAMPLE:
                    write_fq(idfq, name, s, q)
            if idfq is not None:
                # the relative's own read accuracy: a sample of its kept reads against its own isolate assembly
                idfq.close()
                ib = mix / f"{prefix}_idsample.bam"
                run(f"minimap2 -ax map-hifi -t {a.threads} {rw.assembly} {mix}/{prefix}_idsample.fq 2>/dev/null | samtools view -b -o {ib} -")
                readme += identity_stats(prefix, alignment_identities(str(ib), fetch=False))
                os.remove(mix / f"{prefix}_idsample.fq"); os.remove(ib)
            log(f"{prefix} {rw.isolate}: {n_r} reads, {n_b / 1e6:.1f} Mb = {n_b / float(rw.chrom_len):.1f}x of its chromosome "
                f"(fraction {frac:.4f}), {n_ex} donor-material reads dropped")
            readme += [(f"{prefix}_isolate", rw.isolate), (f"{prefix}_bin", rw["bin"]), (f"{prefix}_ani", rw.ani),
                       (f"{prefix}_fraction", round(frac, 5)), (f"{prefix}_reads", n_r), (f"{prefix}_depth", round(n_b / float(rw.chrom_len), 2)),
                       (f"{prefix}_donor_reads_dropped", n_ex)]
        fq.close()
        pd.DataFrame(src_rows, columns=["read", "role", "isolate", "bin", "ani"]).to_csv(mix / "sources.tsv.tmp", sep="\t", index=False)
        os.replace(mix / "reads.fq.tmp", mix / "reads.fq")
        os.replace(mix / "sources.tsv.tmp", mix / "sources.tsv")
        readme += depth_rows
        pd.DataFrame(readme, columns=["key", "value"]).to_csv(mix / "README.tsv", sep="\t", index=False)

    # --- the unedited mixture (co-assembly input, the af0 case): the --af 0 host reads + the same relative / bg reads
    if want_unedited and not (mix / "reads_unedited.fq").exists():
        with open(mix / "reads_unedited.fq.tmp", "w") as fu:
            for name, s, q in fastq_records(str(mix / "spike_af0" / "reads.fq")):
                write_fq(fu, "host_" + name, s, q)
            for name, s, q in fastq_records(str(mix / "reads.fq")):
                if not name.startswith("host_"):
                    write_fq(fu, name, s, q)
        os.replace(mix / "reads_unedited.fq.tmp", mix / "reads_unedited.fq")

    # --- F2 reference, contigs.txt
    if not (mix / "contigs.txt").exists():
        (mix / "contigs.txt").write_text("host_win\n")
    if not (mix / "ref_f2.fa.fai").exists():
        recs = [("host_win", win)]
        for rw in rels:
            recs += list(fasta_records(rw.assembly))
        if a.bg:
            for _, rw in bgs.iterrows():
                recs += list(fasta_records(rw.assembly))
        write_fasta(mix / "ref_f2.fa", recs)

    if a.asm_diff:
        for k, rw in enumerate(rels, 1):
            out = mix / f"rel_diff_{k}.tsv"
            if out.exists():
                continue
            paf = mix / f"rel_diff_{k}.paf"
            run(f"minimap2 -cx asm5 --cs -t {a.threads} {mix}/host_win.fa {rw.assembly} 2>/dev/null | sort -k6,6 -k8,8n > {paf}")
            call = subprocess.run(f"paftools.js call -l 50 -L 50 {paf}", shell=True, check=True, capture_output=True, text=True).stdout
            (mix / f"rel_diff_{k}.call").write_text(call)
            rows = parse_paftools_call(call.splitlines())
            rows = [x for x in rows if x[4] >= 50]
            rows += unaligned_blocks(read_paf(str(paf)), "host_win", a.win_len)
            pd.DataFrame(rows, columns=["contig", "start", "end", "type", "size"]).sort_values("start").to_csv(out, sep="\t", index=False)
            log(f"rel_diff_{k}: {len(rows)} rows ({rw.isolate})")

    if a.coassemble:
        coassemble(a, mix, truth)

    make_cases(a, mix, label, r, bool(rels))
    return mix


def coassemble(a, mix: Path, truth: pd.DataFrame) -> None:
    co = mix / "coasm"
    co.mkdir(exist_ok=True)
    if not (co / "coasm.fa.fai").exists():
        gfa, hlog = co / "asm.p_ctg.gfa", co / "hifiasm.log"
        done = lambda: gfa.exists() and hlog.exists() and "checkpoint: post-assembly" in hlog.read_text()
        if not done():
            cmd = f"/usr/bin/time -v -o {co}/time.txt {HIFIASM_META} -o {co}/asm -t {a.threads} {mix}/reads_unedited.fq > {hlog} 2>&1"
            log(cmd)
            rc = subprocess.run(cmd, shell=True, executable="/bin/bash").returncode
            if rc != 0:
                # hifiasm_meta 0.3-r074 writes p_ctg.gfa, reaches "checkpoint: post-assembly" and only then runs its
                # built-in binning (hamt_simple_binning: t-SNE over the contigs), which exits 1 with "Perplexity too
                # large for the number of data points!" on a community of a few genomes (13 contigs here) and has no
                # option to skip it. The assembly is complete before that step and the bins are not used; any other
                # failure stops the build.
                if not (done() and "Perplexity too large" in hlog.read_text()):
                    raise SystemExit(f"hifiasm_meta failed (exit {rc}), see {hlog}")
                log("hifiasm_meta: binning step failed after the assembly was written (perplexity); p_ctg.gfa used")
        if "Perplexity too large" in hlog.read_text():
            (co / "NOTE.txt").write_text("hifiasm_meta exited 1 in its post-assembly binning (t-SNE perplexity too large for "
                                         "the number of contigs); p_ctg.gfa was complete before that step and is used.\n")
        run(f"awk '$1==\"S\" {{printf \">%s\\n%s\\n\", $2, $3}}' {gfa} > {co}/coasm.fa && samtools faidx {co}/coasm.fa")
    if not (mix / "lift.paf").exists():       # an AF != 0.3 mixture links the AF 0.3 mixture's lift (one co-assembly for both)
        run(f"minimap2 -cx asm5 -t {a.threads} {co}/coasm.fa {mix}/host_win.fa 2>/dev/null > {mix}/lift.paf")
    # where every co-assembly contig comes from: its best placement on the mixture's source assemblies (host isolate,
    # relatives, background), so a collapsed / chimeric / strain-resolved contig is named before any case is read
    if not (co / "coasm_origin.tsv").exists():
        man = load_manifest(a.species, a.manifest_dir)
        rd = pd.read_csv(mix / "README.tsv", sep="\t", dtype=str).set_index("key")["value"]
        isos = {rd["host_isolate"]: "host"}
        for k, v in rd.items():
            m = re.match(r"^(rel\d+|bg\d+)_isolate$", k)
            if m:
                isos[v] = m.group(1)
        with open(co / "sources.fa", "w") as fh:
            for iso in isos:
                fh.write(open(man.loc[man.isolate == iso, "assembly"].iloc[0]).read())
        run(f"minimap2 -cx asm5 --secondary=no -t {a.threads} {co}/sources.fa {co}/coasm.fa 2>/dev/null > {co}/origin.paf")
        coasm_origin(read_paf(str(co / "origin.paf")), str(co / "coasm.fa.fai"), isos).to_csv(co / "coasm_origin.tsv", sep="\t", index=False)
    recs = read_paf(str(mix / "lift.paf"))
    tl = lift_truth(truth, recs)
    tl.to_csv(mix / "truth_lift.tsv", sep="\t", index=False)
    truth_in_lift_coords(tl).to_csv(mix / "truth_f3.tsv", sep="\t", index=False)
    wb = window_bases_by_contig(recs)
    wb["in_f3"] = (wb["win_bases_primary"] >= a.f3_min_bases).astype(int)
    wb.to_csv(mix / "lift_contigs.tsv", sep="\t", index=False)
    (mix / "contigs_f3.txt").write_text("".join(c + "\n" for c in wb.loc[wb.in_f3 == 1, "contig"]))
    log(f"co-assembly lift: {dict(tl['lift_class'].value_counts())}; F3 contigs {list(wb.loc[wb.in_f3 == 1, 'contig'])}")


def link(src: Path, dst: Path) -> None:
    if dst.is_symlink() or dst.exists():
        dst.unlink()
    dst.symlink_to(src)


def make_cases(a, mix: Path, label: str, r: float, has_rel: bool) -> None:
    forms = [f for f in a.forms.split(",") if f]
    for form in forms:
        ref = {"F1": mix / "host_win.fa", "F2": mix / "ref_f2.fa", "F3": mix / "coasm" / "coasm.fa"}[form]
        if not Path(str(ref) + ".fai").exists():
            log(f"form {form}: {ref} missing (F3 needs --coassemble), case not made")
            continue
        cd = mix / case_name(a.species, label, r, form, a.bg, a.seed, a.af)
        cd.mkdir(exist_ok=True)
        link(mix / "reads.fq", cd / "reads.fq")
        link(ref, cd / "ref.fa"); link(Path(str(ref) + ".fai"), cd / "ref.fa.fai")
        link(mix / ("contigs_f3.txt" if form == "F3" else "contigs.txt"), cd / "contigs.txt")
        link(mix / ("truth_f3.tsv" if form == "F3" else "truth.tsv"), cd / "truth.tsv")
        if form == "F3":
            link(mix / "truth_lift.tsv", cd / "truth_lift.tsv")
        link(mix / "sources.tsv", cd / "sources.tsv")
        link(mix / "README.tsv", cd / "README.tsv")
        log(f"case {cd}")
    # the --af 0 arm belongs to the AF 0.3 mixture alone: an AF != 0.3 mixture's unedited reads are the same reads
    if not has_rel and not a.bg and "F1" in forms and not af_suffix(a.af):
        cd = mix / (case_name(a.species, label, r, "F1", a.bg, a.seed) + "_af0")
        cd.mkdir(exist_ok=True)
        link(mix / "reads_unedited.fq", cd / "reads.fq")
        link(mix / "host_win.fa", cd / "ref.fa"); link(mix / "host_win.fa.fai", cd / "ref.fa.fai")
        link(mix / "contigs.txt", cd / "contigs.txt")
        (cd / "truth.tsv").write_text(open(mix / "spike_af0" / "truth.tsv").read())
        # the af0 arm's reads are all host (no relative, no background in this mixture)
        with open(cd / "sources.tsv", "w") as fh:
            fh.write("read\trole\tisolate\tbin\tani\n")
            for name, _, _ in fastq_records(str(mix / "reads_unedited.fq")):
                fh.write(f"{name}\thost\t{a.host_isolate}\thost\t100\n")
        link(mix / "README.tsv", cd / "README.tsv")
        log(f"case {cd} (the --af 0 arm)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", required=True, choices=["sau", "kpn"])
    ap.add_argument("--bins", default="none", help="none | B1..B5 | mix (= B2,B3,B4) | comma list")
    ap.add_argument("--r", type=float, default=1.0, help="relative depth as a multiple of --host-depth (per relative)")
    ap.add_argument("--bg", type=int, choices=[0, 1], default=0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--outroot", required=True)
    ap.add_argument("--forms", default="F1", help="comma list of F1, F2, F3")
    ap.add_argument("--coassemble", action="store_true")
    ap.add_argument("--asm-diff", action="store_true")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--af", type=float, default=0.3)
    ap.add_argument("--host-depth", type=float, default=20.0)
    ap.add_argument("--bg-depth", type=float, default=10.0)
    ap.add_argument("--win-start", type=int, default=500001, help="1-based first base of the window on the host chromosome")
    ap.add_argument("--win-len", type=int, default=1_500_000)
    ap.add_argument("--f3-min-bases", type=int, default=100_000, help="F3 analyses co-assembly contigs receiving >= this many window bases")
    ap.add_argument("--manifest-dir", default=MANIFEST_DIR)
    ap.add_argument("--cache-dir", help="donor BAM cache (default <outroot>/_cache)")
    a = ap.parse_args()
    mix = build_mixture(a)
    print(mix)


if __name__ == "__main__":
    main()
