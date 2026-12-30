#!/usr/bin/env python3
"""Targets of CRISPR spacers assembled from the raw reads: seed on the reads that hold a spacer outside an array, extend
read by read until the walk closes into a circle (bench only; finddel/ untouched).

Idea (shuai 2026-11-15, after Lam & Ye 2019 assembled the protospacer reads with Canu): the sample assembly misses
low-coverage or strain-mixed elements; a walk from the protospacer reads through the whole read pool can still close
them, as finddel extend does for long insertions.

Steps (subcommands; each writes into --out and the later ones read what the earlier wrote):
  prep    the spacers of a sample's genomes (spacer_labels.tsv of the read-level step, every distinct sequence, new and
          old) are searched exactly, both strands, in the raw fastq. A hit read is an ARRAY read when the 20 nt next to
          the spacer recur within 150 nt on the same side (the repeat of an array; repeat-agnostic, so arrays of
          organisms without an assembled genome count too), EDGE when the read is too short on both sides to tell,
          otherwise a PROTOSPACER read. Writes protospacer_hits.tsv, protospacer_reads.fa, the pool as reads.fa(.fai)
          and the minimap2 index reads.mmi.
  walk    protospacer reads are clustered (overlap >= 3 kb or half the shorter read, identity >= 0.98) and the longest
          read of each cluster seeds a walk. Each round maps the 8 kb tip of every open end against the read index
          (minimap2 -c -x map-hifi -p 0 -N 500: every overlapping read, not only the best); a read is an overhang when
          it overlaps the tip dovetail-wise (reaches the tip's end, starts inside the tip or covers its start) at >=
          0.99 identity over >= 1 kb and continues >= 500 nt past it. Overhangs that agree (edit identity >= 0.99 over
          their common length) form groups; the largest group wins and the end grows by the second-longest member's
          length (every new base carried by >= 2 reads). A second group with >= 2 reads and >= 25 % of the winner's is
          a branch (counted, the walk goes on with the majority). An end stops when no read continues it ("no_reads"),
          one read only ("single_read"), its tip recurs inside the walk ("self_repeat"), it runs into another walk
          ("joined"), or the walk reaches --max-len ("budget"). Closure: the first 3 kb of the walk found again,
          >= 0.99, further on, and everything after that point matching the start: the walk is cut to one copy.
  polish  every read of the pool mapped onto the walks, majority consensus (samtools consensus) and depth: the walks
          are raw read sequence (single-read homopolymer indels, about 4 per 10 kb in the test).
  summary protospacer reads mapped onto the walks (which spacers, from which arrays, new or old), each walk against
          the sample assembly (minimap2 asm10: the share of the walk covered by assembled contigs, the best contig and
          whether it is circular), phage hallmark genes (pyrodigal + Pfam terminase / portal / capsid HMMs). Writes
          walks_summary.tsv, walk_spacers.tsv.

Usage:
  python bench/crispr_protospacer_walk.py prep --sample hotspring_1 --fastq F.fq.gz --genomes-dir DIR/reads_all \
      --out OUT --threads 24
  python bench/crispr_protospacer_walk.py walk --out OUT --threads 24
  python bench/crispr_protospacer_walk.py polish --out OUT --threads 24
  python bench/crispr_protospacer_walk.py summary --out OUT --assembly A.fa --threads 24
"""
import argparse
import collections
import glob
import os
import shlex
import shutil
import subprocess
import sys
import time

import edlib
import pysam

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def run(cmd, out=None):
    """A shell pipeline; stdout into the file out when given."""
    log(f"$ {cmd}" + (f" > {out}" if out else ""))
    if out:
        with open(out, "w") as fh:
            subprocess.run(["bash", "-o", "pipefail", "-c", cmd], stdout=fh, check=True)
    else:
        subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)


def paf(path):
    """PAF rows as dicts (12 standard columns)."""
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        yield dict(q=f[0], ql=int(f[1]), qs=int(f[2]), qe=int(f[3]), strand=f[4], t=f[5], tl=int(f[6]), ts=int(f[7]),
                   te=int(f[8]), nm=int(f[9]), bl=int(f[10]))


# ======================================================================== prep
def recurs(kmer, window, max_ed=2):
    if len(kmer) < 20 or len(window) < len(kmer):
        return False
    return edlib.align(kmer, window, mode="HW", task="distance", k=max_ed)["editDistance"] != -1


def read_kind(seq, s, e, k=20, span=150):
    """array / protospacer / edge for a spacer at [s, e) of a read."""
    left_ok, right_ok = s - k - span >= 0, e + k + span <= len(seq)
    if s >= k and recurs(seq[s - k:s], seq[max(0, s - k - span):s - k]):
        return "array"
    if e + k <= len(seq) and recurs(seq[e:e + k], seq[e + k:e + k + span]):
        return "array"
    if not left_ok and not right_ok:
        return "edge"
    return "protospacer"


def cmd_prep(a):
    os.makedirs(a.out, exist_ok=True)
    # the spacers of the sample's genomes
    spacers = {}
    for f in sorted(glob.glob(f"{a.genomes_dir}/{a.sample}_*/spacer_labels.tsv")):
        g = os.path.basename(os.path.dirname(f))
        if not g[len(a.sample) + 1:].split("_")[0].isdigit():
            continue                                    # hotspring_1_* but not hotspring_10_*
        for r in csv_rows(f):
            sq = r["seq"].upper()
            if len(sq) < 20 or set(sq) - set("ACGT"):
                continue
            d = spacers.setdefault(sq, dict(new=False, arrays=set()))
            d["new"] |= r["label"].startswith("n")
            d["arrays"].add(r["array"])
    log(f"{len(spacers)} distinct spacers ({sum(d['new'] for d in spacers.values())} new) from {a.genomes_dir}")
    with open(f"{a.out}/spacers.tsv", "w") as fh:
        fh.write("spacer_id\tseq\tnew\tarrays\n")
        sid = {}
        for i, (sq, d) in enumerate(sorted(spacers.items())):
            sid[sq] = f"s{i}"
            fh.write(f"s{i}\t{sq}\t{int(d['new'])}\t{','.join(sorted(d['arrays']))}\n")
    pats = set(spacers) | {rc(s) for s in spacers}
    with open(f"{a.out}/spacers.patterns", "w") as fh:
        fh.write("\n".join(sorted(pats)) + "\n")
    hits = f"{a.out}/spacer_reads.hits"
    if not os.path.exists(hits + ".done"):
        run(f"pigz -dc -p 4 {shlex.quote(a.fastq)} | grep -B1 -F -f {a.out}/spacers.patterns | grep -v '^--$' || true", hits)
        open(hits + ".done", "w").close()
    lines = [x.rstrip("\n") for x in open(hits)]
    # a fast lookup: spacers by their first 16 nt (both strands)
    by16 = collections.defaultdict(list)
    for sq in spacers:
        by16[sq[:16]].append((sq, "+"))
        by16[rc(sq)[:16]].append((rc(sq), "-"))
    n_reads, kinds = 0, collections.Counter()
    with open(f"{a.out}/protospacer_hits.tsv", "w") as fh, open(f"{a.out}/protospacer_reads.fa", "w") as fa:
        fh.write("read\tread_len\tspacer_id\tstrand\tstart\tend\tkind\n")
        for head, seq in zip(lines[0::2], lines[1::2]):
            if not head.startswith("@") or set(seq) - set("ACGTN"):
                continue
            name = head[1:].split()[0]
            n_reads += 1
            found = []
            for i in range(len(seq) - 15):
                for sq, strand in by16.get(seq[i:i + 16], ()):
                    if seq.startswith(sq, i):
                        found.append((sid[sq if strand == "+" else rc(sq)], strand, i, i + len(sq)))
            proto = False
            for spid, strand, s, e in found:
                kind = read_kind(seq, s, e)
                kinds[kind] += 1
                proto |= kind == "protospacer"
                fh.write(f"{name}\t{len(seq)}\t{spid}\t{strand}\t{s + 1}\t{e}\t{kind}\n")
            if proto:
                fa.write(f">{name}\n{seq}\n")
    log(f"{n_reads} reads hold a spacer; hits by kind: {dict(kinds)}")
    if a.scan_only:
        log("scan done (--scan-only: no pool, no index)")
        return
    # the pool: plain FASTA with an index for random access, and the minimap2 index of all reads
    pool = f"{a.out}/reads.fa"
    if not os.path.exists(pool + ".fai"):
        run(f"seqkit fq2fa -j 4 {shlex.quote(a.fastq)} -o {pool}")
        run(f"samtools faidx {pool}")
    if not os.path.exists(f"{a.out}/reads.mmi"):
        run(f"minimap2 -x map-hifi -I 100G -t {a.threads} -d {a.out}/reads.mmi {pool}")
    log("prep done")


def csv_rows(path, sep="\t"):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split(sep)
        for line in fh:
            f = line.rstrip("\n").split(sep)
            yield dict(zip(head, f + [""] * (len(head) - len(f))))


# ======================================================================== walk
class Walk:
    def __init__(self, wid, seed_name, seq):
        self.id, self.seed, self.seq = wid, seed_name, seq
        self.open = {"right": True, "left": True}
        self.stop = {"right": "", "left": ""}
        self.circular, self.rounds, self.branches = False, 0, 0
        self.support = []                                 # reads of the winning group at every extension
        self.reads = set([seed_name])


def identity_common(a, b, cap=20000):
    L = min(len(a), len(b), cap)
    if L == 0:
        return 0.0
    d = edlib.align(a[:L], b[:L], mode="NW", task="distance", k=int(0.01 * L) + 1)["editDistance"]
    return 0.0 if d < 0 else 1 - d / L


def choose(overhangs, min_id):
    """overhangs: [(ext, read)] -> (ext to append, support, branch?, n_candidates) or None."""
    ov = sorted(overhangs, key=lambda x: -len(x[0]))[:40]
    n = len(ov)
    agree = [[i == j or identity_common(ov[i][0], ov[j][0]) >= min_id for j in range(n)] for i in range(n)]
    groups = [[j for j in range(n) if agree[i][j]] for i in range(n)]
    best = max(range(n), key=lambda i: (len(groups[i]), len(ov[i][0])))
    g = groups[best]
    rest = [i for i in range(n) if i not in g]
    branch = False
    if rest:
        other = max(rest, key=lambda i: len([j for j in groups[i] if j in rest]))
        k = len([j for j in groups[other] if j in rest])
        branch = k >= 2 and k >= 0.25 * len(g)
    lens = sorted((len(ov[j][0]) for j in g), reverse=True)
    if len(g) < 2:
        return None, 1, branch, [ov[j][1] for j in g]
    return ov[best][0][:lens[1]], len(g), branch, [ov[j][1] for j in g]


def closes(seq, head=3000, min_id=0.99):
    """Position P where the walk starts again (seq[P:] == seq[:len-P]), or None."""
    if len(seq) < 2 * head + 1000:
        return None
    h = seq[:head]
    r = edlib.align(h, seq[head + 1000:], mode="HW", task="locations", k=int((1 - min_id) * head))
    if r["editDistance"] < 0:
        return None
    for st, _ in r["locations"]:
        P = head + 1000 + st
        tail = seq[P:]
        if identity_common(tail, seq[:len(tail)], cap=10 ** 9) >= min_id:
            return P
    return None


def tip_recurs(seq, tip=2000, min_id=0.99):
    """The last tip nt found earlier in the walk, away from its start (a repeat inside the element)."""
    if len(seq) < 3 * tip:
        return False
    r = edlib.align(seq[-tip:], seq[tip:-tip - 500], mode="HW", task="distance", k=int((1 - min_id) * tip))
    return r["editDistance"] >= 0


def cmd_walk(a):
    pool = pysam.FastaFile(f"{a.out}/reads.fa")
    proto = {r.name: r.sequence for r in pysam.FastxFile(f"{a.out}/protospacer_reads.fa")}
    log(f"{len(proto)} protospacer reads")
    if not proto:
        open(f"{a.out}/walks.fa", "w").close()
        return
    # clusters of protospacer reads: one walk per cluster, seeded by its longest read
    run(f"minimap2 -c -x map-hifi -p 0 -N 200 -t {a.threads} {a.out}/protospacer_reads.fa {a.out}/protospacer_reads.fa",
        f"{a.out}/proto_vs_proto.paf")
    parent = {n: n for n in proto}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for h in paf(f"{a.out}/proto_vs_proto.paf"):
        if h["q"] == h["t"]:
            continue
        blk = h["qe"] - h["qs"]
        if blk >= min(3000, 0.5 * min(h["ql"], h["tl"])) and h["nm"] / h["bl"] >= 0.98:
            parent[find(h["q"])] = find(h["t"])
    clusters = collections.defaultdict(list)
    for n in proto:
        clusters[find(n)].append(n)
    seeds = sorted((max(c, key=lambda n: len(proto[n])) for c in clusters.values()), key=lambda n: -len(proto[n]))
    T = a.end_trim
    trim = (lambda x: x[T:len(x) - T]) if T else (lambda x: x)
    if a.max_seeds:
        seeds = seeds[:a.max_seeds]
    log(f"{len(clusters)} clusters of protospacer reads -> {len(seeds)} walks")
    walks = [Walk(f"w{i}", n, trim(proto[n])) for i, n in enumerate(seeds)]
    slack = T + 30                                # the unaligned end of an overlap: primer left on a read + errors
    tipfa, tippaf = f"{a.out}/round_tips.fa", f"{a.out}/round_tips.paf"
    rnd = 0
    while True:
        active = [(w, side) for w in walks for side in ("right", "left") if w.open[side]]
        if not active:
            break
        rnd += 1
        with open(tipfa, "w") as fh:
            for w, side in active:
                s = w.seq if side == "right" else rc(w.seq)
                fh.write(f">{w.id}|{side}\n{s[-a.tip:]}\n")
        run(f"minimap2 -c -x map-hifi -p 0 -N 500 --secondary=yes -t {a.threads} {a.out}/reads.mmi {tipfa}", tippaf)
        hits = collections.defaultdict(list)
        for h in paf(tippaf):
            hits[h["q"]].append(h)
        by_id = {w.id: w for w in walks}
        grown = 0
        for w, side in active:
            ov = []
            for h in hits.get(f"{w.id}|{side}", ()):
                if h["qe"] < h["ql"] - slack or h["qe"] - h["qs"] < min(a.min_overlap, int(0.8 * h["ql"])):
                    continue
                if h["nm"] / h["bl"] < a.min_identity:
                    continue
                if h["qs"] > slack and not (h["ts"] <= slack if h["strand"] == "+" else h["te"] >= h["tl"] - slack):
                    continue                              # a local hit (repeat), not an overlap
                off = h["ql"] - h["qe"]
                if h["strand"] == "+":
                    ext = pool.fetch(h["t"], h["te"] + off, h["tl"] - T) if h["te"] + off < h["tl"] - T else ""
                else:
                    ext = rc(pool.fetch(h["t"], T, h["ts"] - off)) if h["ts"] - off > T else ""
                if len(ext) >= a.min_ext:
                    ov.append((ext.upper(), h["t"]))
            if not ov:
                w.open[side], w.stop[side] = False, "no_reads"
                continue
            ext, support, branch, names = choose(ov, a.min_identity)
            w.branches += branch
            if ext is None:
                w.open[side], w.stop[side] = False, "single_read"
                continue
            w.seq = w.seq + ext if side == "right" else rc(ext) + w.seq
            w.support.append(support)
            w.reads.update(names)
            w.rounds += 1
            grown += 1
            P = closes(w.seq)
            if P is not None:
                w.seq, w.circular = w.seq[:P], True
                w.open = {"right": False, "left": False}
                w.stop = {"right": "circle", "left": "circle"}
                continue
            end = w.seq if side == "right" else rc(w.seq)
            if tip_recurs(end):
                w.open[side], w.stop[side] = False, "self_repeat"
            elif len(w.seq) >= a.max_len:
                w.open = {"right": False, "left": False}
                w.stop = {k: (v or "budget") for k, v in w.stop.items()}
        # walks that ran into an earlier walk stop (the earlier one carries on)
        for i, w in enumerate(walks):
            if not any(w.open.values()) or w.circular:
                continue
            for side in ("right", "left"):
                if not w.open[side]:
                    continue
                end = (w.seq if side == "right" else rc(w.seq))[-2000:]
                for v in walks[:i]:
                    if len(end) == 2000 and (edlib.align(end, v.seq, mode="HW", task="distance", k=20)["editDistance"] >= 0
                                             or edlib.align(end, rc(v.seq), mode="HW", task="distance", k=20)["editDistance"] >= 0):
                        w.open[side], w.stop[side] = False, f"joined:{v.id}"
                        break
        n_open = sum(any(w.open.values()) for w in walks)
        log(f"round {rnd}: {len(active)} ends tried, {grown} grown, {n_open} walks open, "
            f"{sum(w.circular for w in walks)} circular, longest {max(len(w.seq) for w in walks):,}")
        write_walks(a.out, walks)
    write_walks(a.out, walks)
    log("walk done")


def write_walks(out, walks):
    with open(f"{out}/walks.fa.tmp", "w") as fa, open(f"{out}/walks.tsv.tmp", "w") as fh:
        fh.write("walk\tseed\tlength\tcircular\trounds\tstop_right\tstop_left\tbranches\tmedian_support\tmin_support\n")
        for w in walks:
            sp = sorted(w.support)
            fa.write(f">{w.id} len={len(w.seq)} circular={int(w.circular)}\n{w.seq}\n")
            fh.write(f"{w.id}\t{w.seed}\t{len(w.seq)}\t{int(w.circular)}\t{w.rounds}\t{w.stop['right']}\t"
                     f"{w.stop['left']}\t{w.branches}\t{sp[len(sp) // 2] if sp else ''}\t{sp[0] if sp else ''}\n")
    os.replace(f"{out}/walks.fa.tmp", f"{out}/walks.fa")
    os.replace(f"{out}/walks.tsv.tmp", f"{out}/walks.tsv")


# ======================================================================== summary
HALLMARK = ("PF03354", "PF04466", "PF03237", "PF05876", "PF04860", "PF05133", "PF05065", "PF03864", "PF01510")


def cmd_polish(a):
    """Every read of the pool mapped onto the walks (each walk doubled-up at its origin when circular is not needed:
    reads across the origin are clipped, a few hundred bases); majority consensus (samtools consensus) and depth."""
    bam = f"{a.out}/reads_on_walks.bam"
    if not os.path.exists(bam + ".bai"):
        run(f"minimap2 -a -x map-hifi --secondary=no -t {a.threads} {a.out}/walks.fa {a.out}/reads.fa "
            f"| samtools view -b -F 0x904 -q 1 - | samtools sort -@ 4 -o {bam} -")
        run(f"samtools index {bam}")
    run(f"samtools consensus -a --show-del no --show-ins yes -d 2 -f fasta {bam}", f"{a.out}/walks.polished.fa.tmp")
    seqs = {}
    for r in pysam.FastxFile(f"{a.out}/walks.polished.fa.tmp"):
        seqs[r.name] = r.sequence
    raw = {r.name: r.sequence for r in pysam.FastxFile(f"{a.out}/walks.fa")}
    with open(f"{a.out}/walks.polished.fa", "w") as fh:
        for n, s0 in raw.items():
            s = seqs.get(n, s0)
            if s.count("N") > 0.01 * len(s):            # too few reads for a consensus over a stretch: keep the walk
                s = s0
            fh.write(f">{n}\n{s}\n")
    os.remove(f"{a.out}/walks.polished.fa.tmp")
    run(f"samtools coverage {bam}", f"{a.out}/walks_depth.tsv")
    log("polish done")


def cmd_summary(a):
    import pyhmmer
    import pyrodigal
    src = f"{a.out}/walks.polished.fa" if os.path.exists(f"{a.out}/walks.polished.fa") else f"{a.out}/walks.fa"
    walks = {r.name: r.sequence for r in pysam.FastxFile(src)}
    info = {r["walk"]: r for r in csv_rows(f"{a.out}/walks.tsv")}
    depth = {}
    if os.path.exists(f"{a.out}/walks_depth.tsv"):
        depth = {r["#rname"]: r["meandepth"] for r in csv_rows(f"{a.out}/walks_depth.tsv")}
    # protospacer reads on the walks
    run(f"minimap2 -c -x map-hifi -t {a.threads} {src} {a.out}/protospacer_reads.fa", f"{a.out}/proto_on_walks.paf")
    on = {}
    for h in paf(f"{a.out}/proto_on_walks.paf"):
        if h["nm"] / h["bl"] >= 0.99 and h["qe"] - h["qs"] >= 0.9 * h["ql"]:
            if h["q"] not in on or h["nm"] > on[h["q"]][1]:
                on[h["q"]] = (h["t"], h["nm"])
    sp = {r["spacer_id"]: r for r in csv_rows(f"{a.out}/spacers.tsv")}
    per_walk = collections.defaultdict(set)
    for r in csv_rows(f"{a.out}/protospacer_hits.tsv"):
        if r["kind"] == "protospacer" and r["read"] in on:
            per_walk[on[r["read"]][0]].add(r["spacer_id"])
    with open(f"{a.out}/walk_spacers.tsv", "w") as fh:
        fh.write("walk\tspacer_id\tnew\tarrays\n")
        for w, ids in sorted(per_walk.items()):
            for i in sorted(ids):
                fh.write(f"{w}\t{i}\t{sp[i]['new']}\t{sp[i]['arrays']}\n")
    # against the sample assembly
    run(f"minimap2 -c -x asm10 -t {a.threads} {shlex.quote(a.assembly)} {src}", f"{a.out}/walks_on_assembly.paf")
    cov = collections.defaultdict(list)
    best = {}
    for h in paf(f"{a.out}/walks_on_assembly.paf"):
        if h["nm"] / h["bl"] < 0.95:
            continue
        cov[h["q"]].append((h["qs"], h["qe"]))
        if h["q"] not in best or h["qe"] - h["qs"] > best[h["q"]][1]:
            best[h["q"]] = (h["t"], h["qe"] - h["qs"], h["tl"])
    # hallmark genes
    hmm_path = f"{a.out}/hallmarks.hmm"
    if not os.path.exists(hmm_path):
        names = {}
        # written under a temporary name: a run that dies here must not leave an empty file that the next run trusts
        with pyhmmer.plan7.HMMFile(a.pfam) as hf:
            with open(hmm_path + ".tmp", "wb") as out:
                for h in hf:
                    acc = h.accession or b""
                    acc = (acc.decode() if isinstance(acc, bytes) else acc).split(".")[0]
                    if acc in HALLMARK:
                        h.write(out)
                        names[acc] = h.name.decode() if isinstance(h.name, bytes) else h.name
        os.replace(hmm_path + ".tmp", hmm_path)
        log(f"hallmark HMMs: {names}")
    with pyhmmer.plan7.HMMFile(hmm_path) as hf:
        hmms = list(hf)
    finder = pyrodigal.GeneFinder(meta=True)
    alph = pyhmmer.easel.Alphabet.amino()
    marks = collections.defaultdict(set)
    prots = []
    for w, s in walks.items():
        for i, g in enumerate(finder.find_genes(s.encode())):
            prots.append(pyhmmer.easel.TextSequence(name=f"{w}|{i}".encode(), sequence=g.translate()).digitize(alph))
    if prots:
        for hits in pyhmmer.hmmsearch(hmms, prots, cpus=a.threads, E=1e-5):
            for h in hits:
                if h.included:
                    marks[(h.name.decode() if isinstance(h.name, bytes) else h.name).split("|")[0]].add(hits.query.name.decode() if isinstance(hits.query.name, bytes) else hits.query.name)
    with open(f"{a.out}/walks_summary.tsv", "w") as fh:
        fh.write("walk\tlength\tcircular\tstop_right\tstop_left\tdepth\tmedian_support\tbranches\tspacers\tnew_spacers\tarrays\t"
                 "assembly_covered\tbest_assembly_contig\tbest_contig_len\tbest_contig_circular\thallmarks\n")
        for w, s in walks.items():
            iv = sorted(cov.get(w, []))
            covered, cur = 0, (-1, -1)
            for st, en in iv:
                if st > cur[1]:
                    covered += max(0, cur[1] - cur[0])
                    cur = (st, en)
                else:
                    cur = (cur[0], max(cur[1], en))
            covered += max(0, cur[1] - cur[0])
            ids = per_walk.get(w, set())
            arrays = sorted({x for i in ids for x in sp[i]["arrays"].split(",") if x})
            b = best.get(w, ("", 0, 0))
            r = info[w]
            fh.write(f"{w}\t{len(s)}\t{r['circular']}\t{r['stop_right']}\t{r['stop_left']}\t{depth.get(w, '')}\t{r['median_support']}\t"
                     f"{r['branches']}\t{len(ids)}\t{sum(sp[i]['new'] == '1' for i in ids)}\t{','.join(arrays)}\t"
                     f"{round(covered / len(s), 3)}\t{b[0]}\t{b[2]}\t{int(b[0].endswith('_C')) if b[0] else ''}\t"
                     f"{','.join(sorted(marks.get(w, ())))}\n")
    log("summary done")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prep")
    p.add_argument("--sample", required=True)
    p.add_argument("--fastq", required=True)
    p.add_argument("--genomes-dir", required=True)
    p.add_argument("--scan-only", action="store_true", help="stop after the spacer search (no read pool, no index)")
    p.add_argument("--out", required=True)
    p.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 4)))
    p = sub.add_parser("walk")
    p.add_argument("--out", required=True)
    p.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 4)))
    p.add_argument("--tip", type=int, default=8000)
    p.add_argument("--min-overlap", type=int, default=1000)
    p.add_argument("--min-identity", type=float, default=0.98,
                   help="overlap and agreement identity; 0.99 stalls in microdiverse phage populations (hot springs)")
    p.add_argument("--end-trim", type=int, default=0,
                   help="bases dropped from both ends of every read (30 for libraries with the SMART PCR primer left on)")
    p.add_argument("--min-ext", type=int, default=500)
    p.add_argument("--max-len", type=int, default=400000)
    p.add_argument("--max-seeds", type=int, default=0, help="0 = every cluster")
    p = sub.add_parser("polish")
    p.add_argument("--out", required=True)
    p.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 4)))
    p = sub.add_parser("summary")
    p.add_argument("--out", required=True)
    p.add_argument("--assembly", required=True)
    p.add_argument("--pfam", default="/shared/db/pfam/36/Pfam-A.hmm")
    p.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 4)))
    a = ap.parse_args()
    {"prep": cmd_prep, "walk": cmd_walk, "polish": cmd_polish, "summary": cmd_summary}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
