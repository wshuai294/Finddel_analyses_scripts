#!/usr/bin/env python3
"""Assemble the element a spacer was taken from when no assembled sequence holds it (bench only).

A new spacer "without a target" may still have its protospacer in a few raw reads (bench/crispr_prophage_raw_sources.py,
raw_source_reads.fa). Those reads are the seeds. The reads of the same molecule population are recruited from ALL raw
reads of the sample (--reads: the pool FASTA with its faidx index, one minimap2 pass per round), round by round:

  a read joins when it overlaps a read of the set over >= --min-ovl nt at a gap-compressed divergence <= --max-div
  (0.5 %: HiFi reads of one strain; a relative at 97 % does not pass), and the alignment is a proper overlap (on each
  side the alignment runs to the end of one of the two reads, <= --max-hang nt left over: a local match inside both
  reads is a shared repeat or a mosaic block, no overlap).

The set must not run along sequence that is assembled already. With --host a read that lies on the host genome over
>= 90 % of its length (all its alignments together) at <= --host-div (5 %: the chromosome of a related strain is chromosome too; a first run that
asked for 0.5 % walked 18 Mb along a relative of the host) is kept out; with --known a read that lies on an assembled
element over >= 90 % at <= --max-div is that element and is kept out. A read that is part known, part new is kept: it
is the junction, and nothing is recruited from its known part because the next read there is refused. What comes out
is the sequence only the unassembled element has, with the reads that tie it to known sequence.

Output in --out: round_<k>.paf.gz (filtered), recruited.fa, recruited.tsv (read, round, length, the read it joined by,
overlap, divergence), done.

layout: a path of the recruited reads between two named reads (e.g. the read with the host junction and a read with
the protospacer), see layout().

Usage: python bench/crispr_unassembled_phage.py layout --dir DIR --start READ --strand + --goal READ --out-fasta X.fa
       python bench/crispr_unassembled_phage.py recruit --seeds seeds.fa --reads pool.fa --out DIR
           [--host genome.fa] [--threads 8] [--rounds 12]
"""
import argparse
import collections
import gzip
import os
import subprocess
import sys

import pysam


def read_fasta(path):
    name, out = None, {}
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        elif name:
            out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


def proper_overlap(f, max_hang):
    """PAF fields -> True when the alignment reaches an end of one of the two reads on each side."""
    ql, qs, qe, strand, tl, ts, te = int(f[1]), int(f[2]), int(f[3]), f[4], int(f[6]), int(f[7]), int(f[8])
    q_left, q_right = qs, ql - qe
    t_left, t_right = (ts, tl - te) if strand == "+" else (tl - te, ts)
    return min(q_left, t_left) <= max_hang and min(q_right, t_right) <= max_hang


def paf_hits(cmd, min_ovl, max_div, max_hang, keep):
    """Run minimap2 and yield the PAF lines that pass; every passing line is also written to keep."""
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, text=True, executable="/bin/bash")
    with gzip.open(keep, "wt") as out:
        for line in p.stdout:
            f = line.rstrip("\n").split("\t")
            if int(f[10]) < min_ovl:
                continue
            de = next((float(x[5:]) for x in f[12:] if x.startswith("de:f:")), 1.0)
            if de > max_div or not proper_overlap(f, max_hang):
                continue
            out.write(line)
            yield f, de
    if p.wait():
        sys.exit(f"minimap2 failed: {cmd}")


def recruit(a):
    os.makedirs(a.out, exist_ok=True)
    reads = read_fasta(a.seeds)
    info = {r: dict(round=0, by="seed", ovl=0, div=0.0) for r in reads}
    pool = pysam.FastaFile(a.reads)
    new = set(reads)
    for k in range(1, a.rounds + 1):
        tgt = f"{a.out}/round_{k}.targets.fa"
        with open(tgt, "w") as fh:                       # only the reads of the last round can add reads
            for r in sorted(new):
                fh.write(f">{r}\n{reads[r]}\n")
        cmd = f"minimap2 -x map-hifi -c -N 20 -t {a.threads} {tgt} {a.reads} 2> {a.out}/round_{k}.log"
        best = {}
        for f, de in paf_hits(cmd, a.min_ovl, a.max_div, a.max_hang, f"{a.out}/round_{k}.paf.gz"):
            q = f[0]
            if q in reads:
                continue
            if q not in best or int(f[10]) > best[q][1]:
                best[q] = (f[5], int(f[10]), de)
        if not best:
            print(f"round {k}: nothing new", flush=True)
            break
        seqs = {n: pool.fetch(n).upper() for n in sorted(best)}
        host = set()
        if (a.host or a.known) and seqs:
            q = f"{a.out}/round_{k}.new.fa"
            open(q, "w").write("".join(f">{n}\n{s}\n" for n, s in seqs.items()))
            # (subject, largest divergence): the chromosome also when the read is a related strain's, a known element
            # only when the read is that element itself
            for ref, div in ((a.host, a.host_div), (a.known, a.max_div)):
                if not ref:
                    continue
                out = subprocess.run(f"minimap2 -x map-hifi -c --secondary=no -t {a.threads} {ref} {q} 2>/dev/null",
                                     shell=True, capture_output=True, text=True).stdout
                on = collections.Counter()               # per read, the bases of all its alignments together: a read
                for line in out.splitlines():            # of a related strain is split by every indel of that strain
                    f = line.split("\t")
                    de = next((float(x[5:]) for x in f[12:] if x.startswith("de:f:")), 1.0)
                    if de <= div:
                        on[f[0]] += int(f[3]) - int(f[2])
                host |= {n for n, v in on.items() if v >= 0.9 * len(seqs[n])}
        new = set()
        for n, s in seqs.items():
            info[n] = dict(round=k, by=best[n][0], ovl=best[n][1], div=best[n][2], host=int(n in host))
            if n in host:
                continue
            reads[n] = s
            new.add(n)
        print(f"round {k}: {len(best)} reads overlap, {len(host)} lie on the host or a known element and stay out, set = {len(reads)} reads, "
              f"{sum(map(len, reads.values())):,} nt", flush=True)
        if not new:
            break
    with open(f"{a.out}/recruited.fa", "w") as fh:
        for r, s in reads.items():
            fh.write(f">{r}\n{s}\n")
    with open(f"{a.out}/recruited.tsv", "w") as fh:
        fh.write("read\tround\tlength\tjoined_by\toverlap\tdivergence\thost_read\n")
        for r, d in info.items():
            fh.write(f"{r}\t{d['round']}\t{len(reads[r]) if r in reads else ''}\t{d['by']}\t{d['ovl']}\t{d['div']:.4f}\t{d.get('host', 0)}\n")
    open(f"{a.out}/done", "w").write("ok\n")


def layout(a):
    """A path of reads from --start (read id, strand) to one of --goal through proper overlaps (>= --min-ovl nt at <=
    --max-div, <= --max-hang nt left over), the fewest reads, longest extensions first; the sequence is the reads
    themselves, switched at the end of each overlap (HiFi reads, no consensus). Writes --out-fasta and prints the path.
    No path = no read continues the start read's molecule at that identity (a relative at 2 % is another variant)."""
    comp = str.maketrans("ACGT", "TGCA")
    rc = lambda x: x.translate(comp)[::-1]
    reads = read_fasta(f"{a.dir}/recruited.fa")
    key = {r.split("/")[1] if "/" in r else r: r for r in reads}
    ava = f"{a.dir}/ava.paf"
    if not os.path.exists(ava):
        subprocess.run(f"minimap2 -x ava-pb -c -N 50 -t {a.threads} {a.dir}/recruited.fa {a.dir}/recruited.fa > {ava}.tmp "
                       f"2> /dev/null && mv {ava}.tmp {ava}", shell=True, check=True)
    edges = collections.defaultdict(list)
    for line in open(ava):
        f = line.rstrip().split("\t")
        q, ql, qs, qe, st, t, tl, ts, te = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[6]), int(f[7]), int(f[8])
        de = next((float(x[5:]) for x in f[12:] if x.startswith("de:f:")), 1.0)
        if q == t or int(f[10]) < a.min_ovl or de > a.max_div:
            continue
        for flip in (False, True):                       # the pair seen with q forward, then with q reversed
            if not flip:
                a_s, a_e, b_s, b_e, bst = qs, qe, (ts if st == "+" else tl - te), (te if st == "+" else tl - ts), st
            else:
                a_s, a_e, b_s, b_e = ql - qe, ql - qs, (tl - te if st == "+" else ts), (tl - ts if st == "+" else te)
                bst = "-" if st == "+" else "+"
            a_l, a_r, b_l, b_r = a_s, ql - a_e, b_s, tl - b_e
            qn = (q, "-" if flip else "+")
            if b_l <= a.max_hang and a_r <= a.max_hang and a_l > b_l and b_r > a_r:        # q, then t
                edges[qn].append(((t, bst), a_s - b_s, a_e, b_e, b_r - a_r, de))
            if a_l <= a.max_hang and b_r <= a.max_hang and b_l > a_l and a_r > b_r:        # t, then q
                edges[(t, bst)].append((qn, b_s - a_s, b_e, a_e, a_r - b_r, de))
    start, goals = (key[a.start], a.strand), {key[k] for k in a.goal.split(",")}
    prev, todo, goal = {start: None}, collections.deque([start]), None
    while todo:
        u = todo.popleft()
        if u[0] in goals and u != start:
            goal = u
            break
        for e in sorted(edges[u], key=lambda x: -x[4]):
            if e[0] not in prev:
                prev[e[0]] = (u,) + e[1:]
                todo.append(e[0])
    if not goal:
        sys.exit(f"no path from {a.start} to {a.goal}: {len(prev)} oriented reads reached")
    path, u = [], goal
    while prev[u]:
        path.append((u, prev[u]))
        u = prev[u][0]
    seq, pos = (reads[start[0]] if start[1] == "+" else rc(reads[start[0]])), 0
    print(f"{start[0]}\t{start[1]}\tlength {len(seq)}")
    for v, (u, off, ae, be, ext, de) in reversed(path):
        nxt = reads[v[0]] if v[1] == "+" else rc(reads[v[0]])
        seq, pos = seq[:pos + ae] + nxt[be:], pos + off
        print(f"{v[0]}\t{v[1]}\textends by {ext}\toverlap divergence {de}\tlength {len(seq)}")
    with open(a.out_fasta, "w") as fh:
        fh.write(f">{a.name}\n{seq}\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("recruit")
    r.add_argument("--seeds", required=True)
    r.add_argument("--reads", required=True, help="all raw reads of the sample, FASTA with a faidx index (the pool)")
    r.add_argument("--host", help="the host genome: a read with >= 90 %% of its length on it at <= --host-div stays out")
    r.add_argument("--host-div", type=float, default=0.05)
    r.add_argument("--known", help="assembled elements (records, phage genomes): a read with >= 90 %% of its length on "
                   "one of them at <= --max-div is that element and stays out")
    r.add_argument("--out", required=True)
    r.add_argument("--min-ovl", type=int, default=2000)
    r.add_argument("--max-div", type=float, default=0.005)
    r.add_argument("--max-hang", type=int, default=300)
    r.add_argument("--rounds", type=int, default=12)
    r.add_argument("--threads", type=int, default=8)
    r.set_defaults(func=recruit)
    y = sub.add_parser("layout")
    y.add_argument("--dir", required=True, help="the directory of recruit (recruited.fa)")
    y.add_argument("--start", required=True, help="read id (the ZMW number of a PacBio name) of the first read")
    y.add_argument("--strand", default="+")
    y.add_argument("--goal", required=True, help="read ids, comma separated: the path ends at the first one reached")
    y.add_argument("--out-fasta", required=True)
    y.add_argument("--name", default="path")
    y.add_argument("--min-ovl", type=int, default=1500)
    y.add_argument("--max-div", type=float, default=0.005)
    y.add_argument("--max-hang", type=int, default=300)
    y.add_argument("--threads", type=int, default=8)
    y.set_defaults(func=layout)
    a = ap.parse_args()
    a.func(a)


if __name__ == "__main__":
    main()
