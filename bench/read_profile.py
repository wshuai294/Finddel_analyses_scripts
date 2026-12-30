#!/usr/bin/env python
"""Estimate an EMPIRICAL HiFi error profile from real reads, for bench/simulate.py --read-model empirical:<json>.

Why (2026-10-03, results/mac_readmodel): the real susan reads have 0.45 errors per kb, 70 % of them insertions and
82 % of the indels inside homopolymer runs; `mutate_hifi` draws 2.05 per kb uniformly. The profile below is what a
context-aware mutator needs and nothing more:
  per_read        the distribution of per-read error rates (errors per aligned kb), so a simulated read draws its own
                  rate the way real reads differ from each other (a few reads carry most errors)
  sub_rate        substitutions per aligned base (outside and inside runs alike)
  hp[k]           for homopolymer runs of length k (k = 1 .. K, the last bin open): the rate of one-base deletions and
                  one-base insertions PER RUN (an error in a run of k identical bases counts once for the run)
  nonhp_ins / nonhp_del  insertion / deletion events per base that are not a homopolymer event
Measured from a minimap2 map-hifi --cs alignment of the reads against their own reference; indels >= 50 bp are
structural and excluded; clips ignored. Reads must be the reference's own strain's (a contig's primaries).

Usage: python bench/read_profile.py --ref contig.fa --reads reads.fa [--threads 4] [--max-k 10] -o profile.json
"""
import argparse
import json
import re
import subprocess
from collections import Counter

CS = re.compile(r"(:[0-9]+|\*[a-z][a-z]|\+[a-z]+|-[a-z]+)")


def runs_of(seq):
    """start -> (base, length) of every maximal homopolymer run; also position -> run start."""
    starts = {}
    pos2run = {}
    i, n = 0, len(seq)
    while i < n:
        j = i
        while j < n and seq[j] == seq[i]:
            j += 1
        starts[i] = (seq[i], j - i)
        for p in range(i, j):
            pos2run[p] = i
        i = j
    return starts, pos2run


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--reads", required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--max-k", type=int, default=10)
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()
    ref = "".join(l.strip() for l in open(a.ref) if not l.startswith(">")).lower()
    starts, pos2run = runs_of(ref)
    K = a.max_k
    paf = subprocess.run(["minimap2", "-cx", "map-hifi", "--cs", "-t", str(a.threads), "--secondary=no", a.ref, a.reads],
                         capture_output=True, text=True, check=True).stdout
    # opportunities: runs of each length covered by the aligned reads (counted per read)
    run_cov = Counter()        # k -> number of (read, run) pairs fully inside the aligned block
    base_cov = 0
    hp_del = Counter(); hp_ins = Counter()
    sub = ins_other = del_other = 0
    per_read = []
    seen = set()
    for line in paf.splitlines():
        f = line.split("\t")
        if f[0] in seen or "tp:A:P" not in line:
            continue
        seen.add(f[0])
        ts, te = int(f[7]), int(f[8])
        cs = next(x for x in f[12:] if x.startswith("cs:Z:"))[5:]
        # runs fully inside [ts, te)
        p = ts
        while p < te:
            r0 = pos2run[p]
            b, k = starts[r0]
            if r0 >= ts and r0 + k <= te:
                run_cov[min(k, K)] += 1
            p = r0 + k
        base_cov += te - ts
        errs = 0
        tpos = ts
        for tok in CS.findall(cs):
            if tok[0] == ":":
                tpos += int(tok[1:])
            elif tok[0] == "*":
                sub += 1; errs += 1; tpos += 1
            elif tok[0] == "+":
                k = len(tok) - 1
                if k >= 50:
                    continue
                errs += 1
                b = tok[1]
                # a homopolymer insertion: one base (or a run of one base) equal to the run it sits beside
                if len(set(tok[1:])) == 1 and ((tpos < len(ref) and ref[tpos] == b) or (tpos > 0 and ref[tpos - 1] == b)):
                    r0 = pos2run[tpos] if tpos < len(ref) and ref[tpos] == b else pos2run[tpos - 1]
                    hp_ins[min(starts[r0][1], K)] += 1
                else:
                    ins_other += 1
            else:
                k = len(tok) - 1
                if k >= 50:
                    tpos += k; continue
                errs += 1
                b = tok[1]
                if len(set(tok[1:])) == 1:
                    r0 = pos2run[tpos]
                    hp_del[min(starts[r0][1], K)] += 1
                else:
                    del_other += 1
                tpos += k
        per_read.append(round(1000 * errs / max(1, te - ts), 4))
    per_read.sort()
    hp = {}
    for k in range(1, K + 1):
        n = run_cov[k]
        hp[k] = dict(runs=n, del_rate=hp_del[k] / n if n else 0.0, ins_rate=hp_ins[k] / n if n else 0.0)
    prof = dict(source=dict(ref=a.ref, reads=a.reads, n_reads=len(per_read), aligned_bases=base_cov),
                sub_rate=sub / max(1, base_cov), nonhp_ins=ins_other / max(1, base_cov), nonhp_del=del_other / max(1, base_cov),
                hp=hp, max_k=K,
                per_read_err_per_kb=dict(mean=sum(per_read) / max(1, len(per_read)),
                                         quantiles={str(q): per_read[int(q * (len(per_read) - 1))] for q in (0.1, 0.25, 0.5, 0.75, 0.9, 0.99)},
                                         sample=per_read[::max(1, len(per_read) // 2000)]))
    json.dump(prof, open(a.out, "w"), indent=1)
    print(f"{len(per_read)} reads, {base_cov/1e6:.1f} Mb aligned; sub {prof['sub_rate']*1e3:.3f}/kb, non-hp ins {prof['nonhp_ins']*1e3:.3f}/kb, "
          f"non-hp del {prof['nonhp_del']*1e3:.3f}/kb; per-read errors/kb median {prof['per_read_err_per_kb']['quantiles']['0.5']} q90 {prof['per_read_err_per_kb']['quantiles']['0.9']}")
    for k in range(1, K + 1):
        print(f"  hp k={k}{'+' if k == K else ''}: runs {hp[k]['runs']}, del/run {hp[k]['del_rate']:.2e}, ins/run {hp[k]['ins_rate']:.2e}")


if __name__ == "__main__":
    main()
