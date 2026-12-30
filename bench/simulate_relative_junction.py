#!/usr/bin/env python
"""Architecture RJ (M146, susan 3589_C 295680, 2026-10-09): a host insertion's R junction beside a RELATIVE's
junction of the same insert material, 27 bp apart.

The real case: 3589_C has a this-strain R junction at 295707 into an 82 kb element X (and a second, complete copy of
X inserted at 284310), while the L junction 27 bp to the left, at 295680, is a RELATIVE's: its reads read [X's end]
[the relative's version of the 3589_C flank], five substitutions in 2 kb (0.25 %), and the relative's flank is
assembled as its own contig (94023_L). The 0.99 read bar admits them as carriers, the walks from the two junctions
meet inside X, and an 82 kb "insertion" no host read joins at its L end was PASS.

Built here, on a random host contig (all sequence random, so nothing is in the reference by chance):
- cells A (--af-a): X inserted at P1 (both junctions the host's: the true insertion, closes by walking);
- cells B (--af-b): host[P2:P2+D] replaced by X[:XB] (REP; the host's R junction at P2 enters X, its L junction is
  P2+D, D bases away);
- a relative at --rel-depth: [Y][X][host[P2-27:] with --rel-snps substitutions per kb], assembled in the reference
  (ref_multi.fa) as the contig rel = X[-12000:] + flank'[:--rel-flank] (the 10976_L + 94023_L pieces).
Truth: INS X at P1, REP P2+1..P2+D with X[:XB]. The false record this architecture produces at HEAD is an INS of X
at P2 (the host R junction joined to the relative's L junction by distance and closed by the walks)."""
import argparse, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from simulate import mutate_hifi, rand_seq


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--host-len", type=int, default=200000)
    ap.add_argument("--x-len", type=int, default=40000)
    ap.add_argument("--xb-len", type=int, default=10000)
    ap.add_argument("--del-len", type=int, default=8000)
    ap.add_argument("--depth", type=float, default=30)
    ap.add_argument("--af-a", type=float, default=0.3)
    ap.add_argument("--af-b", type=float, default=0.3)
    ap.add_argument("--rel-depth", type=float, default=15)
    ap.add_argument("--rel-snps", type=float, default=2.5, help="substitutions per kb of the relative's flank")
    ap.add_argument("--read-mean", type=int, default=6000)
    ap.add_argument("--rel-flank", type=int, default=3000, help="bases of the relative's flank in its reference contig "
                    "(94023_L holds ~4 kb): a relative read running further is placed primary on the host contig")
    a = ap.parse_args()
    rng = random.Random(f"rj-genome-{a.seed}")
    host = rand_seq(a.host_len, rng=rng)
    X = rand_seq(a.x_len, rng=rng)
    Y = rand_seq(20000, rng=rng)
    P1, P2 = 50000, 130000
    D, XB = a.del_len, a.xb_len
    cell_a = host[:P1] + X + host[P1:]
    cell_b = host[:P2] + X[:XB] + host[P2 + D:]
    q = P2 - 27
    fl = list(host[q:q + 40000])
    step = int(1000 / a.rel_snps) if a.rel_snps else 0
    if step:
        for i in range(step // 2, len(fl), step):
            fl[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[fl[i]]
    fl = "".join(fl)
    rel = Y + X + fl
    rel_ctg = X[-12000:] + fl[:a.rel_flank]
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "ref.fa"), "w") as fh:
        fh.write(">host\n" + "\n".join(host[i:i + 80] for i in range(0, len(host), 80)) + "\n")
    with open(os.path.join(a.out, "ref_multi.fa"), "w") as fh:
        for nm, s in (("host", host), ("rel", rel_ctg)):
            fh.write(f">{nm}\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")
    rr = random.Random(f"rj-reads-{a.seed}")
    n = 0
    with open(os.path.join(a.out, "reads.fq"), "w") as fq:
        def emit(src, depth, tag):
            nonlocal n
            made = 0
            while made < depth * len(src):
                L = max(1000, int(rr.lognormvariate(0, 0.35) * a.read_mean))
                if L >= len(src):
                    continue
                s = rr.randrange(0, len(src) - L)
                seq = mutate_hifi(src[s:s + L], rr)
                if rr.random() < 0.5:
                    seq = seq[::-1].translate(str.maketrans("ACGT", "TGCA"))
                fq.write(f"@{tag}_{n}\n{seq}\n+\n{'I' * len(seq)}\n")
                n += 1; made += L
        emit(host, a.depth * (1 - a.af_a - a.af_b), "ref")
        emit(cell_a, a.depth * a.af_a, "cellA")
        emit(cell_b, a.depth * a.af_b, "cellB")
        emit(rel, a.rel_depth, "rel")
    with open(os.path.join(a.out, "truth.tsv"), "w") as fh:
        fh.write("contig\tstart\tend\ttype\tsize\tins_size\tseq\tallele\taf\tarch\n")
        fh.write(f"host\t{P1}\t{P1}\tINS\t{len(X)}\t{len(X)}\t{X}\t\t{a.af_a}\tRJ_true\n")
        fh.write(f"host\t{P2 + 1}\t{P2 + D}\tREP\t{D}\t{XB}\t{X[:XB]}\t\t{a.af_b}\tRJ_rep\n")
    print(f"{n} reads; X {len(X)} at {P1}; REP {P2 + 1}-{P2 + D} by X[:{XB}]; relative L junction at {q + 1}, "
          f"{a.rel_snps} SNPs/kb, {a.rel_depth}x", file=sys.stderr)


if __name__ == "__main__":
    main()
