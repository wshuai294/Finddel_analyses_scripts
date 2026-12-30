#!/usr/bin/env python3
"""Insertions whose SEQUENCE has repeat structure: the stratum the existing grid cannot contain.

bench/simulate.py draws every payload with `_novel_seq`, which verifies that the inserted sequence is ABSENT
from the reference and, being one random draw, has no internal structure either. That is exactly the one case
the greedy walk of finddel/extend.py cannot get wrong: every tip it ever holds is unique, so the read it picks is
the only read that could have been picked. round 9 made the read POOL realistic (relatives, secondary clips);
the payloads stayed clean, so no benchmark so far touches the repeat weakness.

Here the payload itself is built. Eight architectures, all 24 kb so size is not a confounder, each aimed at one
mechanism of finddel/extend.py:

  A0 random        24 kb novel                                     control: both arms should close it
  A1 tandem_short  1.2 kb unit x 6, units 0.5 % apart              `_choose` (extend.py:113) can jump units
  A2 tandem_long   6 kb unit x 3 (unit > read length)              nothing can resolve it; over-confidence test
  A3 interspersed  two copies of a host IS inside the payload      `shared_sequence` brake (extend.py:201)
  A4 is_flanked    IS + cargo + inverted IS (composite transposon) the round-0 tip IS the repeat
  A5 host_cargo    4 kb taken from the host contig itself          `enters_reference` brake (extend.py:298)
  A6 elsewhere     the same element sits in every relative genome  the walk leaves the carrier genome
                   at ANOTHER locus, with other flanks
  A7 two_allele    two versions of one element, 2 % apart, AF/2    no consensus: the walk mixes haplotypes

The host reference gets `--is-copies` copies of the IS element first, so A3 / A4 have somewhere to be recruited
from, and the relatives carry their OWN random insertions at the same eight positions (the round 9 regime: their
clipped reads reach the host contig as secondary alignments and contaminate every site).

Everything is written in host coordinates, 1-based closed, INS start = end = the base before the insertion.
"""
from __future__ import annotations

import argparse
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mappy  # noqa: E402

from simulate import RC, mutate_hifi, rand_seq, read_fasta, add_read_model_arg, set_read_model  # noqa: E402

PAYLOAD_LEN = 24000
IS_LEN = 1500

ARCHS = ["A0_random", "A1_tandem_short", "A2_tandem_long", "A3_interspersed",
         "A4_is_flanked", "A5_host_cargo", "A6_elsewhere", "A7_two_allele"]


def mutate(seq, d, rng):
    """A copy of `seq` at divergence d (80 % substitutions, 10 % insertions, 10 % deletions, as add_repeats.py)."""
    if d <= 0:
        return seq
    out = []
    for b in seq:
        r = rng.random()
        if r < d * 0.8:
            out.append(rng.choice("ACGT".replace(b, "")))
        elif r < d * 0.9:
            out.append(b); out.append(rng.choice("ACGT"))
        elif r < d:
            continue
        else:
            out.append(b)
    return "".join(out)


def novel(n, rng, idx, what, min_block=300, tries=20):
    """Random sequence verified absent from the (already IS-injected) host reference."""
    if n <= 0:
        return ""
    for _ in range(tries):
        s = rand_seq(n, gc=0.5, rng=rng)
        hit = max((h.mlen for h in idx.map(s)), default=0) if idx is not None else 0
        if hit < min_block:
            return s
        print(f"  redrawing {what}: {hit} bp of the draw already exist in the host")
    raise SystemExit(f"no novel sequence for {what}")


def write_fasta(path, seqs, width=80):
    with open(path, "w") as fh:
        for nm, s in seqs:
            fh.write(f">{nm}\n")
            for i in range(0, len(s), width):
                fh.write(s[i:i + width] + "\n")


# --------------------------------------------------------------------------- the host reference
def build_host(ref, is_elem, n_copies, rng, min_gap=15000, edge=30000, div=0.005):
    """`n_copies` copies of the IS element scattered over the reference, half of them reverse complemented.

    They are part of the reference AND of the donor, so they are not events: they exist so that the payloads of
    A3 / A4 have real relatives to be confused with, exactly as an IS family does in a genome."""
    spots = []
    while len(spots) < n_copies:
        p = rng.randrange(edge, len(ref) - edge)
        if all(abs(p - q) >= min_gap for q in spots):
            spots.append(p)
    spots.sort()
    out, cur, rows = [], 0, []
    for p in spots:
        cp = mutate(is_elem, div, rng)
        if rng.random() < 0.5:
            cp = cp.translate(RC)[::-1]
        out.append(ref[cur:p]); out.append(cp)
        rows.append((len(("".join(out))) - len(cp) + 1, len(cp)))    # 1-based start on the host
        cur = p
    out.append(ref[cur:])
    return "".join(out), rows


# --------------------------------------------------------------------------- the payloads
def build_payloads(host, is_elem, rng, idx, cargo_src, a5_tail: int = 10000, a5_div: float = 0.0):
    """One payload per architecture, all PAYLOAD_LEN bp.

    Returns ({arch: (sequence, unit_len, unit_copies)}, {arch: repeat unit}); the units are written out so the
    scorer can COUNT how many copies of the unit a reported sequence contains, which is how an array collapse
    shows itself (a walk that jumps from copy 2 to copy 5 still has high identity and a plausible sequence)."""
    p = {}
    units = {}
    p["A0_random"] = (novel(PAYLOAD_LEN, rng, idx, "A0"), 0, 0)

    unit = novel(1200, rng, idx, "A1 unit")
    array = "".join(mutate(unit, 0.005, rng) for _ in range(6))
    units["A1_tandem_short"] = unit
    left = novel(8000, rng, idx, "A1 left")
    right = novel(max(PAYLOAD_LEN - len(array) - len(left), 0), rng, idx, "A1 right")
    p["A1_tandem_short"] = ((left + array + right)[:PAYLOAD_LEN], 1200, 6)

    unit2 = novel(6000, rng, idx, "A2 unit")
    array2 = unit2 * 3                                    # identical copies, each longer than any read
    units["A2_tandem_long"] = unit2
    left2 = novel(3000, rng, idx, "A2 left")
    right2 = novel(max(PAYLOAD_LEN - len(array2) - len(left2), 0), rng, idx, "A2 right")
    p["A2_tandem_long"] = ((left2 + array2 + right2)[:PAYLOAD_LEN], 6000, 3)

    a3 = (novel(8000, rng, idx, "A3 a") + mutate(is_elem, 0.005, rng) + novel(5000, rng, idx, "A3 b")
          + mutate(is_elem, 0.005, rng).translate(RC)[::-1])
    a3 += novel(max(PAYLOAD_LEN - len(a3), 0), rng, idx, "A3 c")
    p["A3_interspersed"] = (a3[:PAYLOAD_LEN], IS_LEN, 2)

    core = novel(PAYLOAD_LEN - 2 * IS_LEN, rng, idx, "A4 cargo")
    a4 = mutate(is_elem, 0.005, rng) + core + mutate(is_elem, 0.005, rng).translate(RC)[::-1]
    p["A4_is_flanked"] = (a4[:PAYLOAD_LEN], IS_LEN, 2)

    # A5 = [novel][host block][novel tail of `a5_tail` bp]; the defaults (4 kb block, 10 kb tail) are the arena's.
    # M217's variant (2026-12-05): a 1 kb block and a 5 kb tail (--a5-block 1000 --a5-tail 5000), so that single
    # reads span block + tail + the target flank and big-events writes the false REP block end + 1 .. target
    a5 = (novel(PAYLOAD_LEN - a5_tail - len(cargo_src), rng, idx, "A5 a") + mutate(cargo_src, a5_div, rng)
          + novel(a5_tail, rng, idx, "A5 b"))
    p["A5_host_cargo"] = (a5[:PAYLOAD_LEN], len(cargo_src), 1)
    units["A3_interspersed"] = units["A4_is_flanked"] = is_elem
    units["A5_host_cargo"] = cargo_src

    p["A6_elsewhere"] = (novel(PAYLOAD_LEN, rng, idx, "A6"), 0, 0)

    base = novel(PAYLOAD_LEN, rng, idx, "A7 allele 1")
    alt = mutate(base, 0.02, rng)
    cut = len(alt) // 2
    alt = alt[:cut] + alt[cut + 500:]                     # the two alleles also differ by a 500 bp deletion
    p["A7_two_allele"] = (base, 0, 0)
    p["_A7_alt"] = (alt, 0, 0)
    return p, units


def place(host, n, rng, min_gap=60000, edge=50000, avoid=(), keep_away=10000):
    """n insertion positions on the host, `min_gap` apart and `keep_away` from every IS copy."""
    pos = []
    guard = 0
    while len(pos) < n and guard < 100000:
        guard += 1
        q = rng.randrange(edge, len(host) - edge)
        if any(abs(q - r) < min_gap for r in pos):
            continue
        if any(a <= q + keep_away and q - keep_away <= a + ln for a, ln in avoid):
            continue
        pos.append(q)
    if len(pos) < n:
        raise SystemExit("cannot place the insertion sites")
    return sorted(pos)


def apply_insertions(host, items):
    """items: [(position, sequence)] in host coordinates (1-based base before the insertion)."""
    out, cur = [], 0
    for p, s in sorted(items):
        out.append(host[cur:p]); out.append(s); cur = p
    out.append(host[cur:])
    return "".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--depth", type=float, default=30)
    ap.add_argument("--af", type=float, default=1.0, help="fraction of the host reads drawn from the donor")
    ap.add_argument("--relatives", type=int, default=0)
    ap.add_argument("--relative-depth", type=float, default=0.0)
    ap.add_argument("--relative-div", type=float, default=0.015)
    ap.add_argument("--is-copies", type=int, default=8)
    ap.add_argument("--read-lengths", help="empirical read length distribution, one per line")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--a5-block", type=int, default=4000, help="A5: length of the host block copied into the payload")
    ap.add_argument("--a5-tail", type=int, default=10000, help="A5: novel bases after the block (M217 variant: 5000)")
    ap.add_argument("--a5-div", type=float, default=0.0, help="A5: divergence of the block's copy from its host source")
    add_read_model_arg(ap)
    a = ap.parse_args()
    set_read_model(a.read_model)

    out = a.out
    os.makedirs(out, exist_ok=True)
    layout_rng = random.Random(f"layout-{a.seed}")
    pay_rng = random.Random(f"payload-{a.seed}")
    read_rng = random.Random(f"reads-{a.seed}-{a.af}-{a.depth}")
    rel_rng = random.Random(f"relgenome-{a.seed}-{a.relatives}-{a.relative_div}")
    rel_read_rng = random.Random(f"relreads-{a.seed}-{a.relatives}-{a.relative_depth}-{a.depth}")

    name, ref = read_fasta(a.ref)
    is_elem = rand_seq(IS_LEN, rng=pay_rng)
    host, is_rows = build_host(ref, is_elem, a.is_copies, layout_rng)
    idx = mappy.Aligner(seq=host, preset="asm20")
    if not idx:
        raise SystemExit("cannot index the host reference")

    # the 4 kb of host sequence that A5 carries: taken from a region no insertion site will be placed in
    cargo_start = len(host) // 2
    cargo_src = host[cargo_start:cargo_start + a.a5_block]

    payloads, units = build_payloads(host, is_elem, pay_rng, idx, cargo_src, a5_tail=a.a5_tail, a5_div=a.a5_div)
    positions = place(host, len(ARCHS), layout_rng, avoid=is_rows + [(cargo_start, max(a.a5_block, 4000))])

    # donor 1 carries A7 allele 1, donor 2 allele 2; everything else is identical in both
    items1 = [(p, payloads[arch][0]) for p, arch in zip(positions, ARCHS)]
    items2 = [(p, payloads["_A7_alt"][0] if arch == "A7_two_allele" else payloads[arch][0])
              for p, arch in zip(positions, ARCHS)]
    donors = [apply_insertions(host, items1), apply_insertions(host, items2)]

    # relatives: the host at --relative-div, with their OWN random insertion at each of the eight positions
    # (the contamination round 9 measured), and, for A6, a copy of the real element at a DIFFERENT locus
    relatives = []
    for r in range(a.relatives):
        rr = random.Random(f"relative-{a.seed}-{a.relative_div}-{r}")
        rel_ref = "".join(rr.choice("ACGT".replace(b, "")) if b in "ACGT" and rr.random() < a.relative_div else b
                          for b in host)
        items = [(p, rand_seq(len(payloads[arch][0]), rng=rr)) for p, arch in zip(positions, ARCHS)]
        a6_pos = positions[ARCHS.index("A6_elsewhere")]
        while True:
            q = rr.randrange(30000, len(rel_ref) - 30000)
            if all(abs(q - p) > 80000 for p, _ in items) and abs(q - a6_pos) > 200000:
                break
        items.append((q, mutate(payloads["A6_elsewhere"][0], 0.005, rr)))
        relatives.append(apply_insertions(rel_ref, items))
        rel_rng.random()

    write_fasta(os.path.join(out, "ref.fa"), [(name, host)])
    write_fasta(os.path.join(out, "ref_multi.fa"),
                [(name, host)] + [(f"{name}_rel{i+1}", s) for i, s in enumerate(relatives)])
    write_fasta(os.path.join(out, "donor.fa"), [(f"{name}_donor{i+1}", s) for i, s in enumerate(donors)])
    write_fasta(os.path.join(out, "payloads.fa"),
                [(f"{arch}|{p}|{len(payloads[arch][0])}", payloads[arch][0]) for p, arch in zip(positions, ARCHS)]
                + [("A7_two_allele_alt|%d|%d" % (positions[ARCHS.index("A7_two_allele")],
                                                 len(payloads["_A7_alt"][0])), payloads["_A7_alt"][0])])
    write_fasta(os.path.join(out, "units.fa"), [(k, v) for k, v in sorted(units.items())])
    with open(os.path.join(out, "layout.tsv"), "w") as fh:
        fh.write("feature\tstart\tlength\n")
        for s, ln in is_rows:
            fh.write(f"IS_copy\t{s}\t{ln}\n")
        fh.write(f"host_cargo_source\t{cargo_start + 1}\t{len(cargo_src)}\n")

    with open(os.path.join(out, "truth.tsv"), "w") as fh:
        fh.write("contig\tstart\tend\ttype\tsize\tins_size\taf\tseq\tallele\tarch\tunit_len\tunit_copies\n")
        for p, arch in zip(positions, ARCHS):
            seq, ul, uc = payloads[arch]
            if arch == "A7_two_allele":
                alt = payloads["_A7_alt"][0]
                fh.write(f"{name}\t{p}\t{p}\tINS\t{len(seq)}\t{len(seq)}\t{a.af/2}\t{seq}\t1/2\t{arch}\t0\t0\n")
                fh.write(f"{name}\t{p}\t{p}\tINS\t{len(alt)}\t{len(alt)}\t{a.af/2}\t{alt}\t2/2\t{arch}\t0\t0\n")
            else:
                fh.write(f"{name}\t{p}\t{p}\tINS\t{len(seq)}\t{len(seq)}\t{a.af}\t{seq}\t\t{arch}\t{ul}\t{uc}\n")

    # ------------------------------------------------------------------ reads
    lens = [int(x) for x in open(a.read_lengths) if x.strip()] if a.read_lengths else None

    def draw(src, rng):
        rl = rng.choice(lens) if lens else max(500, int(rng.lognormvariate(8.9, 0.45)))
        if rl >= len(src):
            return None
        s = rng.randrange(0, len(src) - rl)
        r = mutate_hifi(src[s:s + rl], rng)
        return r.translate(RC)[::-1] if rng.random() < 0.5 else r

    n = made = 0
    with open(os.path.join(out, "reads.fq"), "w") as fq:
        target = int(a.depth * len(host))
        while made < target:
            u = read_rng.random()
            src = donors[0 if read_rng.random() < 0.5 else 1] if u < a.af else host
            r = draw(src, read_rng)
            if r is None:
                continue
            n += 1; made += len(r)
            fq.write(f"@sim{n}\n{r}\n+\n{'~' * len(r)}\n")
        made_rel = 0
        target_rel = int(a.relative_depth * len(host)) if relatives else 0
        while made_rel < target_rel:
            r = draw(relatives[rel_read_rng.randrange(len(relatives))], rel_read_rng)
            if r is None:
                continue
            n += 1; made_rel += len(r)
            fq.write(f"@rel{n}\n{r}\n+\n{'~' * len(r)}\n")
    print(f"host {len(host)} bp ({a.is_copies} IS copies of {IS_LEN} bp), {len(ARCHS)} insertions of "
          f"{PAYLOAD_LEN} bp, {len(relatives)} relative(s) at {a.relative_div}, {n} reads "
          f"({made/len(host):.1f}x host + {made_rel/max(len(host),1):.1f}x relative)")
    for p, arch in zip(positions, ARCHS):
        print(f"  {arch}\t{p}\t{len(payloads[arch][0])} bp")


if __name__ == "__main__":
    main()
