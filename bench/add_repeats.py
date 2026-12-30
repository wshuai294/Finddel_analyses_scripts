"""Inject repeat structures into a reference so that a false-positive test can be run on it.

The repeats become part of the reference AND of every simulated read (the donor genome is built from this
reference), so no InDel exists at them: every call inside a repeat is a false positive. Three kinds:

  interspersed  U x K : d   K copies of a U bp segment (taken from the reference itself so it looks like a
                          real gene) inserted at random places, half of them reverse-complemented, each copy
                          mutated to divergence d (0 = identical copies)
  tandem        U x N : d   an array of N copies of a random U bp unit inserted at one place, copies mutated
                          to divergence d (like the 1.66 kb x 4 array on the RHZ contig)
  inverted      U : G : d   a U bp segment and its reverse complement separated by a G bp gap (IS-like inverted
                          repeat flanks; the trap for inversion callers)

usage: add_repeats.py --ref ref.fa --out ref_repeats.fa --tsv repeats.tsv --seed 1 \
       --interspersed "3000x4:0.0,6000x3:0.02,1500x6:0.05" --tandem "300x10:0.0,1500x5:0.0,3000x3:0.01" \
       --inverted "2000:3000:0.0,1200:8000:0.02"
Coordinates in repeats.tsv are 1-based on the NEW reference.
"""
import argparse, random, sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from simulate import read_fasta, rand_seq, RC


def mutate(seq, d, rng):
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


def parse(spec, nfields):
    items = []
    for s in (spec or "").split(","):
        if not s.strip():
            continue
        parts = s.replace("x", ":").split(":")
        if len(parts) != nfields:
            raise SystemExit(f"bad spec {s}")
        items.append(parts)
    return items


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True); ap.add_argument("--out", required=True); ap.add_argument("--tsv", required=True)
    ap.add_argument("--interspersed", default=""); ap.add_argument("--tandem", default=""); ap.add_argument("--inverted", default="")
    ap.add_argument("--min-gap", type=int, default=15000, help="min distance between inserted features")
    ap.add_argument("--edge", type=int, default=30000); ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    # The repeat units and the event payloads of simulate.py are both drawn with rand_seq from a
    # random.Random seeded with the SAME number (run_sim_grid.sh passes one seed to both scripts). Two such
    # streams emit IDENTICAL bases wherever they stand at the same offset, and grid v2 hit exactly that: the
    # 100 kb insertion of seed 1 contained 22,497 bases that are byte-identical to the injected
    # INVR_2500_20000 feature, so reads of the insertion aligned to the reference and the "false" calls were
    # real readings of the simulated data. Seeding from a namespaced string keeps the two streams apart
    # (simulate.py additionally VERIFIES that no payload is in the reference).
    rng = random.Random(f"repeats-{a.seed}")
    name, ref = read_fasta(a.ref); L = len(ref)
    inserts = []   # (ref_pos, sequence, feature_dict)
    for U, K, d in parse(a.interspersed, 3):
        U, K, d = int(U), int(K), float(d)
        src_pos = rng.randrange(a.edge, L - a.edge - U)
        unit = ref[src_pos:src_pos + U]
        fam = f"IR{len(inserts)}_{U}x{K}_{d}"
        for k in range(K):
            s = mutate(unit, d, rng); strand = "+"
            if rng.random() < 0.5:
                s = s.translate(RC)[::-1]; strand = "-"
            inserts.append((None, s, dict(kind="interspersed", family=fam, unit=U, copies=K, divergence=d, strand=strand, note=f"source {src_pos+1}-{src_pos+U}")))
    for U, N, d in parse(a.tandem, 3):
        U, N, d = int(U), int(N), float(d)
        unit = rand_seq(U, rng=rng)
        arr = "".join(mutate(unit, d, rng) for _ in range(N))
        inserts.append((None, arr, dict(kind="tandem", family=f"TR_{U}x{N}_{d}", unit=U, copies=N, divergence=d, strand="+", note="")))
    for U, G, d in parse(a.inverted, 3):
        U, G, d = int(U), int(G), float(d)
        seg = rand_seq(U, rng=rng); gap = rand_seq(G, rng=rng)
        s = seg + gap + mutate(seg, d, rng).translate(RC)[::-1]
        inserts.append((None, s, dict(kind="inverted", family=f"INVR_{U}_{G}_{d}", unit=U, copies=2, divergence=d, strand="+-", note=f"gap {G}")))
    # positions on the old reference, non-overlapping with min gap
    rng.shuffle(inserts)
    n = len(inserts)
    free = L - 2 * a.edge - (n - 1) * a.min_gap
    if free < 0:
        raise SystemExit("features do not fit")
    cuts = sorted(rng.randrange(0, free + 1) for _ in range(n))
    pos = []; cur = a.edge; prev = 0
    for c in cuts:
        cur += c - prev; prev = c; pos.append(cur); cur += a.min_gap
    inserts = [(p, s, f) for p, (_, s, f) in zip(pos, inserts)]
    new = []; cur = 0; off = 0; rows = []
    for p, s, f in inserts:
        new.append(ref[cur:p]); start = p + off + 1
        new.append(s); off += len(s); cur = p
        rows.append(dict(contig=name, start=start, end=start + len(s) - 1, length=len(s), **f))
    new.append(ref[cur:]); new = "".join(new)
    with open(a.out, "w") as fh:
        fh.write(f">{name}\n"); [fh.write(new[i:i+80] + "\n") for i in range(0, len(new), 80)]
    with open(a.tsv, "w") as fh:
        cols = ["contig", "start", "end", "length", "kind", "family", "unit", "copies", "divergence", "strand", "note"]
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"reference {L} -> {len(new)} bp, {len(rows)} repeat features ({sum(len(s) for _, s, _ in inserts)} bp inserted)")
    for r in rows:
        print(f"  {r['kind']:12s} {r['start']}-{r['end']} {r['family']} {r['strand']}")


if __name__ == "__main__":
    main()
