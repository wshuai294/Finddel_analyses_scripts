"""Translocation / dispersed-duplication simulation: a host segment cut (or copied) and pasted elsewhere on the contig.

One case = one host contig carrying, per (class, orientation, size), one event of each class:
  TRA   cut-and-paste: the donor LOSES S = ref[s..e] at the source and carries S (or its reverse complement) after
        base Y. Three read signals: the source excision junction s-1 -> e+1 and the two target junctions
        Y -> s / e -> Y+1 (inverted: Y -> e, s -> Y+1).
  DDUP  copy-and-paste (dispersed duplication): the source stays, the donor carries S (or rc S) after Y. Two
        signals, the target junctions only.
The distance source -> target is a stratum: near (3-8 kb, one read can carry the source and the target junction)
or far (100-400 kb, no read can). Sizes default 1 kb / 4 kb / 15 kb, the last longer than most reads.
Controls: one independent DEL and one novel INS, so a caller that links every DEL to every INS is caught.
--m72 N adds N copy-paste events whose segment BEGINS with a copy of a multi-copy element injected into the
reference (the susan 108_C DEL_10 shape, FP_CATALOG M72): characterization, not a detection target.

Why a dedicated simulator (2026-09-30): bench/simulate.py places one cursor per event and verifies every payload
ABSENT from the reference; a translocation needs two loci and a payload that IS reference sequence.

Truth: simulate.py's columns (`contig start end type size ins_size af seq allele`) plus
`event_id event_class part strand distance size_class src_start src_end`. A TRA is TWO rows (DEL of [s,e],
part=src; INS at Y, part=dst), a DDUP one INS row (part=dst): bench/evaluate.py scores each half unchanged and
bench/summarize_translocation.py joins them by event_id. Coordinates 1-based: DEL start..end = the removed bases,
INS start = end = the base before the inserted sequence.

Usage:
  python bench/simulate_translocation.py --ref host.fa --out case_dir --af 0.5 --depth 30 --seed 1
"""
import argparse
import random
import sys
from pathlib import Path

import mappy

sys.path.insert(0, str(Path(__file__).resolve().parent))
from simulate import RC, _novel_seq, _ref_index, mutate_hifi, rand_seq, read_fasta, add_read_model_arg, set_read_model  # noqa: E402
from simulate_is_family import apply_edits  # noqa: E402
from simulate_repeat_insertions import write_fasta  # noqa: E402

NEAR = (3000, 8000)
FAR = (100000, 400000)


def rc(s):
    return s.translate(RC)[::-1]


class Unique:
    """Is a stretch of the reference unique? Every hit of the stretch on the whole reference (both strands,
    all chains) at >= 0.9 identity over >= 50 % of it is a copy; unique = exactly one (itself)."""

    def __init__(self, ref):
        self.ref = ref
        self.idx = mappy.Aligner(seq=ref, preset="asm20", n_threads=2, extra_flags=0x100000)  # MM_F_ALL_CHAINS

    def __call__(self, a, b):
        q = self.ref[a:b]
        n = 0
        for h in self.idx.map(q):
            if h.blen and h.mlen / h.blen >= 0.9 and (h.q_en - h.q_st) >= 0.5 * len(q):
                n += 1
        return n == 1


def place_events(specs, L, rng, uniq, min_gap, edge, fixed=()):
    """specs: [(key, size, distance_class)]. Each event gets a source interval [s, e] (0-based half-open) and a
    target point y (0-based: the payload goes after base y, i.e. between y-1 and y ... see below) such that
    every element (interval or point) is >= min_gap from every element of every OTHER event, the pair's own
    distance falls in its class, and the 1 kb at each segment end and around the target are unique.
    Returns {key: (s, e, y)} with y = number of reference bases BEFORE the insertion (= 1-based base Y)."""
    elems = list(fixed)                       # (a, b) 0-based half-open occupied spans
    out = {}

    def far_enough(a, b):
        return all(b + min_gap <= x or y + min_gap <= a for x, y in elems)

    for key, size, dcls in specs:
        lo, hi = NEAR if dcls == "near" else FAR
        for _ in range(20000):
            s = rng.randrange(edge, L - edge - size)
            e = s + size
            d = rng.randrange(lo, hi)
            y = e + d if rng.random() < 0.5 else s - d
            if y < edge or y > L - edge:
                continue
            if not (far_enough(s, e) and far_enough(y, y + 1)):
                continue
            if not (uniq(s, s + 1000) and uniq(e - 1000, e) and uniq(max(0, y - 1000), y) and uniq(y, y + 1000)):
                continue
            elems += [(s, e), (y, y + 1)]
            out[key] = (s, e, y)
            break
        else:
            raise SystemExit(f"cannot place event {key} (size {size}, {dcls}) on {L} bp")
    return out, elems


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--ref", required=True, help="host contig (first FASTA record)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--sizes", default="1000,4000,15000")
    ap.add_argument("--classes", default="TRA,DDUP")
    ap.add_argument("--control-size", type=int, default=2000)
    ap.add_argument("--m72", type=int, default=0, help="copy-paste events whose segment begins with a multi-copy element (M72 shape)")
    ap.add_argument("--m72-element", type=int, default=1500, help="length of the injected multi-copy element")
    ap.add_argument("--m72-copies", type=int, default=6)
    ap.add_argument("--m72-single", type=int, default=0, help="M72 single-junction form: [800 bp novel][element copy][3 kb unique host block] "
                    "pasted far away, alternately forward and inverted (2026-10-02; needs the injected element)")
    ap.add_argument("--af", type=float, default=1.0)
    ap.add_argument("--depth", type=float, default=30)
    ap.add_argument("--seed", type=int, default=1)
    add_read_model_arg(ap)
    ap.add_argument("--read-lengths", help="file with one read length per line; default lognormal as simulate.py (median ~7.3 kb)")
    ap.add_argument("--min-gap", type=int, default=20000)
    ap.add_argument("--edge", type=int, default=30000)
    a = ap.parse_args()
    set_read_model(a.read_model)
    sizes = [int(x) for x in a.sizes.split(",") if x.strip()]
    classes = [c for c in a.classes.split(",") if c]
    # layout keyed by the seed alone (every AF / depth case of a seed shares reference and truth); reads keyed by
    # the whole case (independent samples, the simulate.py round-8 rule)
    layout_rng = random.Random(f"tra-layout-{a.seed}")
    payload_rng = random.Random(f"tra-payload-{a.seed}")
    read_rng = random.Random(f"tra-reads-{a.seed}-{a.af}-{a.depth}")
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    name, host = read_fasta(a.ref)

    # the case reference: the host, plus (with --m72) copies of one element spread over it
    ref = host
    element_starts = []
    if a.m72 or a.m72_single:
        elem = rand_seq(a.m72_element, rng=payload_rng)
        cuts = sorted(layout_rng.sample(range(a.edge, len(host) - a.edge), a.m72_copies))
        parts, cur = [], 0
        for c in cuts:
            parts += [host[cur:c], elem]; cur = c
        parts.append(host[cur:])
        ref = "".join(parts)
        off = 0
        for c in cuts:
            element_starts.append(c + off); off += len(elem)
    uniq = Unique(ref)

    specs = []
    for cls in classes:
        for strand in ("+", "-"):
            for sz in sizes:
                specs.append([(cls, strand, sz), sz])
    layout_rng.shuffle(specs)
    for i, sp in enumerate(specs):                 # distance class balanced within each (class, strand)
        sp.append("near" if i % 2 == 0 else "far")
    fixed = [(p, p + a.m72_element) for p in element_starts]
    placed, elems = place_events([(k, sz, d) for k, sz, d in specs], len(ref), layout_rng, uniq, a.min_gap, a.edge, fixed)
    dist_of = {k: d for k, _, d in specs}

    ref_idx = _ref_index(ref)
    deletions, insertions, truth = [], [], []
    eid = 0
    for (cls, strand, sz), (s, e, y) in sorted(placed.items(), key=lambda kv: kv[1][0]):
        eid += 1
        seg = ref[s:e]
        pay = seg if strand == "+" else rc(seg)
        insertions.append((y, pay))
        dist = (y - e) if y >= e else (s - y)
        ev = f"tra{eid}"
        dcls = dist_of[(cls, strand, sz)]
        if cls == "TRA":
            deletions.append((s + 1, e))
            if strand == "+" and dist < sz:
                # A forward cut-and-paste IS the spacer between source and target moved the other way: one molecule,
                # two readings, and no read can tell them apart. The truth is written in the reading that moves the
                # fewer bases, the convention finddel/translocation.py reports (one_reading_per_junction_set).
                if y >= e:          # ref [S][P=e+1..y] -> donor [P][S]: P deleted, re-inserted after base s
                    ps, pe, pos = e + 1, y, s
                else:               # ref [P=y+1..s][S] -> donor [S][P]: P deleted, re-inserted after base e
                    ps, pe, pos = y + 1, s, e
                pseq = ref[ps - 1:pe]
                truth.append((name, ps, pe, "DEL", len(pseq), 0, "", ev, cls, "src", strand, dcls, sz, ps, pe))
                truth.append((name, pos, pos, "INS", len(pseq), len(pseq), pseq, ev, cls, "dst", strand, dcls, sz, ps, pe))
                continue
            truth.append((name, s + 1, e, "DEL", sz, 0, "", ev, cls, "src", strand, dcls, sz, s + 1, e))
        truth.append((name, y, y, "INS", sz, sz, pay, ev, cls, "dst", strand, dcls, sz, s + 1, e))

    # M72 shape: the segment starts at an element copy and runs 3 kb into unique sequence; copied to a target
    for j in range(a.m72):
        s = element_starts[j % len(element_starts)]
        e = s + a.m72_element + 3000
        for _ in range(20000):
            d = layout_rng.randrange(*FAR)
            y = e + d if layout_rng.random() < 0.5 else s - d
            if a.edge <= y <= len(ref) - a.edge and all(y + a.min_gap <= x or yy + a.min_gap <= y for x, yy in elems) \
                    and uniq(max(0, y - 1000), y) and uniq(y, y + 1000):
                break
        else:
            raise SystemExit("cannot place an M72 target")
        elems.append((y, y + 1))
        eid += 1
        pay = ref[s:e]
        insertions.append((y, pay))
        truth.append((name, y, y, "INS", len(pay), len(pay), pay, f"tra{eid}", "M72", "dst", "+", "far", len(pay), s + 1, e))

    # M72, single-junction form (2026-10-02; susan 108_C DEL_10, 759_L DEL_6, 434_L DEL_34, 2427_C INV_16, 434_L INV_50):
    # the insert is [800 bp novel][a copy of the element][3 kb of unique host sequence far from any element copy]. The
    # element copy is adjacent to none of the block's reference neighbours, so the block's START junction is never
    # placed (the element is a multi-copy segment, rule A / M27) and only [block end -> Y+1] is: a read [host ..Y]
    # [novel][element][block][host Y+1..] has one placed far junction, which reads as a deletion (forward paste) or an
    # inversion (inverted paste) from the block to Y. Odd events are pasted inverted.
    gap = min(a.min_gap, 5000)      # the single-junction events are small (a 3 kb block, a 1-base target): 5 kb apart is enough
    for j in range(a.m72_single):
        strand = "+" if j % 2 == 0 else "-"
        for _ in range(20000):
            s = layout_rng.randrange(a.edge, len(ref) - a.edge - 3000); e = s + 3000
            if all(e + gap <= x or yy + gap <= s for x, yy in elems) and uniq(s, e):
                break
        else:
            raise SystemExit("cannot place an M72-single block")
        elems.append((s, e))
        for _ in range(20000):
            d = layout_rng.randrange(*FAR)
            y = e + d if layout_rng.random() < 0.5 else s - d
            if a.edge <= y <= len(ref) - a.edge and all(y + gap <= x or yy + gap <= y for x, yy in elems) \
                    and uniq(max(0, y - 1000), y) and uniq(y, y + 1000):
                break
        else:
            raise SystemExit("cannot place an M72-single target")
        elems.append((y, y + 1))
        eid += 1
        core = rand_seq(800, rng=payload_rng) + elem + ref[s:e]
        pay = core if strand == "+" else rc(core)
        insertions.append((y, pay))
        truth.append((name, y, y, "INS", len(pay), len(pay), pay, f"tra{eid}", "M72S", "dst", strand, "far", len(pay), s + 1, e))

    # controls: an independent DEL and a novel INS
    for kind in ("DEL", "INS"):
        for _ in range(20000):
            p = layout_rng.randrange(a.edge, len(ref) - a.edge - a.control_size)
            span = (p, p + (a.control_size if kind == "DEL" else 1))
            if all(span[1] + a.min_gap <= x or yy + a.min_gap <= span[0] for x, yy in elems):
                break
        elems.append(span)
        eid += 1
        if kind == "DEL":
            deletions.append((p + 1, p + a.control_size))
            truth.append((name, p + 1, p + a.control_size, "DEL", a.control_size, 0, "", f"ctl{eid}", "control_del", "src", "+", "", a.control_size, "", ""))
        else:
            pay = _novel_seq(a.control_size, payload_rng, ref_idx, "control INS")
            insertions.append((p, pay))
            truth.append((name, p, p, "INS", a.control_size, a.control_size, pay, f"ctl{eid}", "control_ins", "dst", "+", "", a.control_size, "", ""))

    donor = apply_edits(ref, deletions, insertions)
    assert all(r[4] >= 50 for r in truth)
    keys = [(r[3], r[1], r[2]) for r in truth]
    assert len(keys) == len(set(keys)), "duplicate truth key"

    write_fasta(out / "ref.fa", [(name, ref)])
    write_fasta(out / "donor.fa", [(f"{name}_donor", donor)])
    with open(out / "truth.tsv", "w") as fh:
        fh.write("contig\tstart\tend\ttype\tsize\tins_size\taf\tseq\tallele\tevent_id\tevent_class\tpart\tstrand\tdistance\tsize_class\tsrc_start\tsrc_end\n")
        for c, s, e, t, sz, isz, sq, ev, cls, part, st, dist, scl, ss, se in sorted(truth, key=lambda r: r[1]):
            fh.write(f"{c}\t{s}\t{e}\t{t}\t{sz}\t{isz}\t{a.af}\t{sq}\t\t{ev}\t{cls}\t{part}\t{st}\t{dist}\t{scl}\t{ss}\t{se}\n")

    lens_file = [int(x) for x in open(a.read_lengths) if x.strip()] if a.read_lengths else None
    total = int(a.depth * len(ref)); made = 0; n = 0
    with open(out / "reads.fq", "w") as fq:
        while made < total:
            rl = read_rng.choice(lens_file) if lens_file else max(500, int(read_rng.lognormvariate(8.9, 0.45)))
            src = donor if read_rng.random() < a.af else ref
            if rl >= len(src):
                continue
            st = read_rng.randrange(0, len(src) - rl)
            r = mutate_hifi(src[st:st + rl], read_rng)
            if read_rng.random() < 0.5:
                r = rc(r)
            n += 1; made += len(r)
            fq.write(f"@sim{n}\n{r}\n+\n{'~' * len(r)}\n")
    print(f"host {len(host)} bp -> reference {len(ref)} bp, donor {len(donor)} bp, {len(truth)} truth rows, "
          f"{n} reads, {made / len(ref):.1f}x, af {a.af}")
    for r in sorted(truth, key=lambda r: r[1]):
        print(f"  {r[7]}\t{r[8]}\t{r[9]}\t{r[3]}\t{r[1]}\t{r[2]}\tsize={r[4]}\tstrand={r[10]}\t{r[11]}\tsrc={r[13]}-{r[14]}")


if __name__ == "__main__":
    main()
