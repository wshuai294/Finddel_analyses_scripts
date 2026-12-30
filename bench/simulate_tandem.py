"""Tandem-repeat unit-size sweep: how does a tandem array's unit size (10-1000 bp) affect Finddel?

One case = one host contig carrying, for EVERY unit size U in --units, three tandem arrays (one per event
class) plus unique-sequence controls. Each array holds exactly one event, so the per-unit attribution is
clean. Arrays are part of the reference AND of the donor except where the event changes them.

Why a dedicated simulator (2026-09-29): bench/simulate.py places events at random positions only and its
payloads are verified ABSENT from the reference, so neither "event inside an array" nor "expansion by unit
copies" is expressible there. bench/add_repeats.py records only an array's outer bounds and its copies get
length jitter at divergence > 0, so "delete k whole units" is undefinable from its output. This script
builds the arrays itself and keeps every copy's actual sequence and bounds.

Event classes per unit U (k = max(1, round(--target / U)); net sizes 300-1000 bp, all >= 50):
  contraction  DEL of copies 1..k. Placed at the ARRAY START, so the physical placement IS the canonical
               (leftmost) one in BOTH regimes: in an exact array every placement is the same donor string
               (asserted below), and in a diverged array left-alignment cannot slide, so a mid-array truth
               would score a correctly canonicalized call as FN. Mid-array ambiguity is still exercised:
               the aligner scatters each read's gap across the array and the caller must walk it home.
  expansion    tandem duplication of copies 1..k: the donor inserts ref[copy1..copyk] again before copy 1.
               Truth type DUP [A+1, A+span_k] (the simulate_is_family --dup-events convention): the
               evaluator accepts a DUP of the interval or an INS of its size at either end, so callers
               reporting DUP:TANDEM are not scored mistyped against an INS truth.
  novel_ins    ~--novel-ins bp of verified-novel sequence inserted at the copy boundary nearest the array
               midpoint: the one class that keeps a genuinely mid-array breakpoint (its payload matches
               nothing, so no canonicalization applies).
Controls: one DEL and one INS per distinct nominal net size, in unique sequence far from every array
(the array-vs-control delta is the measured effect of the tandem repeat).

Truth columns are simulate.py's (`contig start end type size ins_size af seq allele`) plus
`unit span div event_class array_start array_end` (controls: unit 0, array bounds empty);
bench/evaluate.py's read_truth keeps the extra columns, so summarize_tandem.py can stratify by unit.
repeats.tsv uses add_repeats.py's exact columns so evaluate's in_repeat / repeat_kind work unchanged.

Usage:
  python bench/simulate_tandem.py --ref host.fa --out case_dir --span 3000 --div 0.02 \
      --af 0.5 --depth 30 --seed 1
"""
import argparse
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from simulate import RC, _novel_seq, _ref_index, mutate_hifi, rand_seq, read_fasta, add_read_model_arg, set_read_model  # noqa: E402
from simulate_repeat_insertions import mutate, write_fasta  # noqa: E402

CLASSES = ("contraction", "expansion", "novel_ins")


def build_arrays(units, span, div, rng):
    """One array per (unit, class): {(U, cls): [copy sequences]}. div=0 gives byte-identical copies."""
    arrays = {}
    for U in units:
        n = max(3, round(span / U))
        for cls in CLASSES:
            unit_seq = rand_seq(U, rng=rng)
            arrays[(U, cls)] = [mutate(unit_seq, div, rng) for _ in range(n)]
    return arrays


def place(host_len, n, rng, min_gap, edge):
    """n host positions (0-based), pairwise >= min_gap apart and edge away from the ends."""
    out, guard = [], 0
    while len(out) < n and guard < 200000:
        guard += 1
        p = rng.randrange(edge, host_len - edge)
        if all(abs(p - q) >= min_gap for q in out):
            out.append(p)
    if len(out) < n:
        raise SystemExit(f"cannot place {n} features on {host_len} bp (min_gap {min_gap}, edge {edge})")
    return sorted(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--ref", required=True, help="host contig (first FASTA record)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--units", default="10,20,50,100,200,500,1000")
    ap.add_argument("--span", type=int, default=3000, help="target array length; copies = max(3, round(span/unit))")
    ap.add_argument("--div", type=float, default=0.0, help="per-copy divergence from the array's unit consensus")
    ap.add_argument("--target", type=int, default=300, help="nominal net size of contraction / expansion (k = max(1, round(target/unit)) units)")
    ap.add_argument("--novel-ins", type=int, default=500, help="payload of the mid-array novel insertion")
    ap.add_argument("--af", type=float, default=1.0)
    ap.add_argument("--depth", type=float, default=30)
    ap.add_argument("--seed", type=int, default=1)
    add_read_model_arg(ap)
    ap.add_argument("--read-lengths", help="file with one read length per line; default lognormal as simulate.py")
    ap.add_argument("--min-gap", type=int, default=20000, help="min host distance between anchors (arrays and controls)")
    ap.add_argument("--edge", type=int, default=50000)
    a = ap.parse_args()
    set_read_model(a.read_model)
    units = [int(x) for x in a.units.split(",") if x.strip()]
    # The LAYOUT (arrays, positions, unit sequences) is keyed by (seed, span, div) so every AF / depth case of
    # one layout shares the reference and the truth; the READS are keyed by the whole case so those cases are
    # independent samples, not nested ones (the simulate.py round-8 fix, replicated).
    layout_rng = random.Random(f"tandem-layout-{a.seed}-{a.span}-{a.div}")
    payload_rng = random.Random(f"tandem-payload-{a.seed}-{a.span}-{a.div}")
    read_rng = random.Random(f"tandem-reads-{a.seed}-{a.af}-{a.depth}-{a.span}-{a.div}")
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    name, host = read_fasta(a.ref)

    arrays = build_arrays(units, a.span, a.div, layout_rng)
    ctrl_sizes = sorted({max(1, round(a.target / U)) * U for U in units})
    n_ctrl = 2 * len(ctrl_sizes)
    anchors = place(len(host), len(arrays) + n_ctrl, layout_rng, a.min_gap, a.edge)
    slots = list(arrays.keys()) + [("control", sz, t) for sz in ctrl_sizes for t in ("DEL", "INS")]
    layout_rng.shuffle(slots)
    anchor_of = dict(zip(slots, anchors))

    # the case reference: host with the arrays inserted; per-copy bounds tracked (1-based closed)
    array_slots = sorted(((anchor_of[s], s) for s in arrays), key=lambda x: x[0])
    parts, cur, off = [], 0, 0
    bounds = {}                          # (U, cls) -> (array_start_1b, array_end_1b, [copy lengths])
    for p, slot in array_slots:
        parts.append(host[cur:p])
        start_1b = p + off + 1
        seq = "".join(arrays[slot])
        parts.append(seq)
        bounds[slot] = (start_1b, start_1b + len(seq) - 1, [len(c) for c in arrays[slot]])
        off += len(seq); cur = p
    parts.append(host[cur:])
    ref = "".join(parts)

    def new_pos(host_p):
        """0-based host position -> 0-based position on the case reference."""
        return host_p + sum(sum(bounds[s][2]) for q, s in array_slots if q <= host_p)

    with open(out / "repeats.tsv", "w") as fh:
        fh.write("contig\tstart\tend\tlength\tkind\tfamily\tunit\tcopies\tdivergence\tstrand\tnote\n")
        for (U, cls) in sorted(arrays, key=lambda s: bounds[s][0]):
            s_, e_, lens = bounds[(U, cls)]
            fh.write(f"{name}\t{s_}\t{e_}\t{e_ - s_ + 1}\ttandem\tTR_{U}x{len(lens)}_{a.div}\t{U}\t{len(lens)}\t{a.div}\t+\t{cls}\n")
    write_fasta(out / "ref.fa", [(name, ref)])

    ref_idx = _ref_index(ref)            # novel payloads verified against the ARRAY-CARRYING reference
    truth = []                           # base columns + unit span div event_class array_start array_end
    ops = []                             # (0-based pos on ref, deleted length, inserted sequence)
    for U in units:
        k = max(1, round(a.target / U))
        # contraction: DEL of copies 1..k, at the array start
        s_, e_, lens = bounds[(U, "contraction")]
        assert k < len(lens), f"contraction U={U}: k={k} needs fewer than {len(lens)} copies"
        dspan = sum(lens[:k])
        ops.append((s_ - 1, dspan, ""))
        truth.append((name, s_, s_ - 1 + dspan, "DEL", dspan, 0, "", "", U, e_ - s_ + 1, a.div, "contraction", s_, e_))
        # expansion: tandem duplication of copies 1..k (the segment inserted again before copy 1)
        s_, e_, lens = bounds[(U, "expansion")]
        dspan = sum(lens[:k])
        seg = ref[s_ - 1: s_ - 1 + dspan]
        ops.append((s_ - 1, 0, seg))
        truth.append((name, s_, s_ - 1 + dspan, "DUP", dspan, 0, seg, "", U, e_ - s_ + 1, a.div, "expansion", s_, e_))
        # novel insertion at the copy boundary nearest the array midpoint
        s_, e_, lens = bounds[(U, "novel_ins")]
        m = len(lens) // 2
        p_ = s_ - 1 + sum(lens[:m])      # 1-based base before the insertion
        pay = _novel_seq(a.novel_ins, payload_rng, ref_idx, f"novel_ins U={U}")
        ops.append((p_, 0, pay))
        truth.append((name, p_, p_, "INS", len(pay), len(pay), pay, "", U, e_ - s_ + 1, a.div, "novel_ins", s_, e_))
    for sz in ctrl_sizes:
        p_ = new_pos(anchor_of[("control", sz, "DEL")])
        ops.append((p_, sz, ""))
        truth.append((name, p_ + 1, p_ + sz, "DEL", sz, 0, "", "", 0, "", a.div, "control_del", "", ""))
        p_ = new_pos(anchor_of[("control", sz, "INS")])
        pay = _novel_seq(sz, payload_rng, ref_idx, f"control INS {sz}")
        ops.append((p_, 0, pay))
        truth.append((name, p_, p_, "INS", sz, sz, pay, "", 0, "", a.div, "control_ins", "", ""))

    def apply_ops(base, op_list):
        parts_, cur_ = [], 0
        for p, dl, ins in sorted(op_list):
            parts_.append(base[cur_:p]); parts_.append(ins); cur_ = p + dl
        parts_.append(base[cur_:])
        return "".join(parts_)

    donor = apply_ops(ref, ops)
    # invariants: every size scoreable, keys unique, array events inside their arrays, and in the exact regime
    # the expansion placed at ANY unit boundary is the same donor string (the placement-equivalence the
    # array-start truth convention rests on)
    assert all(r[4] >= 50 for r in truth), "a truth size is below the evaluator's --min-size 50"
    keys = [(r[3], r[1], r[2]) for r in truth]
    assert len(keys) == len(set(keys)), "duplicate truth key"
    for r in truth:
        if r[11] in CLASSES:
            assert r[12] <= r[1] and r[2] <= r[13], f"event outside its array: {r}"
    if a.div == 0:
        U = units[0]; s_, e_, lens = bounds[(U, "expansion")]
        k = max(1, round(a.target / U)); dspan = sum(lens[:k])
        alt = [(p, dl, ins) for p, dl, ins in ops if not (dl == 0 and p == s_ - 1)]
        alt.append((s_ - 1 + dspan, 0, ref[s_ - 1: s_ - 1 + dspan]))
        assert apply_ops(ref, alt) == donor, "exact-regime expansion placements are not equivalent"

    write_fasta(out / "donor.fa", [(f"{name}_donor", donor)])
    with open(out / "truth.tsv", "w") as fh:
        fh.write("contig\tstart\tend\ttype\tsize\tins_size\taf\tseq\tallele\tunit\tspan\tdiv\tevent_class\tarray_start\tarray_end\n")
        for c, s, e, t, sz, isz, sq, al, U, sp, dv, cls, as_, ae_ in truth:
            fh.write(f"{c}\t{s}\t{e}\t{t}\t{sz}\t{isz}\t{a.af}\t{sq}\t{al}\t{U}\t{sp}\t{dv}\t{cls}\t{as_}\t{ae_}\n")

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
                r = r.translate(RC)[::-1]
            n += 1; made += len(r)
            fq.write(f"@sim{n}\n{r}\n+\n{'~' * len(r)}\n")
    print(f"host {len(host)} bp -> reference {len(ref)} bp ({len(arrays)} arrays), donor {len(donor)} bp, "
          f"{len(truth)} truth rows, {n} reads, {made / len(ref):.1f}x, af {a.af}, span {a.span}, div {a.div}")
    for r in truth:
        print(f"  {r[3]}\t{r[1]}\t{r[2]}\tsize={r[4]}\tunit={r[8]}\t{r[11]}")


if __name__ == "__main__":
    main()
