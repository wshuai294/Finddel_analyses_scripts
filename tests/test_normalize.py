import random

from finddel.normalize import RefSeq, canonical_deletion, smallest_period


class _Fa:
    """The two calls RefSeq makes on a pysam FastaFile."""

    def __init__(self, seq):
        self.seq = seq

    def fetch(self, contig, start=None, end=None):
        return self.seq if start is None else self.seq[start:end]


def _rand(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_smallest_period():
    assert smallest_period("ACGACGACG") == 3
    assert smallest_period("ACGACGAC") == 3          # a partial last unit is still 3-periodic
    assert smallest_period("AAAA") == 1
    assert smallest_period(_rand(300, 1)) == 300     # no repetition: the block is a period of itself


def test_a_deletion_in_unique_sequence_is_not_moved():
    ref = RefSeq(_Fa(_rand(20000, 2)))
    can = canonical_deletion(ref, "c1", 8000, 8299)
    assert (can.start, can.end, can.array) == (8000, 8299, None)


def test_micro_homology_moves_the_deletion_to_its_leftmost_placement():
    """The classic case `bcftools norm` handles: the base before the deleted interval equals its last base, so the
    same bases are removed one position to the left. Here the deleted block ends with the same GGGG that precedes
    it, which makes four placements identical."""
    seq = _rand(996, 3) + "GGGG" + _rand(96, 5) + "GGGG" + _rand(900, 6)
    ref = RefSeq(_Fa(seq))
    can = canonical_deletion(ref, "c1", 1001, 1100)   # the 96 random bases plus the second GGGG
    assert (can.start, can.end) == (997, 1096) and can.homlen >= 4 and can.array is None


def _array_ref(unit_len=60, copies=60, flank=3000, seed=4):
    unit = _rand(unit_len, seed)
    return _rand(flank, seed + 1) + unit * copies + _rand(flank, seed + 2), flank + 1, flank + unit_len * copies


def test_a_block_of_a_tandem_array_is_written_at_the_array():
    """A 300 bp deletion inside a 60 bp x 60 array has 56 equivalent placements, and a block whose length is NOT a
    whole number of units has them too: no read decides the sub-unit phase, because in a periodic region an indel
    error anywhere in the array is traded against the gap (grid v3 seed 1: 299, 301 and 302 bp at 17 offsets)."""
    seq, a, b = _array_ref()
    ref = RefSeq(_Fa(seq))
    whole = canonical_deletion(ref, "c1", a + 1200, a + 1200 + 299)     # 300 bp = 5 whole units
    assert (whole.start, whole.end) == (a, a + 299) and whole.array == (a, b, 60)
    for off, size in ((653, 299), (2128, 299), (814, 301), (2368, 302)):
        can = canonical_deletion(ref, "c1", a + off, a + off + size - 1)
        assert (can.start, can.end) == (a, a + size - 1), f"offset {off} size {size} stayed at {can.start}"
        assert can.array == (a, b, 60)


def test_an_array_that_offers_no_other_placement_is_not_an_array():
    """The whole array deleted: the block is periodic, but the reference around it is not, so there is no other
    placement and nothing to normalize (the deletion keeps the breakpoints the reads gave it)."""
    seq, a, b = _array_ref()
    ref = RefSeq(_Fa(seq))
    can = canonical_deletion(ref, "c1", a, b)
    assert can.array is None and can.start >= a - 1


def test_a_scaffold_gap_is_not_an_array_and_no_walk_crosses_an_N():
    """An assembly gap is hundreds of identical UNKNOWN characters. Two Ns are not the same base, so a deletion
    beside a gap (or inside one) stays where its reads put it; without the rule the N run is a period-1 array and
    the call moved to the far end of the gap (code review, 2026-09-19: 20 kb on a 100 kb gap)."""
    seq = _rand(50000, 8) + "N" * 100000 + _rand(50000, 9)
    ref = RefSeq(_Fa(seq))
    inside = canonical_deletion(ref, "c1", 70001, 70300)
    assert (inside.start, inside.end, inside.array, inside.homlen) == (70001, 70300, None, 0)
    at_edge = canonical_deletion(ref, "c1", 49800, 50099)      # ends inside the gap
    assert (at_edge.start, at_edge.end, at_edge.array) == (49800, 50099, None)


def test_homlen_is_measured_at_the_reported_placement():
    """HOMLEN is the homology of the record the user reads, so it is measured after the interval has moved: a
    299 bp block written at the array's first base has none (299 is not a multiple of the unit), a 300 bp block
    there can slide back over the whole array."""
    seq, a, b = _array_ref()
    ref = RefSeq(_Fa(seq))
    partial = canonical_deletion(ref, "c1", a + 223, a + 223 + 298)
    whole = canonical_deletion(ref, "c1", a + 1200, a + 1200 + 299)
    for can in (partial, whole):
        h = 0
        while seq[can.end + h] == seq[can.start - 1 + h]:      # recomputed independently
            h += 1
        assert can.homlen == h
    assert partial.homlen == 0 and whole.homlen >= b - a - 300


def test_a_long_homopolymer_is_walked_by_slices():
    """The walks are correct on a run far longer than any read and must not take seconds doing it."""
    import time
    seq = _rand(1000, 10) + "A" * 400000 + _rand(1000, 11)
    run = seq.index("A" * 50) + 1               # the random prefix may end in A, so ask the sequence
    ref = RefSeq(_Fa(seq))
    t = time.time()
    can = canonical_deletion(ref, "c1", 200000, 200299)
    assert (can.start, can.end) == (run, run + 299) and time.time() - t < 1.0


def test_an_insertion_written_at_another_offset_is_a_rotation_of_the_same_sequence(tmp_path):
    """grid v4 main_af1.0_d20_s6, the fourth wrong record: 22 reads carry a 300 bp insertion at 961286 and one at
    961279, where its inserted sequence is the same molecule rotated by the seven bases traded with the reference -
    13 edits from the others where its own errors are 2, so it was clustered as a second allele and the site was
    reported twice. `insert_at` writes it in the other frame, where it is 2 edits away. The traded bases come from
    the reference, as `bcftools norm` takes them: requiring them to equal the read's own first inserted bases would
    refuse exactly the case that produces the shift (the aligner moved the junction to avoid three mismatches)."""
    import random, pysam
    from finddel.normalize import RefSeq, insert_at
    rng = random.Random(11)
    ref = "".join(rng.choice("ACGT") for _ in range(50000))
    ins = "".join(rng.choice("ACGT") for _ in range(300))
    fa = tmp_path / "r.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    R = RefSeq(pysam.FastaFile(str(fa)))
    p, k = 20000, 7
    # an insertion has this freedom when its last bases are the reference bases before the insertion point, and
    # then the rotation is exact: the same molecule
    ins_h = ref[p:p + k] + ins[k:]
    later = insert_at(R, "c1", p, ins_h, p + k)
    assert later == ins_h[k:] + ref[p:p + k] and len(later) == len(ins_h)
    assert ref[:p] + ins_h + ref[p:] == ref[:p + k] + later + ref[p + k:]
    assert insert_at(R, "c1", p + k, later, p) == ins_h
    assert insert_at(R, "c1", p, ins_h, p) == ins_h
    assert insert_at(R, "c1", p, ins_h, p + len(ins_h)) is None      # further than the insertion is long

    # the grid case: 22 reads write the insertion at p + k, one at p, where the first k inserted bases are that
    # read's own (erroneous) copy of the reference bases the others matched. Rotated into the others' frame it is
    # its own errors away from them; in its own frame it is the whole traded window away and clusters on its own.
    import edlib
    majority = later                                                 # the insertion as the 22 reads write it
    own = "T" + ref[p + 1:p + k - 1] + "T"                          # the read's copy, 2 mismatches
    minority = own + majority[:len(majority) - k]
    assert edlib.align(minority, majority, mode="NW", task="distance")["editDistance"] > 10
    rotated = insert_at(R, "c1", p, minority, p + k)
    assert edlib.align(rotated, majority, mode="NW", task="distance")["editDistance"] == 0


def test_repeat_block_is_a_copy_of_itself_next_door(tmp_path):
    """The reference geometry in which a deletion's SIZE is not a property of every read that carries it: a block
    that has another copy immediately beside it. A block of a tandem array has one, a block of random sequence does
    not, and a block too short for the neighbouring bases to be anything but chance is never tested."""
    import random, pysam
    from finddel.normalize import RefSeq, repeat_block
    rng = random.Random(5)
    unit = "".join(rng.choice("ACGT") for _ in range(300))
    ref = "".join(rng.choice("ACGT") for _ in range(10000)) + unit * 12 + "".join(rng.choice("ACGT") for _ in range(10000))
    fa = tmp_path / "a.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(fa))
    R = RefSeq(pysam.FastaFile(str(fa)))
    assert repeat_block(R, "c1", 10901, 11500, before=True)      # two units inside the array (10001-13600)
    assert repeat_block(R, "c1", 10901, 11500, before=False)
    assert not repeat_block(R, "c1", 10001, 10600, before=True)  # the array's first two units: nothing before them
    assert not repeat_block(R, "c1", 1000, 1599, before=True)    # random sequence
    assert not repeat_block(R, "c1", 10901, 10902, before=True)  # two bases: a neighbouring copy is chance


def test_canonical_deletion_is_memoized_per_interval_and_answers_as_uncached(monkeypatch):
    """The clusterer asks for the canonical placement of every signal row and the reads of one deletion share its
    interval: the answer is memoized on the RefSeq (a fresh Canonical each call, so a caller may not alter the memo),
    equals the uncached computation, and the block's period is computed once per walk step (the last step's array
    is the returned one)."""
    from finddel import normalize
    rng = random.Random(9)
    unit = _rand(60, 4)
    seq = _rand(5000, 3) + unit * 12 + _rand(5000, 5)
    cases = [(5000 + 61, 5000 + 180), (2000, 2499), (5000 + 200, 5000 + 499), (100, 100)]
    want = [normalize._canonical_deletion(RefSeq(_Fa(seq)), "c1", s, e) for s, e in cases]
    calls = []
    orig = normalize.smallest_period
    monkeypatch.setattr(normalize, "smallest_period", lambda b: calls.append(len(b)) or orig(b))
    ref = RefSeq(_Fa(seq))
    got = [canonical_deletion(ref, "c1", s, e) for s, e in cases]
    n = len(calls)
    assert got == want
    got[0].start = -1                                  # a caller altering its copy does not alter the memo
    assert [canonical_deletion(ref, "c1", s, e) for s, e in cases] == want
    assert len(calls) == n
    assert want[0].array is not None and want[1].array is None


def _invert(seq, s, e):
    """The haplotype of inverting the 1-based closed interval [s, e] of `seq`."""
    rc = str.maketrans("ACGTN", "TGCAN")
    return seq[:s - 1] + seq[s - 1:e].translate(rc)[::-1] + seq[e:]


def test_an_inversion_inside_an_inverted_repeat_is_written_at_the_repeats_outer_edges():
    """Round 28, 5a (M160, strain_v1 sau_B1 INV_3 168488-1366615 + INV_4 172124-1362980): an inversion of [s, e]
    flanked by an inverted repeat X ... rc(X) of k bases is the same haplotype written at [s - j, e + j] for every
    j <= k, and the aligner puts the junction at the repeat's inner or outer edge as it pleases. The canonical
    placement is the outermost one; HOMLEN is the repeat the interval could slide back over, measured at that
    placement (so the inner and the outer placement report the same HOMLEN)."""
    from finddel.normalize import canonical_inversion
    X = _rand(600, 21)
    rc = str.maketrans("ACGT", "TGCA")
    seq = _rand(5000, 22) + X + _rand(3000, 23) + X.translate(rc)[::-1] + _rand(5000, 24)
    ref = RefSeq(_Fa(seq))
    inner, outer = (5601, 8600), (5001, 9200)
    can_in, can_out = canonical_inversion(ref, "c1", *inner), canonical_inversion(ref, "c1", *outer)
    # the random flanks may complement each other by chance for a base or two beyond the repeat: recompute the
    # outermost placement independently and compare with it
    s, e = outer
    while s > 1 and e < len(seq) and seq[s - 2].translate(rc) == seq[e]:
        s, e = s - 1, e + 1
    assert (can_in.start, can_in.end) == (can_out.start, can_out.end) == (s, e) and s <= 5001 and s >= 4990
    hom = 0
    while seq[s - 1 + hom].translate(rc) == seq[e - 1 - hom]:
        hom += 1
    assert can_in.homlen == can_out.homlen == hom >= 600
    assert can_in.array is None
    # the three placements are one haplotype
    assert _invert(seq, *inner) == _invert(seq, *outer) == _invert(seq, s, e)
    assert _invert(seq, *inner) != _invert(seq, 5600, 8600)          # one base short of the repeat: another haplotype


def test_an_inversion_in_unique_sequence_is_not_moved_and_has_no_homology():
    from finddel.normalize import canonical_inversion
    seq = _rand(20000, 25)
    ref = RefSeq(_Fa(seq))
    can = canonical_inversion(ref, "c1", 8000, 9999)
    # the interval's own ends may complement by chance (1 in 4 per base): the independent count is the answer
    hom = 0
    while seq[7999 + hom].translate(str.maketrans("ACGT", "TGCA")) == seq[9998 - hom]:
        hom += 1
    assert (can.start, can.end, can.homlen) == (8000, 9999, hom) if seq[7998].translate(str.maketrans("ACGT", "TGCA")) != seq[9999] else can.start < 8000
    assert canonical_inversion(ref, "c1", 1, 300).start == 1          # the contig's first base: nothing before it to slide over
    assert canonical_inversion(ref, "c1", 0, 300) == canonical_inversion(ref, "c1", 0, 300) and canonical_inversion(ref, "c1", 0, 300).homlen == 0


def test_an_N_inside_the_inverted_repeat_stops_the_slide():
    """Two bases are the same base (here: complementary bases) only when both are known: an N in one copy of the
    repeat ends the slide there, and HOMLEN at the reported placement is what was slid over."""
    from finddel.normalize import canonical_inversion
    X = _rand(600, 26)
    Xn = X[:300] + "N" + X[301:]
    rc = str.maketrans("ACGTN", "TGCAN")
    seq = _rand(5000, 27) + Xn + _rand(3000, 28) + X.translate(rc)[::-1] + _rand(5000, 29)
    ref = RefSeq(_Fa(seq))
    can = canonical_inversion(ref, "c1", 5601, 8600)
    assert (can.start, can.end, can.homlen) == (5601 - 299, 8600 + 299, 299)
    assert _invert(seq, 5601, 8600) == _invert(seq, can.start, can.end)
