import random
from finddel.pair import RefIndex


def test_trim_tail_removes_reference_flank(tmp_path):
    rng = random.Random(51)
    ref = "".join(rng.choice("ACGT") for _ in range(100000)); A = 50000
    ins = "".join(rng.choice("ACGT") for _ in range(1949))
    fa = tmp_path / "ref.fa"; fa.write_text(f">c1\n{ref}\n")
    idx = RefIndex(str(fa))
    r_tail = ins + ref[A:A + 2000]          # read left the reference at A, crossed the insertion, re-anchored (no SA)
    t = idx.trim_tail(r_tail, "R", "c1", A); assert abs(len(t) - len(ins)) <= 5 and ins.startswith(t[:1900])
    l_tail = ref[A - 2000:A] + ins          # read re-entering at A (pure insertion, B == A) carrying upstream flank
    t = idx.trim_tail(l_tail, "L", "c1", A); assert abs(len(t) - len(ins)) <= 5 and ins.endswith(t[-1900:])  # alignment ends may slide a few bp on chance homology
    novel = ins * 3
    assert idx.trim_tail(novel, "R", "c1", A) == novel   # nothing to trim


def test_tail_reentry_reports_where_the_tail_rejoins_the_reference(tmp_path):
    """The position is what separates an insertion from a one-sided view of a deletion: the same 1,949 bp of novel
    sequence re-enters at the breakpoint itself (insertion) or 5 kb later (deletion), and only the position says
    which. `trim_tail` used to compute this hit and return the trimmed string alone."""
    rng = random.Random(52)
    ref = "".join(rng.choice("ACGT") for _ in range(100000)); A = 50000
    ins = "".join(rng.choice("ACGT") for _ in range(1949))
    fa = tmp_path / "ref.fa"; fa.write_text(f">c1\n{ref}\n")
    idx = RefIndex(str(fa))
    novel, pos = idx.tail_reentry(ins + ref[A:A + 2000], "R", "c1", A)
    assert abs(len(novel) - len(ins)) <= 5 and abs(pos - (A + 1)) <= 5        # insertion: re-enters at the breakpoint
    novel, pos = idx.tail_reentry(ins + ref[A + 5000:A + 7000], "R", "c1", A)
    assert abs(len(novel) - len(ins)) <= 5 and abs(pos - (A + 5001)) <= 5     # deletion of 5 kb seen from the left
    novel, pos = idx.tail_reentry(ref[A - 2000:A] + ins, "L", "c1", A)
    assert abs(len(novel) - len(ins)) <= 5 and abs(pos - A) <= 5
    assert idx.tail_reentry(ins * 3, "R", "c1", A) is None                    # never re-enters
    assert idx.tail_reentry(ins[:100], "R", "c1", A) is None                  # shorter than min_match


def test_the_landing_block_must_run_to_the_end_of_the_tail(tmp_path):
    """A real insertion whose element also sits DOWNSTREAM of the breakpoint (an IS element with several copies on
    the contig, the normal case in a metagenome). The tail is [element][flank running to the read's end]: the
    element matches its downstream copy at the very start of the tail, the flank matches where the read really
    continues. Only the second is "where the read comes back": the first is a copy of what the read carries. With
    the first one chosen, the element is trimmed off the insertion and, since round 6 reads a landing as the
    partner breakpoint, the copy is reported as a deletion to it."""
    rng = random.Random(53)
    ref = "".join(rng.choice("ACGT") for _ in range(100000))
    elem = "".join(rng.choice("ACGT") for _ in range(2500))
    ref = ref[:70000] + elem + ref[72500:]           # a copy of the element 20 kb downstream of the breakpoint
    A = 50000
    fa = tmp_path / "ref.fa"; fa.write_text(f">c1\n{ref}\n")
    idx = RefIndex(str(fa))
    novel, pos = idx.tail_reentry(elem + ref[A:A + 2000], "R", "c1", A)
    assert abs(len(novel) - len(elem)) <= 5, f"the element was trimmed away as if it were reference ({len(novel)} bp left)"
    assert abs(pos - (A + 1)) <= 5, f"landed on the downstream copy at {pos} instead of the read's own continuation"


def _mut(seq, rate, rng):
    """Point substitutions at `rate` (a copy of an element diverged from its family consensus)."""
    return "".join(rng.choice("ACGT".replace(b, "")) if rng.random() < rate else b for b in seq)


def _rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def test_a_landing_in_a_multi_copy_repeat_is_no_landing(tmp_path):
    """susan2 3366_C (2026-09-21): two reads made of an inverted PAIR of a 1,448 bp IS from another genome aligned
    with their first IS to one of nine copies on the contig; the clipped second IS landed, at identity 0.997 and
    MAPQ 0, on any copy in the opposite orientation, and the 85,004 bp between two copies became a deletion.
    A hit the aligner places with MAPQ < 20 is one copy of a repeat and is no landing - and MAPQ is not enough:
    with the copies 1 % apart a tail EQUAL to one copy scores MAPQ 46-60 (map-hifi drops the other copies from the
    secondaries), which is what a read from another fragment of the same genome produces, so the block the tail
    landed on is also asked whether the contig holds another copy of it. The rule must not touch the P1b case: an
    element followed by unique flank still lands on the flank."""
    rng = random.Random(54)
    ref = "".join(rng.choice("ACGT") for _ in range(200000))
    elem = "".join(rng.choice("ACGT") for _ in range(1400))
    copies = {}
    for k, at in enumerate((20000, 60000, 90000, 120000, 150000, 180000)):
        cp = _mut(elem, 0.01, rng)                    # pairwise ~2 %: the case MAPQ alone does not see
        copies[at] = cp if k % 2 == 0 else _rc(cp)
    for at in sorted(copies, reverse=True):
        ref = ref[:at] + copies[at] + ref[at + 1400:]
    A = 50000
    fa = tmp_path / "ref.fa"; fa.write_text(f">c1\n{ref}\n")
    idx = RefIndex(str(fa))
    tail = copies[90000][:424]                         # the second IS of the pair, as 3366_C's reads carry it
    assert idx.tail_reentry(tail, "R", "c1", A) is None, "an element-only tail landed on one copy of six"
    assert idx.tail_reentry(elem[:424], "R", "c1", A) is None, "a consensus-like (foreign) tail landed"
    old = RefIndex(str(fa), min_mapq=0, repeat_check=False)
    hit = old.tail_reentry(tail, "R", "c1", A)
    assert hit is not None and hit[1] in (90001, 150001, 60001, 120001, 180001), \
        "without the two conditions a copy IS taken as the landing"
    # P1b: a real insertion of the element, followed by the read's own continuation on the reference
    novel, pos = idx.tail_reentry(copies[90000] + ref[A:A + 2000], "R", "c1", A)
    assert abs(len(novel) - 1400) <= 5 and abs(pos - (A + 1)) <= 5
    novel, pos = idx.tail_reentry(ref[A - 2000:A] + copies[90000], "L", "c1", A)
    assert abs(len(novel) - 1400) <= 5 and abs(pos - A) <= 5
    # trim_tail inherits the rule: the element-only tail stays whole
    assert idx.trim_tail(tail, "R", "c1", A) == tail


def test_two_copies_in_opposite_orientation_already_make_a_tail_ambiguous(tmp_path):
    """MAPQ is strand-agnostic: with ONE other copy on the contig, in the opposite orientation, the tail of the
    3366_C read type ([IS +][IS -]) has an equal competitor chain on the minus strand of the read's own copy, so no
    cross-copy deletion is possible on a two-copy contig either (the argument for judging uniqueness on the
    analysed contig alone)."""
    rng = random.Random(55)
    ref = "".join(rng.choice("ACGT") for _ in range(200000))
    elem = "".join(rng.choice("ACGT") for _ in range(1400))
    ref = ref[:60000] + elem + ref[61400:]; ref = ref[:120000] + _rc(elem) + ref[121400:]
    fa = tmp_path / "ref.fa"; fa.write_text(f">c1\n{ref}\n")
    idx = RefIndex(str(fa))
    A = 61400                                            # the read's first IS ends with the copy at 60000
    tail = _rc(elem)[:424]                               # its second IS, inverted: the copy at 120000 as written
    assert idx.tail_reentry(tail, "R", "c1", A) is None
    assert idx.tail_reentry(tail, "R", "c1", A, repeat_check=False) is None, "MAPQ alone already refuses it"
    assert idx.tail_reentry(tail, "R", "c1", A, min_mapq=0, repeat_check=False)[1] == 120001
