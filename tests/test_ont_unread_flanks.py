"""A junction needs read flanks (`signals.junction_is_read`, DESIGN "A junction needs read flanks (unread stretches,
2026-12-12)"). The basecaller leaves stretches it did not read (about 30 % predicted error, any length); the aligner
bridges one with a gap or ends the alignment there. A gap, clip or split is yielded only when the up to REP_MIN read
bases on each side of every junction of it are mostly (more than half) of Phred >= confident_q. The hifi profile never
looks at qualities."""
import array
import os

import pysam
import pytest

from finddel import platform
from finddel import signals
from finddel.haplotype import read_windows
from finddel.signals import junction_is_read, signals_from_read


@pytest.fixture(autouse=True)
def _restore_platform():
    before, env = platform.active().name, os.environ.get("FINDDEL_PLATFORM")
    try:
        yield
    finally:
        platform.set_active(before)
        if env is None:
            os.environ.pop("FINDDEL_PLATFORM", None)
        else:
            os.environ["FINDDEL_PLATFORM"] = env


HEADER = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "c1", "LN": 1000000}, {"SN": "c2", "LN": 100000}]})


def _aln(cigar, quals, pos=1000, name="r", sa=None, md=None):
    """An alignment whose sequence follows the CIGAR; quals = the Phred value of every stored base (list)."""
    a = pysam.AlignedSegment(HEADER)
    a.query_name = name
    a.reference_id = 0
    a.reference_start = pos
    a.mapping_quality = 60
    a.cigarstring = cigar
    n = sum(l for op, l in a.cigartuples if op in (0, 1, 4, 7, 8))
    assert len(quals) == n
    a.query_sequence = "A" * n
    a.query_qualities = array.array("B", quals)
    a.flag = 0
    a.set_tag("NM", 0)
    if md:
        a.set_tag("MD", md)
    if sa:
        a.set_tag("SA", sa)
    return a


def _kinds(a):
    return sorted(s.kind for s in signals_from_read(a))


def _q(*runs):
    """[(Phred, count), ...] -> the list of one value per base."""
    return [v for v, c in runs for _ in range(c)]


class _NoLook:
    def __len__(self):
        raise AssertionError("hifi must not read qualities")

    def __getitem__(self, i):
        raise AssertionError("hifi must not read qualities")


# (a) junction_is_read ------------------------------------------------------------------------------------------------

def test_junction_is_read_needs_more_than_half_of_each_side():
    platform.set_active("ont")
    assert junction_is_read([30] * 200, 100)
    # left side = bases [50, 100): 25 of 50 confident is unread (MORE than half), 26 is read
    assert not junction_is_read(_q((30, 50), (5, 25), (30, 25), (30, 100)), 100)
    assert junction_is_read(_q((30, 50), (5, 24), (30, 26), (30, 100)), 100)
    # right side = bases [100, 150)
    assert not junction_is_read(_q((30, 100), (30, 25), (5, 25), (30, 50)), 100)
    assert junction_is_read(_q((30, 100), (30, 26), (5, 24), (30, 50)), 100)
    assert not junction_is_read([19] * 200, 100)         # Q19 is not confident (Phred >= 20 is)
    assert junction_is_read([20] * 200, 100)


def test_junction_is_read_judges_a_short_side_on_its_bases():
    platform.set_active("ont")
    assert junction_is_read([30, 30, 5] + [30] * 100, 3)          # 3 bases on the left: 2 of 3 confident
    assert not junction_is_read([30, 5, 5] + [30] * 100, 3)       # 1 of 3
    assert not junction_is_read([30] * 100, 0)                    # no base before the junction: unread
    assert not junction_is_read([30] * 100, 100)                  # no base after it
    assert junction_is_read([30] * 7 + [5] * 100, 7) is False     # the right side [7, 57) is unread
    assert junction_is_read([5] * 100 + [30] * 7, 100) is False   # the right side has 7 bases, all confident, the left not


def test_junction_is_read_hard_clipped_side_is_not_asked():
    platform.set_active("ont")
    assert not junction_is_read([30] * 100, 0)
    assert junction_is_read([30] * 100, 0, hard_left=True)        # the side before is hard-clipped: only the right is asked
    assert not junction_is_read([5] * 100, 0, hard_left=True)     # ... and it is judged
    assert junction_is_read([30] * 100, 100, hard_right=True)
    assert not junction_is_read([30] * 100, 100, hard_left=True)  # the hard clip is on the other end: the side is unread
    assert junction_is_read([30] * 100, -20, hard_left=True)      # a junction inside the hard-clipped bases: right side judged


def test_junction_is_read_hifi_does_not_touch_the_qualities():
    platform.set_active("hifi")
    assert junction_is_read(_NoLook(), 10)
    assert junction_is_read(None, 10)
    platform.set_active("ont")
    assert junction_is_read(None, 10)                             # no qualities: nothing to judge


# (b) CIGAR_DEL ------------------------------------------------------------------------------------------------------

def test_a_deletion_next_to_an_unread_stretch_is_no_signal_on_ont():
    cig = "1000M300D1000M"
    left_unread = _aln(cig, _q((30, 950), (5, 50), (30, 1000)))
    right_unread = _aln(cig, _q((30, 1000), (5, 50), (30, 950)))
    read = _aln(cig, [30] * 2000)
    platform.set_active("hifi")
    assert _kinds(left_unread) == ["CIGAR_DEL"] and _kinds(right_unread) == ["CIGAR_DEL"]
    platform.set_active("ont")
    assert _kinds(left_unread) == [] and _kinds(right_unread) == []
    assert _kinds(read) == ["CIGAR_DEL"]
    # an unread stretch farther than the flank from the gap does not matter
    assert _kinds(_aln(cig, _q((30, 900), (5, 50), (30, 50), (30, 1000)))) == ["CIGAR_DEL"]


# (c) CIGAR_INS ------------------------------------------------------------------------------------------------------

def test_an_insertion_whose_inserted_bases_are_unread_is_no_signal():
    cig = "1000M300I1000M"
    platform.set_active("ont")
    assert _kinds(_aln(cig, _q((30, 1000), (5, 300), (30, 1000)))) == []
    assert _kinds(_aln(cig, _q((30, 1000), (30, 300), (30, 1000)))) == ["CIGAR_INS"]
    assert _kinds(_aln(cig, _q((30, 1000), (30, 250), (5, 50), (30, 1000)))) == []       # the far end of the insert unread
    assert _kinds(_aln(cig, _q((30, 1000), (30, 100), (5, 100), (30, 100), (30, 1000)))) == ["CIGAR_INS"]  # a middle stretch is not asked
    platform.set_active("hifi")
    assert _kinds(_aln(cig, _q((30, 1000), (5, 300), (30, 1000)))) == ["CIGAR_INS"]


# (d) CIGAR_REP ------------------------------------------------------------------------------------------------------

def test_a_replacement_with_an_unread_insert_is_no_signal():
    cig = "1000M300D300I1000M"
    platform.set_active("ont")
    assert _kinds(_aln(cig, [30] * 2300)) == ["CIGAR_REP"]
    assert _kinds(_aln(cig, _q((30, 1000), (5, 300), (30, 1000)))) == []         # neither REP nor the lone D / I
    assert _kinds(_aln(cig, _q((30, 950), (5, 50), (30, 1300)))) == []
    platform.set_active("hifi")
    assert _kinds(_aln(cig, _q((30, 1000), (5, 300), (30, 1000)))) == ["CIGAR_REP"]


# (e) clips ----------------------------------------------------------------------------------------------------------

def test_a_clip_is_a_signal_only_when_both_sides_of_its_boundary_are_read():
    ok_l = _aln("300S1000M", [30] * 1300)
    flank_l = _aln("300S1000M", _q((30, 300), (5, 50), (30, 950)))          # aligned bases next to the clip unread
    clip_l = _aln("300S1000M", _q((30, 250), (5, 50), (30, 1000)))          # clip bases next to the boundary unread
    far_l = _aln("300S1000M", _q((5, 250), (30, 1050)))                     # the far end of the clip unread: not asked
    ok_r = _aln("1000M300S", [30] * 1300)
    flank_r = _aln("1000M300S", _q((30, 950), (5, 50), (30, 300)))
    clip_r = _aln("1000M300S", _q((30, 1000), (5, 50), (30, 250)))
    far_r = _aln("1000M300S", _q((30, 1050), (5, 250)))
    platform.set_active("hifi")
    assert [_kinds(a) for a in (ok_l, flank_l, clip_l, far_l)] == [["CLIP_L"]] * 4
    assert [_kinds(a) for a in (ok_r, flank_r, clip_r, far_r)] == [["CLIP_R"]] * 4
    platform.set_active("ont")
    assert [_kinds(a) for a in (ok_l, flank_l, clip_l, far_l)] == [["CLIP_L"], [], [], ["CLIP_L"]]
    assert [_kinds(a) for a in (ok_r, flank_r, clip_r, far_r)] == [["CLIP_R"], [], [], ["CLIP_R"]]


def test_a_hard_clipped_boundary_is_judged_on_the_stored_side_only():
    # 300H then 1000M: the boundary has no stored base before it (hard-clipped), the aligned side decides
    a = _aln("300H1000M", [30] * 1000)
    b = _aln("300H1000M", _q((5, 50), (30, 950)))
    platform.set_active("ont")
    assert _kinds(a) == ["CLIP_L"] and _kinds(b) == []


# (f) split signals --------------------------------------------------------------------------------------------------

def test_a_split_whose_segment_ends_in_an_unread_stretch_is_no_signal():
    sa = "c1,3001,+,1000S1000M,60,0;"                 # the right segment starts 500 bp after the left one ends
    ok = _aln("1000M1000S", [30] * 2000, sa=sa)
    left_unread = _aln("1000M1000S", _q((30, 950), (5, 50), (30, 1000)), sa=sa)
    far = _aln("1000M1000S", _q((30, 900), (5, 50), (30, 50), (30, 1000)), sa=sa)       # farther than the flank
    right_unread = _aln("1000M1000S", _q((30, 1000), (5, 50), (30, 950)), sa=sa)        # the SA segment's first bases
    platform.set_active("hifi")
    assert _kinds(ok) == ["SPLIT_DEL"] and _kinds(left_unread) == ["SPLIT_DEL"]
    platform.set_active("ont")
    assert _kinds(ok) == ["SPLIT_DEL"] and _kinds(far) == ["SPLIT_DEL"]
    assert _kinds(left_unread) == [] and _kinds(right_unread) == []


def test_a_cross_contig_split_needs_a_read_end():
    sa = "c2,500,+,1000S1000M,60,0;"
    ok = _aln("1000M1000S", [30] * 2000, sa=sa)
    unread = _aln("1000M1000S", _q((30, 950), (5, 50), (30, 1000)), sa=sa)
    platform.set_active("hifi")
    assert _kinds(unread) == ["CLIP_R", "SPLIT_XCTG"]
    platform.set_active("ont")
    assert _kinds(ok) == ["CLIP_R", "SPLIT_XCTG"] and _kinds(unread) == []


def test_an_inversion_junction_needs_a_read_end():
    # the right segment of the read maps on the other strand, joined at the primary's END (an inversion junction A)
    sa = "c1,1501,-,1000M1000S,60,0;"
    ok = _aln("1000M1000S", [30] * 2000, sa=sa)
    unread = _aln("1000M1000S", _q((30, 950), (5, 50), (30, 1000)), sa=sa)
    platform.set_active("hifi")
    assert _kinds(unread) == ["CLIP_R", "SPLIT_INV_A"]
    platform.set_active("ont")
    assert _kinds(ok) == ["CLIP_R", "SPLIT_INV_A"] and _kinds(unread) == []


# (g) the second reader ----------------------------------------------------------------------------------------------

def _bam_with_two_reads(path, quals_by_name, cigar="1000M300D1000M"):
    n = 2000
    md = "1000^" + "A" * 300 + "1000"
    raw = str(path) + ".unsorted.bam"
    with pysam.AlignmentFile(raw, "wb", header=HEADER) as out:
        for name, quals in quals_by_name.items():
            a = _aln(cigar, quals, name=name, md=md)
            out.write(a)
    pysam.sort("-o", str(path), raw)
    pysam.index(str(path))
    return str(path)


def test_read_windows_gives_no_window_for_a_read_with_an_unread_flank(tmp_path):
    bam = _bam_with_two_reads(tmp_path / "w.bam", {"good": [30] * 2000, "bad": _q((30, 950), (5, 50), (30, 1000))})
    platform.set_active("ont")
    with pysam.AlignmentFile(bam) as fh:
        w = read_windows(fh, "c1", 2000, "R")
    assert set(w) == {"good"}
    platform.set_active("hifi")
    with pysam.AlignmentFile(bam) as fh:
        w = read_windows(fh, "c1", 2000, "R")
    assert set(w) == {"good", "bad"}
