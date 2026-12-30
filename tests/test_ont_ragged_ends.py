"""Nanopore R10.4.1 ragged read ends and the junction window (`haplotype.junction_window`, DESIGN "Nanopore R10.4.1:
ragged read ends and the junction window").

A read of R10.4.1 often starts or ends in a few unaligned bases (adapter remnants, low-quality ends), which `describe`
turns into a `novel` piece. The side's outermost piece is then not the placed block the read runs into, the junction
window was refused and the whole side went to abpoa (a 109 kb read half: 83 GB). With a profile whose reads have
ragged ends a terminal unplaced stretch below `describe`'s smallest piece (REP_MIN = 50) is skipped."""
import random
import shutil

import pysam
import pytest

from finddel import haplotype as H
from finddel import platform
from finddel.pair import RefIndex

pytestmark = pytest.mark.skipif(shutil.which("abpoa") is None, reason="abpoa not on PATH")

DEL_AT = 15000            # 0-based junction: the reference's first DEL_LEN bases from here are deleted
DEL_LEN = 2000


def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


@pytest.fixture(autouse=True)
def _profile():
    yield
    platform.set_active("hifi")
    H._SIDE_CACHE.clear()


@pytest.fixture(scope="module")
def ref(tmp_path_factory):
    d = tmp_path_factory.mktemp("ragged")
    rng = random.Random(20261211)
    seq = _rand(30000, rng)
    (d / "ref.fa").write_text(">c1\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    return dict(seq=seq, ri=RefIndex(str(d / "ref.fa")))


def _reads(seq, stubs, seed=1, n=6, tail=(2500, 3500)):
    """n reads across the deletion, outer ends carrying `stubs` (left stub length, right stub length) of random bases;
    the junction index counts the left stub."""
    rng = random.Random(seed)
    donor = seq[:DEL_AT] + seq[DEL_AT + DEL_LEN:]
    win = {}
    for k in range(n):
        lt, rt = rng.randrange(*tail), rng.randrange(*tail)
        ls, rs = stubs(rng)
        s = _rand(ls, rng) + donor[DEL_AT - lt:DEL_AT + rt] + _rand(rs, rng)
        win[f"r{k}"] = (s, ls + lt)
    return win, donor


def _small(rng):
    return rng.randrange(3, 41), rng.randrange(3, 41)


def test_a_ragged_end_stub_does_not_refuse_the_window_and_the_whole_side_is_never_aligned(ref):
    win, donor = _reads(ref["seq"], _small)
    # before the fix (and on hifi): the outermost piece is the stub, no window
    platform.set_active("hifi")
    assert H.junction_window(win, "c1", ref["ri"], DEL_AT, "R") is None
    platform.set_active("ont")
    H._prof_reset()
    w = H.junction_window(win, "c1", ref["ri"], DEL_AT, "R")
    assert w is not None and w[1] is not None and w[4] is not None
    H._SIDE_CACHE.clear()
    cons, jc = H.consensus_at(win, min_support=2, window=w)
    assert H.PROF["msa_bases_whole"] == 0
    # the voted haplotype: the donor's window and the reference past it (the stub is no reference)
    left, right = cons[:jc], cons[jc:]
    assert right == donor[DEL_AT:DEL_AT + len(right)]
    assert left == donor[DEL_AT - len(left):DEL_AT]
    assert len(right) >= 2500 and len(left) >= 2500
    # the beyond strings carry no stub: they are the reference
    assert w[5] in ref["seq"] and w[2][::-1] in ref["seq"]


def test_a_stub_of_60_bases_is_described_and_keeps_the_whole_side(ref):
    win, _ = _reads(ref["seq"], lambda rng: (60, 60))
    platform.set_active("ont")
    H._prof_reset()
    assert H.junction_window(win, "c1", ref["ri"], DEL_AT, "R") is None
    assert H.PROF["window_refused_block"] == 2


def test_a_read_ending_30_bases_into_material_shared_by_two_reads_is_a_stub_too(ref):
    # The extent read (the second longest of the side) ends 30 bases into REAL sequence that is not the reference's
    # (an inserted element shared by two reads). With ragged_ends that tail is below REP_MIN and is skipped like a
    # stub: the window is taken, the side past the window is the reference of the block before it, and the 30 shared
    # bases are NOT written. This is the rule's stated cost (DESIGN): 30 bases of a real, shared end are lost
    # (stubs of 50 bases or more are described and keep the whole side).
    rng = random.Random(5)
    seq = ref["seq"]
    mat = _rand(30, rng)
    donor = seq[:DEL_AT] + seq[DEL_AT + DEL_LEN:]
    win = {}
    for k in range(6):
        lt = rng.randrange(2500, 3500)
        rt = rng.randrange(2500, 3500)
        tail = mat if k < 2 else ""            # two reads (the two longest) carry the 30 shared bases
        if k < 2:
            rt = 4000 + 100 * k
        s = donor[DEL_AT - lt:DEL_AT + rt] + tail
        win[f"r{k}"] = (s, lt)
    platform.set_active("hifi")
    assert H.junction_window(win, "c1", ref["ri"], DEL_AT, "R")[4] is None          # the right side: whole (today)
    platform.set_active("ont")
    w = H.junction_window(win, "c1", ref["ri"], DEL_AT, "R")
    assert w[4] is not None
    assert not w[5].endswith(mat)
    assert abs(len(w[5]) + w[4] - 4000) <= 2    # the block's bases of the extent read (r0, 4000 + the 30), not the 30 shared ones


def test_hifi_gives_todays_result_when_the_outermost_piece_is_a_stub(ref):
    win, _ = _reads(ref["seq"], _small)
    platform.set_active("hifi")
    H._prof_reset()
    assert H.junction_window(win, "c1", ref["ri"], DEL_AT, "R") is None
    assert H.PROF["window_refused_block"] == 2 and H.PROF["window_windowed"] == 0
    assert platform.PROFILES["hifi"].ragged_ends is False and platform.PROFILES["ont"].ragged_ends is True
