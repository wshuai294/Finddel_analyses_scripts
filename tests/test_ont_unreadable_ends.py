"""The unreadable end of a read is not a walk's tip or a seed's end (mins f_40k_45k, Nanopore R10.4.1, 2026-12-13).

One read's terminal stretch of 589 (746) bases, almost all of Phred < 20, was the tip of the 40 kb allele's R walk (seed):
every other read of the allele stopped that many bases short of the tip, `len(seed) - h.r_en > tip_slack`, no read could
continue the walk and it ended `no_growth`. A statistic over both-confident columns is decidable only with MIN_BOTH_COLS
columns and MIN_BOTH_FRAC of them, which a stretch that is almost all unconfident can never reach.
`confseq.unreadable_end` is the sequence after the last decidable window (a run of MIN_BOTH_COLS confident bases) when its
confident fraction is under MIN_BOTH_FRAC; `extend._overhangs` and `cli._seed_of` drop it on a platform with `ragged_ends`."""
import os
import random

import numpy as np
import pytest

from finddel import confseq, extend, platform
from finddel.cli import _seed_of
from finddel.confseq import ConfSeq, drop_unreadable_end, unreadable_end


@pytest.fixture(autouse=True)
def _restore():
    before, env = platform.active().name, os.environ.get("FINDDEL_PLATFORM")
    try:
        yield
    finally:
        platform.set_active(before)
        if env is None:
            os.environ.pop("FINDDEL_PLATFORM", None)
        else:
            os.environ["FINDDEL_PLATFORM"] = env


def _rand(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _masked(seq, mask):
    return ConfSeq(seq, np.asarray(mask, dtype=bool))


def _junk_mask(n_good, n_junk, p_conf=0.1, seed=1):
    rng = np.random.RandomState(seed)
    return np.concatenate([np.ones(n_good, bool), rng.rand(n_junk) < p_conf])


def test_junk_end_is_cut_on_both_sides():
    m = _junk_mask(3000, 600)
    s = _masked(_rand(3600, 1), m)
    k = unreadable_end(s, "R")
    assert 560 <= k <= 600, k                       # the stretch after the last confident run (the run ends it)
    assert len(drop_unreadable_end(s, "R")) == 3600 - k
    r = _masked(str(s), m[::-1])                    # the same read with its junk at the head
    assert unreadable_end(r, "L") == k
    assert drop_unreadable_end(r, "L") == str(r)[k:]
    assert unreadable_end(r, "R") == 0              # the other end is a normal end


def test_normal_end_with_scattered_unconfident_bases_is_not_cut():
    rng = np.random.RandomState(2)
    m = rng.rand(5000) > 0.12                       # 12 % unconfident, scattered
    m[-30:] = rng.rand(30) > 0.5                    # a ragged few bases at the very end
    s = _masked(_rand(5000, 2), m)
    assert unreadable_end(s, "R") == 0
    assert unreadable_end(s, "L") == 0


def test_stretch_with_confident_fraction_above_the_floor_is_readable():
    # 300 bases at 40 % confident (no 20-run): decidable (>= MIN_BOTH_COLS columns, fraction >= MIN_BOTH_FRAC), kept
    rng = np.random.RandomState(3)
    tailm = np.zeros(300, bool); tailm[rng.permutation(300)[:120]] = True
    # break every 20-run so the fraction rule alone decides
    tailm[19::20] = False
    m = np.concatenate([np.ones(2000, bool), tailm])
    assert tailm.mean() > confseq.MIN_BOTH_FRAC
    assert unreadable_end(_masked(_rand(2300, 3), m), "R") == 0


def test_good_sequence_before_a_long_junk_end_is_not_pulled_in():
    # 1000 good bases, 150 junk, 50 good, 3000 junk: the end is the 3000 junk plus nothing of the 50 good bases' window
    m = np.concatenate([np.ones(1000, bool), np.zeros(150, bool), np.ones(50, bool), np.zeros(3000, bool)])
    s = _masked(_rand(len(m), 4), m)
    assert unreadable_end(s, "R") == 3000


def test_short_stretch_and_plain_str_and_whole_junk_read():
    m = np.concatenate([np.ones(500, bool), np.zeros(19, bool)])
    assert unreadable_end(_masked(_rand(519, 5), m), "R") == 0       # under MIN_BOTH_COLS decides nothing
    assert unreadable_end(_rand(4000, 6), "R") == 0                  # plain str: all confident
    z = _masked(_rand(800, 7), np.zeros(800, bool))
    assert unreadable_end(z, "R") == 800 and drop_unreadable_end(z, "R") == ""


def _walk_case():
    """A seed and ONE read that continues it by 3,000 bases and ends in 600 bases of junk (random bases, unconfident)."""
    genome = _rand(9000, 11)
    seed = genome[:4000]
    ext = genome[2500:7500]                      # overlaps the seed by 1,500, continues 3,500
    junk = _rand(600, 12)
    read = ext + junk
    m = _junk_mask(len(ext), len(junk), p_conf=0.08, seed=5)
    return seed, ConfSeq(read, m), genome


@pytest.mark.parametrize("name,cut", [("ont", True), ("hifi", False)])
def test_overhang_with_unreadable_end(name, cut):
    platform.set_active(name)
    seed, read, genome = _walk_case()
    ov = extend._overhangs(seed, {"r1": read}, 1000, 0.97, 200, 50)
    assert len(ov) == 1
    full = len(read) - 1500                      # the read less its overlap with the seed
    if cut:
        k = unreadable_end(read, "R")
        assert 560 <= k <= 600
        assert len(ov[0].seq) == full - k
        assert str(ov[0].seq) == genome[4000:4000 + len(ov[0].seq)]       # the walk grows by genome sequence only
    else:
        assert len(ov[0].seq) == full                                      # hifi: the old expression, junk included


def test_seed_of_drops_the_unreadable_end_on_ont_only():
    tail = ConfSeq(_rand(3600, 21), _junk_mask(3000, 600, seed=3))
    for name in ("ont", "hifi"):
        platform.set_active(name)
        got = _seed_of([("rd", str(tail))], ["rd"], {"rd": tail}, name == "ont", "R")
        if name == "ont":
            assert len(got) == 3600 - unreadable_end(tail, "R") and len(got) < 3600
        else:
            assert got == str(tail) and len(got) == 3600
    platform.set_active("ont")
    ltail = ConfSeq(_rand(3600, 22), _junk_mask(3000, 600, seed=4)[::-1].copy())   # the L tail: junk at its head
    got = _seed_of([("rd", str(ltail))], ["rd"], {"rd": ltail}, True, "L")
    assert len(got) == 3600 - unreadable_end(ltail, "L")
