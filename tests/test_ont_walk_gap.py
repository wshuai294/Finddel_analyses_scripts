"""`walk_agrees` and a gap of 50 bases or more (mins f_40k_45k, Nanopore, 2026-12-13).

The 44,860 bp L walk of the 45 kb allele began with the tail of ONE read, whose 55 bp and 33 bp "deletions" have their gap
points inside 52 and 20 bases of Phred < 20; the literal refusal of every gap >= `big` made the re-entry closure with the
gap-free R walk (same allele) fail. On a platform with `confident_q` the `big` bar is applied to what is read from confident
bases (`confseq.indel_confident_size`: the gap point confident in the sequence that lacks the bases, the other sequence's
flanks confident, the size = the confident bases among the gap's own); hifi keeps the unconditional refusal."""
import os
import random

import numpy as np
import pytest

from finddel import confseq, platform
from finddel.bridge import walk_agrees
from finddel.confseq import ConfSeq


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


def _rs(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _noisy_mask(n, seed, frac=0.07):
    return np.random.RandomState(seed).rand(n) >= frac


def test_true_300bp_difference_with_7pct_unconfident_is_refused_on_ont():
    platform.set_active("ont")
    n, at, gap = 6000, 3000, 300
    closed_s = _rs(n, 1)
    walk_s = closed_s[:at] + closed_s[at + gap:]
    mc, mw = _noisy_mask(n, 2), _noisy_mask(len(walk_s), 3)
    mc[at - 3:at + gap + 3] = True                    # flanks confident; its own bases keep the 7 % unconfident ones
    mc[at:at + gap] = _noisy_mask(gap, 4)
    mw[at - 3:at + 3] = True
    assert not mc[at:at + gap].all() and mc[at:at + gap].sum() >= 50
    ok, why = walk_agrees(ConfSeq(closed_s, mc), ConfSeq(walk_s, mw), "R")
    assert not ok and "300 bp deletion" in why


def test_burst_gap_point_in_unconfident_run_is_not_refused_on_ont():
    platform.set_active("ont")
    n, at, gap = 4000, 2000, 55
    closed_s = _rs(n, 7)
    walk_s = closed_s[:at] + closed_s[at + gap:]
    m = np.ones(len(walk_s), dtype=bool)
    m[at - 30:at + 30] = False
    ok, why = walk_agrees(ConfSeq(closed_s), ConfSeq(walk_s, m), "R")
    assert ok, why


def test_insertion_of_mostly_unconfident_bases_is_not_a_big_gap_on_ont():
    platform.set_active("ont")
    n, at, gap = 4000, 2000, 60
    closed_s = _rs(n, 8)
    walk_s = closed_s[:at] + _rs(gap, 9) + closed_s[at:]          # the walk holds 60 extra bases
    m = np.ones(len(walk_s), dtype=bool)
    m[at + 10:at + gap] = False                                   # 10 of 60 confident
    ok, why = walk_agrees(ConfSeq(closed_s), ConfSeq(walk_s, m), "R")
    assert ok, why
    m[at:at + gap] = True                                         # all confident: a real 60 bp insertion
    ok, why = walk_agrees(ConfSeq(closed_s), ConfSeq(walk_s, m), "R")
    assert not ok and "60 bp insertion" in why


def test_hifi_refuses_the_gap_whatever_the_mask():
    platform.set_active("hifi")
    n, at, gap = 4000, 2000, 55
    closed_s = _rs(n, 7)
    walk_s = closed_s[:at] + closed_s[at + gap:]
    m = np.ones(len(walk_s), dtype=bool)
    m[at - 30:at + 30] = False
    ok, why = walk_agrees(ConfSeq(closed_s), ConfSeq(walk_s, m), "R")
    assert not ok and "55 bp deletion" in why


def test_indel_confident_size_rule():
    q = ConfSeq("A" * 100, np.r_[np.ones(40, bool), np.zeros(5, bool), np.ones(55, bool)])
    t = ConfSeq("A" * 100)
    assert confseq.indel_confident_size(q, t, 10, 10, 20, 2) == 20       # deletion in q, gap point confident
    assert confseq.indel_confident_size(q, t, 42, 10, 20, 2) == 0        # gap point inside unconfident bases of q
    assert confseq.indel_confident_size(q, t, 38, 10, 10, 1) == 5        # insertion in q: 5 of 10 own bases unconfident
    assert confseq.indel_confident_size("A" * 10, "A" * 10, 3, 3, 4, 2) == 4   # plain str: all confident
