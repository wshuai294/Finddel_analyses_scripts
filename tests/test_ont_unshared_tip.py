"""A walk's tip that only its donor read holds (Nanopore R10.4.1, `extend._private_tip`).

Mechanism (ladder/reports/ont_residual_losses_45f2eb8_2026-12-13.md 2a): a walk appends the WHOLE overhang of the read
`_choose` ranks first, and that read's last bases (adapter remnant, junk, the far half of a chimera) are held by no
other read. The other reads of the molecule align up to where the private end begins and continue for kb, but none
reaches the walk end, so `_overhangs` refuses every one of them and the walk stops `no_growth`. The rule: in a round
without any overhang, when >= 2 reads of other molecules leave the walk at one point inside the donor's last piece, no
read shares the tip and their continuations agree, the tip is cut and the walk goes on with them.
"""
import os
import random

import pytest

from finddel import platform
from finddel.extend import _round, extend_insertion, revcomp

CARRIER = {"R": 30, "L": 30}
EL_LEN = 16000
SEEDLEN = 3000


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


def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _noisy(seq, rng, rate=0.002):
    return "".join(rng.choice([b for b in "ACGT" if b != c]) if rng.random() < rate else c for c in seq)


def _reads(rng, n_peers=3, private=150, peers_end=15000, donor_end=4000, junk_seed=None):
    """EL = the molecule; the donor holds EL[:donor_end] + `private` random bases; the peers hold EL[20k:peers_end]
    with 0.2 % errors (the donor is exact: it wins `_choose` by its identity over the tip; the peers lie over the whole
    walk, as reads of the walk's molecule do)."""
    el = _rand(EL_LEN, rng)
    junk = _rand(private, random.Random(junk_seed if junk_seed is not None else rng.random()))
    pool = {"donor": el[:donor_end] + junk}
    for k in range(n_peers):
        pool[f"peer{k}"] = _noisy(el[20 * k:peers_end], rng)
    return el, junk, pool


def _walk(el, pool, one_sided="R", **kw):
    return extend_insertion(el[:SEEDLEN], "", pool, one_sided=one_sided, carrier=CARRIER, max_rounds=12, depth_ratio=0, **kw)


def test_walk_grows_past_a_donors_private_end_on_ont_and_stops_on_hifi():
    """The donor's 150 private bases end the walk (no read reaches them); with >= 2 leavers that agree the tip is cut."""
    el, junk, pool = _reads(random.Random(1))
    platform.set_active("hifi")
    old = _walk(el, pool)
    assert old.seed_r.endswith(junk) and not old.cut_tips and len(old.seed_r) == 4000 + len(junk)   # hifi: no_growth at the private end
    platform.set_active("ont")
    new = _walk(el, pool)
    assert len(new.cut_tips) == 1 and new.cut_tips[0][3] >= 100
    assert new.seed_r[:4000] == el[:4000] and junk not in new.seed_r
    assert len(new.seed_r) > 10000                                 # went on with the peers


def test_one_leaver_only_stays_no_growth():
    """One leaver against one donor is undecidable: two versions of the tip, no third read to say which is the molecule's."""
    platform.set_active("ont")
    el, junk, pool = _reads(random.Random(2), n_peers=1)
    res = _walk(el, pool)
    assert not res.cut_tips and res.seed_r.endswith(junk) and res.status == "no_growth"
    el, junk, pool = _reads(random.Random(2), n_peers=2)            # control: a second leaver and the same walk is cut
    assert len(_walk(el, pool).cut_tips) == 1


def test_a_second_molecule_that_shares_the_tip_blocks_the_cut():
    """A read of another molecule that holds the donor's last bases means two versions exist: the walk does not switch."""
    platform.set_active("ont")
    el, junk, pool = _reads(random.Random(3))
    pool["twin"] = pool["donor"][600:]                              # holds the donor's end, 100 bases shorter at the front
    res = _walk(el, pool)
    assert not res.cut_tips


def test_a_leaving_point_before_the_last_appended_piece_is_no_private_end():
    """Leavers that leave before the donor's piece began mark a real divergence of sequence earlier rounds built."""
    platform.set_active("ont")
    rng = random.Random(4)
    el = _rand(EL_LEN, rng)
    seed = el[:SEEDLEN]
    donor = el[500:4000] + _rand(150, rng)
    pool = {f"peer{k}": _noisy(el[20 * k:15000], rng) for k in range(3)}
    full = seed + donor[SEEDLEN - 500:]                             # the walk after the donor: seed + its 1150 bp piece
    args = (1000, 0.99, 200, 50, 5000, None, 0)
    # the piece began at 3,990 of the walk: peers leave at 4,000 of the walk (EL's end of donor), 10 bases inside it
    ext, st, _, ov = _round(full[:-150], pool, *args, last=("donor", SEEDLEN))
    assert ext is not None                                          # sanity: a walk without the private end grows
    # now claim the piece began AFTER the peers' leaving point: no cut
    ext, st, _, ov = _round(full, pool, *args, last=("donor", len(full) - 10))
    assert ext is None and not ov


def test_leavers_that_disagree_with_each_other_do_not_cut():
    """The leavers' continuations are checked against each other (`_overhang_agrees`): no consensus, no cut."""
    platform.set_active("ont")
    rng = random.Random(5)
    el, junk, pool = _reads(rng, n_peers=0)
    for k in range(3):                                              # three reads that agree with the walk to 4,000, then each its own sequence
        pool[f"peer{k}"] = _noisy(el[20 * k:4000], rng) + _rand(6000, rng)
    res = _walk(el, pool)
    assert not res.cut_tips and res.seed_r.endswith(junk)


def test_reads_of_another_copy_of_a_repeat_do_not_cut_the_walk():
    """The donor's piece runs through a 1.2 kb repeat and on into the molecule's own sequence, which no other read holds
    (a coverage gap). Three reads of ANOTHER copy of the repeat start inside it, share 1.1 kb with the walk, leave it
    where the copy ends and agree with each other (their own locus): two reads against one, but they are not reads of
    this walk (they do not lie over its brake window). Cutting there would send the walk into the other locus."""
    platform.set_active("ont")
    rng = random.Random(6)
    left, rep, own, other = _rand(6000, rng), _rand(1200, rng), _rand(2000, rng), _rand(6000, rng)
    el = left + rep + own
    pool = {"donor": el[500:]}
    for k in range(3):
        pool[f"copy{k}"] = _noisy(rep[100 - 20 * k:] + other, rng)
    res = _walk(el, pool)
    assert not res.cut_tips and res.seed_r == el and res.status == "no_growth"


def test_every_status_that_comes_from_a_walk_says_its_dropped_tips():
    """cli._cut_tips_note is the one text of `res.cut_tips` (a closure's status, an unclosed pair, a one-sided row): ''
    without a cut; with `side` only that side's cuts, without it each cut names its side."""
    from types import SimpleNamespace
    from finddel.cli import _cut_tips_note
    assert _cut_tips_note(SimpleNamespace(cut_tips=[])) == ""
    res = SimpleNamespace(cut_tips=[(3, "R", "donor", 150, 4000, "peer0", "ACGT"), (5, "L", "d2", 90, 3000, "peer1", "AC")])
    assert _cut_tips_note(res) == ("private tip dropped: R 150 bp of read donor in round 3 (walk went on from 4000 bp with "
                                   "read peer0); L 90 bp of read d2 in round 5 (walk went on from 3000 bp with read peer1)")
    assert _cut_tips_note(res, "L") == ("private tip dropped: 90 bp of read d2 in round 5 (walk went on from 3000 bp "
                                        "with read peer1)")
    assert _cut_tips_note(res, "R").startswith("private tip dropped: 150 bp") and "d2" not in _cut_tips_note(res, "R")
