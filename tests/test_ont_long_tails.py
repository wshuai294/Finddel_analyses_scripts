"""Whole-side alignments on a profile with long read-length tails: the parts are cut to the reach of the vote
(`haplotype._reach_parts`, DESIGN "Whole-side alignments: parts cut to the reach of the vote"). hifi: untouched."""
import random
import shutil

import pytest

from finddel import haplotype as H
from finddel import platform

pytestmark = pytest.mark.skipif(shutil.which("abpoa") is None, reason="abpoa not on PATH")

LENS = (40000, 8000, 7000, 6000)


@pytest.fixture(autouse=True)
def _profile(monkeypatch):
    platform.set_active("hifi")
    H._SIDE_CACHE.clear()
    yield
    platform.set_active("hifi")
    H._SIDE_CACHE.clear()


@pytest.fixture
def calls(monkeypatch):
    rec = []
    real = H._abpoa_msa

    def spy(parts):
        rec.append([len(p) for p in parts])
        return real(parts)
    monkeypatch.setattr(H, "_abpoa_msa", spy)
    return rec


def _hap(n, seed=7):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(s, rng, n=4, limit=5000):
    s = list(s)
    for _ in range(n):
        i = rng.randrange(100, min(limit, len(s) - 10))
        if rng.random() < 0.5:
            s[i] = "ACGT"[("ACGT".index(s[i]) + 1) % 4]
        else:
            del s[i]
    return "".join(s)


def _parts(lens=LENS, seed=7):
    h = _hap(max(lens) + 10, seed)
    rng = random.Random(seed + 1)
    return [_mutate(h[:n], rng) for n in lens]


def _run(profile, parts, k):
    H._SIDE_CACHE.clear()
    platform.set_active(profile)
    return H._side_consensus(parts, k, 30)


def test_ont_cuts_the_longest_part_and_keeps_the_consensus(calls):
    parts = _parts()
    ref = _run("hifi", parts, 2)
    assert calls[-1] == sorted((len(p) for p in parts), reverse=True)
    calls.clear()
    out = _run("ont", parts, 2)
    assert out == ref
    second = sorted(len(p) for p in parts)[-2]
    sel = sorted(parts, key=lambda s: (-len(s), s))
    got = [len(p) for p in H._reach_parts(sel, 2)]      # the whole side is then aligned in chunks (test_ont_chunked_side)
    assert got[0] == second + max(H.REP_MIN, second // 20)
    assert got[1:] == sorted((len(p) for p in parts), reverse=True)[1:]


def test_k3_takes_the_cap_from_the_third_longest(calls):
    parts = _parts()
    ref = _run("hifi", parts, 3)
    calls.clear()
    out = _run("ont", parts, 3)
    assert out == ref
    third = sorted(len(p) for p in parts)[-3]
    cap = third + max(H.REP_MIN, third // 20)
    lens = sorted((len(p) for p in parts), reverse=True)
    sel = sorted(parts, key=lambda s: (-len(s), s))
    assert [len(p) for p in H._reach_parts(sel, 3)] == [min(n, cap) for n in lens]


def test_a_part_within_the_slack_is_not_cut():
    parts = [_hap(8300), _hap(8000)]
    platform.set_active("ont")
    got = H._reach_parts(sorted(parts, key=len, reverse=True), 2)
    assert [len(p) for p in got] == [8300, 8000]       # 8000 + 400 slack >= 8300
    got = H._reach_parts([_hap(8500), _hap(8000)], 2)
    assert [len(p) for p in got] == [8400, 8000]
    short = [_hap(300), _hap(100)]
    assert [len(p) for p in H._reach_parts(short, 2)] == [150, 100]      # slack floor REP_MIN = 50


def test_hifi_receives_whole_parts(calls):
    parts = _parts()
    _run("hifi", parts, 2)
    assert calls[-1] == sorted((len(p) for p in parts), reverse=True)
    sel = sorted(parts, key=lambda s: (-len(s), s))
    assert H._reach_parts(sel, 2) is sel                # same list object


def test_two_parts_k2(calls):
    parts = _parts((20000, 9000))
    ref = _run("hifi", parts, 2)
    calls.clear()
    assert _run("ont", parts, 2) == ref
    assert [len(p) for p in H._reach_parts(sorted(parts, key=lambda s: (-len(s), s)), 2)] == [9450, 9000]
    assert max(max(c) for c in calls) <= 2 * (H.FLANK + max(H.REP_MIN, H.FLANK // 20))      # chunked: 9.4 kb > one chunk


def test_prefetch_and_consensus_at_share_the_memo_keys(calls, monkeypatch):
    import threading
    monkeypatch.setattr(H, "_MSA_SLOTS", threading.Semaphore(1))
    monkeypatch.setattr(H, "_MSA_HELPERS", 0)
    platform.set_active("ont")
    left, right = _hap(30000, 3), _hap(30000, 4)
    rng = random.Random(5)
    reads = {}
    for i, (a, b) in enumerate(((30000, 20000), (7000, 6500), (6000, 6800), (5000, 5500))):
        l, r = _mutate(left[:a], rng), _mutate(right[:b], rng)
        reads[f"r{i}"] = (l[::-1] + r, len(l))
    H._SIDE_CACHE.clear()
    H.prefetch_consensus([reads], min_support=2)
    n = len(calls)
    assert n >= 2                                       # each side is a run of chunk alignments
    H.consensus_at(reads, min_support=2)
    assert len(calls) == n                              # every side found in the memo: no second MSA
    cut = [max(c) for c in calls]
    assert max(cut) < 30000
