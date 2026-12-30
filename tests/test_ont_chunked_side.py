"""Whole sides aligned and voted in chunks on a profile with `long_tails` (`haplotype._chunked_side_vote`, DESIGN
"Whole sides are aligned in chunks"). hifi and sides within one chunk: the single alignment, unchanged."""
import shutil
import threading

import numpy as np
import pytest

from finddel import haplotype as H
from finddel import platform

pytestmark = pytest.mark.skipif(shutil.which("abpoa") is None, reason="abpoa not on PATH")

W = H.FLANK
SLACK = max(H.REP_MIN, W // 20)


@pytest.fixture(autouse=True)
def _profile():
    platform.set_active("ont")
    H._SIDE_CACHE.clear()
    yield
    platform.set_active("hifi")
    H._SIDE_CACHE.clear()


@pytest.fixture
def sizes(monkeypatch):
    rec = []
    real = H._abpoa_msa

    def spy(parts):
        rec.append([len(p) for p in parts])
        return real(parts)
    monkeypatch.setattr(H, "_abpoa_msa", spy)
    return rec


def _molecule(n, seed=1):
    return "".join(np.random.default_rng(seed).choice(list("ACGT"), n))


def _noisy(s, rng, rate=0.02):
    """Substitutions, 1-base insertions / deletions (rate in total) and a few 5-base homopolymer length errors."""
    out = []
    i = 0
    while i < len(s):
        u = rng.random()
        if u < rate / 3:
            out.append("ACGT"[(("ACGT".index(s[i]) + 1 + int(rng.integers(3))) % 4)])
        elif u < 2 * rate / 3:
            out.append(s[i] + "ACGT"[int(rng.integers(4))])
        elif u < rate:
            pass
        elif u < rate + 0.0003:
            out.append(s[i] * 5)
        else:
            out.append(s[i])
        i += 1
    return "".join(out)


def _sorted(parts):
    return sorted((p.upper() for p in parts), key=lambda s: (-len(s), s))


def _both(parts, k):
    parts = _sorted(parts)
    return H._chunked_side_vote(parts, k), H._side_vote(H._abpoa_msa(parts), k)


def _edit(a, b):
    import edlib
    return edlib.align(a, b, mode="NW", task="distance")["editDistance"]


def test_a_error_free_parts_are_the_molecule_prefix():
    mol = _molecule(30000)
    parts = [mol[:n] for n in (30000, 22000, 9000, 1500)]
    chunked, single = _both(parts, 2)
    assert chunked == single == mol[:22000]


def test_b_noisy_parts_chunked_vs_single():
    mol = _molecule(30000, 2)
    rng = np.random.default_rng(3)
    parts = [_noisy(mol[:n], rng) for n in (30000, 26000, 20000, 11000, 6000, 3000)]
    chunked, single = _both(parts, 2)
    reach = 26000
    dc = _edit(chunked, mol[:reach])
    ds = _edit(single, mol[:reach])
    print("edit distance to the molecule: chunked", dc, "single", ds, "lengths", len(chunked), len(single))
    assert dc <= ds + 10 and dc <= 250
    assert abs(len(chunked) - len(single)) <= 40
    assert _edit(chunked, single) <= 40


@pytest.mark.parametrize("second", [12000, W, 2 * W, W + SLACK, W + SLACK + 1, 2 * W + 7, 3 * W - 1])
def test_c_the_end_rule(second):
    mol = _molecule(30000, 4)
    parts = [mol[:30000], mol[:second]]
    chunked, single = _both(parts, 2)
    assert chunked == single == mol[:second]
    three = [mol[:30000], mol[:second], mol[:second - 5]]
    chunked, single = _both(three, 2)
    assert chunked == single == mol[:second]
    chunked, single = _both(three, 3)
    assert chunked == single == mol[:second - 5]


def test_c_k_parts_reach_the_end_one_part_longer():
    mol = _molecule(30000, 5)
    rng = np.random.default_rng(6)
    parts = [mol[:30000]] + [_noisy(mol[:12000], rng, 0.01) for _ in range(2)]
    chunked, single = _both(parts, 3)
    assert abs(len(chunked) - len(single)) <= 20
    assert abs(len(chunked) - 12000) <= 120


def test_d_short_sides_take_the_single_alignment(sizes):
    mol = _molecule(6000, 7)
    cases = [[mol[:5000]], [mol[:5000], mol[:5000]], [mol[:2300], mol[:2200], mol[:900]]]
    for parts in cases:
        H._SIDE_CACHE.clear()
        sizes.clear()
        got = H._side_consensus(parts, 2, 30)
        sp = H._reach_parts(_sorted(parts), min(2, len(parts))) if len(parts) > 1 else _sorted(parts)
        want = sp[0] if len(sp) == 1 else H._side_vote(H._abpoa_msa(sp), min(2, len(sp)))
        assert got == want
    assert H._whole_side_vote.__name__           # entry point used by both paths
    sizes.clear()
    H._whole_side_vote(_sorted([mol[:2000 + SLACK], mol[:1800]]), 2)
    assert sizes == [[2000 + SLACK, 1800]]       # exactly one chunk plus slack: one alignment


def test_e_hifi_runs_one_alignment(sizes):
    platform.set_active("hifi")
    mol = _molecule(30000, 8)
    parts = [mol[:30000], mol[:25000], mol[:7000]]
    H._SIDE_CACHE.clear()
    out = H._side_consensus(parts, 2, 30)
    assert sizes == [[30000, 25000, 7000]]
    assert out == mol[:25000]


def test_f_complement_equivariance():
    mol = _molecule(15000, 9)
    rng = np.random.default_rng(10)
    parts = _sorted([_noisy(mol[:n], rng) for n in (15000, 12000, 9000, 4000)])
    comp = [p.translate(H._COMP) for p in parts]
    assert [len(p) for p in comp] == [len(p) for p in parts]
    a = H._chunked_side_vote(parts, 2)
    b = H._chunked_side_vote(comp, 2)
    assert b == a.translate(H._COMP)


def test_g_direct_and_batch_paths_agree(monkeypatch):
    monkeypatch.setattr(H, "_MSA_SLOTS", threading.Semaphore(1))
    monkeypatch.setattr(H, "_MSA_HELPERS", 0)
    left, right = _molecule(14000, 11), _molecule(14000, 12)
    rng = np.random.default_rng(13)
    reads = {}
    for i, (a, b) in enumerate(((14000, 9000), (8000, 6500), (6000, 8800), (5000, 5500))):
        l, r = _noisy(left[:a], rng, 0.01), _noisy(right[:b], rng, 0.01)
        reads[f"r{i}"] = (l[::-1] + r, len(l))
    H._SIDE_CACHE.clear()
    H.prefetch_consensus([reads], min_support=2)
    batch = dict(H._SIDE_CACHE)
    assert len(batch) == 2
    H._SIDE_CACHE.clear()
    H.consensus_at(reads, min_support=2)
    assert dict(H._SIDE_CACHE) == batch
    # the memo entry equals the direct call on the same parts
    lefts, rights, _ = H._halves(reads, None, 0.98, None)
    for half in (lefts, rights):
        H._SIDE_CACHE.clear()
        direct = H._side_consensus(half, 2, 30)
        assert direct in batch.values()


def test_h_alignment_inputs_are_bounded(sizes):
    mol = _molecule(40000, 14)
    rng = np.random.default_rng(15)
    parts = [_noisy(mol[:n], rng, 0.01) for n in (40000, 36000, 30000, 25000, 21000, 18000, 9000, 5000)]
    H._SIDE_CACHE.clear()
    out = H._side_consensus(parts, 2, 30)
    assert len(sizes) > 5
    assert all(sum(s) <= len(parts) * (W + SLACK) and max(s) <= W + SLACK for s in sizes)
    assert abs(len(out) - 36000) <= 300


# ---- junction windows (`_chunked_window_vote`) ----

def _wboth(parts, k, r, cut):
    return H._chunked_window_vote(parts, k, r, cut), H._window_vote(H._abpoa_msa(parts), k, r, cut)


def test_w_a_error_free_window_with_a_whole_part():
    mol = _molecule(30000, 21)
    parts = [mol[:30000], mol[:15000], mol[:15000], mol[:15000], mol[:15000]]   # row 0: no located end, whole
    for r in (1, 4):
        (cc, rc), (cs, rs) = _wboth(parts, 2, r, 12000)
        assert cc == cs == mol[:12000] and rc is True and rs is True


def test_w_b_noisy_window():
    mol = _molecule(30000, 22)
    rng = np.random.default_rng(23)
    lens = (30000, 28000, 24000, 21000, 20400, 12000, 6000, 3000)
    parts = [_noisy(mol[:n], rng) for n in lens]
    r = 4
    (cc, rc), (cs, rs) = _wboth(parts, 2, r, 20000)
    dc, ds = _edit(cc, mol[:20000]), _edit(cs, mol[:20000])
    print("window noisy: to truth chunked", dc, "single", ds, "lengths", len(cc), len(cs), "mutual", _edit(cc, cs))
    assert rc == rs
    assert dc <= ds + 10 and _edit(cc, cs) <= 40 and abs(len(cc) - len(cs)) <= 30


def test_w_c_fewer_than_k_reach_the_window_end():
    mol = _molecule(30000, 24)
    parts = [mol[:30000], mol[:16000], mol[:9000], mol[:8000]]
    (cc, rc), (cs, rs) = _wboth(parts, 3, 1, 14000)       # only two parts reach 14 kb; k = 3 stops at 9 kb
    assert rc is False and rs is False
    assert cc == cs == mol[:9000]
    rng = np.random.default_rng(25)
    npart = [_noisy(p, rng) for p in parts]
    (cc, rc), (cs, rs) = _wboth(npart, 3, 1, 14000)
    assert rc is False and rs is False and abs(len(cc) - len(cs)) <= 30


@pytest.mark.parametrize("cut", [W, 2 * W, W + 1, 2 * W + 1, W + SLACK, W + SLACK + 1, 2 * W + SLACK, 3 * W - 3])
def test_w_d_cuts_at_chunk_boundaries(cut):
    mol = _molecule(20000, 26)
    parts = [mol[:20000], mol[:cut + 40], mol[:cut + 40], mol[:cut + 40]]
    (cc, rc), (cs, rs) = _wboth(parts, 2, 1, cut)
    assert cc == cs == mol[:cut] and rc is True and rs is True


def test_w_e_extent_row_is_not_row_zero_and_cut_beyond_the_part():
    mol = _molecule(20000, 27)
    parts = [mol[:20000], mol[:18000], mol[:9000], mol[:7000]]
    (cc, rc), (cs, rs) = _wboth(parts, 2, 2, 12000)       # cut longer than the extent part: its last base
    assert (cc, rc) == (cs, rs)
    assert cc == mol[:9000] and rc is True


def test_w_f_inputs_are_bounded(sizes):
    mol = _molecule(40000, 28)
    rng = np.random.default_rng(29)
    parts = [_noisy(mol[:n], rng, 0.01) for n in (40000, 36000, 30000, 25000, 21000, 12000, 9000, 5000)]
    H._chunked_window_vote(parts, 2, 3, 24000)
    assert len(sizes) > 5
    assert all(max(s) <= W + 2 * SLACK and sum(s) <= len(parts) * (W + 2 * SLACK) for s in sizes)


def test_w_g_hifi_runs_one_alignment(sizes):
    platform.set_active("hifi")
    mol = _molecule(30000, 30)
    parts = [mol[:30000], mol[:15000], mol[:15000]]
    got = H._window_vote_parts(parts, 2, 1, 12000)
    assert sizes == [[30000, 15000, 15000]]
    assert got == (mol[:12000], True)


def test_w_h_window_side_and_batch_agree(monkeypatch):
    monkeypatch.setattr(H, "_MSA_SLOTS", threading.Semaphore(1))
    monkeypatch.setattr(H, "_MSA_HELPERS", 0)
    mol = _molecule(16000, 31)
    rng = np.random.default_rng(32)
    parts = [_noisy(mol[:n], rng, 0.01) for n in (16000, 12500, 9000, 8800)]
    other = _molecule(16000, 33)
    oparts = [_noisy(other[:n], rng, 0.01) for n in (16000, 13000, 9100, 8700)]
    H._SIDE_CACHE.clear()
    H._SIDE_CACHE.update({})
    cut, rep = 7000, parts[2]
    ends = {}
    job = H._window_job(parts, 2, 30, cut, rep, ends)
    key, cparts, k, r, _ = job
    jobs = H._consensus_jobs({f"r{i}": (p[::-1] + q, len(p)) for i, (p, q) in enumerate(zip(parts, oparts))}, 2, 30, None, 0.98, None)
    assert jobs                                  # whole sides still jobs
    run = H._window_run(k, r, cut)
    direct = H._window_side(parts, 2, 30, cut, rep, ends, "")
    assert H._SIDE_CACHE[key] == run(cparts)
    assert direct == H._SIDE_CACHE[key][0]


def test_w_i_complement_equivariance():
    mol = _molecule(15000, 34)
    rng = np.random.default_rng(35)
    parts = [_noisy(mol[:n], rng) for n in (15000, 12000, 9500, 9000, 4000)]
    comp = [p.translate(H._COMP) for p in parts]
    a = H._chunked_window_vote(parts, 2, 3, 9000)
    b = H._chunked_window_vote(comp, 2, 3, 9000)
    assert b == (a[0].translate(H._COMP), a[1])
