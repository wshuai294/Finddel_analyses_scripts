import sys
from pathlib import Path

import numpy as np
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bench"))
import isolate_purity as ip  # noqa: E402


def hist_of(*parts):
    ids = []
    for centre, n in parts:
        ids += list(np.random.default_rng(1).normal(centre, 0.0015, n))
    return ip.identity_hist(np.clip(ids, 0, 1))


def test_single_mode_no_second():
    assert not ip.second_mode(hist_of((0.999, 5000)))


def test_second_strain_mode():
    assert ip.second_mode(hist_of((0.9995, 4000), (0.985, 600)))


def test_small_second_mode_ignored():
    assert not ip.second_mode(hist_of((0.9995, 5000), (0.985, 40)))


def test_tail_is_no_mode():
    ids = 1 - np.random.default_rng(2).exponential(0.004, 9000)  # error tail decaying away from the mode
    assert not ip.second_mode(ip.identity_hist(ids))


def test_window_fraction():
    d = np.full(100_000, 50.0)
    d[:20_000] = 10  # 2 of 10 windows low
    assert ip.window_outside_fraction(d) == 0.2
    assert ip.window_outside_fraction(np.full(100_000, 30.0)) == 0.0


def _read(cigar, start=10_000):
    r = pysam.AlignedSegment()
    r.query_name = "r"
    r.reference_start = start
    r.cigarstring = cigar
    r.query_sequence = "A" * sum(int(x) for x in __import__("re").findall(r"(\d+)[MIS]", cigar))
    return r


def test_clip_rule():
    assert ip.has_long_clip(_read("1500S5000M"))
    assert ip.has_long_clip(_read("5000M1200S"))
    assert not ip.has_long_clip(_read("500S5000M"))
    assert not ip.has_long_clip(_read("5000M"))


def test_touches_end():
    assert ip.touches_end(100, 5000, 100_000)
    assert ip.touches_end(90_000, 99_000, 100_000)
    assert not ip.touches_end(10_000, 20_000, 100_000)


def test_identity_from_de_and_nm():
    r = _read("1000M")
    r.set_tag("de", 0.004)
    assert abs(ip.read_identity(r) - 0.996) < 1e-9
    r2 = _read("1000M")
    r2.set_tag("NM", 10)
    assert abs(ip.read_identity(r2) - 0.99) < 1e-9


def test_clip_ends_positions():
    r = _read("1500S5000M1200S")
    assert len(ip.clip_ends(r)) == 2 and ip.clip_ends(r)[0] == r.reference_start
    assert ip.clip_ends(_read("500S5000M")) == []
