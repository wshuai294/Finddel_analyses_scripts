"""`haplotype.reads_on_molecule` (M217: does a row have a read of its own beside a molecule) on a platform with
`confident_q` (ont): the whole read is compared with the molecule over the columns where both are confident, at the
unchanged cut FIT_IDENTITY. A read of the molecule whose errors sit at its unconfident bases fits (its raw identity,
about 0.95, does not); a read that differs from the molecule at confident bases does not fit; hifi keeps mlen / blen.
Measured case: kpn AF8_1_C:2433177, five reads of one 44.9 kb replacement at raw 0.946 to 0.962 and >= 0.997 over the
both-confident columns (ladder/reports/ont_bars_c1_h2_measure_2026-12-13.md)."""
import os
import random

import numpy as np
import pytest

from finddel import platform
from finddel.confseq import ConfSeq
from finddel.haplotype import FIT_IDENTITY, reads_on_molecule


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


def _rs(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _sub(b, rng):
    return rng.choice([x for x in "ACGT" if x != b])


def _read(seq, rng, unconf=0.16, err=0.3, conf_err=0.0):
    """`seq` read with substitutions at `err` of its unconfident bases (runs of 5, `unconf` of the bases) and at
    `conf_err` of its confident ones."""
    m = np.ones(len(seq), dtype=bool)
    for st in rng.sample(range(len(seq)), int(unconf * len(seq) / 5)):
        m[st:st + 5] = False
    out = [(_sub(b, rng) if rng.random() < (conf_err if m[i] else err) else b) for i, b in enumerate(seq)]
    return ConfSeq("".join(out), m)


def _raw_identity(a, b):
    return sum(x == y for x, y in zip(a, b)) / len(b)


def _case():
    rng = random.Random(7)
    mol = _rs(30000, rng)
    piece = mol[9000:19000]
    own = _read(piece, rng)                         # the molecule's read: errors only where it is unconfident
    other = _read(piece, rng, conf_err=0.03)        # another molecule: 3 % apart at confident bases too
    assert _raw_identity(own, piece) < FIT_IDENTITY - 0.01
    return mol, own, other


def test_ont_a_read_of_the_molecule_fits_by_its_confident_bases():
    mol, own, other = _case()
    platform.set_active("ont")
    fit, tested = reads_on_molecule({"own": own, "other": other}, mol)
    assert tested == {"own", "other"} and set(fit) == {"own"}
    r_st, r_en = fit["own"][:2]
    assert abs(r_st - 9000) < 50 and abs(r_en - 19000) < 50


def test_ont_reverse_strand_read():
    mol, own, _ = _case()
    platform.set_active("ont")
    fit, _ = reads_on_molecule({"own": own.rc()}, mol)
    assert set(fit) == {"own"} and fit["own"][3] == -1


def test_ont_a_plain_read_is_all_confident():
    mol, own, _ = _case()
    platform.set_active("ont")
    fit, tested = reads_on_molecule({"own": str(own)}, mol)        # no mask: the raw identity, which fails
    assert tested == {"own"} and not fit


def test_hifi_keeps_the_raw_identity():
    mol, own, other = _case()
    platform.set_active("hifi")
    fit, tested = reads_on_molecule({"own": own, "other": other, "clean": mol[2000:9000]}, mol)
    assert tested == {"own", "other", "clean"} and set(fit) == {"clean"}
