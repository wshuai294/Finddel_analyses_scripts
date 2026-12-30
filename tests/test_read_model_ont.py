"""bench/read_model_ont.py (the `ontq` Nanopore read model of bench/simulate.py) on a tiny synthetic profile."""
import importlib.util
import os
import random
import sys

import numpy as np

BENCH = os.path.join(os.path.dirname(__file__), "..", "bench")
sys.path.insert(0, BENCH)
from read_model_ont import NC, OntQModel, pack  # noqa: E402


def _profile(sub=(0.0, 0.0), dele=0.0, ins_rep=0.0, ins_oth=0.0, ends=False):
    """Two Phred bins (0-19, 20-60); tracks of alternating blocks of Phred 10 and 40."""
    blk = np.concatenate([np.full(25, 10), np.full(25, 40)] * 40).astype(np.uint8)
    dl = {str(c): [1.0] + [0.0] * 48 for c in range(NC)}
    return dict(model="ontq", qbins=[[0, 19], [20, 60]],
                del_rate=[[dele] * NC, [0.0] * NC], ins_rep_rate=[[ins_rep] * NC, [0.0] * NC],
                ins_other_rate=[[ins_oth] * NC, [0.0] * NC], sub_rate=list(sub), del_len=dl,
                sub_matrix=[[0, 1, 1, 1], [1, 0, 1, 1], [1, 1, 0, 1], [1, 1, 1, 0]], lengths=[300, 400],
                tracks=[pack(blk), pack(blk[7:])], ends=ends,
                end_pools=dict(head=dict(p_long=1.0, p_short=0.0, long=[pack(np.full(12, 5))], short=[]),
                               tail=dict(p_long=0.0, p_short=1.0, long=[], short=[pack(np.full(7, 6))])))


def _tmpl(n=400, seed=2):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def _q(s):
    return np.frombuffer(s.encode(), dtype=np.uint8).astype(int) - 33


def test_deterministic_and_quality_length():
    m = OntQModel(_profile(sub=(0.2, 0.0), dele=0.05, ins_rep=0.03, ins_oth=0.03))
    t = _tmpl()
    a = m.read(t, random.Random(7), False); b = m.read(t, random.Random(7), False)
    assert a == b
    assert a != m.read(t, random.Random(8), False)
    for minus in (False, True):
        s, q = m.read(t, random.Random(3), minus)
        assert len(s) == len(q) > 0 and s != t


def test_zero_rates_return_the_template_and_strand_flip():
    m = OntQModel(_profile())
    t = _tmpl()
    s, q = m.read(t, random.Random(1), False)
    assert s == t and len(q) == len(t)
    s2, q2 = m.read(t, random.Random(1), True)
    assert s2 == t.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    assert q2 == q[::-1]


def test_substitutions_sit_at_low_quality_bases():
    m = OntQModel(_profile(sub=(0.5, 0.0)))
    t = _tmpl(2000)
    s, q = m.read(t, random.Random(4), False)
    assert len(s) == len(t)
    qv = _q(q)
    diff = np.array([a != b for a, b in zip(s, t)])
    assert diff.sum() > 50
    assert (qv[diff] < 20).all()                       # no error at a Phred >= 20 base
    assert 0.35 < diff[qv < 20].mean() < 0.65         # about the rate at the low bases


def test_insertions_and_deletions_change_length_and_keep_qualities_aligned():
    m = OntQModel(_profile(dele=0.1))
    t = _tmpl(2000)
    s, q = m.read(t, random.Random(5), False)
    assert len(s) < len(t) and len(s) == len(q)
    m = OntQModel(_profile(ins_rep=0.1))
    s, q = m.read(t, random.Random(5), False)
    assert len(s) > len(t) and len(s) == len(q)


def test_local_quality_factor_scales_the_rates():
    """local_h[event][q bin][local bin] multiplies the rate: 0 switches the errors off, 2 doubles them."""
    from read_model_ont import NL, LOC_EDGES
    t = _tmpl(6000)
    frac = {}
    for h in (0.0, 1.0, 2.0):
        prof = _profile(sub=(0.1, 0.0))
        prof["local_h"] = dict(edges=LOC_EDGES, window=15, **{k: [[h] * NL] * 2 for k in ("del", "ins", "sub")})
        s, q = OntQModel(prof).read(t, random.Random(9), False)
        frac[h] = np.mean([a != b for a, b in zip(s, t)])
    assert frac[0.0] == 0.0
    assert 1.6 < frac[2.0] / frac[1.0] < 2.4


def test_ends_are_switchable():
    t = _tmpl()
    off = OntQModel(_profile(ends=False)); on = OntQModel(_profile(ends=True))
    s, q = off.read(t, random.Random(1), False)
    assert off.add_ends(s, q, random.Random(2)) == (s, q)
    s2, q2 = on.add_ends(s, q, random.Random(2))
    assert len(s2) == len(s) + 12 + 7 and len(q2) == len(s2)
    assert s2[12:-7] == s and q2[:12] == chr(5 + 33) * 12


def test_mutate_output_is_unchanged_for_a_fixed_seed():
    """The default model must stay byte-identical: the string below came from bench/simulate.py BEFORE the ontq
    change."""
    spec = importlib.util.spec_from_file_location("simulate_ontq_test", os.path.join(BENCH, "simulate.py"))
    sim = importlib.util.module_from_spec(spec); spec.loader.exec_module(sim)
    sim.set_read_model("mutate")
    r5 = random.Random(5)
    seq = "".join(r5.choice("ACGT") for _ in range(120))
    out = sim.mutate_hifi(seq, random.Random(11), sub=0.03, ins=0.03, dele=0.03)
    assert out == ("GGATCACAGTCTACACTTGCTTCCTCCAACCACGGCCCCTGGTCCGAAGATGAGGTCTTCAGATGTATGTATACCACTGGGTAGGATACGCGGAGGGCACGTCAATACGGTTCAAGTGCC")
    try:
        sim.set_read_model("ontq:/nonexistent.json")
    except SystemExit as e:
        assert "bench/simulate.py only" in str(e)
    else:
        raise AssertionError("ontq must be refused unless the caller allows it")
