"""finddel/confseq.py: the ConfSeq carrier (mask kept through the operations the walk uses) and the both-confident pair
statistics, against an independent per-column reference and against `compare` of bench/ont_isolates/read_pair_identity.py."""
import copy
import importlib.util
import os
import pickle
import random
import sys

import numpy as np
import pytest

from finddel import confseq, platform
from finddel.confseq import (ConfSeq, bar_identity, is_masked, mask_of, pair_from_cigar, pair_from_edlib,
                             pair_from_hit, plain)
from finddel.extend import revcomp

BASES = "ACGT"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def rnd_seq(rng, n):
    return "".join(rng.choice(BASES) for _ in range(n))


def rnd_mask(rng, n, stretches=3):
    m = np.array([rng.random() > 0.08 for _ in range(n)])
    for _ in range(stretches):
        a = rng.randrange(n)
        m[a:a + rng.randrange(1, 40)] = False
    return m


def rc_plain(s):
    return "".join(COMP[c] for c in reversed(s))


# ------------------------------------------------------------------ the carrier
def test_construction_forms():
    m = np.array([1, 0, 1, 1, 0, 1, 1, 1, 1, 0], dtype=bool)
    a = ConfSeq("ACGTACGTAC", m)
    assert a == "ACGTACGTAC" and hash(a) == hash("ACGTACGTAC")
    assert (a.mask == m).all() and not a.mask.flags.writeable
    b = ConfSeq("ACGTACGTAC", np.packbits(m).tobytes())
    assert (b.mask == m).all()
    assert len(a.packed) == 2
    c = ConfSeq("ACGT")
    assert c.packed is None and c.mask.all() and not is_masked(c) and not c.has_unconfident()
    assert ConfSeq("ACGT", np.ones(4, bool)).packed is None      # all True stores nothing
    assert is_masked(a) and not is_masked("ACGT")
    with pytest.raises(ValueError):
        ConfSeq("ACGT", np.ones(3, bool))
    with pytest.raises(ValueError):
        ConfSeq("ACGT", b"\x00\x00")


def test_from_lowercase_and_quals():
    a = ConfSeq.from_lowercase("ACgtAcGT")
    assert str(a) == "ACGTACGT" and list(a.mask) == [1, 1, 0, 0, 1, 0, 1, 1]
    assert ConfSeq.from_lowercase("ACGT").packed is None
    q = ConfSeq.from_quals("ACGT", [30, 19, 20, 5], 20)
    assert list(q.mask) == [1, 0, 1, 0]
    assert ConfSeq.from_quals("ACGT", None, 20).packed is None


def test_operations_keep_the_mask():
    rng = random.Random(1)
    s = rnd_seq(rng, 300)
    m = rnd_mask(rng, 300)
    a = ConfSeq(s, m)
    for key in (slice(10, 90), slice(None, 50), slice(250, None), slice(None, None, -1), slice(280, 20, -1),
                slice(-40, -3), slice(5, 5)):
        r = a[key]
        assert isinstance(r, ConfSeq) and str(r) == s[key] and (r.mask == m[key]).all(), key
    assert type(a[7]) is str and a[7] == s[7]
    assert type(a[-1]) is str
    b = ConfSeq("ACGT", [1, 0, 1, 1])
    for r, ex in ((a + b, np.concatenate((m, [1, 0, 1, 1]))), (a + "TTT", np.concatenate((m, [1, 1, 1]))),
                  ("GG" + a, np.concatenate(([1, 1], m))), (b + a, np.concatenate(([1, 0, 1, 1], m)))):
        assert isinstance(r, ConfSeq) and (r.mask == ex.astype(bool)).all()
    assert str("GG" + a) == "GG" + s
    t = a.translate(str.maketrans("ACGT", "TGCA"))
    assert isinstance(t, ConfSeq) and (t.mask == m).all()
    low = ConfSeq("acgtac", [1, 0, 1, 1, 0, 1])
    assert isinstance(low.upper(), ConfSeq) and low.upper() == "ACGTAC" and (low.upper().mask == low.mask).all()
    assert type(low.lower()) is str
    x = a.rc()
    assert isinstance(x, ConfSeq) and str(x) == rc_plain(s) and (x.mask == m[::-1]).all()
    # finddel.extend.revcomp unchanged, mask reversed
    y = revcomp(a)
    assert isinstance(y, ConfSeq) and str(y) == rc_plain(s) and (y.mask == m[::-1]).all()
    # slicing a reverse complement
    z = y[17:120]
    assert (z.mask == m[::-1][17:120]).all()
    # plain operands
    assert type(revcomp("ACGT")) is str
    assert mask_of("ACGT").all() and len(mask_of("ACGT")) == 4


def test_operations_that_lose_the_mask():
    a = ConfSeq("ACGTAC", [1, 0, 1, 1, 0, 1])
    j = "".join([a, a])
    assert type(j) is str and not is_masked(j)       # documented: join loses the mask
    assert type(a.replace("A", "T")) is str
    assert type(f"{a}") is str and type(a.strip()) is str
    assert type(plain(a)) is str and plain(a) == "ACGTAC"
    assert type(str(a)) is str


def test_pickle_copy_hash():
    rng = random.Random(2)
    a = ConfSeq(rnd_seq(rng, 123), rnd_mask(rng, 123))
    for b in (pickle.loads(pickle.dumps(a)), pickle.loads(pickle.dumps(a, 2)), a.copy(), copy.copy(a), copy.deepcopy(a)):
        assert isinstance(b, ConfSeq) and b == a and hash(b) == hash(a) and (b.mask == a.mask).all()
    p = ConfSeq("ACGT")
    assert pickle.loads(pickle.dumps(p)).packed is None
    d = {a: 1}
    assert d[str(a)] == 1
    a.drop_cache()
    assert a._arr is None and (a.mask == pickle.loads(pickle.dumps(a)).mask).all()
    assert pickle.loads(pickle.dumps(ConfSeq("", None))) == ""


def test_mappy_and_edlib_accept_confseq():
    import edlib
    import mappy
    rng = random.Random(3)
    ref = rnd_seq(rng, 3000)
    read = ref[200:2200]
    cref = ConfSeq(ref, rnd_mask(rng, len(ref)))
    cread = ConfSeq(read, rnd_mask(rng, len(read)))
    h_str = list(mappy.Aligner(seq=ref, preset="map-ont").map(read))
    h_cs = list(mappy.Aligner(seq=cref, preset="map-ont").map(cread))
    assert h_str and [(h.q_st, h.q_en, h.r_st, h.r_en, h.strand, h.cigar_str) for h in h_str] == \
        [(h.q_st, h.q_en, h.r_st, h.r_en, h.strand, h.cigar_str) for h in h_cs]
    mut = read[:500] + "A" + read[501:900] + read[905:]
    r1 = edlib.align(mut, read, mode="NW", task="path")
    r2 = edlib.align(ConfSeq(mut, rnd_mask(rng, len(mut))), cread, mode="NW", task="path")
    assert r1["editDistance"] == r2["editDistance"] and r1["cigar"] == r2["cigar"]
    r3 = edlib.align(ConfSeq(mut[:80]), cread, mode="HW", task="locations")
    assert r3["editDistance"] >= 0


# ------------------------------------------------------------------ statistics
def slow_reference(cig, q, t, qst, tst, mq, mt, big=50):
    """Per-column loop; q, t plain strings, mq, mt bool arrays."""
    i, j = qst, tst
    errors = columns = aligned = 0

    def ok_q(x):
        return x < 0 or x >= len(q) or bool(mq[x])

    def ok_t(x):
        return x < 0 or x >= len(t) or bool(mt[x])

    for n, op in cig:
        if op in (0, 7, 8):
            for _ in range(n):
                aligned += 1
                if mq[i] and mt[j]:
                    columns += 1
                    errors += q[i].upper() != t[j].upper()
                i += 1
                j += 1
        elif op == 1:
            if n < big:
                good = all(ok_q(x) for x in range(i, i + n)) and ok_q(i - 1) and ok_q(i + n) and ok_t(j - 1) and ok_t(j)
                if good:
                    errors += 1
                    columns += 1
            i += n
        elif op == 2:
            if n < big:
                good = all(ok_t(x) for x in range(j, j + n)) and ok_q(i - 1) and ok_q(i) and ok_t(j - 1) and ok_t(j + n)
                if good:
                    errors += 1
                    columns += 1
            j += n
        else:
            raise AssertionError(op)
    return errors, columns, aligned


def synth_alignment(rng, n_blocks, with_big):
    """Random alignment ops with consistent sequences: returns (cigar, q, t, qst, tst) with flanks around the aligned part."""
    qs, ts, cig = [], [], []
    qpad, tpad = rng.randrange(0, 7), rng.randrange(0, 7)
    qs.append(rnd_seq(rng, qpad))
    ts.append(rnd_seq(rng, tpad))
    for b in range(n_blocks):
        n = rng.randrange(20, 120)
        blk = rnd_seq(rng, n)
        other = list(blk)
        for k in range(n):
            if rng.random() < 0.05:
                other[k] = rng.choice([c for c in BASES if c != blk[k]])
        other = "".join(other)
        qs.append(blk)
        ts.append(other)
        cig.append((n, 0))
        if b == n_blocks - 1:
            break
        kind = rng.choice([1, 2])
        ln = rng.choice([1, 1, 2, 3, 5, 49, 50, 80]) if with_big else rng.choice([1, 1, 2, 3, 5, 12])
        ins = rnd_seq(rng, ln)
        (qs if kind == 1 else ts).append(ins)
        cig.append((ln, kind))
    qs.append(rnd_seq(rng, rng.randrange(0, 7)))
    ts.append(rnd_seq(rng, rng.randrange(0, 7)))
    return cig, "".join(qs), "".join(ts), qpad, tpad


@pytest.mark.parametrize("seed", range(12))
def test_pair_from_cigar_vs_slow_reference(seed):
    rng = random.Random(100 + seed)
    for rep in range(15):
        cig, q, t, qst, tst = synth_alignment(rng, rng.randrange(1, 9), with_big=bool(seed % 2))
        # the masks include flank positions around the alignment and positions of every operation
        mq, mt = rnd_mask(rng, len(q)), rnd_mask(rng, len(t))
        ex = slow_reference(cig, q, t, qst, tst, mq, mt)
        got = pair_from_cigar(cig, ConfSeq(q, mq), ConfSeq(t, mt), qst, tst)
        assert got == ex, (seed, rep, got, ex)
        # a plain operand is all confident
        ex2 = slow_reference(cig, q, t, qst, tst, mq, np.ones(len(t), bool))
        assert pair_from_cigar(cig, ConfSeq(q, mq), t, qst, tst) == ex2
        ex3 = slow_reference(cig, q, t, qst, tst, np.ones(len(q), bool), np.ones(len(t), bool))
        assert pair_from_cigar(cig, q, t, qst, tst) == ex3
        # extended cigar form (= and X) gives the same triple as M blocks
        ext = []
        i, j = qst, tst
        for n, op in cig:
            if op == 0:
                for k in range(n):
                    ext.append((1, 7 if q[i + k] == t[j + k] else 8))
                i += n
                j += n
            else:
                ext.append((n, op))
                i += n if op == 1 else 0
                j += n if op == 2 else 0
        assert pair_from_cigar(ext, ConfSeq(q, mq), ConfSeq(t, mt), qst, tst) == ex


def test_pair_big_threshold_and_empty():
    q = "ACGT" * 40 + "G" * 50 + "ACGT" * 40
    t = "ACGT" * 80
    cig = [(160, 0), (50, 1), (160, 0)]
    assert pair_from_cigar(cig, q, t) == (0, 320, 320)       # the 50 base insertion is left out
    assert pair_from_cigar(cig, q, t, big=51) == (1, 321, 320)
    assert pair_from_cigar([], q, t) == (0, 0, 0)


def test_bar_identity():
    assert bar_identity(1, 100, 100) == pytest.approx(0.99)
    assert bar_identity(0, 0, 100) is None
    assert bar_identity(0, 40, 100, min_cols=30, min_frac=0.5) is None   # 0.4 of the aligned columns (the provisional floors)
    assert bar_identity(1, 60, 100) == pytest.approx(1 - 1 / 60)
    assert bar_identity(0, 30, 60, min_cols=30, min_frac=0.5) == 1.0   # a short comparison is not always refused
    assert bar_identity(0, 8, 8) == 1.0
    assert bar_identity(0, 20, 60, min_cols=30, min_frac=0.5) is None    # below the absolute floor of 30
    # the calibrated defaults (MIN_BOTH_COLS 20, MIN_BOTH_FRAC 0.3, ladder/reports/ont_pair_bars_impl_2026-12-12.md)
    from finddel.confseq import MIN_BOTH_COLS, MIN_BOTH_FRAC
    assert (MIN_BOTH_COLS, MIN_BOTH_FRAC) == (20, 0.3)
    assert bar_identity(0, 40, 100) == 1.0 and bar_identity(0, 29, 100) is None
    assert bar_identity(0, 20, 50) == 1.0 and bar_identity(0, 19, 50) is None     # the smallest `_tail_matches`
    assert bar_identity(0, 299, 1000) is None and bar_identity(0, 300, 1000) == 1.0
    assert bar_identity(0, 10, 100, min_cols=5, min_frac=0.05) == 1.0


def mutate(rng, s, rate=0.02):
    out = []
    i = 0
    while i < len(s):
        r = rng.random()
        if r < rate:
            out.append(rng.choice([c for c in BASES if c != s[i]]))
            i += 1
        elif r < rate * 1.5:
            i += rng.randrange(1, 4)
        elif r < rate * 2:
            out.append(rnd_seq(rng, rng.randrange(1, 4)))
        else:
            out.append(s[i])
            i += 1
    return "".join(out)


def test_pair_from_hit_both_strands_vs_slow_reference():
    import mappy
    rng = random.Random(7)
    done = {1: 0, -1: 0}
    for rep in range(30):
        ref = rnd_seq(rng, 6000)
        a = rng.randrange(0, 500)
        read = mutate(rng, ref[a:a + 4000], 0.03)
        if rep % 2:
            read_plain = rc_plain(read)
        else:
            read_plain = read
        mr, mt = rnd_mask(rng, len(read_plain)), rnd_mask(rng, len(ref))
        s = ConfSeq(read_plain, mr)
        t = ConfSeq(ref, mt)
        hits = list(mappy.Aligner(seq=ref, preset="map-ont").map(read_plain))
        assert hits
        h = max(hits, key=lambda x: x.blen)
        # reference: orient the read by hand, with the mask reversed by hand
        if h.strand == 1:
            qo, mo, qst = read_plain, mr, h.q_st
        else:
            qo, mo, qst = rc_plain(read_plain), mr[::-1], len(read_plain) - h.q_en
        ex = slow_reference(h.cigar, qo, ref, qst, h.r_st, mo, mt)
        assert pair_from_hit(h, s, t) == ex
        # a plain str read and a plain target: all confident
        ex2 = slow_reference(h.cigar, qo, ref, qst, h.r_st, np.ones(len(qo), bool), np.ones(len(ref), bool))
        assert pair_from_hit(h, read_plain, ref) == ex2
        done[h.strand] += 1
    assert done[1] > 3 and done[-1] > 3


def _load_compare():
    path = os.path.join(os.path.dirname(__file__), "..", "bench", "ont_isolates", "read_pair_identity.py")
    if not os.path.exists(path):
        pytest.skip("bench/ont_isolates/read_pair_identity.py not available")
    spec = importlib.util.spec_from_file_location("read_pair_identity_ref", path)
    mod = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(mod)          # import has no side effects (main() sits behind __main__)
    except ImportError as e:                  # pandas / pysam missing
        pytest.skip(f"cannot import the reference: {e}")
    return mod


def test_pair_from_edlib_equals_bench_compare():
    ref_mod = _load_compare()
    rng = random.Random(11)
    checked = 0
    for rep in range(60):
        A = rnd_seq(rng, rng.randrange(300, 1500))
        B = mutate(rng, A, 0.04)
        qa = np.array([rng.choice([8, 12, 18, 22, 28, 35]) for _ in A], dtype=np.int64)
        qb = np.array([rng.choice([8, 12, 18, 22, 28, 35]) for _ in B], dtype=np.int64)
        for a, b in ((20, 25),):
            lo = rng.randrange(len(A))
            qa[lo:lo + rng.randrange(1, 60)] = 3          # an unconfident stretch
        out = ref_mod.compare(A, qa, B, qb, 0.0, 0.0)
        if isinstance(out, str):                           # "bigindel": left out of this comparison
            continue
        ca = ConfSeq.from_quals(A, qa, 20)
        cb = ConfSeq.from_quals(B, qb, 20)
        got = pair_from_edlib(ca, cb, "NW")
        assert got is not None
        e, c, al = got
        idt = 1 - e / c if c else float("nan")
        exp = out["conf20"]
        assert (np.isnan(idt) and np.isnan(exp)) or idt == pytest.approx(exp, abs=1e-12), (rep, idt, exp)
        checked += 1
    assert checked > 40


def test_pair_from_edlib_k_and_hw():
    rng = random.Random(5)
    a = rnd_seq(rng, 500)
    b = mutate(rng, a, 0.1)
    assert pair_from_edlib(a, b, "NW", k=3) is None
    assert pair_from_edlib(a, b, "NW", k=-1) is not None
    ref = rnd_seq(rng, 200) + a[100:300] + rnd_seq(rng, 200)
    e, c, al = pair_from_edlib(a[100:300], ref, "HW")
    assert (e, c, al) == (0, 200, 200)


def test_unmasked_counter():
    confseq.reset_counters()
    before = platform.active().name
    try:
        platform.set_active("hifi")
        pair_from_edlib("ACGT" * 20, "ACGT" * 20)
        assert confseq.unmasked == 0                       # hifi: no counting
        platform.set_active("ont")
        pair_from_edlib(ConfSeq("ACGT" * 20), "ACGT" * 20)
        assert confseq.unmasked == 1
        confseq.reset_counters()
        assert confseq.unmasked == 0
    finally:
        platform.set_active(before)
        os.environ.pop("FINDDEL_PLATFORM", None) if before == "hifi" else None
        confseq.reset_counters()
