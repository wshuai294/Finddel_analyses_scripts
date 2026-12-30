"""Steps 4 to 6 of the ont pool-confidence mechanism (ladder/reports/ont_pool_confidence_plan_2026-12-12.md): on a platform
with `confident_q` > 0 every read-against-read bar compares the identity over the BOTH-CONFIDENT columns of the two
sequences (finddel/confseq.py, `stat_hit` / `stat_edlib`) with the bar's own, unchanged cut; no credit is added and the
reads' predicted error is not consulted. A plain str operand (reference, consensus, dict pool) is all confident.

Bars (name = the plan's table): E1 `_overhangs`, E2 `_overhang_agrees`, E3 `_junction_reads`, E4 `recruit_matching`, E5a
`_vote`, E5b `meeting_evidence`, E6a `collapsed_array`, E6b `unproven_self_copy`, B1 `_suffix_prefix`, B2 `bridge_tails`,
B5a `_tail_matches`, B5b `walk_agrees` (and its `_phase`).

Per bar and where the bar can be built: (1) a read of the same haplotype whose errors sit at unconfident bases passes where
its observed identity fails (and fails on hifi); (2) a read of another strain (differences at confident bases, 2.5 %, above
both cuts) is refused; (3) the reverse strand;
(4) too few both-confident columns refuse; (5) hifi takes its present path: the results of
HEAD 55dc8de (the commit before this step) are recorded in HIFI below and `fingerprint()` must give them."""
import os
import random

import numpy as np
import pytest

from finddel import confseq, platform
from finddel.bridge import _suffix_prefix, _tail_matches, bridge_tails, walk_agrees
from finddel.confseq import ConfSeq
from finddel.extend import (Overhang, _junction_reads, _overhang_agrees, _overhangs, _vote, collapsed_array,
                            meeting_evidence, recruit_matching, revcomp, unproven_self_copy)
from finddel.pool import ReadPool


@pytest.fixture(autouse=True)
def _restore():
    before, env = platform.active().name, os.environ.get("FINDDEL_PLATFORM")
    confseq.reset_counters()
    try:
        yield
    finally:
        platform.set_active(before)
        if env is None:
            os.environ.pop("FINDDEL_PLATFORM", None)
        else:
            os.environ["FINDDEL_PLATFORM"] = env


# ---------------------------------------------------------------------------------------------- read makers
def _rs(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _sub(b, rng):
    return rng.choice([x for x in "ACGT" if x != b])


def _runs(n, rng, frac, run=5):
    """A mask (True = confident) whose unconfident bases come in runs of about `run`; about `frac` of the bases."""
    m = np.ones(n, dtype=bool)
    for st in rng.sample(range(n), int(frac * n / run)):
        m[st:st + run] = False
    return m


def noisy(seq, rng, unconf=0.12, err=0.25):
    """The same haplotype, read with errors ONLY at unconfident bases: `unconf` of the bases are unconfident and a
    fraction `err` of them is a substitution (observed identity about 1 - unconf x err = 0.97; both-confident identity 1)."""
    m = _runs(len(seq), rng, unconf)
    out = [(_sub(b, rng) if (not m[i] and rng.random() < err) else b) for i, b in enumerate(seq)]
    return ConfSeq("".join(out), m)


def strain(seq, rng, rate=0.025, unconf=0.08, err=0.15):
    """A read of another strain: substitutions at CONFIDENT bases at `rate` (above the 1 % bar), plus its own noise at
    unconfident bases."""
    m = _runs(len(seq), rng, unconf)
    out = []
    for i, b in enumerate(seq):
        if m[i] and rng.random() < rate:
            out.append(_sub(b, rng))
        elif not m[i] and rng.random() < err:
            out.append(_sub(b, rng))
        else:
            out.append(b)
    return ConfSeq("".join(out), m)


def thin(seq, rng):
    """No error at all, but only about 15 % of the bases confident (islands of 4): the both-confident columns are far below
    the floor (0.3 of the aligned columns)."""
    m = np.zeros(len(seq), dtype=bool)
    for st in rng.sample(range(len(seq) - 4), int(0.1625 * len(seq) / 4)):
        m[st:st + 4] = True
    return ConfSeq(seq, m)


def _fastq(path, reads):
    """FASTQ of {name: ConfSeq}: Q40 at confident bases, Q2 at unconfident."""
    with open(path, "w") as fh:
        for name, s in reads.items():
            q = "".join("I" if c else "#" for c in confseq.mask_of(s))
            fh.write(f"@{name}\n{s}\n+\n{q}\n")


def _pool(tmp_path, reads, tag):
    fq = str(tmp_path / f"{tag}.fq")
    _fastq(fq, reads)
    return ReadPool.from_fastq(fq, str(tmp_path / tag))


EL = _rs(14000, random.Random(401))


def _variant(kind, seq, seed):
    rng = random.Random(seed)
    return {"noisy": noisy, "strain": strain, "thin": thin}[kind](seq, rng)


def _plain(x):
    """The plain str of a read (a hifi pool holds no mask)."""
    if isinstance(x, dict):
        return {k: _plain(v) for k, v in x.items()}
    return confseq.plain(x)


# ---------------------------------------------------------------------------------------------- the bars
def bar_E1(kind, plain=False, rc=False):
    seed = EL[:6000]
    read = _variant(kind, EL[3000:13000], 1)
    if rc:
        read = read.rc()
    if plain:
        read = _plain(read)
    got = _overhangs(seed, {"r": read}, 1000, 0.99, 200, 50)
    return [(o.read_id, len(o.seq), round(o.identity, 4)) for o in got]


def _overhangs_E2(kind, plain):
    target = EL[6000:11000]
    own = _variant(kind, target, 2)
    others = [target] * 3 if kind == "thin" else [noisy(target, random.Random(10 + i)) for i in range(3)]   # thin: the error-free read meets clean ones
    f = _plain if plain else (lambda x: x)
    objs = [Overhang(f"o{i}", f(x), 0.97, 5000, True) for i, x in enumerate(others)]
    return Overhang("own", f(own), 0.97, 5000, True), objs


def bar_E2(kind, plain=False):
    o, others = _overhangs_E2(kind, plain)
    return _overhang_agrees(o, others, 0.99)


def bar_E3(kind, plain=False, rc=False):
    left, right = EL[:1500], EL[1500:3000]
    read = _variant(kind, EL[500:2500], 3)
    if rc:
        read = read.rc()
    if plain:
        read = _plain(read)
    return _junction_reads({"r": read}, left, right, min_identity=0.99, min_each=500)


def bar_E4(tmp_path, kind, rc=False):
    seq = EL[:6000]
    read = _variant(kind, EL[500:5500], 4)
    if rc:
        read = read.rc()
    pool = _pool(tmp_path, {"r": read}, f"e4{kind}{int(rc)}")
    return sorted(recruit_matching(pool, seq, min_match=1000, min_aln=1000))


def bar_E5a(kind, plain=False, rc=False):
    import mappy
    fl, fr = EL[:500], EL[2500:3000]
    hap = fl + EL[500:2500] + fr
    read = _variant(kind, hap, 5)
    if rc:
        read = read.rc()
    if plain:
        read = _plain(read)
    al = mappy.Aligner(seq=hap, preset=platform.active().map_preset)
    kw = {"hap": hap} if platform.active().confident_q else {}          # `hap` (the target's mask) exists since step 5
    _, _, _, placed = _vote({"r": read}, al, len(hap), 500, 2000, 0.99, 300, **kw)
    return sorted(placed)


def bar_E5b(kind, plain=False, rc=False):
    fl, fr = EL[:500], EL[2500:3000]
    seq = EL[500:2500]
    read = _variant(kind, EL[300:2700], 6)
    if rc:
        read = read.rc()
    if plain:
        read = _plain(read)
    return meeting_evidence(seq, (800, 1700), {"r": read}, fl, fr, ref=None)


def _array_site():
    rng = random.Random(281)
    return _rs(2000, rng), _rs(2000, rng), _rs(2000, rng)


def bar_E6a(kind, plain=False, rc=False):
    U, fl, fr = _array_site()
    allele = U + U[:1000]
    rng = random.Random(7)
    reads = {}
    for i in range(3):
        r = U[-1500 + 10 * i:] + U[:1500 - 10 * i]
        r = {"noisy": noisy, "strain": strain, "thin": thin}[kind](r, rng)
        reads[f"j{i}"] = _plain(r) if plain else (r.rc() if rc else r)
    reads["f1"], reads["f2"] = fl[-1500:] + allele[:1500], allele[-1500:] + fr[:1500]
    return collapsed_array(allele, reads, fl, fr) is not None


def bar_E6b(kind, plain=False, rc=False):
    rng = random.Random(33)
    X, fl, fr = _rs(1500, rng), _rs(2000, rng), _rs(2000, rng)
    hap = fl + X + X + fr
    inside = {f"in{i}": (X + X)[i * 100:i * 100 + 2000] for i in range(8)}
    span = _variant(kind, hap[1300:len(hap) - 1300], 8)
    if rc:
        span = span.rc()
    reads = dict(inside, span=_plain(span) if plain else span)
    return unproven_self_copy(X + X, reads, fl, fr) is None      # True = the number of copies is proven


def bar_B1(kind, plain=False):
    r = EL[:3000]
    l = _variant(kind, EL[2000:5000], 9)
    if plain:
        l = _plain(l)
    hit = _suffix_prefix(r, l, 300, 0.98)
    return None if hit is None else (hit[0], round(hit[1], 4))


def bar_B2(kind, plain=False):
    r = EL[:3000]
    l = _variant(kind, EL[2000:5000], 9)
    if plain:
        l = _plain(l)
    b = bridge_tails({"a": r}, {"b": l})
    return None if b is None else (b.overlap, b.size, b.identity)


def bar_B5a(kind, plain=False, rc=False):
    allele = EL[:2000]
    tail = _variant(kind, EL[:2500], 10)
    if plain:
        tail = _plain(tail)
    return _tail_matches(tail, allele, "R", min_identity=0.98)


def bar_B5b(kind, plain=False):
    closed = EL[:9000]
    walk = _variant(kind, EL[:6000], 11)
    if plain:
        walk = _plain(walk)
    ok, why = walk_agrees(closed, walk, "R")
    return ok


# ---------------------------------------------------------------------------------------------- recorded results of 55dc8de
# fingerprint(): hifi (plain str), run on HEAD
# 55dc8de in a detached worktree (git worktree add --detach, 2026-12-12, removed afterwards; output kept in
# logs/ont_pair_bars_check/fingerprint_head_55dc8de.txt). Keys: bar-kind.
BARS_PLAIN = [("E1", bar_E1), ("E3", bar_E3), ("E5a", bar_E5a), ("E5b", bar_E5b), ("E6a", bar_E6a), ("E6b", bar_E6b),
              ("B1", bar_B1), ("B2", bar_B2), ("B5a", bar_B5a), ("B5b", bar_B5b)]
KINDS = ("noisy", "strain", "thin")


def fingerprint():
    out = {}
    for name, fn in BARS_PLAIN:
        for k in KINDS:
            out[f"{name}-{k}"] = fn(k, plain=True)
    for k in KINDS:
        out[f"E2-{k}"] = bar_E2(k, plain=True)
    import pathlib
    import tempfile
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="ont_pair_bars_fp_"))
    for k in KINDS:
        (tmp / k).mkdir()
        out[f"E4-{k}"] = bar_E4(tmp / k, k)
    return out


HIFI = {'B1-noisy': None,
 'B1-strain': None,
 'B1-thin': (1000, 1.0),
 'B2-noisy': None,
 'B2-strain': None,
 'B2-thin': (1000, 5000, 1.0),
 'B5a-noisy': False,
 'B5a-strain': False,
 'B5a-thin': True,
 'B5b-noisy': False,
 'B5b-strain': False,
 'B5b-thin': True,
 'E1-noisy': [],
 'E1-strain': [],
 'E1-thin': [('r', 7000, 1.0)],
 'E2-noisy': False,
 'E2-strain': False,
 'E2-thin': True,
 'E3-noisy': 0,
 'E3-strain': 0,
 'E3-thin': 1,
 'E4-noisy': [],
 'E4-strain': [],
 'E4-thin': ['r'],
 'E5a-noisy': [],
 'E5a-strain': [],
 'E5a-thin': ['r'],
 'E5b-noisy': (0, 0),
 'E5b-strain': (0, 0),
 'E5b-thin': (1, 1),
 'E6a-noisy': False,
 'E6a-strain': False,
 'E6a-thin': True,
 'E6b-noisy': False,
 'E6b-strain': False,
 'E6b-thin': True}


# ---------------------------------------------------------------------------------------------- the tests
def _accepted(name, res):
    return {"E1": lambda r: len(r) == 1, "E3": lambda r: r == 1, "E5a": lambda r: r == ["r"], "E5b": lambda r: r[0] == 1,
            "E6a": bool, "E6b": bool, "B1": lambda r: r is not None, "B2": lambda r: r is not None, "B5a": bool,
            "B5b": bool, "E2": bool}[name](res)


BAR_FN = dict(BARS_PLAIN, E2=bar_E2)
ALL = [n for n, _ in BARS_PLAIN] + ["E2"]
RC_BARS = ["E1", "E3", "E5a", "E5b", "E6a", "E6b"]       # B1, B2, B5 are strand +1 by construction; E2 compares overhangs in seed orientation


def _run(name, kind, **kw):
    return BAR_FN[name](kind, **kw)


@pytest.mark.parametrize("name", ALL)
def test_same_haplotype_with_errors_at_unconfident_bases_passes_on_ont_where_the_observed_identity_fails(name):
    platform.set_active("ont")
    assert _accepted(name, _run(name, "noisy")), name
    platform.set_active("hifi")
    assert not _accepted(name, _run(name, "noisy", plain=True)), name     # the same read on a platform without the mask


@pytest.mark.parametrize("name", ALL)
def test_another_strain_is_refused_on_ont(name):
    platform.set_active("ont")
    assert not _accepted(name, _run(name, "strain")), name


@pytest.mark.parametrize("name", ALL)
def test_too_few_both_confident_columns_refuse(name):
    platform.set_active("ont")
    if name == "E2":
        # E2 asks the OTHER overhangs for a second opinion: one that shares too few both-confident columns has none to
        # give and is skipped, like an overhang that does not cover this one (it voted 0.0 until 2026-12-13, so one or
        # two low-quality neighbours contradicted every read: tests/test_ont_seed_mask.py)
        assert _accepted(name, _run(name, "thin")), name
    else:
        assert not _accepted(name, _run(name, "thin")), name              # no error at all, 15 % confident
    platform.set_active("hifi")
    assert _accepted(name, _run(name, "thin", plain=True)), name          # hifi has no mask: the same read is a perfect match


@pytest.mark.parametrize("name", RC_BARS)
def test_reverse_strand_reads_carry_the_mask_round(name):
    platform.set_active("ont")
    assert _accepted(name, _run(name, "noisy", rc=True)), name
    assert not _accepted(name, _run(name, "strain", rc=True)), name
    assert not _accepted(name, _run(name, "thin", rc=True)), name


@pytest.mark.parametrize("name", [n for n, _ in BARS_PLAIN] + ["E2"])
def test_hifi_takes_the_path_of_55dc8de(name):
    platform.set_active("hifi")
    h = fingerprint()
    assert h == HIFI


def test_E1_the_overhang_identity_stays_the_observed_one():
    platform.set_active("ont")
    got = _overhangs(EL[:6000], {"r": _variant("noisy", EL[3000:13000], 1)}, 1000, 0.99, 200, 50)
    assert len(got) == 1 and got[0].identity == pytest.approx(0.9753, abs=1e-4) and got[0].identity < 0.99


@pytest.mark.parametrize("kind,want", [("noisy", ["r"]), ("strain", []), ("thin", [])])
@pytest.mark.parametrize("rc", [False, True])
def test_E4_recruit_matching(tmp_path, kind, want, rc):
    platform.set_active("ont")
    assert bar_E4(tmp_path, kind, rc=rc) == want


def test_E4_hifi(tmp_path):
    platform.set_active("hifi")
    assert bar_E4(tmp_path, "noisy") == []                                # observed 0.975
    assert bar_E4(tmp_path, "thin") == ["r"]


def test_B5b_the_refusal_prints_the_both_confident_identity_and_its_columns():
    platform.set_active("ont")
    closed, walk = EL[:9000], _variant("strain", EL[:6000], 11)
    ok, why = walk_agrees(closed, walk, "R")
    assert not ok and "both-confident of" in why and "observed" in why and "< 0.99" in why and "read error" not in why, why
    ok, why = walk_agrees(closed, _variant("thin", EL[:6000], 11), "R")
    assert not ok and "too few both-confident columns" in why, why
    ok, why = walk_agrees(closed, _variant("noisy", EL[:6000], 11), "R")
    assert ok and "both-confident of" in why, why


def test_B5b_phase_overhang_of_a_tandem_unit_is_decided_over_both_confident_columns():
    """`_phase`: the walk starts one unit before the closed sequence's breakpoint end; that overhang recurs at the closed
    sequence's start (array phase, not content) when it agrees with it at the bar. Its errors sit at unconfident bases."""
    rng = random.Random(77)
    P, U = _rs(3000, rng), _rs(200, rng)
    closed, walk = U * 6 + P, U * 7 + P
    m = np.ones(len(walk), dtype=bool)
    out = list(walk)
    for i in range(200):
        if rng.random() < 0.3:
            m[i] = False
            out[i] = _sub(out[i], rng)
    noisy_walk = ConfSeq("".join(out), m)
    platform.set_active("ont")
    ok, why = walk_agrees(closed, noisy_walk, "R")
    assert ok, why
    ok, why = walk_agrees(closed, ConfSeq("".join(out)), "R")                 # the same bases, every one confident
    assert not ok and "does not align" in why
    # a unit whose errors are at CONFIDENT bases is another unit
    out2 = list(walk)
    for i in rng.sample(range(200), 40):
        out2[i] = _sub(out2[i], rng)
    ok, why = walk_agrees(closed, ConfSeq("".join(out2)), "R")
    assert not ok
    platform.set_active("hifi")
    ok, why = walk_agrees(closed, "".join(out), "R")
    assert not ok and "does not align" in why                                 # hifi: the observed identity of the unit


def test_B1_B2_are_strand_plus_one_only_and_bridge_the_noisy_overlap():
    platform.set_active("ont")
    r = EL[:3000]
    l = _variant("noisy", EL[2000:5000], 9)
    b = bridge_tails({"a": r}, {"b": l})
    assert b is not None and b.overlap == 1000 and b.size == 5000 and b.identity < 0.98    # the observed identity is reported
    assert bridge_tails({"a": r}, {"b": l.rc()}) is None                                    # minus strand: no hit of strand +1


def test_the_helpers_pair_stat_and_the_edit_cap():
    platform.set_active("ont")
    rng = random.Random(5)
    a = _rs(2000, rng)
    b = ConfSeq(a[:1000] + "T" * 60 + a[1000:])                       # a 60 base insertion: >= 50
    import edlib
    st = confseq.stat_edlib(b, a, "NW", k=confseq.edit_cap(len(a)))
    assert st.errors == 60 and st.columns >= 2000 and st.identity < 0.98             # keep_big: the bases count (edit distance)
    st = confseq.stat_edlib(b, a, "NW", k=confseq.edit_cap(len(a)), keep_big=False)
    assert st.errors == 0 and st.identity == 1.0                                       # left out of both counts
    other = _rs(2000, rng)
    assert confseq.stat_edlib(a, other, "NW", k=confseq.edit_cap(2000)) is confseq.NO_ALIGNMENT or \
        confseq.stat_edlib(a, other, "NW", k=confseq.edit_cap(2000)).identity is None
    assert not confseq.NO_ALIGNMENT.passes(0.0) and confseq.NO_ALIGNMENT.value() == 0.0
    assert confseq.PairStat(0.98, 1, 50, 50).passes(0.98)                              # 1 - 1/50 against 0.98: the epsilon
    assert "too few" in confseq.PairStat(None, 3, 10, 100).text()
    assert not confseq.active() or platform.active().confident_q > 0
    platform.set_active("hifi")
    assert not confseq.active()


def test_a_plain_str_pool_is_all_confident_on_ont():
    """A dict pool of plain str (unit runs, foreign FASTA reads): the identity over the both-confident columns is the
    observed identity (small indels as events)."""
    platform.set_active("ont")
    rng = random.Random(3)
    read = str(strain(EL[3000:13000], rng, rate=0.0, unconf=0.0, err=0.0))
    assert read == EL[3000:13000]
    assert len(_overhangs(EL[:6000], {"r": read}, 1000, 0.99, 200, 50)) == 1
    bad = confseq.plain(_variant("noisy", EL[3000:13000], 1))             # the noisy read without its mask: observed 0.975
    assert _overhangs(EL[:6000], {"r": bad}, 1000, 0.99, 200, 50) == []
