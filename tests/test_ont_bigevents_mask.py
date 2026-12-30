"""The allele clustering of `finddel big-events` reads the both-confident statistic on a platform with `confident_q`
(DESIGN "Nanopore R10.4.1: read against read over the both-confident columns", big-events step; trace
ladder/reports/ont_allele_split_trace_2026-12-13.md).

Mechanism: the windows `big-events` clusters into alleles were plain str taken from the BAM, so every base counted as
confident and the allele bar (`bridge._same_allele_uncached`: mlen / blen >= 0.98 on a mappy hit, edlib at (1 - 0.98) n
for a short tail) read the OBSERVED identity of two raw reads. Two Nanopore reads of ONE molecule differ by 0.94 to 0.98
observed and by 0.997 over the columns where both bases are confident, so the reads of one haplotype were split over
many alleles. Now `haplotype.read_windows` carries the mask of the read's own Phred >= confident_q bases (`ConfSeq`),
the bar reads the statistic over the both-confident columns at the unchanged cut, `_far_sides_agree` the same, and an
allele's consensus gets the mask of its reads (`confseq.mask_from_reads`). hifi keeps plain str and today's verdicts."""
import array
import os
import random

import pysam
import pytest

from finddel import bridge, confseq, platform
from finddel.bridge import _same_allele, _same_allele_uncached, cluster_tails
from finddel.confseq import ConfSeq
from finddel.haplotype import read_windows
from finddel import molecules
from finddel.molecules import _allele, _far_sides_agree, alleles_at


@pytest.fixture(autouse=True)
def _restore():
    before, env = platform.active().name, os.environ.get("FINDDEL_PLATFORM")
    bridge._SAME_ALLELE_MEMO.clear()
    try:
        yield
    finally:
        platform.set_active(before)
        bridge._SAME_ALLELE_MEMO.clear()
        if env is None:
            os.environ.pop("FINDDEL_PLATFORM", None)
        else:
            os.environ["FINDDEL_PLATFORM"] = env


def _rs(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _sub(b, rng):
    return rng.choice([x for x in "ACGT" if x != b])


def noisy(base, rng, rate=0.025, n_conf_err=3, as_conf=True):
    """A Nanopore-like read of ``base``: errors at ``rate`` per base (70 % substitutions, 15 % insertions and 15 %
    deletions of 1 to 3 bases), every error base and its neighbours unconfident, plus ``n_conf_err`` substitutions at
    CONFIDENT bases. Returns a ConfSeq (``as_conf``) or the plain text of the same read."""
    out, conf = [], []
    i = 0
    while i < len(base):
        if rng.random() < rate:
            t = rng.random()
            if t < 0.7:
                out.append(_sub(base[i], rng)); conf.append(False); i += 1
            elif t < 0.85:
                for _ in range(rng.randint(1, 3)):
                    out.append(rng.choice("ACGT")); conf.append(False)
                out.append(base[i]); conf.append(True); i += 1
            else:
                i += rng.randint(1, 3)
                if conf:
                    conf[-1] = False
                if i < len(base):
                    out.append(base[i]); conf.append(False); i += 1
        else:
            out.append(base[i]); conf.append(True); i += 1
    for j in range(len(conf) - 1):          # the neighbours of an error base are unconfident too
        if not conf[j] and conf[j + 1] is True and rng.random() < 0.5:
            conf[j + 1] = False
    for _ in range(n_conf_err):
        p = rng.randrange(50, len(out) - 50)
        out[p] = _sub(out[p], rng); conf[p] = True
    seq = "".join(out)
    return ConfSeq(seq, conf) if as_conf else seq


def mutate(base, rng, rate):
    """``base`` with substitutions at ``rate`` (another strain: the differences are for the reads to carry
    confidently)."""
    return "".join(_sub(b, rng) if rng.random() < rate else b for b in base)


def _ont():
    platform.set_active("ont")


# ------------------------------------------------------------------------------------------------- the mechanism
def test_one_molecule_is_one_cluster_with_masks_and_several_without():
    rng = random.Random(11)
    mol = _rs(6000, rng)
    reads = [noisy(mol[: 6000 - 100 * i], rng) for i in range(8)]
    _ont()
    masked = {f"r{i}": t for i, t in enumerate(reads)}
    plain = {k: str(v) for k, v in masked.items()}
    assert len(cluster_tails(masked, "R", min_identity=0.98)) == 1
    bridge._SAME_ALLELE_MEMO.clear()
    assert len(cluster_tails(plain, "R", min_identity=0.98)) > 1        # the mechanism: the observed identity splits it
    bridge._SAME_ALLELE_MEMO.clear()
    assert len(cluster_tails({k: v[::-1] for k, v in masked.items()}, "L", min_identity=0.98)) == 1


def test_two_molecules_three_percent_apart_at_confident_columns_stay_two_clusters():
    rng = random.Random(12)
    a = _rs(6000, rng)
    b = mutate(a, rng, 0.03)
    tails = {}
    for i in range(4):
        tails[f"a{i}"] = noisy(a[: 6000 - 50 * i], rng)
        tails[f"b{i}"] = noisy(b[: 6000 - 50 * i], rng)
    _ont()
    cl = cluster_tails(tails, "R", min_identity=0.98)
    assert sorted(sorted(c) for c in cl) == [["a0", "a1", "a2", "a3"], ["b0", "b1", "b2", "b3"]]


def test_a_short_tail_is_judged_over_the_both_confident_columns():
    rng = random.Random(13)
    mol = _rs(180, rng)
    # find a pair the observed edit bar (3 edits at 150 bp) refuses although every error sits at an unconfident base
    for _ in range(50):
        x, y = noisy(mol, rng, rate=0.035, n_conf_err=0), noisy(mol[:150], rng, rate=0.035, n_conf_err=0)
        _ont()
        if not _same_allele_uncached(str(x), str(y), "R", 0.98, 100):
            break
    else:
        pytest.fail("no refused pair found")
    assert _same_allele_uncached(x, y, "R", 0.98, 100)
    assert _same_allele_uncached(x[::-1], y[::-1], "L", 0.98, 100)
    # another molecule 4 % apart at confident columns stays apart
    z = ConfSeq(mutate(mol[:150], rng, 0.05))
    assert not _same_allele_uncached(x, z, "R", 0.98, 100)


def test_the_memo_key_covers_the_masks_both_ways():
    rng = random.Random(14)
    mol = _rs(4000, rng)
    x, y = noisy(mol, rng), noisy(mol[:3500], rng)
    _ont()
    assert not _same_allele(str(x), str(y), "R", 0.98, 100)      # plain first ...
    assert _same_allele(x, y, "R", 0.98, 100)                    # ... the same bases with their masks are not the cached verdict
    bridge._SAME_ALLELE_MEMO.clear()
    assert _same_allele(x, y, "R", 0.98, 100)
    assert not _same_allele(str(x), str(y), "R", 0.98, 100)      # masked first, then plain
    # a plain tail keeps the key of before the masks
    ka = [k for k in bridge._SAME_ALLELE_MEMO]
    assert all(len(k) == 5 for k in ka)


# --------------------------------------------------------------------------------------------------- hifi pinned
def test_hifi_windows_are_plain_str_and_the_bars_give_todays_verdicts(tmp_path):
    platform.set_active("hifi")
    bam = _bam(tmp_path, {"r1": [30] * 2000})
    with pysam.AlignmentFile(bam) as fh:
        w = read_windows(fh, "c1", 2000, "R")
    assert type(w["r1"][0]) is str
    rng = random.Random(15)
    mol = _rs(5000, rng)
    x, y = noisy(mol, rng, as_conf=False), noisy(mol[:4500], rng, as_conf=False)
    z = noisy(mol[:4500], rng, rate=0.0, n_conf_err=2, as_conf=False)
    # the values the code gave at c40795d on these inputs (HIFI_* below)
    assert _same_allele_uncached(x, y, "R", 0.98, 100) is HIFI_XY
    assert _same_allele_uncached(x, z, "R", 0.98, 100) is HIFI_XZ
    assert _far_sides_agree((x[:300] + x, 300), (y[:300] + y, 300), "R", 0.99, 0.98) is HIFI_FAR
    assert _far_sides_agree((x[:300] + x, 300), (z[:300] + z, 300), "R", 0.99, 0.98) is HIFI_FAR_Z


HIFI_XY = False
HIFI_XZ = False
HIFI_FAR = False
HIFI_FAR_Z = True


# ------------------------------------------------------------------------------------------------- read_windows
HEADER = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "c1", "LN": 1000000}]})


def _bam(tmp_path, quals_by_name, cigar="1000M300D1000M"):
    raw = str(tmp_path / "w.unsorted.bam")
    path = str(tmp_path / "w.bam")
    with pysam.AlignmentFile(raw, "wb", header=HEADER) as out:
        for name, quals in quals_by_name.items():
            a = pysam.AlignedSegment(HEADER)
            a.query_name = name
            a.reference_id = 0
            a.reference_start = 1000
            a.mapping_quality = 60
            a.cigarstring = cigar
            a.query_sequence = "ACGT" * (len(quals) // 4)
            a.query_qualities = array.array("B", quals)
            a.flag = 0
            a.set_tag("NM", 0)
            a.set_tag("MD", "1000^" + "A" * 300 + "1000")
            out.write(a)
    pysam.sort("-o", path, raw)
    pysam.index(path)
    return path


def test_read_windows_on_ont_carries_the_phred_mask_of_the_read(tmp_path):
    rng = random.Random(16)
    quals = [rng.choice([8, 19, 20, 25, 33, 33, 33, 33, 33, 33]) for _ in range(2000)]
    bam = _bam(tmp_path, {"r1": quals})
    platform.set_active("ont")
    with pysam.AlignmentFile(bam) as fh:
        w = read_windows(fh, "c1", 2000, "R")
    seq = w["r1"][0]
    assert isinstance(seq, ConfSeq) and seq == "ACGT" * 500
    assert [bool(m) for m in seq.mask] == [q >= 20 for q in quals]
    # slices keep the mask (the far / near sides, reversed for an L tail)
    far = seq[w["r1"][1]:]
    assert [bool(m) for m in far.mask] == [q >= 20 for q in quals[w["r1"][1]:]]
    assert [bool(m) for m in seq[:300][::-1].mask] == [q >= 20 for q in quals[:300][::-1]]


# ---------------------------------------------------------------------------------------------------- _allele
def _window(read_tail, host):
    return (host + read_tail, len(host))


def test_a_one_read_allele_carries_that_reads_mask_and_the_same_text():
    rng = random.Random(17)
    host, tail = _rs(700, rng), _rs(3000, rng)
    read = noisy(host + tail, rng)
    wins = {"r1": (read, 700)}
    plain_wins = {"r1": (str(read), 700)}
    ident = {"r1": 0.99}
    platform.set_active("hifi")
    a_h = _allele("c1", (700, "R"), ["r1"], plain_wins, ident, 1, None)
    assert type(a_h.cons) is str
    _ont()
    a = _allele("c1", (700, "R"), ["r1"], wins, ident, 1, None)
    assert isinstance(a.cons, ConfSeq) and str(a.cons) == a_h.cons
    assert confseq.mask_ok(a.cons)
    assert a.tail.has_unconfident() and a.tail[:2000].has_unconfident()
    # where the consensus is the read's own text its mask is the read's own
    off = a.cons.find(str(read)[100:140])
    assert off >= 0
    assert [bool(m) for m in a.cons.mask[off:off + 40]] == [bool(m) for m in read.mask[100:140]]


# ------------------------------------------------------------------------------------------- architecture level
def _site_windows(rng, n=15, n_tail=4000, host_len=800):
    host, tail = _rs(host_len, rng), _rs(n_tail, rng)
    out, plain = {}, {}
    for i in range(n):
        a = rng.randrange(0, 300)
        read = noisy(host[a:] + tail[: n_tail - 60 * i], rng)
        out[f"r{i}"] = (read, host_len - a)
        plain[f"r{i}"] = (str(read), host_len - a)
    return out, plain


def test_one_insertion_carried_by_fifteen_noisy_reads_is_one_allele_on_ont():
    rng = random.Random(18)
    wins, plain = _site_windows(rng)
    ident = {k: 0.975 for k in wins}      # the reads' own alignment identity (2.5 % error)
    _ont()
    al = alleles_at("c1", (800, "R"), wins, ident)
    assert [len(a.reads) for a in al] == [15]
    bridge._SAME_ALLELE_MEMO.clear()
    many = alleles_at("c1", (800, "R"), plain, ident)
    assert len(many) > 1                          # plain str: the observed identity splits the molecule


def test_far_sides_agree_reads_the_both_confident_statistic_on_ont():
    rng = random.Random(19)
    mol = _rs(3000, rng)
    x, y = noisy(mol, rng, rate=0.03, n_conf_err=2), noisy(mol, rng, rate=0.03, n_conf_err=2)
    wa, wb = (x[:0] + x, 0), (y, 0)
    _ont()
    assert _far_sides_agree(wa, wb, "R", 0.99, 0.98)
    # another strain 4 % apart at confident columns is refused with masks too
    z = ConfSeq(mutate(mol, rng, 0.04))
    assert not _far_sides_agree(wa, (z, 0), "R", 0.99, 0.98)


def test_a_multi_read_allele_consensus_gets_the_mask_of_its_reads():
    """abpoa writes plain text: before the fix the consensus of three reads counted every base as confident."""
    rng = random.Random(20)
    host, tail = _rs(700, rng), _rs(2500, rng)
    wins = {f"r{i}": (noisy(host[i * 10:] + tail[: 2500 - 40 * i], rng), 700 - i * 10) for i in range(3)}
    ident = {k: 0.99 for k in wins}
    _ont()
    a = _allele("c1", (700, "R"), sorted(wins), wins, ident, 2, None)
    assert isinstance(a.cons, ConfSeq) and confseq.mask_ok(a.cons)
    m = a.cons.mask
    assert 0.5 < m.mean() < 1.0                       # some bases are unconfident, most are confident
    platform.set_active("hifi")
    h = _allele("c1", (700, "R"), sorted(wins), {k: (str(v[0]), v[1]) for k, v in wins.items()}, ident, 2, None)
    assert type(h.cons) is str and h.cons == str(a.cons)
