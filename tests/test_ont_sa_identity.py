"""SA entries read their record's confident identity (`finddel.saidentity`, `signals._sa_evidence_identities`; DESIGN
"SA entries read their record's confident identity (2026-12-12)"). An SA entry has NM and a CIGAR but no mismatch
positions or qualities; the segment's own record in the BAM has both, so with `confident_q` (ont) and a loaded table the
entry's value is that record's `confident_identity`. An entry whose record the BAM does not hold is no evidence (0.0).
Without a loaded table, and on hifi, the earlier rule (observed + credit) is unchanged."""
import array
import os

import pysam
import pytest

from finddel import cli, platform, saidentity, signals
from finddel.signals import (_parse_sa, _sa_evidence_identities, _sa_identities, alignment_defines_junction,
                             confident_identity, signals_from_read)

HEADER = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"},
                                          "SQ": [{"SN": "c1", "LN": 1000000}, {"SN": "c2", "LN": 100000}]})
HALF = 1500          # aligned bases of each segment of the test reads


@pytest.fixture(autouse=True)
def _clean():
    before, env = platform.active().name, os.environ.get("FINDDEL_PLATFORM")
    saidentity.clear()
    try:
        yield
    finally:
        saidentity.clear()
        platform.set_active(before)
        if env is None:
            os.environ.pop("FINDDEL_PLATFORM", None)
        else:
            os.environ["FINDDEL_PLATFORM"] = env


def _md(cigar_len, mism):
    out, count = [], 0
    for k in range(cigar_len):
        if k in mism:
            out.append(f"{count}C")
            count = 0
        else:
            count += 1
    out.append(str(count))
    return "".join(out)


def _rec(name, cigar, pos0, quals, mism=(), flag=0, sa=None, ref=0, mapq=60):
    """A record of read ``name``; ``mism`` = the stored-query offsets of its mismatches (the MD tag and NM follow)."""
    a = pysam.AlignedSegment(HEADER)
    a.query_name = name
    a.reference_id = ref
    a.reference_start = pos0
    a.mapping_quality = mapq
    a.cigarstring = cigar
    n = sum(l for op, l in a.cigartuples if op in (0, 1, 4))
    assert len(quals) == n
    a.query_sequence = "A" * n
    a.query_qualities = array.array("B", quals)
    a.flag = flag
    first = a.cigartuples[0]
    off = first[1] if first[0] == 4 else 0                  # stored offset of the first aligned base
    m = [x - off for x in mism]
    a.set_tag("NM", len(m))
    a.set_tag("MD", _md(sum(l for op, l in a.cigartuples if op == 0), set(m)))
    if sa:
        a.set_tag("SA", sa)
    return a


def _split(tmp_path, supp_mism=(), supp_q=30, prim_q=30, supp_pos0=20000, reverse=False, supp_present=True,
           name="rd", extra=None, fname="s.bam"):
    """A BAM with one split read: primary 1500M1500S at c1:1001 (1-based), supplementary 1500S1500M at c1:supp_pos0 + 1
    (a 19 kb deletion between them), mismatches of the supplementary at the stored offsets ``supp_mism`` (>= 1500) with
    base quality ``q_mism`` (the base quality at a mismatch is ``supp_q``, elsewhere Q30). Returns (path, primary)."""
    s = "-" if reverse else "+"
    fl = 16 if reverse else 0
    pq = [prim_q] * (2 * HALF)
    sq = [30] * (2 * HALF)
    for x in supp_mism:
        sq[x] = supp_q
    nm_s = len(supp_mism)
    prim = _rec(name, f"{HALF}M{HALF}S", 1000, pq, flag=fl, sa=f"c1,{supp_pos0 + 1},{s},{HALF}S{HALF}M,60,{nm_s};")
    recs = [prim]
    if supp_present:
        recs.append(_rec(name, f"{HALF}S{HALF}M", supp_pos0, sq, supp_mism, flag=2048 | fl,
                         sa=f"c1,1001,{s},{HALF}M{HALF}S,60,0;"))
    recs += extra or []
    recs.sort(key=lambda r: (r.reference_id, r.reference_start))
    path = str(tmp_path / fname)
    with pysam.AlignmentFile(path, "wb", header=HEADER) as out:
        for r in recs:
            out.write(r)
    pysam.index(path)
    return path, prim


def _kinds(a, ident=0.995):
    return sorted(s.kind for s in signals_from_read(a, sa_min_identity=ident))


def _prim_of(path, flag_sup=False):
    with pysam.AlignmentFile(path) as b:
        return [a for a in b.fetch() if a.is_supplementary == flag_sup][0]


MISM_Q5 = [HALF + 10 + 20 * k for k in range(75)]      # 75 mismatches (5 %) of the supplementary, all at Q5 bases
MISM_Q30 = [HALF + 10 + 33 * k for k in range(45)]     # 45 mismatches (3 %), at Q30 bases


# (a) mismatches at unconfident bases ------------------------------------------------------------------------------------

def test_mismatches_at_q5_bases_pass_with_the_registry_not_without(tmp_path):
    platform.set_active("ont")
    path, _ = _split(tmp_path, MISM_Q5, supp_q=5)
    prim = _prim_of(path)
    sa = prim.get_tag("SA")
    ids = _sa_identities(sa)
    assert ids[0] == pytest.approx(0.95)                                 # observed identity
    # without the registry: observed + half credit of the mean predicted error of the PRIMARY's Q30 bases (~0): refused
    assert not saidentity.loaded()
    old = _sa_evidence_identities(prim, sa, ids)[0]
    assert old < 0.995
    assert "SPLIT_DEL" not in _kinds(prim)
    assert signals.load_sa_identities(path) > 0
    assert saidentity.loaded()
    new = _sa_evidence_identities(prim, sa, ids)[0]
    assert new == pytest.approx(1.0)                                     # no confident mismatch
    assert "SPLIT_DEL" in _kinds(prim)


# (b) mismatches at confident bases ---------------------------------------------------------------------------------------

def test_mismatches_at_q30_bases_stay_refused_whatever_the_credit(tmp_path):
    platform.set_active("ont")
    path, _ = _split(tmp_path, MISM_Q30, supp_q=30, prim_q=12)           # a noisy primary: the old credit is large
    prim = _prim_of(path)
    sa = prim.get_tag("SA")
    ids = _sa_identities(sa)
    old = _sa_evidence_identities(prim, sa, ids)[0]
    assert ids[0] == pytest.approx(0.97)
    assert old > 0.97                                                    # the credit lifts it
    signals.load_sa_identities(path)
    new = _sa_evidence_identities(prim, sa, ids)[0]
    assert new == pytest.approx(0.97, abs=1e-3)
    assert not signals.identity_ok(new, 0.98)
    path2, _ = _split(tmp_path, MISM_Q30, supp_q=30, fname="s2.bam")
    p2 = _prim_of(path2)
    signals.load_sa_identities(path2)
    assert "SPLIT_DEL" not in _kinds(p2, 0.98)


# (c) the record is not in the BAM -----------------------------------------------------------------------------------------

def test_an_entry_without_its_record_is_no_evidence_and_the_clip_stays(tmp_path):
    platform.set_active("ont")
    path, _ = _split(tmp_path, supp_present=False)
    prim = _prim_of(path)
    sa = prim.get_tag("SA")
    ids = _sa_identities(sa)
    assert ids[0] == pytest.approx(1.0)
    assert "SPLIT_DEL" in _kinds(prim)                                   # without a registry the entry is judged by NM
    signals.load_sa_identities(path)
    assert _sa_evidence_identities(prim, sa, ids) == [0.0]
    kinds = _kinds(prim)
    assert "SPLIT_DEL" not in kinds
    assert "CLIP_R" in kinds                                             # the clipped bases are unexplained: the clip signal


# (d) key conventions ------------------------------------------------------------------------------------------------------

def test_key_is_one_based_and_strand_aware(tmp_path):
    platform.set_active("ont")
    for reverse in (False, True):
        path, _ = _split(tmp_path, MISM_Q5, supp_q=5, reverse=reverse, fname=f"k{reverse}.bam")
        prim = _prim_of(path)
        (rname, spos0, strand, _c, _m), = _parse_sa(prim.get_tag("SA"))
        assert strand == ("-" if reverse else "+")
        signals.load_sa_identities(path)
        assert saidentity.of("rd", rname, spos0 + 1, strand)[0]          # 1-based
        assert not saidentity.of("rd", rname, spos0, strand)[0]          # off by one
        assert not saidentity.of("rd", rname, spos0 + 2, strand)[0]
        assert not saidentity.of("rd", rname, spos0 + 1, "+" if reverse else "-")[0]
        assert _sa_evidence_identities(prim, prim.get_tag("SA"), [None])[0] == pytest.approx(1.0)
        saidentity.clear()


def test_two_supplementaries_of_one_read_are_told_apart(tmp_path):
    platform.set_active("ont")
    pq = [30] * (3 * HALF)
    good = [30] * (3 * HALF)
    bad = [30] * (3 * HALF)
    mism = [2 * HALF + 20 * k for k in range(75)]
    for x in mism:
        bad[x] = 30                                                     # confident mismatches (3 * 1500 stored; 75 of 1500 = 5 %)
    prim = _rec("r2", f"{HALF}M{2 * HALF}S", 1000, pq,
                sa=f"c1,20001,+,{HALF}S{HALF}M{HALF}S,60,0;c1,40001,+,{2 * HALF}S{HALF}M,60,{len(mism)};")
    s1 = _rec("r2", f"{HALF}S{HALF}M{HALF}S", 20000, good, flag=2048, sa=f"c1,1001,+,{HALF}M{2 * HALF}S,60,0;")
    s2 = _rec("r2", f"{2 * HALF}S{HALF}M", 40000, bad, mism, flag=2048, sa=f"c1,1001,+,{HALF}M{2 * HALF}S,60,0;")
    path = str(tmp_path / "two.bam")
    with pysam.AlignmentFile(path, "wb", header=HEADER) as out:
        for r in sorted([prim, s1, s2], key=lambda r: r.reference_start):
            out.write(r)
    pysam.index(path)
    signals.load_sa_identities(path)
    p = _prim_of(path)
    v = _sa_evidence_identities(p, p.get_tag("SA"), _sa_identities(p.get_tag("SA")))
    assert v[0] == pytest.approx(1.0) and v[1] == pytest.approx(0.95, abs=1e-3)


# (e) hifi -----------------------------------------------------------------------------------------------------------------

def test_hifi_never_builds_or_reads_the_registry(tmp_path):
    platform.set_active("hifi")
    path, _ = _split(tmp_path, MISM_Q5, supp_q=5)
    prim = _prim_of(path)
    assert signals.load_sa_identities(path) == 0
    assert not saidentity.loaded()
    sa = prim.get_tag("SA")
    ids = _sa_identities(sa)
    assert _sa_evidence_identities(prim, sa, ids) is ids
    saidentity.load(path)                                                # even a loaded table is not read on hifi
    assert saidentity.loaded()
    assert _sa_evidence_identities(prim, sa, ids) is ids
    saidentity.clear()
    out = str(tmp_path / "sig.tsv")
    assert cli.main(["signals", path, "--contig", "c1", "--min-identity", "0.98", "--platform", "hifi", "--out", out]) == 0
    assert not saidentity.loaded()


def test_the_signals_stage_loads_the_registry_on_ont(tmp_path):
    path, _ = _split(tmp_path, MISM_Q5, supp_q=5)
    out = str(tmp_path / "sig.tsv")
    assert cli.main(["signals", path, "--contig", "c1", "--min-identity", "0.995", "--platform", "ont", "--out", out]) == 0
    assert saidentity.loaded() and saidentity.size() == 2
    assert "SPLIT_DEL" in open(out).read()


# (f) load twice / another path ----------------------------------------------------------------------------------------------

def test_load_twice_is_a_noop_and_another_path_replaces(tmp_path):
    platform.set_active("ont")
    p1, _ = _split(tmp_path, MISM_Q5, supp_q=5, name="aa", fname="a.bam")
    p2, _ = _split(tmp_path, name="bb", fname="b.bam")
    n = saidentity.load(p1)
    assert n == 2 and saidentity.of("aa", "c1", 20001, "+")[0]
    saidentity._table[("zz", "c1", 1, "+")] = 0.5                        # a marker: a second load must not rebuild
    saidentity.load(p1)
    assert saidentity.of("zz", "c1", 1, "+") == (True, 0.5)
    saidentity.load(p2)
    assert not saidentity.of("aa", "c1", 20001, "+")[0] and saidentity.of("bb", "c1", 20001, "+")[0]
    assert not saidentity.of("zz", "c1", 1, "+")[0]


def test_contigs_load_finds_partners_on_other_contigs(tmp_path):
    platform.set_active("ont")
    pq = [30] * (2 * HALF)
    prim = _rec("rx", f"{HALF}M{HALF}S", 1000, pq, sa=f"c2,5001,+,{HALF}S{HALF}M,60,0;")
    sup = _rec("rx", f"{HALF}S{HALF}M", 5000, pq, flag=2048, ref=1, sa=f"c1,1001,+,{HALF}M{HALF}S,60,0;")
    path = str(tmp_path / "x.bam")
    with pysam.AlignmentFile(path, "wb", header=HEADER) as out:
        out.write(prim)
        out.write(sup)
    pysam.index(path)
    saidentity.load(path, ["c1"])
    assert saidentity.of("rx", "c1", 1001, "+")[0]
    assert saidentity.of("rx", "c2", 5001, "+") == (True, 1.0)


# (g) M148 consistency ---------------------------------------------------------------------------------------------------------

def test_the_entry_equals_the_confident_identity_the_record_is_judged_at(tmp_path):
    platform.set_active("ont")
    for mism, q in ((MISM_Q5, 5), (MISM_Q30, 30)):
        path, _ = _split(tmp_path, mism, supp_q=q, fname=f"m{q}.bam")
        prim = _prim_of(path)
        sup = _prim_of(path, True)
        signals.load_sa_identities(path)
        entry = _sa_evidence_identities(prim, prim.get_tag("SA"), _sa_identities(prim.get_tag("SA")))[0]
        assert entry == confident_identity(sup)
        for cut in (0.95, 0.98, 0.995):
            assert signals.identity_ok(entry, cut) == alignment_defines_junction(sup, cut)
        saidentity.clear()
