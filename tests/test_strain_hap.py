"""bench/strain_hap.py: strain_explained by haplotype (strain_v1 round 2, Step 1b) on synthetic host / relative pairs.

The relative = the host with 0.3 % substitutions, an 8 kb deletion, a 1.5 kb novel insertion and a 6 kb inversion; the
relative's assembly is aligned to the host with minimap2 asm10 (as bench/summarize_strain.relative_diffs caches it), and
records are judged the way summarize_strain does: a record the relative carries at the locus is explained, a record of
the wrong size / wrong sequence / at an unchanged locus is not, a record whose anchored flank lies inside the relative's
deletion has no locus there (the L4 shape of SD_strain_v1_reading_unexplained.md), a relative lacking the contig anchors
nothing."""
import os
import random
import shutil
import subprocess
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "bench"))
import strain_hap as sh  # noqa: E402

pytestmark = pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not on PATH")

RC = str.maketrans("ACGT", "TGCA")
DEL = (20000, 28000)        # 0-based half-open host interval the relative lacks
INS_AT = 40000              # the relative's novel insert follows host base 40000 (1-based)
INV = (45000, 51000)        # 0-based half-open host interval the relative carries inverted


def _rand(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mut(seq, rate, seed):
    rng = random.Random(seed)
    out = list(seq)
    for i in range(len(out)):
        if rng.random() < rate:
            out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


def _rc(s):
    return s.translate(RC)[::-1]


@pytest.fixture(scope="module")
def pair(tmp_path_factory):
    d = tmp_path_factory.mktemp("hap")
    host = _rand(60000, 1)
    insert = _rand(1500, 2)
    rel = _mut(host, 0.003, 3)
    rel = rel[:INV[0]] + _rc(rel[INV[0]:INV[1]]) + rel[INV[1]:]
    rel = rel[:INS_AT] + insert + rel[INS_AT:]
    rel = rel[:DEL[0]] + rel[DEL[1]:]
    hp, rp = d / "host.fa", d / "rel.fa"
    hp.write_text(">host_win\n" + host + "\n"); rp.write_text(">rel_1_C\n" + rel + "\n")
    for p in (hp, rp):
        subprocess.run(["samtools", "faidx", str(p)], check=True)
    paf = d / "rel.asm10.paf"
    with open(paf, "w") as fh:
        subprocess.run(["minimap2", "-cx", "asm10", "--cs", str(hp), str(rp)], stdout=fh, stderr=subprocess.DEVNULL, check=True)
    locus = sh.RelativeLocus("rel1", str(rp), [(str(paf), True)])
    return dict(host=host, insert=insert, rel=rel, locus=locus, dir=d)


def _rec(svtype, pos, end, alt="N", inslen=0, svlen=0, one_sided="", lower_bound=False, idm="0.998"):
    return dict(id="r1", contig="host_win", pos=pos, end=end, ref="N", alt=alt, filter="PASS", svtype=svtype, svlen=svlen,
                inslen=inslen, support=5, support_l="", support_r="", spanning=3, af=0.5, id_median=idm, id_min=idm,
                lower_bound=lower_bound, status="", closure="", alt_contigs="", site_alleles="", depth_ratio="",
                one_sided=one_sided, reads=[], info={})


def _judge(pair, r, tails=None):
    return sh.explained_by_haplotype(r, pair["host"], tails or {}, {"rel1": pair["locus"]})


def test_the_relatives_deletion_is_explained_and_a_wrong_size_is_not(pair):
    ok = _judge(pair, _rec("DEL", DEL[0], DEL[1], svlen=-(DEL[1] - DEL[0])))
    assert ok["explained"] and ok["explained_rel"] == "rel1" and "ok" in ok["note"]
    assert ok["hap_ed"] <= ok["flank_ed"] + 40
    wrong = _judge(pair, _rec("DEL", DEL[0], DEL[0] + 3000, svlen=-3000))
    assert not wrong["explained"] and "event>budget" in wrong["note"]


def test_a_deletion_where_the_relative_equals_the_host_is_unexplained(pair):
    r = _judge(pair, _rec("DEL", 10000, 11000, svlen=-1000))
    assert not r["explained"] and ("event>budget" in r["note"] or "relative_equals_reference" in r["note"])


def test_the_relatives_insertion_is_explained_by_sequence_not_by_position(pair):
    host, ins = pair["host"], pair["insert"]
    good = _judge(pair, _rec("INS", INS_AT, INS_AT, alt=host[INS_AT - 1] + ins, inslen=len(ins), svlen=len(ins)))
    assert good["explained"]
    junk = _judge(pair, _rec("INS", INS_AT, INS_AT, alt=host[INS_AT - 1] + _rand(len(ins), 9), inslen=len(ins), svlen=len(ins)))
    assert not junk["explained"] and "event>budget" in junk["note"]
    # a competitor's symbolic insertion has no haplotype: the caller falls back to proximity
    sym = _judge(pair, _rec("INS", INS_AT, INS_AT, alt="<INS>", inslen=len(ins), svlen=len(ins)))
    assert sym["n_haps"] == 0 and sym["note"] == "no_haplotype"


def test_one_sided_views_of_the_insertion_from_either_side(pair):
    host, ins = pair["host"], pair["insert"]
    right = _judge(pair, _rec("BND", INS_AT, INS_AT, alt=host[INS_AT - 1] + ins[:800] + ".", one_sided="R"))
    assert right["explained"], right["note"]
    left = _judge(pair, _rec("BND", INS_AT + 1, INS_AT + 1, alt="." + ins[-800:] + host[INS_AT], one_sided="L"))
    assert left["explained"], left["note"]
    junk = _judge(pair, _rec("BND", INS_AT, INS_AT, alt=host[INS_AT - 1] + _rand(800, 11) + ".", one_sided="R"))
    assert not junk["explained"]
    # a LOWER_BOUND insertion whose R tail is the relative's insert (finddel extend's PARTIAL FASTA)
    tails = {(INS_AT, INS_AT, "R"): ins[:900]}
    lb = _judge(pair, _rec("INS", INS_AT, INS_AT, alt="<INS>", inslen=900, svlen=900, lower_bound=True), tails)
    assert lb["explained"] and lb["n_haps"] == 1


def test_a_flank_inside_the_relatives_deletion_has_no_locus(pair):
    """The L4 shape: a one-sided record whose anchored flank lies entirely inside the relative's 8 kb deletion. The one
    long alignment spans the flank as a D operation, so the host base has no relative counterpart: unexplained with the
    reason named, whatever the tail says."""
    host = pair["host"]
    bp = DEL[0] + 6000                                             # flank bp-4999..bp lies inside [20000, 28000)
    r = _judge(pair, _rec("BND", bp, bp, alt=host[bp - 1] + pair["rel"][5000:5800] + ".", one_sided="R"))
    assert not r["explained"] and "flank_not_carried" in r["note"]


def test_the_inversion_is_explained(pair):
    r = _judge(pair, _rec("INV", INV[0] + 1, INV[1], alt="<INV>", svlen=INV[1] - INV[0]))
    assert r["explained"], r["note"]
    not_inv = _judge(pair, _rec("INV", 5001, 11000, alt="<INV>", svlen=6000))
    assert not not_inv["explained"]


def test_a_relative_without_the_contig_anchors_nothing(pair, tmp_path):
    other = tmp_path / "other.fa"
    other.write_text(">x\n" + _rand(5000, 7) + "\n")
    subprocess.run(["samtools", "faidx", str(other)], check=True)
    (tmp_path / "empty.paf").write_text("")
    loc = sh.RelativeLocus("rel2", str(other), [(str(tmp_path / "empty.paf"), True)])
    r = sh.explained_by_haplotype(_rec("DEL", DEL[0], DEL[1], svlen=-8000), pair["host"], {}, {"rel2": loc})
    assert not r["explained"] and "flank_not_carried" in r["note"]


def test_locate_takes_the_longest_covering_alignment_and_reports_deletions(pair):
    loc = pair["locus"]
    a, q = loc.locate("host_win", 10000)
    assert a is not None and q is not None and a.host == "host_win"
    a2, q2 = loc.locate("host_win", DEL[0] + 4000)
    assert a2 is not None and q2 is None                            # inside the deletion: spanned as a D operation
    assert loc.locate("nope", 5)[0] is None


def test_junction_material_below_the_record_resolution_is_the_same_event(tmp_path):
    """sau DEL_2 54884-56832: the relative replaced the deleted IS copy by 37 bp of its own, which a DEL record never
    carries (the pipeline's minimum event size is 50 bp): still the relative's version of the record. 300 bp of other
    sequence in its place is another event."""
    host = _rand(40000, 21)
    for n, expect in ((30, True), (300, False)):
        rel = _mut(host, 0.002, 22)
        rel = rel[:15000] + _rand(n, 23 + n) + rel[19000:]           # the host's 15000-19000 replaced by n novel bases
        hp, rp = tmp_path / f"h{n}.fa", tmp_path / f"r{n}.fa"
        hp.write_text(">host_win\n" + host + "\n"); rp.write_text(">rel_1_C\n" + rel + "\n")
        for p in (hp, rp):
            subprocess.run(["samtools", "faidx", str(p)], check=True)
        paf = tmp_path / f"r{n}.paf"
        with open(paf, "w") as fh:
            subprocess.run(["minimap2", "-cx", "asm10", "--cs", str(hp), str(rp)], stdout=fh, stderr=subprocess.DEVNULL, check=True)
        loc = sh.RelativeLocus("rel1", str(rp), [(str(paf), True)])
        r = sh.explained_by_haplotype(_rec("DEL", 15000, 19000, svlen=-4000), host, {}, {"rel1": loc})
        assert r["explained"] == expect, (n, r["note"])


def test_edit_is_edlib_exactly_with_a_doubled_band_and_one_alignment_per_pair(monkeypatch):
    """_edit answers what a single edlib call with the full k answers (distance when <= k, else -1), but starts from a
    narrow band and aligns a pair once (the whole-window readings pass k larger than the sequences)."""
    import edlib
    rnd = random.Random(7)
    a = "".join(rnd.choice("ACGT") for _ in range(30000))
    b = list(a)
    for i in range(0, 30000, 40):               # ~750 substitutions
        b[i] = "A" if b[i] != "A" else "C"
    b = "".join(b[:15000]) + a[15040:]          # + a 40 bp deletion
    ref = edlib.align(a, b, mode="NW", task="distance")["editDistance"]
    assert ref > 300                                       # beyond the first band (256), so the band doubles
    calls = []
    real = edlib.align

    def spy(q, t, **kw):
        calls.append(kw["k"]); return real(q, t, **kw)
    monkeypatch.setattr(edlib, "align", spy)
    sh._EDIT_CACHE.clear()
    assert sh._edit(a, b, "NW", 10 * len(a)) == ref                       # k far above the sequences
    assert max(calls) < len(a) and len(calls) >= 1                        # the band never had to be the whole matrix
    assert sh._edit(a, b, "NW", ref) == ref and sh._edit(a, b, "NW", ref - 1) == -1
    assert sh._edit(a, b, "NW", 20) == -1
    assert sh._edit(a, a, "NW", 5) == 0
    big_a, big_b = a * 4, b * 4                                           # above the cache threshold: one alignment per pair
    sh._EDIT_CACHE.clear(); calls.clear()
    r1 = sh._edit(big_a, big_b, "NW", 10 * len(big_a)); n = len(calls)
    assert sh._edit(big_a, big_b, "NW", 10 * len(big_a)) == r1 and len(calls) == n
