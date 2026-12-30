"""finddel/haplotype.py: a read-reconstructed haplotype described against the reference by one convention.

One synthetic 200 kb contig: a 1,500 bp element with three copies (a repeat: a copy names no position), a diverged
tandem array (ten 64 bp units at ~5 % divergence, M68's VNTR shape), everything else random. Each test builds the
haplotype string of one architecture, describes it and reads the events."""
import os
import random
import subprocess
import zlib

import pysam
import pytest

from finddel.haplotype import (canonical_insertion, consensus_at, describe, events_from_path, read_windows,
                              revcomp)
from finddel.pair import RefIndex

ARRAY_AT = 140000          # 0-based start of the array
UNIT = 64
COPIES = 10
IS_AT = (20000, 90000, 160000)


def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _novel(n, rng, not_first=None, not_last=None):
    """n random bases whose first base differs from `not_first` and whose last from `not_last`: the reference bases a
    junction would otherwise absorb (an insertion ending with the left flank's last base left-aligns by one; a
    replacement starting with the first replaced base keeps that base as flank). A test asserting an EXACT junction
    draws its material this way, like the TSD test does by hand; a test tolerating the slide (_near) draws plainly."""
    out = list(_rand(n, rng))
    while not_first is not None and out[0] == not_first:
        out[0] = rng.choice("ACGT")
    while not_last is not None and out[-1] == not_last:
        out[-1] = rng.choice("ACGT")
    return "".join(out)


def _mutate(s, rate, rng):
    out = list(s)
    for i in range(len(out)):
        if rng.random() < rate:
            out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


@pytest.fixture(scope="module")
def R(tmp_path_factory):
    d = tmp_path_factory.mktemp("hap")
    rng = random.Random(11)
    elem = _rand(1500, rng)
    unit = _rand(UNIT, rng)
    ref = list(_rand(200000, rng))
    for p in IS_AT:
        ref[p:p + 1500] = elem
    arr = "".join(_mutate(unit, 0.05, rng) for _ in range(COPIES))
    ref[ARRAY_AT:ARRAY_AT + len(arr)] = arr
    ref = "".join(ref)
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    ri = RefIndex(str(d / "ref.fa"))
    return dict(dir=d, ref=ref, elem=elem, unit=unit, ri=ri, fetch=lambda c, s, e: ref[s:e])


@pytest.fixture
def rng(request):
    """One seeded stream PER TEST (the seed is the test's own name), never shared: a stream shared through the
    module fixture gave each test whatever the tests before it on the same xdist worker had left (260 of the 1,024
    orderings of the ten tests drawing before the self-reentry test moved its junction by 1-2 bp, 2026-10-14).
    Renaming a test changes its draws; a test asserting an exact junction draws with _novel."""
    return random.Random(zlib.crc32(request.node.name.encode()))


def _desc(R, seq, lo, hi, er=None, el=None):
    return describe(seq, "c1", R["ri"], lo, hi, expect_r=er, expect_l=el)


def _events(R, seq, lo, hi, er=None, el=None):
    p = _desc(R, seq, lo, hi, er, el)
    return p, events_from_path(p, R["fetch"])


def _near(ev, typ, start, end=None, tol=2):
    """The aligner places a junction within a base or two of the truth when a flank's end base happens to equal the
    material's; the haplotype is the same and the canonical placement decides later."""
    return ev.type == typ and abs(ev.start - start) <= tol and (end is None or abs(ev.end - end) <= tol)


def _flanks(ref, a, b):
    """2 kb of host before 1-based base a (inclusive) and 2 kb from 1-based base b on."""
    return ref[a - 2000:a], ref[b - 1:b - 1 + 2000]


# ----------------------------------------------------------------------------------------------------- simple events
def test_a_deletion_is_one_departure_without_material(R):
    ref = R["ref"]
    hap = ref[:50000] + ref[53000:56000]
    p, ev = _events(R, hap, 50000, 53001, 50000, 53001)
    assert p.anchoring == "two_sided" and p.left == "host" and p.right == "host"
    assert [(e.type, e.start, e.end) for e in ev] == [("DEL", 50001, 53000)]


def test_a_novel_insertion_is_one_departure_without_a_gap(R, rng):
    ref = R["ref"]
    nov = _novel(1000, rng, not_first=ref[50000], not_last=ref[49999])
    l, r = _flanks(ref, 50000, 50001)
    p, ev = _events(R, l + nov + r, 50000, 50001, 50000, 50001)
    assert [(e.type, e.start, e.end, e.ins_size) for e in ev] == [("INS", 50000, 50000, 1000)]
    assert ev[0].alt == nov and not ev[0].host_derived and ev[0].homlen == 0


def test_a_replacement_is_a_gap_with_novel_material(R, rng):
    ref = R["ref"]
    nov = _novel(800, rng, not_first=ref[50000], not_last=ref[51999])
    l, r = _flanks(ref, 50000, 52001)
    p, ev = _events(R, l + nov + r, 50000, 52001, 50000, 52001)
    assert [(e.type, e.start, e.end, e.ins_size) for e in ev] == [("REP", 50001, 52000, 800)]
    assert ev[0].alt == nov


def test_an_inverted_segment_in_place_is_an_inversion(R):
    ref = R["ref"]
    l, r = _flanks(ref, 50000, 53001)
    hap = l + revcomp(ref[50000:53000]) + r
    p, ev = _events(R, hap, 50000, 53001, 50000, 53001)
    assert [(e.type, e.start, e.end) for e in ev] == [("INV", 50001, 53000)]


def test_an_inverted_block_with_a_forward_remainder_is_not_an_inversion(R):
    # M33: [109 bp of forward reference from elsewhere][rc of most of the interval] replaces the interval: a compound
    # host-derived replacement, not a pure inversion (the first version called it one at 90 % minus-strand coverage)
    ref = R["ref"]
    l, r = _flanks(ref, 50000, 53001)
    hap = l + ref[48000:48109] + revcomp(ref[50109:53000]) + r
    p, ev = _events(R, hap, 50000, 53001, 50000, 53001)
    assert len(ev) == 1 and ev[0].type == "REP" and ev[0].host_derived and ev[0].type != "INV"


def test_a_copy_of_the_adjacent_reference_is_a_tandem_duplication(R):
    ref = R["ref"]
    l, r = _flanks(ref, 50000, 50001)
    hap = l + ref[49000:50000] + r
    p, ev = _events(R, hap, 50000, 50001, 50000, 50001)
    assert [(e.type, e.start, e.end) for e in ev] == [("DUP", 49001, 50000)]


def test_a_read_entering_a_duplication_inside_its_first_copy_still_reads_a_duplication(R):
    """stress_circle s1 569470 (2026-10-06): a 4,273 bp tandem duplication whose reads hold 2.8 kb of the first copy,
    then the whole second copy, then the host. [..a][C..a][a+1..] is the duplication's haplotype whatever share of the
    first copy the read holds; until 2026-10-06 the first anchor had to cover the copy and the read wrote "INS at a of
    host C..a", which canonical placement then slid into the unit."""
    ref = R["ref"]
    hap = ref[48200:50000] + ref[46000:50000] + ref[50000:52000]
    p, ev = _events(R, hap, 50000, 50001, 50000, 50001)
    assert [(e.type, e.start, e.end) for e in ev] == [("DUP", 46001, 50000)], (p.to_string(), ev)


def test_material_that_continues_a_host_block_in_place_is_no_material(R):
    """A deletion whose far junction lies 95 bp before an element copy: the molecule is ref[..a] + ref[b..]. minimap2
    may leave the right chain's start unextended (seeds in a two-copy element are ambiguous): in cpr / near /
    prophage s3 401514 the copy was then placed at another copy and the 95 bases before it were novel, a REP 1,118 bp
    beside the same reads' DEL. The pieces as the aligner left them are joined; describe gives the deletion."""
    from finddel.haplotype import Piece, _host_continuations
    ref = R["ref"]
    a, b = 60000, IS_AT[1] - 94               # 1-based: last base kept, first base after the deletion
    hap = ref[a - 2000:a] + ref[b - 1:b - 1 + 3000]
    for er, el in ((a, b), (a, IS_AT[1] + 1501), (None, None)):
        p, ev = _events(R, hap, a, b, er, el)
        assert p.anchoring == "two_sided" and len(ev) == 1 and _near(ev[0], "DEL", a + 1, b - 1), (er, el, p.to_string())
    other = IS_AT[0]                          # the element's other copy, where the aligner may place the material's copy
    pcs = [Piece("ref", 0, 2000, "c1", a - 1999, a, 1, True, identity=0.998),
           Piece("novel", 2000, 2095),
           Piece("ref", 2095, 3595, "c1", other + 1, other + 1500, 1, False, identity=1.0),
           Piece("ref", 3595, 5000, "c1", IS_AT[1] + 1501, IS_AT[1] + 2905, 1, True, identity=0.998)]
    out = _host_continuations(pcs, hap, "c1", R["ri"])
    assert [(x.kind, x.q_st, x.q_en, x.r_st, x.r_en) for x in out] == [("ref", 0, 2000, a - 1999, a), ("ref", 2000, 5000, b, IS_AT[1] + 2905)]
    # a copy of the bases before the junction is a tandem duplication's material, never the host: unchanged
    dup = ref[a - 2000:a] + ref[a - 300:a] + ref[a:a + 2000]
    pcs = [Piece("ref", 0, 2000, "c1", a - 1999, a, 1, True, identity=0.998), Piece("novel", 2000, 2300),
           Piece("ref", 2300, 4300, "c1", a + 1, a + 2000, 1, True, identity=0.998)]
    assert len(_host_continuations(pcs, dup, "c1", R["ri"])) == 3


def test_a_piece_from_inside_the_interval_is_not_a_duplication(R):
    ref = R["ref"]
    l, r = _flanks(ref, 50000, 50001)
    hap = l + ref[48000:49000] + r
    p, ev = _events(R, hap, 50000, 50001, 50000, 50001)
    assert [(e.type, e.start, e.host_derived, e.source) for e in ev] == [("INS", 50000, True, "c1:48001-49000:+")]


# ----------------------------------------------------------------------------------------------------- host blocks
def test_h1_a_far_host_copy_is_a_host_derived_insertion(R):
    ref = R["ref"]
    l, r = _flanks(ref, 150000, 150001)
    hap = l + ref[30000:31500] + r
    p, ev = _events(R, hap, 150000, 150001, 150000, 150001)
    assert len(ev) == 1 and _near(ev[0], "INS", 150000) and ev[0].host_derived and ev[0].source.startswith("c1:3000")
    assert ev[0].extras == (0, 0) and abs(ev[0].ins_size - 1500) <= 2


def test_h2_novel_is_copy_block_is_one_insertion_with_the_whole_material(R, rng):
    ref, elem = R["ref"], R["elem"]
    nov = _rand(800, rng)
    l, r = _flanks(ref, 150000, 150001)
    hap = l + nov + elem + ref[30000:40000] + r
    p, ev = _events(R, hap, 150000, 150001, 150000, 150001)
    assert len(ev) == 1 and ev[0].type == "INS" and ev[0].host_derived
    assert ev[0].source.startswith("c1:3000") and ev[0].source.endswith(":+") and abs(ev[0].extras[0] - 2300) <= 2
    assert ev[0].extras[1] <= 2 and len(ev[0].repeat_copies) == 1 and abs(ev[0].repeat_copies[0] - 1500) <= 2
    assert abs(ev[0].ins_size - len(nov + elem + ref[30000:40000])) <= 2


def test_h3_block_then_novel_is_one_insertion(R, rng):
    ref = R["ref"]
    nov = _novel(1200, rng, not_first=ref[40000])     # a novel start equal to ref[40000..] would extend the block
    l, r = _flanks(ref, 150000, 150001)
    hap = l + ref[30000:40000] + nov + r
    p, ev = _events(R, hap, 150000, 150001, 150000, 150001)
    assert len(ev) == 1 and ev[0].type == "INS" and ev[0].source.startswith("c1:3000") and ev[0].extras[0] <= 2 and abs(ev[0].extras[1] - 1200) <= 2


def test_h5_block_then_novel_right_after_the_block_stays_at_its_junction(R, rng):
    # hostblock_s1 69564: [block][novel] inserted right after the block. The ALT's suffix is novel, so no shift
    ref = R["ref"]
    nov = _rand(600, rng)
    l, r = _flanks(ref, 150000, 150001)
    hap = l + ref[149000:150000] + nov + r
    p, ev = _events(R, hap, 150000, 150001, 150000, 150001)
    assert len(ev) == 1 and _near(ev[0], "INS", 150000) and ev[0].host_derived
    assert abs(ev[0].ins_size - 1600) <= 2
    pos, alt, exact = canonical_insertion(R["fetch"], "c1", ev[0].start, ev[0].alt)
    assert abs(pos - 150000) <= 2 and exact <= 2 and sorted(alt) == sorted(ev[0].alt)


def test_an_expansion_of_a_diverged_array_stays_at_its_reads_placement_m195(R):
    # M68's case: three more (diverged) units after the seventh of ten; the exact shift is 0 (no unit is an exact
    # copy of its neighbour). Until 2026-11-06 M68's 0.8 band walked it to the array's start, a molecule that differs
    # from the reads' by the units' own divergence (M195: 45 of 81 imprecise insertions of the isolate-pair grid).
    # The array is context (TANDEM_REPEAT), the placement is the reads'.
    unit = R["unit"]
    rng = random.Random(3)
    extra = "".join(_mutate(unit, 0.05, rng) for _ in range(3))
    pos0 = ARRAY_AT + 7 * UNIT                                    # 1-based base before the insertion
    pos, alt, exact = canonical_insertion(R["fetch"], "c1", pos0, extra)
    assert exact <= 3 and pos == pos0 - exact
    assert sorted(alt) == sorted(extra)                            # a rotation of the reads' own bases


def test_an_expansion_of_an_exact_array_moves_to_the_arrays_start_exactly(R):
    # the same molecule written leftmost: inserting exact copies of the three units right before the point after
    # the seventh unit equals inserting them after the fourth, so the exact suffix walks those three units and stops
    # at the diverged ones before them (R's units are 5 % apart)
    ref = R["ref"]
    pos0 = ARRAY_AT + 7 * UNIT
    extra = ref[ARRAY_AT + 4 * UNIT:ARRAY_AT + 7 * UNIT]          # the three units right before the insertion point
    pos, alt, exact = canonical_insertion(R["fetch"], "c1", pos0, extra)
    assert 3 * UNIT <= exact < 4 * UNIT and pos == pos0 - exact
    assert ref[:pos] + alt + ref[pos:] == ref[:pos0] + extra + ref[pos0:]   # the same molecule


def test_m195_one_more_unit_of_a_0_85_array_stays_where_every_read_puts_it():
    """iso_pair_v1 sau SRR19519931 > SRR19519871 af0.3 s1 INS_8 (tests/fixtures/m195_sau_ins8.fa): a 1,010 bp
    insertion (49 novel + one more copy of a 506 bp unit at 0.85 + 1) that all five reads place at 561117 (window
    base 1001). M68's band found the ALT's last 60 bases at >= 0.8 against the host before the point four times and
    wrote the record 240 bp left: a haplotype with 47 substitutions against the relative where the reads' has 1
    (the array's units differ at 23 of the 240 bases). The exact suffix is 0: the record stays."""
    import pysam
    fx = pysam.FastaFile(os.path.join(os.path.dirname(__file__), "fixtures", "m195_sau_ins8.fa"))
    host, ins = fx.fetch("host"), fx.fetch("insert")
    fetch = lambda c, s, e: host[max(s, 0):e]
    pos, alt, exact = canonical_insertion(fetch, "host", 1001, ins)
    assert (pos, exact, alt) == (1001, 0, ins)


def test_h6_a_walk_anchored_in_host_at_neither_end_is_foreign(R, rng):
    ref = R["ref"]
    hap = _rand(4000, rng) + ref[60000:61500] + ref[0:1400] + _rand(3000, rng)
    p, ev = _events(R, hap, 60000, 61500)
    assert p.anchoring == "foreign" and p.left == "novel" and p.right == "novel" and ev == []
    assert any(x.kind == "ref" and x.placed and abs(x.r_st - 60001) <= 3 for x in p.pieces)


def test_a_foreign_read_sharing_a_copy_and_its_flank_is_foreign(R, rng):
    # M38: [novel][element copy][500 bp of its host flank][novel]
    ref = R["ref"]
    hap = _rand(2000, rng) + ref[IS_AT[1]:IS_AT[1] + 1500 + 500] + _rand(2000, rng)
    p, ev = _events(R, hap, IS_AT[1], IS_AT[1] + 2000)
    assert p.anchoring == "foreign" and ev == []


def test_h8_an_inverted_paste_is_a_host_derived_insertion_on_the_minus_strand(R, rng):
    ref, elem = R["ref"], R["elem"]
    nov = _rand(800, rng)
    l, r = _flanks(ref, 150000, 150001)
    mat = revcomp(nov + elem + ref[30000:40000])
    p, ev = _events(R, l + mat + r, 150000, 150001, 150000, 150001)
    assert len(ev) == 1 and _near(ev[0], "INS", 150000) and ev[0].host_derived
    assert ev[0].source.startswith("c1:3000") and ev[0].source_strand == "-" and ev[0].extras[0] <= 2 and abs(ev[0].extras[1] - 2300) <= 2
    assert abs(ev[0].ins_size - len(mat)) <= 2


def test_a_tsd_insertion_appends_the_core_and_left_aligns_over_it_exactly(R, rng):
    # 543_C INS_6's shape: body inserted after r with the 10 nt core O = ref[r-9..r] duplicated: hl O body O hr
    ref = R["ref"]
    core = ref[149990:150000]
    body = _rand(1000, rng)
    # no chance match at either junction: the first body base differs from the base after the core, the last from
    # the base before it (otherwise the leftmost placement legitimately moves by that base)
    body = ("C" if ref[150000] != "C" else "G") + body[1:-1] + ("C" if ref[149989] != "C" else "G")
    l = ref[148000:150000]
    r = ref[149990:152000]
    p, ev = _events(R, l + body + r, 150000, 149991, 150000, 149991)
    # the aligner may put the junction at either end of the core (body + O after 150000, or O + body after 149990:
    # the same haplotype); the canonical placement is the leftmost, with the core in front
    assert len(ev) == 1 and ev[0].type == "INS" and 149990 <= ev[0].start <= 150000 and ev[0].ins_size == 1010
    assert ev[0].homlen in (0, 150000 - ev[0].start)
    pos, alt, exact = canonical_insertion(R["fetch"], "c1", ev[0].start, ev[0].alt)
    assert pos == 149990 and alt == core + body and exact == ev[0].start - 149990


def test_the_overlap_bases_of_an_insertion_are_the_reads_own_m195(R):
    """M195, part 2 (iso_pair_v1 eco E0039 218 bp / kpn E0019 166 / E0020 216 / sau E0014 70): the relative carries
    [host ..a][material][X2][a+1 ..] where X2 is ITS copy of the host's last 200 bases before a, diverged at 6 sites.
    The aligner anchors B from X2 (the anchors overlap by 200: junction homology), and the insertion at a is
    material + X2 as the read spells it. Until 2026-11-06 the reference's copy was appended instead, the written
    molecule lost the 6 sites every read carries, and the canonical placement found a 200 bp "exact" suffix no read
    has and wrote the record 200 bp left of every read."""
    ref = R["ref"]
    p, h = 150000, 200
    rng = random.Random(195)
    core = ref[p - h:p]
    x2 = list(core)
    for i in (17, 59, 88, 121, 150, 183):
        x2[i] = "ACGT"[("ACGT".index(x2[i]) + 1) % 4]
    x2 = "".join(x2)
    body = _rand(1000, rng)
    body = ("C" if ref[p] != "C" else "G") + body[1:-1] + ("C" if ref[p - 1] != "C" else "G")
    l, r = ref[148000:p], ref[p:152000]
    pp, ev = _events(R, l + body + x2 + r, p, p, p, p)
    # the aligner may stop A a few bases early where X2's tail equals the core's (16 bases after the last site here):
    # an equivalent description; the molecule it spells must be the read's, not the reference's core
    assert len(ev) == 1 and ev[0].type == "INS" and p - 20 <= ev[0].start <= p, [str(e) for e in ev]
    e = ev[0]
    assert ref[148000:e.start] + e.alt.upper() + ref[e.start:152000] == l + body + x2 + r, (e.homlen, e.alt[-60:], x2[-60:])
    pos, alt, exact = canonical_insertion(R["fetch"], "c1", e.start, e.alt)
    assert exact < 20 and p - 20 <= pos <= p                          # no exact window through the diverged copy
    assert ref[148000:pos] + alt + ref[pos:152000] == l + body + x2 + r


def test_overlap_bases_are_cut_where_the_overlaps_alignment_ends():
    from finddel.haplotype import _overlap_bases
    rng = random.Random(7)
    ov = _rand(100, rng); tail = _rand(50, rng)
    assert _overlap_bases(ov + tail, 0, ov) == ov                                # exact copy: the reference's spelling
    x2 = ov[:40] + ("A" if ov[40] != "A" else "C") + ov[41:]
    assert _overlap_bases("NNN" + x2 + tail, 3, ov) == x2                       # the read's copy, one substitution
    x2i = ov[:40] + ov[41:]                                                     # a 1-base read deletion in the window
    assert _overlap_bases(x2i + tail, 0, ov) == x2i
    x2j = ov[:40] + "T" + ov[40:]                                               # a 1-base read insertion
    assert _overlap_bases(x2j + tail, 0, ov) == x2j
    assert _overlap_bases("", 0, ov) == ov                                      # nothing to read: the reference's


def test_a_host_copy_written_with_its_target_site_duplication_still_names_its_source_m55(R):
    # M55 (susan 1791_L 940614): a copied segment inserted with a 15 bp target-site duplication O is written
    # [host ..y][segment][O][host y-14 ..]; the duplicated bases are host anchors, not material, so the block is
    # still the whole insert's source
    ref = R["ref"]
    y, att = 150000, 15
    seg = ref[60000:61500]
    hap = ref[y - 2000:y] + seg + ref[y - att:y + 2000]
    p, ev = _events(R, hap, y, y - att + 1, y, y - att + 1)
    assert len(ev) == 1 and ev[0].type == "INS" and ev[0].host_derived, [(e.type, e.start, e.source) for e in ev]
    a, b = (int(x) for x in ev[0].source.split(":")[1].split("-"))
    assert ev[0].source.endswith(":+") and abs(a - 60001) <= 2 and abs(b - 61500) <= 2      # a chance base at a junction
    assert abs(ev[0].ins_size - (1500 + att)) <= 2


def test_a_cut_and_paste_reads_as_the_shorter_segment_moved(R):
    # S = 100001-103000 (3 kb) moved past P = 103001-109000 (6 kb): the reading moving S wins = DEL of S + INS of S after P
    ref = R["ref"]
    hap = ref[98000:100000] + ref[103000:109000] + ref[100000:103000] + ref[109000:111000]
    p, ev = _events(R, hap, 100000, 109001, 100000, 109001)
    assert len(ev) == 2 and _near(ev[0], "DEL", 100001, 103000) and _near(ev[1], "INS", 109000)
    assert ev[1].host_derived and ev[1].source.startswith("c1:1000") and abs(ev[1].ins_size - 3000) <= 2


def test_258_l_four_deletions_on_one_molecule_are_four_events(R):
    ref = R["ref"]
    hap = ref[48000:50000] + ref[50167:52000] + ref[52168:52500] + ref[52669:55000] + ref[56700:58000]
    p, ev = _events(R, hap, 50000, 56701, 50000, 56701)
    want = [("DEL", 50001, 50167), ("DEL", 52001, 52168), ("DEL", 52501, 52669), ("DEL", 55001, 56700)]
    assert len(ev) == 4 and all(_near(e, *w) for e, w in zip(ev, want))


def test_a_short_exact_block_below_the_floor_is_novel(R, rng):
    ref = R["ref"]
    l, r = _flanks(ref, 150000, 150001)
    hap = l + _novel(500, rng, not_last=ref[149999]) + ref[30000:30040] + _novel(500, rng, not_first=ref[150000]) + r
    p, ev = _events(R, hap, 150000, 150001, 150000, 150001)
    assert len(ev) == 1 and ev[0].type == "INS" and not ev[0].host_derived and ev[0].ins_size == 1040


# ----------------------------------------------------------------------------------------------------- one-sided
def test_a_one_sided_walk_into_a_far_host_block_has_a_far_anchor(R):
    ref = R["ref"]
    hap = ref[148000:150000] + ref[30000:34000]
    p, ev = _events(R, hap, 150000, 150001, 150000)
    assert p.anchoring == "one_sided_R" and p.right == "elsewhere" and p.far_anchor == ("c1", 30001, 34000, "+")
    assert ev == [] and p.jr == 150000


def test_a_one_sided_walk_whose_far_block_is_a_repeat_copy_has_none(R):
    ref, elem = R["ref"], R["elem"]
    hap = ref[148000:150000] + elem
    p, ev = _events(R, hap, 150000, 150001, 150000)
    assert p.anchoring == "one_sided_R" and p.right == "repeat" and p.far_anchor is None


def test_a_divergent_relative_block_is_no_far_anchor(R):
    ref = R["ref"]
    rng = random.Random(9)
    hap = ref[148000:150000] + _mutate(ref[30000:40000], 0.15, rng)
    p, ev = _events(R, hap, 150000, 150001, 150000)
    assert p.anchoring == "one_sided_R" and p.right == "divergent" and p.far_anchor is None


def test_a_tail_returning_collinearly_downstream_is_a_deletion_seen_from_one_side(R):
    ref = R["ref"]
    hap = ref[148000:150000] + ref[153000:156000]
    p, ev = _events(R, hap, 150000, 150001, 150000)
    assert p.anchoring == "two_sided" and [(e.type, e.start, e.end) for e in ev] == [("DEL", 150001, 153000)]


def test_a_self_reentry_is_an_insertion_seen_from_one_side(R, rng):
    ref = R["ref"]
    nov = _novel(1500, rng, not_first=ref[150000], not_last=ref[149999])
    hap = ref[148000:150000] + nov + ref[150000:151000]
    p, ev = _events(R, hap, 150000, 150001, 150000)
    assert p.anchoring == "two_sided" and [(e.type, e.start, e.ins_size) for e in ev] == [("INS", 150000, 1500)]


def test_the_reference_itself_has_no_event(R):
    ref = R["ref"]
    p, ev = _events(R, ref[148000:152000], 150000, 150001, 150000, 150001)
    assert ev == [] and p.anchoring == "two_sided"


# ----------------------------------------------------------------------------------------------------- consensus
def _mapped(d, ref_fa, reads: dict):
    (d / "reads.fa").write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", ref_fa, str(d / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(d / "reads.bam"))
    return str(d / "reads.bam")


def _err(seq, rng, n=4):
    s = list(seq)
    for _ in range(n):
        i = rng.randrange(len(s))
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def test_the_junction_consensus_joins_clip_split_and_cigar_reads_of_one_junction(R):
    # one molecule [host..150000][novel 1 kb][150001..]: reads spanning it (a CIGAR insertion), reads ending inside
    # the novel part (a clip) - all cross the R junction at 150000 and give ONE consensus = the molecule
    ref = R["ref"]
    rng = random.Random(21)
    nov = _rand(1000, rng)
    donor = ref[:150000] + nov + ref[150000:]
    reads = {}
    for k in range(8):                                   # spanning reads
        st = 150000 - 3000 - rng.randrange(2000)
        reads[f"span{k}"] = _err(donor[st:st + 8000], rng)
    for k in range(6):                                   # reads ending inside the insert (clipped at 150000)
        st = 150000 - 2500 - rng.randrange(1500)
        reads[f"clip{k}"] = _err(donor[st:150000 + 400 + rng.randrange(500)], rng)
    bam = _mapped(R["dir"], str(R["dir"] / "ref.fa"), reads)
    with pysam.AlignmentFile(bam) as fh:
        win = read_windows(fh, "c1", 150000, "R")
    assert len(win) == 14
    cons, j = consensus_at(win, min_support=2)
    assert abs(j - (150000 - min(150000 - 3000 - 1999, 150000 - 2500 - 1499))) < 4000  # the junction index is inside the consensus
    p, ev = _events(R, cons, 150000, 150001, 150000)
    assert p.anchoring == "two_sided" and len(ev) == 1 and _near(ev[0], "INS", 150000)
    assert abs(ev[0].ins_size - 1000) <= 3


def test_a_junction_half_runs_as_far_as_min_support_reads_carry_it(R):
    # a foreign molecule sharing a 4 kb stretch of host: [foreign 2 kb][host 100001-104000][foreign 3 kb], seen from its
    # L junction at 100001. Nine reads end inside the host stretch (their READS end), three reach into the second
    # foreign part. abpoa's heaviest column stopped the right half where most reads stop, inside the host, so the
    # molecule looked anchored in host (near s2 269928); the half must run as far as min_support reads carry it,
    # and the molecule is then anchored in host at neither end
    ref = R["ref"]
    rng = random.Random(31)
    f1, f2 = _rand(2000, rng), _rand(3000, rng)
    mol = f1 + ref[100000:104000] + f2
    win = {}
    for k in range(9):
        st = 2000 - 1500 - rng.randrange(400)
        win[f"short{k}"] = (_err(mol[st:2000 + 1500 + rng.randrange(800)], rng), 2000 - st)
    for k in range(3):
        st = 2000 - 1200 - rng.randrange(400)
        win[f"long{k}"] = (_err(mol[st:2000 + 4000 + 2000 + rng.randrange(800)], rng), 2000 - st)
    cons, j = consensus_at(win, min_support=2)
    assert len(cons) - j > 4000 + 1500                    # the right half reaches into the second foreign part
    p = _desc(R, cons, 100001, 100001, None, 100001)
    assert p.anchoring == "foreign"


def test_a_host_spacer_inside_a_replacements_material_is_a_deletion_beside_an_insertion(R):
    # [..a][S][I][b..]: an IS deletion and an insertion 56 bp after it on one haplotype. The 56 bp spacer S is too short
    # for the aligner to place, so the aligner's path reads as ONE replacement whose material is S + I (near s1
    # 480341); S is the reference in place between the two host blocks, so the haplotype is DEL + INS. The mirror
    # [I][S] too; a material with no in-place stretch stays a replacement
    ref = R["ref"]
    a, b = 60000, 62057                        # 1-based: last base kept, first base after the interval
    ins = _rand(1030, random.Random(41))
    l, r = _flanks(ref, a, b)
    p, ev = _events(R, l + ref[62000:62056] + ins + r, a, b, a, b)
    assert [(e.type, e.ins_size) for e in ev] == [("DEL", 0), ("INS", 1030)], (p.to_string(), ev)
    assert _near(ev[0], "DEL", 60001, 62000) and _near(ev[1], "INS", 62056) and ev[1].alt == ins
    p, ev = _events(R, l + ins + ref[60000:60084] + r, a, b, a, b)
    assert [(e.type, e.ins_size) for e in ev] == [("INS", 1030), ("DEL", 0)], (p.to_string(), ev)
    assert _near(ev[0], "INS", 60000) and _near(ev[1], "DEL", 60085, 62056)
    p, ev = _events(R, l + ins + r, a, b, a, b)
    assert [e.type for e in ev] == ["REP"]
    # a read error in the spacer's last bases (flanks at ~0.998, as a consensus of HiFi reads) is no end of it: the
    # spacer is carried to the insert, the insertion keeps its position and its 1,030 bases
    rng = random.Random(45)
    lm, rm = list(l), list(r)
    for x in (300, 900, 1500):
        lm[x] = "A" if lm[x] != "A" else "C"; rm[x] = "A" if rm[x] != "A" else "C"
    for back in (1, 4):
        sp = list(ref[62000:62056])
        sp[-back] = "A" if sp[-back] != "A" else "C"
        p, ev = _events(R, "".join(lm) + "".join(sp) + ins + "".join(rm), a, b, a, b)
        assert [(e.type, e.ins_size) for e in ev] == [("DEL", 0), ("INS", 1030)], (back, p.to_string(), ev)
        assert _near(ev[1], "INS", 62056, tol=0), (back, ev)


def test_a_reference_spacer_left_in_place_between_two_deletions_is_two_deletions(R):
    """prophage_s3 401514: DEL 401514-421513 (cell 8) and an IS deletion 421609-422637 (cells 7, 8): the cell-8
    molecule is [..401513][421514-421606][422638..]. The 93 bp spacer is too short for map-hifi to seed, it is neither
    block's in-place continuation, and the path read as ONE replacement 401514-422635 with a 93 bp insert (the record
    was mistyped, the 20 kb deletion missing). It is the reference in place between the two host blocks: two
    deletions of one haplotype."""
    ref = R["ref"]
    a, x, y, b = 60000, 70001, 70093, 75001     # 1-based: A ends at a, the spacer is x..y, B begins at b
    hap = ref[a - 2000:a] + ref[x - 1:y] + ref[b - 1:b - 1 + 3000]
    for er, el in ((a, b), (None, None)):
        p, ev = _events(R, hap, a, b, er, el)
        assert [e.type for e in ev] == ["DEL", "DEL"], (er, el, p.to_string(), ev)
        assert _near(ev[0], "DEL", a + 1, x - 1) and _near(ev[1], "DEL", y + 1, b - 1), ev


def test_a_reference_spacer_between_two_insertions_is_two_insertions(R):
    """Two insertions 60 bp apart on one haplotype: the 60 reference bases between them are the whole reference gap
    of the path and lie in place inside the material [I1][S][I2]. Inserts longer than map-hifi chains across (no
    minimizer in 10 kb) leave the 60 bases alone, too short to seed, and the path read as one replacement of the 60
    bases by I1 + S + I2."""
    ref = R["ref"]
    rng = random.Random(42)
    i1, i2 = _rand(12000, rng), _rand(11000, rng)
    a, b = 60000, 60061
    l, r = _flanks(ref, a, b)
    p, ev = _events(R, l + i1 + ref[a:b - 1] + i2 + r, a, b, a, b)
    assert [(e.type, e.ins_size) for e in ev] == [("INS", 12000), ("INS", 11000)], (p.to_string(), ev)
    assert _near(ev[0], "INS", a) and _near(ev[1], "INS", b - 1)


def test_material_not_in_order_between_the_host_blocks_stays_material(R):
    """The rule places only a stretch the reference holds strictly between the two blocks, in order and on the
    + strand, of at least the piece floor (REP_MIN): a copy of bases before the left block, an inverted copy of a
    stretch inside the gap and a 40 bp exact stretch from inside the gap (below the floor) keep the material."""
    ref = R["ref"]
    a, b = 60000, 75001
    l, r = _flanks(ref, a, b)
    rng = random.Random(44)
    for mat in (ref[50000:50093], revcomp(ref[70000:70093]), _rand(300, rng) + ref[70000:70040] + _rand(300, rng)):
        p, ev = _events(R, l + mat + r, a, b, a, b)
        assert len(ev) == 1 and ev[0].type == "REP" and abs(ev[0].ins_size - len(mat)) <= 2, (p.to_string(), ev)


def test_an_outer_repeat_copy_beyond_the_host_block_is_no_departure_from_the_host(R):
    # [IS copy][host 148001-150000][novel 3 kb]: the R junction's reads carry a second event (an element inserted
    # 2 kb before the junction in some cells) and end inside the element's copy. The molecule is anchored in host at
    # the block next to the junction; only a NOVEL end says it leaves the host (prophage s1 456702 was FOREIGN)
    ref, elem = R["ref"], R["elem"]
    nov = _rand(3000, random.Random(43))
    hap = elem[-800:] + ref[148000:150000] + nov
    p = _desc(R, hap, 150000, 150000, 150000, None)
    assert p.anchoring == "one_sided_R" and p.jr == 150000, p.to_string()
    assert hap[p.jr_q:] == nov                            # the tail starts at the junction, not after the outer copy


# ----------------------------------------------------------------------------------------------------- the allele's own junction
def _desc_at(R, seq, lo, hi, er, el, jc, side):
    return describe(seq, "c1", R["ri"], lo, hi, expect_r=er, expect_l=el, jc=jc, side=side)


def test_a_junction_is_two_sided_although_its_consensus_reaches_another_events_material(R):
    """[600 bp of another insertion's material][host 100001-103000][J][host 106001-109000]: circle_s3 257589 (34
    carriers of a 3 kb deletion, two of them long reads of cell 8 that run 6.7 kb back into the 38 kb insertion at
    250845) and hostblock_s2 70303 (29 carriers, `novel:111|ref..70303|ref 73304..`). The outermost piece is that
    insertion's material, so the path was one-sided at the deletion's FAR block, paired by distance with itself and
    lost. The junction is anchored by the host blocks beside it (jc); the material beyond is the other event's."""
    ref = R["ref"]
    nov = _rand(600, random.Random(61))
    hap = nov + ref[100000:103000] + ref[106000:109000]
    for h, jc in ((hap, 3600), (ref[100000:103000] + ref[106000:109000] + nov, 3000)):      # and its mirror
        for side in ("R", "L"):
            p = _desc_at(R, h, 103001, 106001, 103000, 106001, jc=jc, side=side)
            assert p.anchoring == "two_sided" and abs(p.jr - 103000) <= 2 and p.jl - p.jr == 3001, (side, p.to_string(), p.anchoring)
            ev = events_from_path(p, R["fetch"])
            assert len(ev) == 1 and _near(ev[0], "DEL", 103001, 106000), ev


def test_a_far_placement_beyond_the_return_is_another_event_not_the_junctions_far_anchor(R):
    """[host ..103000][J][host 110001-111300][a block placed at 30001-34000]: hostblock_s1 648029 (a 16,775 bp deletion
    whose carriers' consensus runs past its return into the H7 host-copy insertion at 666135, `...|664805-666135|
    271591-275787`): the outermost block is placed behind the junction, so the path was one-sided with that block as
    its far anchor. The return block beside the junction anchors it; the block beyond is the insertion's material.
    Likewise a compound return [host][J][host][IS copy][host] whose last block misses the group's expected junction:
    the deletion is anchored at the block beside J, and the IS, returning to host on the backbone, is the molecule's
    second (compound) event."""
    ref, elem = R["ref"], R["elem"]
    hap = ref[100000:103000] + ref[110000:111300] + ref[30000:34000]
    p = _desc_at(R, hap, 103001, 103001, 103000, None, jc=3000, side="R")
    assert p.anchoring == "two_sided" and p.jl - p.jr == 7001, (p.to_string(), p.anchoring)
    ev = events_from_path(p, R["fetch"])
    assert len(ev) == 1 and _near(ev[0], "DEL", 103001, 110000), ev
    hap = ref[100000:103000] + ref[106000:109000] + elem + ref[109000:111000]
    p = _desc_at(R, hap, 103001, 106001, 103000, 106001, jc=3000, side="R")
    assert p.anchoring == "two_sided", (p.to_string(), p.anchoring)
    ev = events_from_path(p, R["fetch"])                 # the IS returns to host on the backbone: a compound event
    assert len(ev) == 2 and _near(ev[0], "DEL", 103001, 106000) and ev[1].type == "INS" and abs(ev[1].start - 109000) <= 2, ev
    hap = ref[100000:103000] + ref[106000:109000] + elem          # ... and its own group's when the molecule ends in it
    p = _desc_at(R, hap, 103001, 106001, 103000, 106001, jc=3000, side="R")
    assert p.anchoring == "two_sided" and p.jl - p.jr == 3001, (p.to_string(), p.anchoring)
    ev = events_from_path(p, R["fetch"])
    assert len(ev) == 1 and _near(ev[0], "DEL", 103001, 106000), ev


def test_an_event_on_the_near_side_does_not_move_the_junction_or_make_it_foreign(R):
    """[host 96001-99000][IS copy][host 99001-102000][J][novel 3 kb]: circle_s3 331474 (the R carriers of a 14 kb
    insertion in cell 9 also carry the IS inserted at 328318 3 kb before it). Described against the group's
    expectation the outermost block missed the junction and the molecule was FOREIGN; without one it was one-sided at
    the IS's junction 99000, another group's breakend, and the allele was handed to that group (13 reads lost). The
    junction is the block beside J: one-sided at 102000 with the novel bases as its tail, either way."""
    ref, elem = R["ref"], R["elem"]
    nov = _rand(3000, random.Random(62))
    hap = ref[96000:99000] + elem + ref[99000:102000] + nov
    for er, el in ((102000, 102001), (102000, None), (None, None)):
        p = _desc_at(R, hap, 102001, 102001, er, el, jc=7500, side="R")
        assert p.anchoring == "one_sided_R" and abs(p.jr - 102000) <= 2, (er, el, p.to_string(), p.anchoring, p.jr)
        assert hap[p.jr_q:] == nov[p.jr - 102000:]          # the tail begins at the junction (a base or two of homology)


def test_a_placed_block_inside_the_material_is_no_anchor_of_a_junction_at_its_edge(R):
    """[host ..103000][block 30001-34000 placed elsewhere][host 103001..]: a host-derived insertion (H1, M72's shape);
    reads clipped at the block's source edge 34000 have their junction (jc) at the block's end. The host in place
    is the outer pair 103000 | 103001, the block is material: no deletion 34001-103000 from the block to the
    return, and the path reads as without jc (group() then describes it whole and finds the breakend inside)."""
    ref = R["ref"]
    hap = ref[100000:103000] + ref[30000:34000] + ref[103000:106000]
    for er, el in ((34000, None), (34000, 34001), (None, None)):
        p0 = _desc(R, hap, 34001, 34001, er, el)
        p = _desc_at(R, hap, 34001, 34001, er, el, jc=7000, side="R")
        assert (p.anchoring, p.jr, p.jl) == (p0.anchoring, p0.jr, p0.jl), (p.to_string(), p.anchoring, p0.anchoring)
        if p.anchoring == "two_sided":
            ev = events_from_path(p, R["fetch"])
            assert len(ev) == 1 and ev[0].type == "INS" and ev[0].host_derived, ev


def test_a_collinear_block_followed_by_novel_material_is_no_far_anchor_without_an_expectation(R):
    """[host ..103000][J][novel 800][block 133001-135500][novel 3 kb], no expected L junction (the breakend's own walk,
    a crossing read): the block 30 kb downstream is as well a host-derived block inside an insertion (M72's reading)
    as a replacement's return, and nothing beyond it is host. The outermost reading stands: one-sided at 103000, no
    30 kb REP (the code review's probe)."""
    ref = R["ref"]
    rng = random.Random(64)
    hap = ref[100000:103000] + _rand(800, rng) + ref[133000:135500] + _rand(3000, rng)
    p0 = _desc(R, hap, 103001, 103001, 103000, None)
    p = _desc_at(R, hap, 103001, 103001, 103000, None, jc=3000, side="R")
    assert p.anchoring == p0.anchoring == "one_sided_R" and p.jr == p0.jr and p.bounds is None, (p.to_string(), p.anchoring)
    # nor when a block placed elsewhere follows it: host beyond a block makes it a return only right at the junction
    hap = ref[100000:103000] + _rand(800, rng) + ref[133000:135500] + _rand(500, rng) + ref[30000:33000]
    p0 = _desc(R, hap, 103001, 103001, 103000, None)
    p = _desc_at(R, hap, 103001, 103001, 103000, None, jc=3000, side="R")
    assert (p.anchoring, p.jr, p.jl, p.bounds) == (p0.anchoring, p0.jr, p0.jl, None), (p.to_string(), p.anchoring)


def test_a_junction_landing_in_host_behind_it_is_one_sided_at_its_own_block(R):
    """[novel 500][host 100001-100800][J][block 60001-63000 placed behind]: the far side lands in host right at the
    junction (an adjacency), the near side's novel bases are another event's material. One-sided at 100800 with
    the block as its far anchor - not one-sided at the block's start (the outermost reading)."""
    ref = R["ref"]
    hap = _rand(500, random.Random(65)) + ref[100000:100800] + ref[60000:63000]
    p = _desc_at(R, hap, 100801, 100801, 100800, None, jc=1300, side="R")
    assert p.anchoring == "one_sided_R" and abs(p.jr - 100800) <= 2 and p.far_anchor is not None, (p.to_string(), p.anchoring)
    assert abs(p.far_anchor[1] - 60001) <= 2


def test_two_host_blocks_between_novel_ends_stay_foreign(R):
    """[novel][host 100001-101200][novel 300][host 101501-104000][J][novel]: a relative sharing two stretches of host
    across a divergent gap (M38 / M59's geometry, near s1 150757) - the molecule is host at neither END, so the
    junction anchors nothing new (the code review's probe)."""
    ref = R["ref"]
    rng = random.Random(66)
    hap = _rand(1500, rng) + ref[100000:101200] + _rand(300, rng) + ref[101500:104000] + _rand(2500, rng)
    p = _desc_at(R, hap, 104001, 104001, 104000, None, jc=5500, side="R")
    assert p.anchoring == _desc(R, hap, 104001, 104001, 104000, None).anchoring == "foreign", (p.to_string(), p.anchoring)


def test_a_single_host_block_between_novel_ends_stays_foreign(R):
    """[novel][host 100001-103000][J][novel]: a foreign genome sharing a stretch of host (M38 / M59) and an insertion
    seen from both sides inside another event's material read alike from one consensus; with no host beyond the
    block on either side the junction anchors nothing and the molecule stays FOREIGN (cis_views decides)."""
    ref = R["ref"]
    rng = random.Random(63)
    hap = _rand(2000, rng) + ref[100000:103000] + _rand(2000, rng)
    p = _desc_at(R, hap, 103001, 103001, 103000, None, jc=5000, side="R")
    assert p.anchoring == "foreign", (p.to_string(), p.anchoring)


def _hand_path(R, parts, left="host", right="host"):
    """A Path built piece by piece: parts = [("ref", 1-based r_st, r_en) | ("novel", seq)], every ref piece placed on
    c1's + strand (describe's chain ends are the aligner's; these tests fix them)."""
    from finddel.haplotype import Path, Piece
    ref, seq, pcs = R["ref"], "", []
    for p in parts:
        s = ref[p[1] - 1:p[2]] if p[0] == "ref" else p[1]
        pcs.append(Piece("ref", len(seq), len(seq) + len(s), "c1", p[1], p[2], 1, True, identity=1.0, mapq=60)
                   if p[0] == "ref" else Piece("novel", len(seq), len(seq) + len(s)))
        seq += s
    hosts = [k for k, p in enumerate(pcs) if p.kind == "ref"]
    f, l = pcs[hosts[0]], pcs[hosts[-1]]
    return Path(seq, "c1", pcs, left=left, right=right, jr=f.r_en, jl=l.r_st, anchoring="two_sided", jr_q=f.q_en, jl_q=l.q_st)


def test_skipped_bases_split_between_the_materials_two_ends_are_homology(R):
    """hostblock_s3 536913 (2026-10-06): an IS inserted between C (536913) and G (536914), read by the L junction's
    consensus as [..536912][C IS G][536915..]: the two skipped bases are the material's own first and last base, so
    the departure is an insertion of the IS, not a 2 bp replacement (which the R junction's INS of the same molecule
    did not match, and the graph kept the REP)."""
    ref = R["ref"]
    X = _rand(1500, random.Random(67))
    a = 120000                                            # 1-based last base of the left anchor
    while ref[a + 1] == X[0] or ref[a] == X[-1]:          # neither end alone holds both skipped bases
        a += 1
    sk = ref[a:a + 2]                                     # 1-based a+1, a+2: skipped by both anchors
    p = _hand_path(R, [("ref", a - 1999, a), ("novel", sk[0] + X + sk[1]), ("ref", a + 3, a + 2002)])
    ev = events_from_path(p, R["fetch"])
    assert len(ev) == 1 and ev[0].type == "INS" and ev[0].ins_size == 1500, [(e.type, e.start, e.end, e.ins_size) for e in ev]
    e = ev[0]                                             # the same molecule, whichever homology base it is written after
    assert ref[a - 100:e.start] + e.alt + ref[e.start:a + 100] == ref[a - 100:a + 1] + X + ref[a + 1:a + 100]


def test_the_backbone_is_forced_through_the_anchors_not_the_paths_first_piece(R):
    """hostblock_s1 978160 (2026-10-06): a crossing read `novel:2|ref:..978160|block 877589-884448|novel|ref:978161..`.
    The path's host anchors are the blocks beside its stub; forcing its first piece (the stub, no candidate) let the
    longest chain run block -> return and the read wrote a 92 kb REP from the block's end. Forced through the anchor
    the block is the insertion's material."""
    ref = R["ref"]
    nov = _rand(1500, random.Random(68))
    p = _hand_path(R, [("novel", "AC"), ("ref", 118001, 120000), ("ref", 60001, 66000), ("novel", nov), ("ref", 120001, 123000)])
    ev = events_from_path(p, R["fetch"])
    assert len(ev) == 1 and ev[0].type == "INS" and ev[0].start == 120000 and ev[0].host_derived, \
        [(e.type, e.start, e.end, e.ins_size) for e in ev]


def test_a_deletion_is_placed_by_the_molecules_bases_not_the_chain_end():
    # near-identical 97 bp copies flank a 9,616 bp deletion (543_C 1802369): the molecule keeps the right copy; written
    # 5 bp left of the exact homology the deletion is a haplotype no read carries (REFINE_INCONSISTENT). The placement
    # moves it to the leftmost of the haplotype-identical placements
    from finddel.haplotype import Event, Path, _place_deletion
    rng = random.Random(3)
    X = _rand(97, rng)
    Xp = list(X)
    for k in (10, 30, 51):
        Xp[k] = "A" if Xp[k] != "A" else "C"
    ref = _rand(2000, rng) + X + _rand(9519, rng) + "".join(Xp) + _rand(3000, rng)
    hap = ref[:2000] + ref[11616:]
    p = Path.__new__(Path)
    p.contig, p.seq = "c", hap
    ev = _place_deletion(p, Event("DEL", 1996, 11611, jr=1995, jl=11612, q_st=1995, q_en=1995), lambda c, a, b: ref[a:b])
    assert (ev.start, ev.end) == (2001, 11616)
    assert ref[:ev.start - 1] + ref[ev.end:] == hap


def test_the_junction_representative_holds_both_sides_and_reads_place_only_over_its_bases():
    # 543_C INS_6 (2026-10-06): the longest read of an insertion allele holds 6 kb of host and 100 bases of the
    # insert; twelve reads carry 600-4,000 bp of it. Placed in the longest read, every 500 + 500 bp junction segment
    # missed the insert bases that read lacks and a diverged partial copy of the element 3.4 kb upstream won the
    # placement: the reads were cut at their ends and the insert's consensus was 100 bp. The representative is the
    # read holding the most bases on BOTH sides, and a segment is compared only over what it holds
    from finddel.haplotype import _common_split, junction_representative
    rng = random.Random(0)
    ins = _rand(5000, rng)
    host = _rand(4000, rng) + _mutate(ins[:600], 0.15, rng) + _rand(3400, rng)
    mol = host + ins
    J = len(host)
    win = {"rep": (_err(mol[J - 6000:J + 100], rng), 6000)}
    tails = []
    for k in range(12):
        near, tail = 500 + rng.randrange(1500), 600 + rng.randrange(3400)
        tails.append(tail)
        win[f"r{k:02d}"] = (_err(mol[J - near:J + tail], rng), near)
    assert junction_representative(win) != "rep"
    cut = _common_split(win)
    assert all(cut[n][1] == win[n][1] for n in win)       # every read already sits at its true junction
    cons, j = consensus_at(win, min_support=2)
    assert len(cons) - j >= sorted(tails)[-2] - 20          # where two reads still carry it (abpoa trims a few end bases)
    assert cons[j:j + 500] == ins[:500] or sum(a != b for a, b in zip(cons[j:j + 500], ins[:500])) <= 2


def test_a_split_by_junction_representative_short_on_host_does_not_split_one_molecule():
    # prophage s3 857900 (2026-10-06): the longest window of an R breakend held 408 host bases (and a long far side);
    # every other read's 500 bp host segment then missed ~92 bases of it, failed the reads' error budget and 24
    # reads of one molecule were split off. One molecule stays one group
    from finddel.molecules import _split_by_junction
    rng = random.Random(3)
    host, far = _rand(3000, rng), _rand(6000, rng)
    mol = host + far
    J = len(host)
    windows = {"long": (_err(mol[J - 408:J + 6000], rng), 408)}
    for k in range(8):
        near = 900 + rng.randrange(1500)
        windows[f"r{k}"] = (_err(mol[J - near:J + 300 + rng.randrange(800)], rng), near)
    ident = {n: 0.999 for n in windows}
    groups = _split_by_junction(sorted(windows), windows, "R", ident, 0.98)
    assert len(groups) == 1 and len(groups[0]) == len(windows)


def _hifi_err(seq, rng, n):
    """n random 1-bp errors (substitution, deletion or insertion), independent per read."""
    s = list(seq)
    for _ in range(n):
        i = rng.randrange(len(s))
        t = rng.random()
        if t < 1 / 3:
            s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
        elif t < 2 / 3:
            s[i] = ""
        else:
            s[i] += rng.choice("ACGT")
    return "".join(s)


def _side_parts(seed):
    """One junction side of one molecule: a 3 kb truth read from the junction by five reads to its end and eight
    reads ending 700-1,100 bp in (where most READS end), each with its own 1-bp errors (one per 400 bp)."""
    rng = random.Random(seed)
    truth = _rand(3000, rng)
    lens = [3000] * 5 + [700 + rng.randrange(400) for _ in range(8)]
    return truth, [_hifi_err(truth[:n], rng, max(1, n // 400)) for n in lens]


def test_a_side_consensus_is_the_truth_where_most_reads_end_midway():
    # cpr s1 17715 (2026-10-07): the right half's consensus stopped where most reads end (abpoa's heaviest column
    # counts a read's END as a vote against the bases beyond it), and the 2-4 parts reaching further were joined
    # on by a second consensus at the stop: three 1-bp deletions ~800 bp in, ALT 1,027 for 1,030. Every column is a
    # vote of the parts covering it, so the five reads carrying the far end give the truth
    from finddel.haplotype import _side_consensus
    for seed in range(20):
        truth, parts = _side_parts(seed)
        assert _side_consensus(parts, 2, 30) == truth, seed


def test_a_reads_end_is_no_vote_a_short_part_does_not_change_the_side_consensus():
    # circle s2 241973 (2026-10-07): one read's left half of 104 bp joined the allele, moved the stop of abpoa's
    # first consensus (1,816 -> 1,778 bp) and with it every base written after it (ALT 2,534 -> 2,527); prophage
    # s1 115863 the same with a 110 bp half. A part votes only on the columns it covers
    from finddel.haplotype import _side_consensus
    for seed in range(20):
        _, parts = _side_parts(seed)
        assert _side_consensus(parts, 2, 30) == _side_consensus(parts + [parts[0][:104]], 2, 30), seed


def test_two_parts_that_disagree_keep_the_longer_parts_base_up_to_where_the_shorter_ends():
    # a 1 : 1 vote cannot decide: the longer part's base is written, a gap of the longer part against a base of the
    # shorter one stays a gap, and the consensus stops at the shorter part's last base (min_support 2)
    from finddel.haplotype import _side_consensus
    rng = random.Random(7)
    truth = _rand(1200, rng)
    long_ = truth[:500] + ("A" if truth[500] != "A" else "C") + truth[501:]
    short = truth[:300] + truth[300] + truth[300:800]
    assert _side_consensus([short, long_], 2, 30) == long_[:800]


def test_a_side_consensus_without_abpoa_raises(monkeypatch):
    import shutil
    from finddel.haplotype import _side_consensus
    real = shutil.which
    monkeypatch.setattr(shutil, "which", lambda name, *a, **k: None if name == "abpoa" else real(name, *a, **k))
    _, parts = _side_parts(0)
    with pytest.raises(RuntimeError, match="abpoa not found"):
        _side_consensus(parts, 2, 30)


def test_a_molecules_reads_support_only_the_events_whose_junctions_they_cross(R):
    """Per-event read attribution (near_s3 277193 / 277251's shape, 2026-10-06): one molecule carries an insertion
    and, 58 bp of host later, a deletion. A read through both supports both; a read ending inside the 58 bp spacer
    and a read of the insertion-only haplotype (the reference continues where this molecule deletes) cross the
    insertion's left junction only - neither its right junction (the deletion's departure lies inside its window)
    nor the deletion. graph.py's crossing: MARGIN bases each side, fewer than LARGE indel bases there."""
    from finddel.haplotype import event_reads
    ref = R["ref"]
    X = _rand(1000, random.Random(77))
    hap = ref[44000:50000] + X + ref[50000:50058] + ref[51100:56000]
    p, ev = _events(R, hap, 50000, 51101, 50000, 51101)
    assert len(ev) == 2 and _near(ev[0], "INS", 50000) and _near(ev[1], "DEL", 50059, 51100), ev
    ins_only = ref[44000:50000] + X + ref[50000:54000]
    windows = {"both": (hap[2000:10000], 0), "end_spacer": (hap[2000:7040], 0), "cell6": (ins_only[2000:9500], 0)}
    att = event_reads(p, ev, ["both", "end_spacer", "cell6"], windows)
    (ins, ins_l, ins_r), (dele, del_l, del_r) = att
    assert ins == ["both", "end_spacer", "cell6"] and ins_l == ins and ins_r == ["both"]
    assert dele == del_l == del_r == ["both"]


def test_a_duplication_is_supported_by_reads_through_its_back_jump_only(R):
    """event_marks: a tandem duplication's junction is its back-jump; the copy's end is followed by the next reference
    base, so a read through it alone is a read of the reference."""
    from finddel.haplotype import event_marks, event_reads
    ref = R["ref"]
    hap = ref[48000:50000] + ref[49000:50000] + ref[50000:52000]
    p, ev = _events(R, hap, 50000, 50001, 50000, 50001)
    assert [(e.type, e.start, e.end) for e in ev] == [("DUP", 49001, 50000)]
    assert event_marks(ev[0]) == (2000, 2000)
    windows = {"jump": (hap[1500:2600], 0), "copy_end": (hap[2400:4000], 0)}
    assert event_reads(p, ev, ["jump", "copy_end"], windows) == [(["jump"], ["jump"], ["jump"])]


def test_a_read_running_off_the_haplotypes_end_covers_what_the_haplotype_holds(R):
    """The crossing window is capped at what the haplotype holds (150 bp after the deletion's junction here). A read
    whose bases run past the haplotype's end crosses even when the aligner clips the haplotype's last bases (a
    consensus's least supported bases, here two that differ from the read); a read ending inside those 150 bp does
    not. (describe places no host piece this short, so the path is written out.)"""
    from finddel.haplotype import Event, Path, event_reads
    ref = R["ref"]
    hap = ref[44000:50000] + ref[51000:51150]
    p = Path(hap, "c1", [], anchoring="two_sided")
    ev = [Event("DEL", 50001, 51000, q_st=6000, q_en=6000)]
    tail = ref[51000:52000]
    mut = tail[:148] + "".join("A" if b != "A" else "C" for b in tail[148:150]) + tail[150:]
    windows = {"off_end": (ref[45000:50000] + mut, 0), "short": (ref[45000:50000] + tail[:100], 0)}
    assert event_reads(p, ev, ["off_end", "short"], windows) == [(["off_end"], ["off_end"], ["off_end"])]


def _sub_at(s, idx):
    return "".join(("A" if c != "A" else "C") if i in idx else c for i, c in enumerate(s))


def test_a_read_votes_once_on_the_material_whatever_copies_of_it_the_read_holds():
    # an IS hotspot (2678_C 661-678 kb): a read carrying the inserted element at the site and three more copies of a
    # 1 % diverged subfamily elsewhere in the read has four forward primary chains on the frame. A part per chain gave
    # 4 reads 16 votes, 12 of them the subfamily's, which then wrote every variant column of the ALT; a read votes
    # once, with its alignment at its own junction
    from finddel.haplotype import material_vote
    rng = random.Random(31)
    L, X, R = _rand(2000, rng), _rand(1300, rng), _rand(2000, rng)
    X2 = _sub_at(X, set(range(50, 1300, 100)))
    windows = {}
    for i in range(4):
        a = 1500 - 211 * i
        s = L[a:] + X + R + "".join(_rand(1500, rng) + X2 for _ in range(3)) + _rand(1500, rng)
        windows[f"r{i}"] = (s, 2000 - a)
    seq = L + _sub_at(X, {700}) + R                    # the frame carries one error of its own
    assert material_vote(seq, 2000, 3300, windows) == X


def test_a_material_column_tie_goes_to_the_part_with_more_own_bases_and_the_frame_never_votes():
    from finddel.haplotype import material_vote
    rng = random.Random(32)
    L, X, R = _rand(1500, rng), _rand(900, rng), _rand(1500, rng)
    V = _sub_at(X, {400})
    long_ = L[200:] + V + R[:1300]                     # covers the whole frame, its own base at X[400]
    short = L[1100:] + X[:700]                         # the other base there, fewer own bases
    third = next(c for c in "ACGT" if c not in (X[400], V[400]))
    seq = L + X[:400] + third + X[401:] + R            # the frame: a third character at X[400], no vote
    assert material_vote(seq, 1500, 2400, {"z_long": (long_, 1300), "a_short": (short, 400)}) == V
    assert material_vote(seq, 1500, 2400, {"z_long": (long_, 1300), "a_short": (short, 400), "b2": (short[50:], 350)}) == X


def test_a_read_votes_with_its_alignment_across_the_events_junction_not_at_its_own_junction_index():
    # a read fetched at another event of the molecule (a compound path, a view joined from another group) carries that
    # event's junction index: here at its start, where a 1 % diverged subfamily copy of the element lies. The chain
    # nearest that index is the copy; the read's vote on THIS event is its alignment across the event's junctions
    from finddel.haplotype import material_vote
    rng = random.Random(33)
    L, X, R = _rand(2000, rng), _rand(1300, rng), _rand(2000, rng)
    X2 = _sub_at(X, set(range(50, 1300, 100)))
    windows = {}
    for i in range(4):
        a = 1500 - 211 * i
        windows[f"r{i}"] = (_rand(300, rng) + X2 + _rand(1500, rng) + L[a:] + X + R[:1500 + 97 * i], 0)
    assert material_vote(L + X + R, 2000, 3300, windows) == X


def test_an_indel_beside_a_junction_homology_is_voted_inside_the_material():
    # the frame's material lacks its first (last) base, which the host flank repeats beside the junction: the reads'
    # one-base insertion is equivalent at the junction and one base into the host, and the aligner writes it into the
    # host, where the material (the gaps from the left junction to the right one) never saw it - the ALT was one base
    # short of the reads' haplotype (code review, 2026-10-07)
    from finddel.haplotype import material_vote
    rng = random.Random(41)
    H1, X, H2 = _rand(2999, rng) + "C", "C" + _rand(1498, rng) + "G", "G" + _rand(2999, rng)
    truth = H1 + X + H2
    windows = {f"r{i}": (truth[300 * i:len(truth) - 280 * i], 3000 - 300 * i) for i in range(6)}
    for frame_x in (X[1:], X[:-1], X[1:-1]):
        assert material_vote(H1 + frame_x + H2, 3000, 3000 + len(frame_x), windows) == X


def test_reads_of_one_insertion_that_differ_by_an_error_do_not_split_its_vote_against_nothing():
    # six of ten reads carry a 10 bp insertion the frame lacks, three of them with an error inside it (each its own
    # string): four reads inserting nothing outvoted every string, and the six carriers lost
    from finddel.haplotype import material_vote
    rng = random.Random(42)
    H1, A, B, H2 = _rand(3000, rng), _rand(700, rng), _rand(700, rng), _rand(3000, rng)
    ins = "TTGACCAGGA"
    variants = [ins, ins, ins, ins[:3] + "C" + ins[4:], ins[:5] + "T" + ins[6:], ins[:7] + "A" + ins[8:]]
    windows = {}
    for i, v in enumerate(variants + ["", "", "", ""]):
        hap = H1 + A + v + B + H2
        windows[f"r{i}"] = (hap[200 + 37 * i:len(hap) - 150 - 41 * i], 2800 - 37 * i)
    frame = H1 + A + B + H2
    assert material_vote(frame, 3000, 3000 + len(A) + len(B), windows) == A + ins + B


# ----------------------------------------------------------------- perf commits: same answers, less work (2026-10-08)
def _old_junction_query(a, side, pos, tol, fetch=None, gap_rules=None, pairs=None, walks=None):
    """junction_query as of 704f6e3: the per-base walk over get_aligned_pairs(matches_only=True), the reference the
    matched-block reading (b71415c) must reproduce."""
    from bisect import bisect_left
    from finddel.haplotype import in_place_junction, spacer_junctions, split_start_index
    if pairs is None:
        pairs = a.get_aligned_pairs(matches_only=True)
    if not pairs:
        return None
    walks = {} if walks is None else walks           # the per-base walk of one alignment and side, done once
    if side not in walks:
        jumps = []
        for (q1, r1), (q2, r2) in zip(pairs, pairs[1:]):
            if r2 - r1 > 50 or q2 - q1 > 50:
                jumps.append((r1 + 1, q1 + 1) if side == "R" else (r2 + 1, q2))
        walks[side] = jumps
    cands = list(walks[side])
    ct = a.cigartuples
    if side == "R" and ((ct and ct[-1][0] == 4 and ct[-1][1] >= 50) or a.has_tag("SA")):
        moved = in_place_junction(a, "R", pairs, fetch, **(gap_rules or {}))
        cands.append((moved[1], moved[0]) if moved else (pairs[-1][1] + 1, pairs[-1][0] + 1))
    if side == "L" and ((ct and ct[0][0] == 4 and ct[0][1] >= 50) or a.has_tag("SA")):
        j0 = split_start_index(a, pairs) if a.has_tag("SA") else pairs[0][0]
        moved = in_place_junction(a, "L", pairs, fetch, **(gap_rules or {})) if j0 == pairs[0][0] else None
        if moved:
            cands.append((moved[1], moved[0]))
        elif j0 is not None:
            k = bisect_left(walks.setdefault("qs", [q for q, _ in pairs]), j0)
            cands.append((pairs[k][1] + 1, j0))
    if a.has_tag("SA"):
        cands += [(r, q) for q, r in spacer_junctions(a, side, pairs, fetch, **(gap_rules or {}))]
    near = [c for c in cands if abs(c[0] - pos) <= tol]
    if not near:
        return None
    best = min(near, key=lambda c: abs(c[0] - pos))
    return best[1], best[0]


_JQ_OPS = {"M": 0, "I": 1, "D": 2, "N": 3, "S": 4, "H": 5, "=": 7, "X": 8}


def _jq_alignments(seed=3, n=200):
    """Synthetic alignments on a 40 kb random contig: CIGARs mixing M / = / X / I / D / N between soft or hard
    clips, I next to D in both orders, a first block beginning at a deletion, adjacent matched blocks of different
    kinds, gaps of 49 / 50 / 51 bp (the discontinuity bar) and long ones. Half carry a random same-strand SA segment
    (upstream, downstream, or covering the alignment's first read bases: split_start_index); a 900 bp soft clip
    continues the alignment in place for 120 bases and, on most such reads, an SA segment begins 0-60 read bases
    after that continuation (in_place_junction / spacer_junctions read the gap)."""
    rng = random.Random(seed)
    ref = _rand(40000, rng)
    hdr = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "c1", "LN": len(ref)}]})
    lens = (1, 2, 5, 30, 49, 50, 51, 60, 200, 700)
    out = []
    for i in range(n):
        ops = []
        lead = rng.choice(["", "S", "H", "S", "HS"])
        for ch in lead:
            ops.append((ch, rng.choice((20, 60, 300, 900))))
        if rng.random() < 0.1:
            ops.append(("D", rng.choice(lens)))              # a first block beginning at a deletion
        for _ in range(rng.randrange(1, 8)):
            ops.append((rng.choice("M=XM"), rng.choice((40, 150, 800, 2000))))
            gap = rng.random()
            if gap < 0.2:
                ops += [("I", rng.choice(lens)), ("D", rng.choice(lens))]
            elif gap < 0.4:
                ops += [("D", rng.choice(lens)), ("I", rng.choice(lens))]
            elif gap < 0.6:
                ops.append((rng.choice("ID"), rng.choice(lens)))
            elif gap < 0.7:
                ops.append(("N", rng.choice(lens)))
            elif gap < 0.8:                                   # adjacent matched blocks of different kinds
                ops.append((rng.choice("=X"), rng.choice((1, 3, 50))))
        ops.append((rng.choice("M=X"), rng.choice((40, 150, 800))))
        trail = rng.choice(["", "S", "H", "S", "SH"])
        for ch in trail:
            ops.append((ch, rng.choice((20, 60, 300, 900))))
        ref_len = sum(n_ for op, n_ in ops if op in "MDN=X")
        start = rng.randrange(500, len(ref) - ref_len - 500) if ref_len < len(ref) - 1000 else 0
        qlen = sum(n_ for op, n_ in ops if op in "MIS=X")
        seq = list(_rand(qlen, rng))
        a = pysam.AlignedSegment(hdr)
        a.query_name = f"r{i}"
        a.reference_id = 0
        a.reference_start = start
        a.mapping_quality = 60
        a.is_reverse = rng.random() < 0.5
        a.cigartuples = [(_JQ_OPS[op], n_) for op, n_ in ops]
        # the bases a trailing / leading soft clip holds continue the alignment in place for a quarter of the reads
        if ops[-1][0] == "S" and (ops[-1][1] == 900 or rng.random() < 0.25):
            k = ops[-1][1]
            seq[qlen - k:qlen - k + min(k, 120)] = ref[a.reference_end:a.reference_end + min(k, 120)]
        if ops[0][0] == "S" and (ops[0][1] == 900 or rng.random() < 0.25):
            k = ops[0][1]
            seq[max(0, k - 120):k] = ref[max(0, start - min(k, 120)):start]
        a.query_sequence = "".join(seq)
        strand = "-" if a.is_reverse else "+"
        hard = ops[0][1] if ops[0][0] == "H" else 0
        q_total = qlen + sum(n_ for op, n_ in ops if op == "H")
        if rng.random() < 0.5:
            s_left = rng.choice((0, hard, max(0, hard + rng.randrange(0, 400)), q_total - 300))
            s_qry = rng.choice((200, 500, 1500))
            s_left = max(0, min(s_left, q_total - s_qry - 1))
            spos = rng.choice((start - rng.randrange(100, 3000), start + ref_len + rng.randrange(0, 3000)))
        elif rng.random() < 0.5 and ops[-1] == ("S", 900):
            # the neighbour segment on the read right after an in-place continuation of 120 + 0-60 read bases
            s_left = hard + qlen - 900 + 120 + rng.choice((0, 0, 30, 60))
            s_qry = q_total - s_left - (ops[-1][1] if ops[-1][0] == "H" else 0) - 50
            spos = a.reference_end + rng.choice((300, 2500, 9000))
        elif ops[0] == ("S", 900) or (len(ops) > 1 and ops[1] == ("S", 900)):
            # the neighbour segment on the read right before an in-place continuation (leading side)
            s_qry = 600
            s_left = hard + 900 - 120 - rng.choice((0, 0, 30, 60)) - s_qry
            spos = start - rng.choice((300, 2500, 9000)) - s_qry
        else:
            s_left = None
        if s_left is not None and s_qry > 0 and s_left >= 0:
            spos = min(max(1, spos), len(ref) - s_qry - 1)
            s_right = max(0, q_total - s_left - s_qry)
            cig = (f"{s_left}S" if s_left else "") + f"{s_qry}M" + (f"{s_right}S" if s_right else "")
            a.set_tag("SA", f"c1,{spos},{strand},{cig},{rng.choice((60, 60, 5))},{rng.randrange(0, 5)};")
        a.set_tag("NM", 0)
        out.append(a)
    return ref, out


def test_junction_query_from_matched_blocks_equals_the_per_base_walk():
    # b71415c reads the discontinuities from the CIGAR's matched blocks instead of the aligned-pair list; the pairs
    # of one M / = / X block step by (1, 1), so every candidate, both ends of the pair list and the bisect of
    # split_start_index's index must be what the per-base walk gives, whatever the CIGAR holds around the blocks
    from bisect import bisect_left
    from finddel.haplotype import _matched_blocks, _ref_at_or_after, junction_query
    ref, alns = _jq_alignments()
    fetch = lambda c, s, e: ref[s:e]
    n_calls = n_found = 0
    for a in alns:
        pairs = a.get_aligned_pairs(matches_only=True)
        blocks = _matched_blocks(a)
        assert [(q + i, r + i) for q, r, ln in blocks for i in range(ln)] == [tuple(p) for p in pairs], a.cigarstring
        qs = [q for q, _ in pairs]
        for j in sorted({qs[0], qs[-1], *qs[::97], *(q + 1 for q in qs[::131] if q + 1 <= qs[-1])}):
            assert _ref_at_or_after(blocks, j) == pairs[bisect_left(qs, j)][1], (a.cigarstring, j)
        walks = {}
        probes = {a.reference_start + 1, a.reference_end + 1}
        for (q1, r1), (q2, r2) in zip(pairs, pairs[1:]):
            if r2 - r1 > 50 or q2 - q1 > 50:
                probes |= {r1 + 1, r2 + 1}
        for p in sorted(probes):
            for off in (0, -3, 7, -60, 120):
                for side in ("R", "L"):
                    for tol in (500, 25):
                        for f in (None, fetch):
                            old = _old_junction_query(a, side, p + off, tol, fetch=f, pairs=pairs, walks=walks)
                            new = junction_query(a, side, p + off, tol, fetch=f)
                            assert new == old, (a.cigarstring, a.get_tag("SA") if a.has_tag("SA") else None,
                                                side, p + off, tol, f is not None)
                            n_calls += 1
                            n_found += new is not None
    assert n_calls > 25000 and n_found > 12000                # the probes hit real junctions, not only misses


def _allele_reads(seed, n=8, lj=1800, rj=1800):
    """One junction allele: reads of a 3.6 kb molecule crossing its junction at 1,800, each with its own errors."""
    rng = random.Random(seed)
    truth = _rand(lj + rj, rng)
    reads = {}
    for i in range(n):
        a, b = rng.randrange(0, lj - 300), rng.randrange(lj + 300, lj + rj)
        s = _hifi_err(truth[a:b], rng, 3)
        reads[f"m{seed}_{i}"] = (s, min(lj - a, len(s)))
    return reads


def test_the_side_consensus_memo_is_keyed_by_content(monkeypatch):
    # 44b10fd: a repeated call with the same parts (new string objects, lower case, another order) reads the memo
    # and runs no MSA; parts one base apart are another key and run one
    import finddel.haplotype as H
    monkeypatch.setattr(H, "_SIDE_CACHE", {})
    calls = []
    real = H._abpoa_msa
    monkeypatch.setattr(H, "_abpoa_msa", lambda parts: calls.append(len(parts)) or real(parts))
    _, parts = _side_parts(3)
    first = H._side_consensus(parts, 2, 30)
    assert len(calls) == 1 and len(H._SIDE_CACHE) == 1
    again = H._side_consensus([("" + p).lower() for p in reversed(parts)], 2, 30)
    assert again == first and len(calls) == 1
    i = len(parts[0]) // 2
    other = [parts[0][:i] + ("A" if parts[0][i] != "A" else "C") + parts[0][i + 1:]] + parts[1:]
    H._side_consensus(other, 2, 30)
    assert len(calls) == 2 and len(H._SIDE_CACHE) == 2
    assert H._consensus_key(sorted(p.upper() for p in parts), 2) != H._consensus_key(sorted(p.upper() for p in parts), 1)
    # the memo holds what an MSA gives: a fresh computation equals the cached value
    monkeypatch.setattr(H, "_SIDE_CACHE", {})
    assert H._side_consensus(parts, 2, 30) == first and len(calls) == 3


def test_prefetched_consensus_fills_exactly_the_memo_consensus_at_would_and_changes_nothing(monkeypatch):
    # 0c3ebbb: prefetch_consensus runs a group's MSAs side by side and leaves them in the memo; the keys and values
    # are those consensus_at computes, and consensus_at afterwards runs no MSA and returns the same haplotypes
    import threading
    import finddel.haplotype as H
    sets = [_allele_reads(s) for s in (1, 2, 3)] + [{"solo": _allele_reads(4)["m4_0"]}]
    monkeypatch.setattr(H, "_MSA_SLOTS", None)
    monkeypatch.setattr(H, "_SIDE_CACHE", {})
    plain = [consensus_at(r, min_support=2, max_reads=30) for r in sets]
    want = dict(H._SIDE_CACHE)
    assert len(want) == 6                                   # two sides of three alleles; one read builds no MSA

    monkeypatch.setattr(H, "_SIDE_CACHE", {})
    H.prefetch_consensus(sets, min_support=2, max_reads=30)
    assert H._SIDE_CACHE == {}                              # no free slot: nothing runs ahead

    monkeypatch.setattr(H, "_MSA_SLOTS", threading.Semaphore(3))
    monkeypatch.setattr(H, "_MSA_HELPERS", 3)
    started = []
    real_thread = threading.Thread
    monkeypatch.setattr(threading, "Thread", lambda *a, **k: started.append(1) or real_thread(*a, **k))
    H.prefetch_consensus(sets, min_support=2, max_reads=30)
    assert H._SIDE_CACHE == want
    assert len(started) == 3                                # 6 MSAs, helpers capped at the free slots
    monkeypatch.setattr(threading, "Thread", real_thread)
    calls = []
    real = H._abpoa_msa
    monkeypatch.setattr(H, "_abpoa_msa", lambda parts: calls.append(1) or real(parts))
    assert [consensus_at(r, min_support=2, max_reads=30) for r in sets] == plain
    assert calls == []


def test_describe_memoizes_its_mappings_and_returns_the_same_path(R, monkeypatch):
    """describe's three aligner tiers are pure functions of the index and the query: an allele described again with
    other expectations (walk's second and third calls) maps nothing again when the hint window is the same, and the
    path equals the one an unmemoized describe returns (fresh hits each call: describe sets their flags)."""
    import dataclasses
    from finddel import haplotype
    ref = R["ref"]
    # a 1,200 bp novel insertion after 1-based base 60000 (tier 1 places the flanks, tier 2 sees the insert)
    ins = _rand(1200, random.Random(3))
    hap = ref[58000:60000] + ins + ref[60000:62000]
    ri = RefIndex(R["ri"].fasta)
    calls = []
    orig = haplotype._hits_of
    monkeypatch.setattr(haplotype, "_hits_of", lambda *a, **k: calls.append(a[2:5]) or orig(*a, **k))
    p1 = describe(hap, "c1", ri, 60000, 60001, expect_r=60000, expect_l=60001)
    n1 = len(calls)
    assert n1 >= 2                                    # the window and the whole-reference tier
    p2 = describe(hap, "c1", ri, 60000, 60001)        # other expectations, the same hint window
    p3 = describe(hap, "c1", ri, 60000, 60001, expect_r=60000, expect_l=60001)
    assert len(calls) == n1
    ri_cold = RefIndex(R["ri"].fasta)
    monkeypatch.setattr(haplotype, "_hits_of", orig)
    cold = describe(hap, "c1", ri_cold, 60000, 60001, expect_r=60000, expect_l=60001)
    cold2 = describe(hap, "c1", RefIndex(R["ri"].fasta), 60000, 60001)
    asdict = lambda p: (p.seq, [dataclasses.astuple(x) for x in p.pieces], p.anchoring, p.jr, p.jl, p.bounds, p.far_anchor)
    assert asdict(p1) == asdict(p3) == asdict(cold)
    assert asdict(p2) == asdict(cold2)
    ev = events_from_path(p1, R["fetch"])
    assert len(ev) == 1 and ev[0].type == "INS"


def test_side_consensus_of_complemented_parts_is_derived_without_a_second_msa(monkeypatch):
    """An inversion's two junctions hold the same reads in opposite orientations, so the halves at one are the
    complements of the halves at the other: the second side consensus is the complement of the first (abpoa scores
    bases by equality alone), taken from the memo, and equals what abpoa computes on the complemented parts. When
    complementing reorders two equal-length parts the input order differs and abpoa runs."""
    from finddel import haplotype
    rng = random.Random(21)
    base = _rand(1500, rng)
    parts = [_mutate(base[:n], 0.01, rng) for n in (1500, 1400, 1200, 900)]
    comp = lambda p: p.translate(str.maketrans("ACGT", "TGCA"))
    calls = []
    orig = haplotype._abpoa_msa
    monkeypatch.setattr(haplotype, "_abpoa_msa", lambda ps: calls.append(len(ps)) or orig(ps))
    haplotype._SIDE_CACHE.clear()
    a = haplotype._side_consensus(parts, 2, 12)
    b = haplotype._side_consensus([comp(p) for p in parts], 2, 12)
    assert len(calls) == 1 and b == comp(a)
    haplotype._SIDE_CACHE.clear()
    assert haplotype._side_consensus([comp(p) for p in parts], 2, 12) == b       # abpoa on the complements itself
    assert len(calls) == 2
    # equal-length parts whose order the complement reverses ('A...' < 'C...' but 'T...' > 'G...'): no reuse
    x, y = "A" + base[1:1000], "C" + base[1:1000]
    haplotype._SIDE_CACHE.clear()
    haplotype._side_consensus([x, y, base[:600]], 2, 12)
    haplotype._side_consensus([comp(x), comp(y), comp(base[:600])], 2, 12)
    assert len(calls) == 4


def _indel_mutate(s, rate, rng):
    out = []
    for ch in s:
        x = rng.random()
        if x < rate / 3:
            continue                                         # deletion
        if x < 2 * rate / 3:
            out.append(rng.choice([b for b in "ACGT" if b != ch]))
            continue
        out.append(ch)
        if x < rate:
            out.append(rng.choice("ACGT"))                   # insertion
    return "".join(out)


@pytest.mark.skipif(__import__("shutil").which("abpoa") is None, reason="abpoa not on PATH")
def test_abpoa_side_consensus_is_complement_equivariant(monkeypatch):
    """The assumption c9391f4 rests on, pinned against the installed abpoa: complementing every part (A<->T, C<->G, N
    kept; NOT reversed, the parts stay anchored at their first base = the junction) complements every gapped row of
    abpoa's MSA and the side consensus. It holds because abpoa's default matrix scores bases by equality alone (N 0
    against all) and _side_vote never breaks a tie by symbol. Both directions are aligned by abpoa here (the memo is
    cleared between the calls), so an abpoa that scored A/C/G/T asymmetrically (a transition matrix, strand-aware
    seeding) fails this test instead of silently changing an inversion's consensus."""
    from finddel import haplotype
    comp = lambda p: p.translate(str.maketrans("ACGTN", "TGCAN"))
    rng = random.Random(41)
    unit = _rand(37, rng)
    sets = {
        "tandem": (unit * 60)[:2200],
        "homopolymer": "".join(b * rng.randrange(1, 9) for b in (rng.choice("ACGT") for _ in range(500)))[:2000],
        "with_N": _rand(800, rng) + "N" * 25 + _rand(900, rng),
        "random": _rand(1800, rng),
    }
    calls = []
    real = haplotype._abpoa_msa
    monkeypatch.setattr(haplotype, "_abpoa_msa", lambda ps: calls.append(1) or real(ps))
    for name, base in sets.items():
        lens = sorted(rng.sample(range(len(base) // 3, len(base) + 1), 6), reverse=True)   # distinct lengths
        parts = [_indel_mutate(base[:n], 0.01, rng) for n in lens]
        if name == "random":                                 # a second allele beside the first
            alt = _rand(700, rng)
            parts += [base[:150] + _indel_mutate(alt, 0.005, rng)[:m] for m in (700, 650, 600)]
        parts = sorted(parts, key=lambda s: (-len(s), s))
        assert haplotype._complement_key(parts, 2) is not None, name
        rows = real(parts)
        crows = real([comp(p) for p in parts])
        assert crows == [comp(r) for r in rows], name                      # the gapped rows themselves
        n0 = len(calls)
        haplotype._SIDE_CACHE.clear()
        a = haplotype._side_consensus(parts, 2, 12)
        haplotype._SIDE_CACHE.clear()
        b = haplotype._side_consensus([comp(p) for p in parts], 2, 12)
        assert len(calls) - n0 == 2, name                                   # abpoa ran both ways
        assert b == comp(a) and len(a) > 0, name
    haplotype._SIDE_CACHE.clear()


def test_skipped_bases_the_voted_alt_ends_with_are_homology_and_the_event_an_insertion():
    """grid v4 main_af1.0_d20_s6 817895 (2026-10-07): a 10 kb insertion whose last 4 bases equal the 4 reference
    bases after the insertion point. The described consensus differed from those 4 bases by one base, so
    `_departure` wrote a REP 817896-817899 with a 10,004 bp insert; the vote of all crossing reads then ended the insert
    with exactly the 4 skipped bases, and the record was a replacement whose haplotype is the truth's insertion. The
    spelling follows the voted material: the same homology rule `_departure` applies, an INS of the rest."""
    from types import SimpleNamespace
    from finddel.haplotype import Event, homology_split
    from finddel.molecules import _vote_event
    rng = random.Random(817)
    ref = _rand(12000, rng)
    a = 5000                                            # the insertion follows ref[:a]
    S = ref[a:a + 4]
    X = _rand(1500, rng)
    wrong = S[:3] + {"A": "C", "C": "G", "G": "T", "T": "A"}[S[3]]
    desc = ref[:a] + X + wrong + ref[a + 4:]             # the described haplotype: REP of S by X + S'
    truth = ref[:a] + X + ref[a:]                        # = ref[:a] + X + S + ref[a+4:]
    windows = {f"r{k}": (truth[a - 1800 + 37 * k:a + 1500 + 1800 - 29 * k], 1800 - 37 * k) for k in range(6)}
    ev = Event("REP", a + 1, a + 4, alt=X + wrong, ins_size=len(X) + 4, jr=a, jl=a + 5, q_st=a, q_en=a + len(X) + 4)
    path = SimpleNamespace(seq=desc, contig="c1")
    assert homology_split(S, X + S) == 0 and homology_split(S, S + X) == 4 and homology_split(S, X + wrong) is None
    out = _vote_event(path, ev, list(windows), windows, lambda c, x, y: ref[x:y])
    assert out.type == "INS" and out.start == out.end == a and out.alt.upper() == X.upper(), (out.type, out.start, len(out.alt))
    assert _vote_event(path, ev, list(windows), windows).type == "REP"      # no reference at hand: the spelling stays


def _array_contig(tmp_path, seed=7):
    """A 20 kb contig: 3 kb unique, an EXACT 150 bp x 60 tandem array (3000-12000, 0-based), unique to the end (fp
    d100_none's array 996195-1005194)."""
    rng = random.Random(seed)
    unit = _rand(150, rng)
    ref = _rand(3000, rng) + unit * 60 + _rand(8000, rng)
    (tmp_path / "arr.fa").write_text(">a1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(tmp_path / "arr.fa"))
    return ref, RefIndex(str(tmp_path / "arr.fa"))


def test_a_junction_segment_is_placed_at_the_representatives_own_junction_not_at_an_array_copy(tmp_path):
    # fp d100_none 1000382 (2026-10-08): two reference reads begin inside a 150 bp x 60 array, the aligner clipped
    # their array starts at a unit boundary (indices 953 / 819, 4 bp apart on the molecule). The second read's
    # 500 + 500 bp junction segment, all array, fits the representative at every whole-unit shift within the reads'
    # error budget; the first such placement moved its cut by whole units (the real case: to -826, clamped to 0) and
    # the consensus became an array expansion no read carries, described as a one-sided junction. A segment that fits
    # two places names no cut: the read cannot be cut at the representative's base and stays out of the consensus
    from finddel.haplotype import _common_split
    from finddel.signals import REP_MIN
    ref, ri = _array_contig(tmp_path)
    J = 3000 + 150 * 40                                   # a unit boundary inside the array
    a = ref[J - 953:J - 953 + 6280]                       # reaches 2.3 kb of unique host beyond the array
    b = ref[J - 4 - 819:J - 4 - 819 + 6255]
    win = {"rep": (a, 953), "other": (b, 819)}
    cut = _common_split(win)
    assert cut == {"rep": (a, 953)}
    cons, jc = consensus_at(win, min_support=2)
    assert len(cons) <= max(len(a), len(b)) + REP_MIN    # no array expansion that neither read carries
    p = describe(cons, "a1", ri, J + 1, J + 1, expect_l=J + 1, jc=jc, side="L")
    assert p.anchoring == "two_sided" and not events_from_path(p, lambda c, s, e: ref[s:e])


@pytest.mark.parametrize("who,err", [("rep", 24), ("rep", 976), ("reads", 300)])
def test_a_one_base_error_is_no_second_placement_of_a_unique_junction_segment(who, err):
    # 21_C BND 2173759 (M143, 2026-10-09): the representative 136512200 carries a 1-base insertion error 24 bases into
    # the three other reads' 500 + 500 bp junction segments (unique sequence). `_second_placement` cut its search
    # window d = max(k, REP_MIN) + 1 TARGET bases into the best placement; with the extra base among them only d - 1 = k
    # segment bases fell in the cut, the SAME placement passed at exactly k edits and all three reads were "copies":
    # left out of the consensus, which ran on the representative alone (tail 2,320 -> 318 bp). A second placement is
    # another diagonal: both windows now cut exactly d SEGMENT bases of the best placement, read off its path, so the
    # same placement costs at least d > k there. ("rep", 976) = the representative's error 24 bases before the
    # segment's end and ("reads", 300) = an extra base every other read holds: the end window must stay quiet too.
    # At identity 0.98 (k 62 > REP_MIN), as in big-events
    from finddel.haplotype import _common_split
    rng = random.Random(21)
    mol = _rand(9000, rng)
    J = 4000                                                        # the junction: base J of the molecule
    e = J - 500 + err
    if who == "rep":
        rep = (mol[J - 2700:e] + "A" + mol[e:J + 6000], 2700 + (1 if err < 500 else 0))
        rmol, rJ = mol, J
    else:
        rep = (mol[J - 2700:J + 6000], 2700)
        rmol, rJ = mol[:e] + "A" + mol[e:], J + 1                   # every other read holds one extra base
    reads = {"rep": rep}
    for n, (a, b) in {"r1": (1200, 4000), "r2": (900, 4500), "r3": (1500, 3000)}.items():
        reads[n] = (rmol[rJ - a:rJ + b], a)
    cut = _common_split(reads)
    assert cut == reads                                             # every read in, each cut at the molecule's base J
    cons, jc = consensus_at(reads, min_support=2)
    assert len(cons) - jc >= 4000 and jc >= 1500                    # the consensus runs on all reads, not on rep alone


def test_a_read_of_an_array_deletion_is_cut_at_the_representatives_base_when_its_segment_has_one_placement(tmp_path):
    # grid main_af0.5_d30_s1 (2026-10-08): the reads of a 300 bp deletion in a 60 bp x 60 array write the deletion at
    # different units, so their junction indices sit at different bases of one molecule. sim3161's junction lies
    # 415 bp after the array start: its 500 bp left segment reaches the unique flank, has one placement, and moves the
    # cut by 66 bp to the representative's base (a rule placing the segment only within REP_MIN of the
    # representative's own junction left it there); sim1619's segment is all array, fits at every unit and is left out
    from finddel.haplotype import _common_split
    rng = random.Random(9)
    unit = _rand(60, rng)
    ref = _rand(3000, rng) + unit * 60 + _rand(6000, rng)          # array 3000-6600 (0-based)
    hap = ref[:6000] + ref[6300:]                                    # 5 units deleted near the array end
    R, N, I = 3235, 3355, 4500                                      # junctions on the molecule (hap, 0-based)
    rep = (hap[R - 1500:R + 5500], 1500)                            # the longest window: the representative
    near = (hap[N - 1200:N + 5000], 1200)                           # 2 units right of R; 145 bp of its segment unique
    inner = (hap[I - 1300:I + 4900], 1300)                          # its 500 + 500 bp segment all array
    cut = _common_split({"rep": rep, "near": near, "inner": inner}, ident={"rep": 0.998, "near": 0.998, "inner": 0.998})
    assert cut["rep"] == rep
    assert cut["near"][1] == R - (N - 1200)                         # 1,080: the base R of the molecule
    assert "inner" not in cut


# ----------------------------------------------------------------------------------------- the junction window (P1)
def _insertion_allele(R, nov_len, seed, n_span=8, n_short=0):
    """Windows {read: (sequence, junction index)} of the R breakend 150000 of [host..150000][novel][150001..]: n_span
    reads crossing the insertion into the right flank, n_short reads ending inside the novel part; 1-bp errors."""
    ref = R["ref"]
    rng = random.Random(seed)
    nov = _rand(nov_len, rng)
    donor = ref[:150000] + nov + ref[150000:]
    win = {}
    for k in range(n_span):
        st = 150000 - 3000 - rng.randrange(2000)
        s = donor[st:st + 5000 + nov_len + rng.randrange(3000)]
        win[f"span{k}"] = (_hifi_err(s, rng, max(1, len(s) // 1500)), 150000 - st)
    for k in range(n_short):
        st = 150000 - 2000 - rng.randrange(1000)
        s = donor[st:150000 + nov_len // 2 + rng.randrange(nov_len // 3)]
        win[f"short{k}"] = (s, 150000 - st)
    return win, nov


def test_the_side_consensus_over_the_junction_window_is_the_whole_read_consensus_there(R):
    # P1 (2026-10-08): the MSA of an allele's side covers its junction window only - the departure, the material and
    # 500 host bases into the block where the side's extent read (the part reaching as far as min_support parts reach)
    # re-enters the host - and past it the consensus is the reference spelling of that read's bases. Inside the
    # window the consensus is the one whole read halves give, its extent is the same, past it it is the reference,
    # and the molecule's events are the same
    from finddel.haplotype import junction_window
    for seed in (3, 4, 5):
        win, nov = _insertion_allele(R, 1000, seed)
        w = junction_window(win, "c1", R["ri"], 150000, "R")
        assert w is not None
        el, cl, bl, er, cr, br = w
        assert abs(cl - 500) <= 10 and abs(cr - (1000 + 500)) <= 10, (seed, w[1], w[4])
        ref = R["ref"]
        # past the window: the reference, outward from the junction, from the base where the window ends
        assert abs(ref.find(bl[::-1]) + len(bl) - (150000 - cl)) <= 10
        assert abs(ref.find(br) - (150000 + cr - 1000)) <= 10
        old, jo = consensus_at(win, min_support=2)
        new, jn = consensus_at(win, min_support=2, window=w)
        assert jn - cl - 10 <= jo and len(new) - jn - cr - 10 <= len(old) - jo
        for side, o, n in (("L", old[:jo][::-1], new[:jn][::-1]), ("R", old[jo:], new[jn:])):
            beyond = bl if side == "L" else br
            assert n.endswith(beyond)
            voted = n[:len(n) - len(beyond)]
            assert len(voted) >= (cl if side == "L" else cr) - 10, (seed, side)
            assert o.startswith(voted), (seed, side)                       # the window's vote = the whole halves' vote
            assert abs(len(n) - len(o)) <= 20, (seed, side)                # the extent: as far as min_support reads reach
        po, eo = _events(R, old, 150000, 150001, 150000)
        pn, en = _events(R, new, 150000, 150001, 150000)
        assert pn.anchoring == po.anchoring == "two_sided"
        assert [(e.type, e.start, e.end, e.ins_size) for e in en] == [(e.type, e.start, e.end, e.ins_size) for e in eo]


def test_a_side_whose_reads_end_in_material_is_aligned_whole(R):
    # the reads end inside a 3 kb insertion (a one-sided R allele) and one crosses it into the right flank: the right
    # side's extent read (the second longest) ends in material, so the whole side is aligned (the one-sided tail is
    # the whole halves' consensus), and the left side's window is the host flank's junction segment
    from finddel.haplotype import junction_window
    for seed in (6, 7):
        win, nov = _insertion_allele(R, 3000, seed, n_span=1, n_short=5)
        w = junction_window(win, "c1", R["ri"], 150000, "R")
        assert w is not None and w[3] is None and w[4] is None and abs(w[1] - 500) <= 10
        old, jo = consensus_at(win, min_support=2)
        new, jn = consensus_at(win, min_support=2, window=w)
        assert new[jn:] == old[jo:]


def test_a_read_departing_beyond_the_window_is_cut_where_it_holds_the_window_end_not_to_nothing():
    # a read whose junction segment does not place on the representative keeps its own junction index
    # (_common_split): fp d100_none 1001282, one of two reads placed 819 bases away inside a tandem array. Its side is
    # cut where IT holds the extent read's window end (the window's last 500 host bases located in it), not at the
    # window's length counted from its own junction, which would leave abpoa two parts that do not overlap; a read
    # that does not hold the window's end is aligned whole, never cut to nothing
    from finddel.haplotype import _window_end, _window_job
    rng = random.Random(9)
    side = _rand(9000, rng)
    ext = _hifi_err(side, rng, 4)                    # the extent read, from its junction
    late = _rand(819, rng) + _hifi_err(side, rng, 4)  # the same molecule 819 bases after this read's own junction
    other = _rand(9000, rng)                         # holds nothing of the window
    cut = 1500
    e_late = _window_end(ext, cut, late, 0.995, 0.98)
    assert e_late is not None and abs(e_late - (cut + 819)) <= 40
    assert _window_end(ext, cut, other, 0.995, 0.98) is None
    parts = [ext, late, other]
    key, cut_parts, k, r, lk = _window_job(parts, 2, 12, cut, ext, {1: e_late})
    assert cut_parts[r] == ext[:cut].upper()
    assert sorted(len(p) for p in cut_parts) == sorted([cut, e_late, len(other)])
    from finddel.haplotype import _abpoa_msa, _window_vote
    cons, reached = _window_vote(_abpoa_msa(cut_parts), k, r, cut)
    assert reached and len(cons) >= cut - 20


@pytest.mark.skipif(__import__("shutil").which("abpoa") is None, reason="abpoa not on PATH")
def test_no_window_part_ends_at_the_window_end_so_the_side_reaches_it_near_s2_deletion():
    # P1 fix (2026-10-08), the case's own reads (tests/fixtures: ladder near s2, breakend 1021641 R, the 10 reads of the
    # 2,000 bp deletion 1021642-1023641): the extent read's left part was cut exactly at the window's 500th base and
    # abpoa's free end gaps placed its last two bases four columns past every other part, so no second part covered
    # the window's last column, the side stopped at 510 bases (a repeat copy, placed at 653112) and the deletion was
    # written as a REP_PAIR of two one-sided alleles. Every part, the extent read's too, now runs a few bases past the
    # window's end, and the window's last column is the extent read's cut-th base.
    import json
    import os
    from finddel import haplotype as H
    d = json.load(open(os.path.join(os.path.dirname(__file__), "fixtures", "near_s2_del_1021641R_allele.json")))
    wins = {n: (sq, j) for n, (sq, j) in d["windows"].items()}
    w = tuple(d["window"])
    assert w[1] == 500 and w[4] == 500
    lefts, rights, cuts = H._halves(wins, d["ident"], d["identity"], w)
    cut, rep, ends = cuts[0][:3]
    key, parts, k, r, _ = H._window_job(lefts, 2, 30, cut, rep, ends)
    assert all(len(p) > cut for p in parts)                         # no part ends at the window end
    import numpy as np
    rows = H._abpoa_msa(parts)
    last = int(np.flatnonzero(np.frombuffer(rows[r].encode(), dtype=np.uint8) != ord("-"))[cut - 1])
    covering = sum(int(np.flatnonzero(np.frombuffer(x.encode(), dtype=np.uint8) != ord("-"))[-1]) >= last for x in rows)
    assert covering >= 2
    H._SIDE_CACHE.clear()
    a = dict(min_support=2, max_reads=30, ident=d["ident"], identity=d["identity"])
    old, jo = consensus_at(wins, **a)
    new, jn = consensus_at(wins, window=w, **a)
    assert jo == jn == 3422 and new[:jn] == old[:jo]                # the left side reaches past its window
    import edlib
    assert edlib.align(new[jn:], old[jo:])["editDistance"] <= 3
    H._SIDE_CACHE.clear()


def test_the_window_end_is_marked_by_bases_that_occur_once_on_the_side(R):
    # P1 fix (2026-10-08, hostblock s1 69564 L, architecture H5): an insertion of [a 1,700 bp copy of the host just
    # before its site][688 novel bases]; at the novel | host junction the left side reads novel, the copy, then the
    # host whose last 1,700 bases the copy repeats. A window ending 500 bases into that host block is marked by bases
    # the copy also holds: the other reads were cut at the copy (edlib reports only the minimum-edit placements, and a
    # read's errors decide which copy fits better), no second part reached the window's end and the side stopped at
    # ~1,200 bases, a 689 bp insertion allele beside the true one. The window now ends where its last 500 bases occur
    # once on the extent read's side. Synthetic geometry first, then the case's own 21 reads (tests/fixtures).
    import json
    import os
    from finddel import haplotype as H
    ref = R["ref"]
    rng = random.Random(69564)
    copy, nov = ref[150000 - 1700:150000], _rand(688, rng)
    donor = ref[:150000] + copy + nov + ref[150000:]
    j0 = 150000 + 1700 + 688                                         # the junction: the first host base after the novel
    win = {}
    for k, ln in enumerate((6200, 5600, 5100, 4700, 2600, 2300, 2000, 1500, 1300, 900)):
        st = j0 - ln
        s = donor[st:j0 + 2000 + rng.randrange(2000)]
        win[f"r{k}"] = (_hifi_err(s, rng, max(1, len(s) // 250)), j0 - st)
    w = H.junction_window(win, "c1", R["ri"], 150000, "L")
    assert w is not None and w[1] >= 688 + 1700 + 500 + 400, w[1]  # past the copy's sequence
    old, jo = consensus_at(win, min_support=2)
    new, jn = consensus_at(win, min_support=2, window=w)
    assert abs(jn - jo) <= 10 and new[:jn][::-1].startswith(old[:jo][::-1][:w[1] - 10])
    # the case: the first version's window (cut 2,891 = 688 + 1 + 1,701 + 500) is marked twice on the extent read's
    # side, the fixed one (4,391) once; with the first the left side stops at the copy, with the fixed one it is the
    # whole halves' side
    d = json.load(open(os.path.join(os.path.dirname(__file__), "fixtures", "hostblock_s1_ins_69564L_allele.json")))
    wins = {n: (sq, j) for n, (sq, j) in d["windows"].items()}
    w_p1, w_fix = tuple(d["window_p1"]), tuple(d["window_fix"])
    rs = H._common_split(wins, d["ident"], d["identity"])
    ext = rs[w_p1[0]][0][:rs[w_p1[0]][1]][::-1]
    assert (w_p1[1], w_fix[1]) == (2891, 4391)
    assert not H._marks_once(ext, 2891, 500, d["ident"][w_p1[0]], d["identity"])
    assert all(not H._marks_once(ext, c, 500, d["ident"][w_p1[0]], d["identity"]) for c in (3391, 3891))
    assert H._marks_once(ext, 4391, 500, d["ident"][w_p1[0]], d["identity"])
    a = dict(min_support=2, max_reads=30, ident=d["ident"], identity=d["identity"])
    H._SIDE_CACHE.clear()
    whole, jw = consensus_at(wins, **a)
    bad, jb = consensus_at(wins, window=w_p1, **a)
    good, jg = consensus_at(wins, window=w_fix, **a)
    assert jw == 5176 and jb < 1300 and abs(jg - jw) <= 3
    import edlib
    assert edlib.align(good[:jg], whole[:jw])["editDistance"] <= 3
    H._SIDE_CACHE.clear()


def test_a_window_end_inside_a_tandem_array_marks_no_one_place():
    # P1 fix (2026-10-08): inside a tandem array the window's last 500 bases, shifted by whole units, overlap their own
    # placement; a search with their own interval masked found no other placement and passed them as a marker. The
    # segment is searched with its own placement costing k + 1 edits (the side cut k + 1 bases short of it / from
    # k + 1 bases past its start), so a shifted placement, overlapping or not, is found
    from finddel.haplotype import _marks_once
    rng = random.Random(60)
    unit = _rand(60, rng)
    side = _rand(300, rng) + unit * 12 + _rand(2000, rng)         # array 300-1020 from the junction
    # the last 500 window bases inside the array: every other placement (whole units away) overlaps them
    assert not _marks_once(side, 900, 500, 0.999, 0.98)
    assert _marks_once(side, 1400, 500, 0.999, 0.98)              # 120 array bases + 380 unique ones
    plain = _rand(4000, rng)
    assert _marks_once(plain, 1500, 500, 0.999, 0.98)


def test_the_reference_past_the_window_joins_only_a_vote_that_ends_at_the_window_end():
    # P1 fix (2026-10-08, grid main_af1.0_d30_s1): two DEL carriers inside a 60 bp x 60 exact tandem array whose
    # junctions _common_split placed 1,261 bases apart (before M141). Their window parts do not share their first base,
    # the vote over the window was one base, yet both parts covered the window's last column; the 2,990 reference
    # bases past the extent read's window were appended to that one base, a molecule no read carries (two 2-read PASS
    # BNDs). The reference continues the extent read from its window's end, so it joins only a vote ending with that
    # read's last window bases. The parts here have that geometry: one read's side starts 1,261 bases earlier
    from finddel import haplotype as H
    rng = random.Random(1256)          # a seed where abpoa aligns the two frames from their first bases
    side = _rand(3000, rng)
    cut, beyond = 500, _rand(300, rng)
    off = _rand(1261, rng) + side
    e_off, e_self = H._window_end(side, cut, off, 0.999, 0.98), H._window_end(side, cut, side, 0.999, 0.98)
    assert e_off is not None and abs(e_off - 1261 - cut) <= 10 and e_self >= cut
    key, parts, k, r, _ = H._window_job([off, side], 2, 30, cut, side, {0: e_off, 1: e_self})
    vote, reached = H._window_vote(H._abpoa_msa(parts), k, r, cut)
    assert reached and len(vote) < cut - 100                       # covered, but the vote does not spell the window
    H._SIDE_CACHE.clear()
    out = H._window_side([off, side], 2, 30, cut, side, {0: e_off, 1: e_self}, beyond, bar=20)
    assert not out.endswith(beyond)
    # the same reads in one frame: the vote spells the window and the reference continues it
    same = _hifi_err(side, rng, 2)
    e_same = H._window_end(side, cut, same, 0.999, 0.98)
    out2 = H._window_side([same, side], 2, 30, cut, side, {0: e_same, 1: e_self}, beyond, bar=20)
    assert out2.endswith(beyond) and abs(len(out2) - cut - len(beyond)) <= 5
    H._SIDE_CACHE.clear()


def test_the_reference_past_the_window_joins_only_where_it_is_the_reads_vote(R):
    # P1 fix 4 (2026-10-09, 108_C BND 876112 / 2141594): past the window P1 wrote the REFERENCE of the extent read's
    # outermost placed block, assuming that a block placed at >= COPY_ID (0.95) is the reference. A block placed at
    # 0.98 is another VERSION of that sequence (a relative strain's copy, 1.4-1.8 % divergent): every junction read
    # carries it and none the reference, yet the reference was written past the window (46 / 62 edits from what the
    # reads say). The reference joins now only where it is what the reads' vote writes past the window: every read
    # holding the window's end aligned from there to the reference, a difference carried by a strict majority of the
    # reads covering its position is the vote's; otherwise the side WAS aligned whole (`_reference_is_the_vote`).
    # 2026-10-12 (SR_bigevents_profile): the side keeps its window and the material past it is the reads' VOTE, the
    # reference with the differences a strict majority carries applied (`_vote_beyond`): the whole-half fallback was
    # 95 % of big-events' time on a non-competitively mapped strain case (every relative's flank votes its version).
    # Synthetic: an insertion at 150000 whose right flank is the reference for 700 bases, then a 1.5 % divergent
    # version of the next 3.3 kb (the window ends 500 bases into the flank, before the divergence).
    import edlib
    from finddel import haplotype as H
    from finddel.haplotype import junction_window
    ref = R["ref"]
    for seed in (31, 32):
        rng = random.Random(seed)
        nov = _rand(1000, rng)
        version = _mutate(ref[150700:154000], 0.015, rng)
        donor = ref[:150000] + nov + ref[150000:150700] + version + ref[154000:]
        win, ident = {}, {}
        for k in range(8):
            st = 150000 - 2500 - rng.randrange(1500)
            s = donor[st:150000 + 1000 + 3500 + rng.randrange(2500)]
            win[f"r{k}"] = (_hifi_err(s, rng, max(1, len(s) // 2000)), 150000 - st)
            ident[f"r{k}"] = 0.999
        w = junction_window(win, "c1", R["ri"], 150000, "R", ident=ident, identity=0.98)
        H._SIDE_CACHE.clear()
        whole, jo = consensus_at(win, min_support=2, ident=ident, identity=0.98)
        new, jn = consensus_at(win, min_support=2, ident=ident, identity=0.98, window=w)
        truth = nov + ref[150000:150700] + version + ref[154000:160000]
        d_whole = edlib.align(whole[jo:], truth, mode="SHW")["editDistance"]
        d_new = edlib.align(new[jn:], truth, mode="SHW")["editDistance"]
        assert d_new <= d_whole + 3, (seed, d_new, d_whole)        # the reads' version, not the reference
        assert w is not None and w[4] is not None                 # the right side keeps its window ...
        d_ref = edlib.align(new[jn:], nov + ref[150000:160000], mode="SHW")["editDistance"]
        assert d_ref > d_new + 30, (seed, d_ref, d_new)           # ... and what follows it is the version, not the reference
        # the left side's flank IS the reference: its window and the reference past it stay
        assert w is not None and w[1] is not None and new[:jn].endswith(whole[:jo][-200:])
        H._SIDE_CACHE.clear()


@pytest.mark.skipif(__import__("shutil").which("abpoa") is None, reason="abpoa not on PATH")
def test_window_memo_keys_never_cross_and_complemented_windows_are_derived(monkeypatch):
    # P1 + P2 (rebase, 2026-10-08): a junction window's alignment has its own memo key (prefix ("window", r)), so a
    # whole-part consensus is never returned for a windowed request or the reverse, even when the cut parts equal the
    # whole parts; the complemented cut parts of an inversion's other junction (same order, same extent row) take the
    # complement of the memoized window consensus without a second MSA, equal to what abpoa computes on them
    from finddel import haplotype as H
    rng = random.Random(23)
    base = _rand(2000, rng)
    parts = [_indel_mutate(base[:n], 0.01, rng) for n in (2000, 1900, 1700, 1500)]
    parts = sorted(parts, key=lambda s: (-len(s), s))
    rep = parts[1]
    comp = lambda p: p.translate(str.maketrans("ACGTN", "TGCAN"))
    calls = []
    real = H._abpoa_msa
    monkeypatch.setattr(H, "_abpoa_msa", lambda ps: calls.append(1) or real(ps))
    H._SIDE_CACHE.clear()
    whole = H._side_consensus(parts, 2, 12)
    # a window as long as the extent read: the cut parts are the whole parts, and the key still differs
    job = H._window_job(parts, 2, 12, len(rep), rep, {})
    assert job[1] == [p.upper() for p in parts] and job[0] not in H._SIDE_CACHE
    n0 = len(calls)
    a = H._side_consensus(parts, 2, 12, cut=1000, rep=rep, ends={}, beyond="ACGT")
    assert len(calls) == n0 + 1 and a != whole
    b = H._side_consensus([comp(p) for p in parts], 2, 12, cut=1000, rep=comp(rep), ends={}, beyond="TGCA")
    assert len(calls) == n0 + 1                                     # derived from the complement
    H._SIDE_CACHE.clear()
    c = H._side_consensus([comp(p) for p in parts], 2, 12, cut=1000, rep=comp(rep), ends={}, beyond="TGCA")
    assert len(calls) == n0 + 2 and b == c                           # abpoa on the complements itself agrees
    assert b[:-4] == comp(a[:-4])
    H._SIDE_CACHE.clear()


def test_schedule_a_piece_of_exactly_slack_bases_is_not_its_own_predecessor():
    """ERR13656089 1_L group 597: a read cut by five 54-100 bp deletions left a piece of exactly `slack` (= min_piece,
    50) query bases; _schedule searched the predecessor among ALL hits, that piece ended at its own q_st + slack and
    found itself (prev[i] == i), and the back-trace appended it forever (big-events at 240-336 GB). The predecessor
    is searched among the earlier hits only; the chain holds every piece once and the call returns."""
    from finddel.haplotype import _Hit, _schedule
    slack = 50
    spans = [(0, 4025), (4025, 4075), (4075, 7894)]           # the middle piece is exactly `slack` bases long
    hits = []
    for a, b in spans:
        h = _Hit(a, b, a, b, "c", 1, 60, 0.999, 1)
        h.weight = float(b - a)
        hits.append(h)
    hits[1].forced = True; hits[1].weight += 1e9                 # as in describe(): the chain must hold it
    chain = _schedule(hits, slack)
    assert [(h.q_st, h.q_en) for h in chain] == spans         # one chain, every piece once, in query order
    # two hits ending at the same base: an overlap beyond the slack still excludes the shorter one, whatever
    # the input order (the sort by (q_en, q_st) decides which is "earlier")
    a, b = _Hit(0, 100, 0, 100, "c", 1, 60, 0.999, 1), _Hit(40, 100, 40, 100, "c", 1, 60, 0.999, 1)
    a.weight, b.weight = 100.0, 60.0
    assert [(h.q_st, h.q_en) for h in _schedule([b, a], slack)] == [(0, 100)]


# ------------------------------------------------------------------------------- M122: the SA identity rule
def _split_read_bam(d, ref: str, nm_supp: int) -> str:
    """One read [ref 100000-104999][ref 120000-122999] written as minimap2 writes a split read: a primary `5000M3000S`
    and a soft-clipped supplementary `5000S3000M` with NM `nm_supp`, each SA tag naming the other segment."""
    seq = ref[100000:105000] + ref[120000:123000]
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": len(ref)}]}
    raw, bam = str(d / f"split{nm_supp}.raw.bam"), str(d / f"split{nm_supp}.bam")
    with pysam.AlignmentFile(raw, "wb", header=header) as out:
        for flag, start, cigar, nm, sa in ((0, 100000, "5000M3000S", 0, f"c1,120001,+,5000S3000M,60,{nm_supp};"),
                                           (2048, 120000, "5000S3000M", nm_supp, "c1,100001,+,5000M3000S,60,0;")):
            a = pysam.AlignedSegment()
            a.query_name, a.query_sequence, a.flag = "r1", seq, flag
            a.reference_id, a.reference_start, a.mapping_quality, a.cigarstring = 0, start, 60, cigar
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            a.set_tag("NM", nm)
            a.set_tag("SA", sa)
            out.write(a)
    pysam.sort("-o", bam, raw)
    pysam.index(bam)
    return bam


def test_a_supplementary_below_the_analysis_identity_shows_no_junction_in_the_read_windows(R):
    # signals.py: a supplementary aligned below the analysis identity defines no junction (round 18 (e), the near
    # set's 82 % segment); big-events' read windows read the BAM again and must apply the same rule (M122)
    bam_low, bam_ok = _split_read_bam(R["dir"], R["ref"], 540), _split_read_bam(R["dir"], R["ref"], 3)
    rules = dict(min_mapq=20, sa_min_identity=0.995)
    with pysam.AlignmentFile(bam_ok) as fh:
        assert "r1" in read_windows(fh, "c1", 120001, "L", gap_rules=rules)    # 0.999: the junction is the read's
    with pysam.AlignmentFile(bam_low) as fh:
        assert "r1" not in read_windows(fh, "c1", 120001, "L", gap_rules=rules)   # 0.82: no junction, as in signals
        assert "r1" in read_windows(fh, "c1", 120001, "L")                     # no analysis identity given: no rule


def _sched_hit(a, b, w, forced=False):
    from finddel.haplotype import _Hit
    h = _Hit(a, b, a, b, "c", 1, 60, 0.999, 1)
    h.weight = float(w) + (1e9 if forced else 0.0)
    h.forced = forced
    return h


def test_schedule_a_weak_hit_wedged_before_a_block_does_not_hide_the_good_earlier_chain_m166():
    """M166: best[i] took the chain ENDING AT the last compatible earlier hit, not the best chain ending at or before
    it, so a weak hit D wedged right before C (and incompatible with A) forced C onto D's chain: best = [1000, 50,
    950] and the back-trace returned [A] for [A, C] (weight 1900). In describe a short repeat-copy hit between two
    host blocks dropped the host return of a real deletion / insertion."""
    from finddel.haplotype import _schedule
    A, D, C = _sched_hit(0, 1000, 1000), _sched_hit(900, 1050, 50), _sched_hit(1100, 2000, 900)
    chain = _schedule([A, D, C], 50)
    assert [(h.q_st, h.q_en) for h in chain] == [(0, 1000), (1100, 2000)]
    # input order does not matter
    assert [(h.q_st, h.q_en) for h in _schedule([C, D, A], 50)] == [(0, 1000), (1100, 2000)]


def test_schedule_a_forced_hit_wins_against_a_heavier_unforced_chain():
    """A forced hit (an expected flank) carries a weight no chain without it can reach: the chain holds it even
    when an unforced hit covering the same bases is heavier and the forced hit's companions are light."""
    from finddel.haplotype import _schedule
    H = _sched_hit(0, 2000, 2000)                       # one long hit over everything
    F = _sched_hit(0, 100, 100, forced=True)            # the expected flank, incompatible with H
    C = _sched_hit(100, 2000, 1000)                     # a lighter continuation after F
    chain = _schedule([H, F, C], 50)
    assert [(h.q_st, h.q_en) for h in chain] == [(0, 100), (100, 2000)]
    # the forced hit alone against a heavier chain of two unforced hits
    X, Y = _sched_hit(0, 900, 900), _sched_hit(900, 2000, 1100)
    assert [(h.q_st, h.q_en) for h in _schedule([X, Y, F], 50)] == [(0, 100), (900, 2000)]


def test_schedule_matches_brute_force_on_random_intervals():
    """The chain's total weight equals the optimum over every subset of hits whose intervals, in (q_en, q_st)
    order, overlap by at most `slack` consecutively (n <= 8, exhaustive)."""
    from itertools import combinations
    from finddel.haplotype import _schedule
    rng = random.Random(20261014)
    for trial in range(300):
        n = rng.randint(1, 8)
        slack = rng.choice([0, 10, 50])
        hits = []
        for _ in range(n):
            a = rng.randint(0, 500); ln = rng.randint(1, 200)
            hits.append(_sched_hit(a, a + ln, rng.randint(1, 1000)))
        if rng.random() < 0.3:
            hits[rng.randrange(n)].forced = True; hits[rng.randrange(n)].weight += 1e9
        def valid(sub):
            s = sorted(sub, key=lambda h: (h.q_en, h.q_st))
            return all(s[k].q_en <= s[k + 1].q_st + slack for k in range(len(s) - 1))
        best = 0.0
        for k in range(1, n + 1):
            for sub in combinations(hits, k):
                if valid(sub):
                    best = max(best, sum(h.weight for h in sub))
        chain = _schedule(hits, slack)
        assert valid(chain), trial
        assert len(set(id(h) for h in chain)) == len(chain), trial
        assert abs(sum(h.weight for h in chain) - best) < 1e-6, (trial, slack, [(h.q_st, h.q_en, h.weight) for h in hits])


# ---------------------------------------------------- M174: the read windows obey the analysis identity for primaries
def _primary_bam(d, ref: str, tag: str, cigar: str, nm: int, seq: str, start: int = 100000) -> str:
    """One primary record of `seq` at `start` with `cigar` and NM `nm`, no SA."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": len(ref)}]}
    raw, bam = str(d / f"prim_{tag}.raw.bam"), str(d / f"prim_{tag}.bam")
    with pysam.AlignmentFile(raw, "wb", header=header) as out:
        a = pysam.AlignedSegment()
        a.query_name, a.query_sequence, a.flag = "r1", seq, 0
        a.reference_id, a.reference_start, a.mapping_quality, a.cigarstring = 0, start, 60, cigar
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        a.set_tag("NM", nm)
        out.write(a)
    pysam.sort("-o", bam, raw)
    pysam.index(bam)
    return bam


def test_a_primary_below_the_analysis_identity_shows_no_junction_in_the_read_windows(R):
    """REVIEW_bigevents_path.md finding 3 (M174): read_windows applied signals' identity rule to supplementaries
    (M122) and to no primary, so a 0.95-identity primary clipped at a junction entered the window, counted in
    SUPPORT and shifted the consensus while ID_MIN / LOW_IDENTITY were computed from other reads. One definition
    of an acceptable alignment (`signals.alignment_ok`'s identity: `read_identity`, event gaps excluded)."""
    ref = R["ref"]
    rules = dict(min_mapq=20, sa_min_identity=0.995)
    clipped = ref[100000:105000] + ref[120000:123000]
    low = _primary_bam(R["dir"], ref, "low", "5000M3000S", 250, clipped)          # identity 0.95: no evidence
    with pysam.AlignmentFile(low) as fh:
        assert "r1" not in read_windows(fh, "c1", 105000, "R", gap_rules=rules)
        assert "r1" in read_windows(fh, "c1", 105000, "R")                      # no analysis identity given: no rule
    ok = _primary_bam(R["dir"], ref, "ok", "5000M3000S", 3, clipped)              # 0.9994: the junction is the read's
    with pysam.AlignmentFile(ok) as fh:
        assert "r1" in read_windows(fh, "c1", 105000, "R", gap_rules=rules)
    # a carrier whose only "errors" are its own 2 kb deletion: the event gap is no error (read_identity)
    carrier = _primary_bam(R["dir"], ref, "del", "3000M2000D3000M", 2000, ref[100000:103000] + ref[105000:108000])
    with pysam.AlignmentFile(carrier) as fh:
        assert "r1" in read_windows(fh, "c1", 103000, "R", gap_rules=rules)
        assert "r1" in read_windows(fh, "c1", 105001, "L", gap_rules=rules)
    # a read placed on repeat-copy blocks alone is of the breakend's molecule and shows no junction of its own, like
    # a MAPQ < 20 read (the `placed` set, M119): the identity rule keeps it, measured over the whole alignment
    in_copy = dict(rules, block_is_repeat=lambda c, s, e: True)
    with pysam.AlignmentFile(ok) as fh:
        assert "r1" in read_windows(fh, "c1", 105000, "R", gap_rules=in_copy)
    with pysam.AlignmentFile(low) as fh:
        assert "r1" not in read_windows(fh, "c1", 105000, "R", gap_rules=in_copy)


# ------------------------------------------------------------------------------- M175: a repeat copy is no host anchor
def test_a_far_repeat_copy_inside_the_host_blocks_span_is_not_cut_out_of_it_as_a_tandem_copy(R):
    """stress_prophage_cells10_d100_s3 536913 (2,539 bp IS inserted 1.4 kb upstream of a native copy of itself): the
    left-clipped reads' tail is [IS copy][host 536914..], and with M166's heavier-copy chain the IS bases are placed on
    the NATIVE copy (same strand, unplaced, ending INSIDE the host hit's reference span). describe's "the aligner
    chained a second copy of the block before the departure into the host continuation" cut then split the forced host
    hit at that copy's end: ref 536914-540891 as a placed 'copy' piece plus a 540892-541022 continuation, the path
    became two-sided with the wrong anchors, never joined the insertion and 10 of its L reads were lost (support 24 ->
    14). That rule is about a PLACED host anchor ending at a with the next hit starting a copy-length before it; an
    unplaced repeat copy elsewhere says nothing about where the host hit's own copy begins."""
    ref, elem = R["ref"], R["elem"]
    P = 18000                                              # 0-based: the host resumes at ref[P], the element copy is at 20000
    assert ref[IS_AT[0]:IS_AT[0] + 1500] == elem
    seq = elem + ref[P:P + 4000]                           # [IS copy][host P..] = a left-clipped read's tail + host
    p = describe(seq, "c1", R["ri"], P + 1, P + 1, expect_l=P + 1)
    host = [x for x in p.pieces if x.kind == "ref" and x.placed and x.strand == 1]
    assert len(host) == 1 and host[0].r_st == P + 1 and host[0].r_en >= P + 4000 - 2, p.to_string()
    assert not any(getattr(x, "copy", False) for x in p.pieces), p.to_string()


def test_the_overlap_end_is_fixed_by_the_anchors_continuation_not_a_free_end_m195():
    # stress_prophage s3 526378 (tier 1 of 5cb3271): a 6 bp overlap AGCGTC whose read copy ends in G where the
    # reference has C. Aligned alone with a free end, "delete the C" and "substitute C by G" tie and the first ends
    # the copy one base early (the ALT lost the body's last base); aligned with the bases B continues into, the
    # substitution is the only reading and the copy keeps its 6 bases.
    from finddel.haplotype import _overlap_bases
    read = "AGCGTGGGCCGACTGCATAGCCGACCGAATCACCGA"
    assert _overlap_bases(read, 0, "AGCGTC", after="GGCCGACTGCATAGCCGACCGAATCACC") == "AGCGTG"
    assert _overlap_bases(read, 0, "AGCGTC") == "AGCGTG"                        # no continuation: the end nearest h
    rng = random.Random(11)
    ov = _rand(100, rng); after = _rand(30, rng)
    x2i = ov[:40] + ov[41:]                                                     # a read deletion inside the window
    assert _overlap_bases(x2i + after, 0, ov, after=after) == x2i
    x2j = ov[:40] + "T" + ov[40:]                                               # a read insertion inside the window
    assert _overlap_bases(x2j + after, 0, ov, after=after) == x2j
    x2d = ov[:-1]                                                               # the read really lacks the last base
    after2 = ("A" if ov[-1] != "A" else "C") + after[1:]                        # (not a homopolymer with the flank: a
    assert _overlap_bases(x2d + after2, 0, ov, after=after2) == x2d             # lost base shared with the flank is the
    assert _overlap_bases(x2d + ov[-1] + after[1:], 0, ov, after=ov[-1] + after[1:]) == ov   # flank's, the copy exact)


def test_the_overlap_copy_is_voted_with_the_material_m195(R):
    # M195 part 3a: the ALT of an insertion with junction homology is material + the copy of the overlap at the start
    # of the next anchor (part 2), one stretch of the described haplotype; `_vote_event` voted the material only and
    # kept the appended bases as the haplotype had them. A bridged allele's haplotype (molecules.py) carries the
    # REFERENCE flank from the re-entry base, a crossing-read closure one read's errors: sau E0014 1606121 (70 bp,
    # every read disagrees with the ALT's copy), kpn SRR32375298 2304405 (3 reads, 2 errors of the describing read,
    # the exact suffix stopped 197 bp short). The whole stretch is voted by the allele's reads.
    from finddel.haplotype import Event, Path
    from finddel.molecules import _vote_event
    ref = R["ref"]; rng = random.Random(31)
    p, h = 150000, 166
    core = ref[p - h:p]
    x2 = list(core)
    for i in (40, 100):                                                  # the relative's two sites in the copy
        x2[i] = "A" if x2[i] != "A" else "C"
    x2 = "".join(x2)
    M = _rand(1500, rng)
    l, r = ref[p - 2000:p], ref[p:p + 2000]
    carriers = {f"c{i}": (l[-1500 + 37 * i:] + M + x2 + r[:1500 - 37 * i], 1500 - 37 * i) for i in range(4)}
    hap = l + M + core + r                   # a bridged allele's haplotype: the reference flank from the re-entry base
    path = Path(hap, "c1", [], anchoring="two_sided")
    ev = Event("INS", p, p, alt=M + core, ins_size=len(M) + h, homlen=h, jr=p, jl=p - h + 1, q_st=2000, q_en=2000 + len(M))
    ev2 = _vote_event(path, ev, list(carriers), carriers)
    assert ref[p - 2000:ev2.start] + ev2.alt.upper() + ref[ev2.start:p + 2000] == l + M + x2 + r, ev2.alt[-40:]


def _m214_reads(extra, rng_seed=214):
    """A molecule host + insert whose insert begins with the next host base's letter (G): the representative is
    clipped after its last host base and carries `extra` as a 1-base insertion error right behind its junction, the
    three other reads matched the insert's first base and are clipped one base later."""
    rng = random.Random(rng_seed)
    host = _rand(3994, rng) + "TTTTTC"
    mol = host + "GTCAG" + _rand(7000, rng)
    J = len(host)                                                   # the molecule's junction: host | insert
    reads = {"rep": (mol[J - 2700:J] + extra + mol[J:J + 6000], 2700)}
    for n, (a, b) in {"r1": (1200, 4000), "r2": (900, 4500), "r3": (1500, 3000)}.items():
        reads[n] = (mol[J - a:J + 1 + b], a + 1)
    return mol, J, reads


def test_a_read_is_cut_at_the_base_that_maps_onto_the_representatives_junction():
    # M214 (the README example, BB001 648963, 2026-12-04): eight reads clip one base into a 25 kb insertion (its first
    # base G is the next host base), the representative sim2897 clips at the last host base and carries a 1-base
    # insertion error (T) right behind its junction. `_common_split` located each read's OWN junction base in the
    # representative (two representative bases behind its junction: the error and the G) and moved the read's cut by
    # that many READ bases; the read holds one base there, not two, so every read was cut one base too far left. The
    # eight left halves then outvoted the representative's last host base, the consensus junction index named the base
    # before it while the allele kept the representative's position: the tail began with the host base C, the walk's
    # seed carried it and the assembled insertion was 25,001 bp, one C too many at the left junction. The cut is the
    # read base the path aligns to the representative's junction (the inverse mapping), whatever lies between
    from finddel.haplotype import _common_split
    mol, J, reads = _m214_reads("T")
    cut = _common_split(reads)
    assert {n: cut[n][1] for n in sorted(cut)} == {"r1": 1200, "r2": 900, "r3": 1500, "rep": 2700}
    cons, jc = consensus_at(reads, min_support=2)
    assert cons[jc - 30:jc] == mol[J - 30:J] and cons[jc:jc + 30] == mol[J:J + 30]   # jc = the molecule's junction


@pytest.mark.parametrize("gap", [3, 40, 300])
def test_an_error_between_two_junctions_does_not_move_the_cut(gap):
    # M214, the general form: the reads of one molecule clip `gap` bases apart (a junction homology) and the
    # representative holds one base more (an insertion error) or one base less (a deletion error) between the two
    # junctions. The cut is the read base aligned to the representative's junction in both
    from finddel.haplotype import _common_split
    rng = random.Random(2140 + gap)
    mol = _rand(9000, rng)
    J = 4000
    e = J + gap // 2 + 1                                            # the error: between J and J + gap
    for rep_seq in (mol[J - 2700:e] + "A" + mol[e:J + 6000], mol[J - 2700:e] + mol[e + 1:J + 6000]):
        reads = {"rep": (rep_seq, 2700)}
        for n, (a, b) in {"r1": (1200, 4000), "r2": (900, 4500), "r3": (1500, 3000)}.items():
            reads[n] = (mol[J - a:J + gap + b], a + gap)            # clipped `gap` bases further along the molecule
        cut = _common_split(reads)
        assert {n: cut[n][1] for n in sorted(cut)} == {"r1": 1200, "r2": 900, "r3": 1500, "rep": 2700}
