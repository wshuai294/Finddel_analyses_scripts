"""finddel refine: repeat verdict and boundary refinement on a synthetic contig with a tandem array."""
import random, subprocess
import pandas as pd
import pysam
import pytest

from finddel.refine import Refiner, junctions_for_row
from finddel.vcf_out import write_vcf

RC = str.maketrans("ACGT", "TGCA")


def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


@pytest.fixture(scope="module")
def synth(tmp_path_factory):
    """Reference: 30 kb unique | 150 bp x 60 tandem array (9 kb) | 30 kb unique. Reads mapped with minimap2."""
    d = tmp_path_factory.mktemp("refine")
    rng = random.Random(11)
    left, unit, right = _rand(30000, rng), _rand(150, rng), _rand(30000, rng)
    ref = left + unit * 60 + right
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    reads = {}
    # (a) 2,000 bp deletion at 10001-12000 (1-based) carried by 3 reads; the flanks share 4 bp of micro-homology
    # so the placement is ambiguous by 4 bp: the truth interval is written leftmost.
    A, B = 10000, 12001                      # last kept / first kept base (1-based)
    donor = ref[:A] + ref[B - 1:]
    for k in range(3):
        s = 10000 - 4000 - 300 * k
        reads[f"del{k}"] = donor[s:s + 9000]
    # (b) a read clipped INSIDE the array: 300 bp novel, then array sequence from an arbitrary point in unit 8 and on
    # through the array end into 3 kb of unique flank (so the read itself maps with high MAPQ, but the 2 kb anchor
    # next to the junction lies entirely inside the array)
    arr0 = 30000
    reads["arr"] = _rand(300, rng) + ref[arr0 + 150 * 7 + 40: arr0 + 9000 + 3000]
    # (c) a read clipped in unique sequence: 300 bp novel + 2,500 bp unique from 50001
    reads["uniq"] = _rand(300, rng) + ref[50000:52500]
    with open(d / "reads.fa", "w") as f:
        for n, s in reads.items():
            f.write(f">{n}\n{s}\n")
    bam = d / "reads.bam"
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(d / "ref.fa"), str(d / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(bam), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(bam))
    return d, ref, A, B


def _row(**kw):
    base = dict(contig="c1", start=0, end=0, type="DEL", size=0, ins_size=0, support=1, support_l=1, support_r=0, edge=0,
                id_median=1.0, id_min=1.0, id_max=1.0, status="", reads="")
    base.update(kw)
    return base


def test_junctions():
    assert junctions_for_row(_row(type="BIG_CIGAR_DEL", start=101, end=200)) == [("R", 100), ("L", 201)]
    assert junctions_for_row(_row(type="INS_PAIR", start=500, end=500)) == [("R", 500), ("L", 501)]
    assert junctions_for_row(_row(type="CLIP_L_ONLY", start=700, end=700)) == [("L", 700)]
    assert junctions_for_row(_row(type="XCTG_LINK", start=1, end=1)) == []


def test_deletion_unique_and_refined_to_leftmost(synth):
    d, ref, A, B = synth
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    # the caller reported the deletion 3 bp to the right of the leftmost placement
    hom_left = 0
    while ref[A - 1 - hom_left] == ref[B - 2 - hom_left]:
        hom_left += 1
    hom_right = 0
    while ref[A + hom_right] == ref[B - 1 + hom_right]:
        hom_right += 1
    row = _row(type="BIG_CIGAR_DEL", start=A + 1 + 3, end=B - 1 + 3, size=2000, support=3, reads="del0,del1,del2")
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique", out
    assert out["refine_read"].startswith("del")
    assert out["start"] == A + 1 - hom_left and out["end"] == B - 1 - hom_left, (out, hom_left)
    assert out["size"] == 2000 and out["homlen"] == hom_left + hom_right


def test_clip_inside_tandem_array_is_repeat(synth):
    """The 2 kb anchor next to the junction lies entirely inside the array (59 copies); the read's own contiguous
    block runs through the array end into 3 kb of unique flank and places the junction (rule 3). Until 2026-09-23
    this test asserted `repeat` for the full read too, and passed only because mappy's partial chains of the block
    on its own diagonal counted as copies (`test_a_partial_chain_of_the_anchor_on_its_own_diagonal_is_the_anchor_itself`)."""
    d, ref, A, B = synth
    a = next(x for x in pysam.AlignmentFile(str(d / "reads.bam")) if x.query_name == "arr")
    row = _row(type="CLIP_L_ONLY", start=a.reference_start + 1, end=a.reference_start + 1, size=300, ins_size=300, reads="arr")
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"), retest_full_anchor=False)
    out = rf.refine_row(row)
    assert out["refine_status"] == "repeat", (out, a.reference_start, a.mapq, a.cigarstring[:40])
    assert out["refine_alt_locus"]
    out = Refiner(str(d / "ref.fa"), str(d / "reads.bam")).refine_row(dict(row))
    assert out["refine_status"] == "unique" and out["refine_reads_tested"] == 1, out


def test_clip_in_unique_sequence_is_unique(synth):
    d, ref, A, B = synth
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    row = _row(type="CLIP_L_ONLY", start=50001, end=50001, size=300, ins_size=300, reads="uniq")
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique" and out["start"] == 50001 and out["refine_read"] == "uniq", out


def test_vcf_drops_repeat_rows_and_reports_refinement(synth, tmp_path):
    d, ref, A, B = synth
    cols = list(_row().keys()) + ["refine_read", "refine_status", "refine_reads_tested", "refine_alt_locus", "homlen", "orig_start", "orig_end"]
    rows = [dict(_row(type="BIG_CIGAR_DEL", start=A + 1, end=B - 1, size=2000, support=3, reads="del0"),
                 refine_read="del0", refine_status="unique", refine_reads_tested=1, refine_alt_locus="", homlen=4, orig_start=A + 4, orig_end=B + 2),
            dict(_row(type="CLIP_L_ONLY", start=31090, end=31090, size=300, ins_size=300, reads="arr"),
                 refine_read="arr", refine_status="repeat", refine_reads_tested=1, refine_alt_locus="c1:30500-32300:+", homlen="", orig_start=31090, orig_end=31090),
            dict(_row(type="CLIP_L_ONLY", start=50001, end=50001, size=300, ins_size=300, reads="uniq"),
                 refine_read="uniq", refine_status="short_anchor", refine_reads_tested=1, refine_alt_locus="", homlen="", orig_start=50001, orig_end=50001),
            dict(_row(type="BIG_SPLIT_DEL", start=31000, end=33000, size=2000, support=1, reads="arr"),
                 refine_read="arr", refine_status="mixed", refine_reads_tested=2, refine_alt_locus="c1:30500-32300:+", homlen="", orig_start=31000, orig_end=33000)]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(d / "ref.fa"), str(out), min_support=1) == 2
    recs = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
    assert len(recs) == 2
    assert "PRECISE" in recs[0][7] and "REFINE_READ=del0" in recs[0][7] and "HOMLEN=4" in recs[0][7] and f"ORIG_POS={A+4},{B+2}" in recs[0][7]
    assert "REFINE_STATUS=short_anchor" in recs[1][7] and "PRECISE" not in recs[1][7]


@pytest.fixture(scope="module")
def two_contigs(tmp_path_factory):
    """c1 carries a clipped read in unique sequence; c2 is a second contig holding an identical copy of that
    sequence (alternative-allele contig). A third read's only alignment at its junction has MAPQ 0."""
    d = tmp_path_factory.mktemp("refine2")
    rng = random.Random(23)
    left, right = _rand(20000, rng), _rand(20000, rng)
    shared = _rand(6000, rng)
    c1 = left + shared + right
    c2 = _rand(5000, rng) + shared + _rand(5000, rng)            # same 6 kb block on another contig
    dup_unit = _rand(4000, rng)
    c3 = _rand(20000, rng) + dup_unit + _rand(3000, rng) + dup_unit + _rand(20000, rng)   # two identical 4 kb copies
    with open(d / "ref.fa", "w") as f:
        for n, sq in (("c1", c1), ("c2", c2), ("c3", c3)):
            f.write(f">{n}\n" + "\n".join(sq[i:i + 80] for i in range(0, len(sq), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    reads = {"clipped": _rand(400, rng) + c1[20000 + 1000: 20000 + 1000 + 3000],       # clipped read, anchor inside the shared block
             # read: unique flank of c3, then copy 1 of dup_unit, then a NOVEL tail (its alignment at the copy is ambiguous
             # only if the anchor lies within the duplicated unit): 3.5 kb of copy + 400 novel
             "dupclip": c3[20000 - 500: 20000 + 3500] + _rand(400, rng),
             # the same clip, but the read starts INSIDE the copy: nothing in it distinguishes copy 1 from copy 2,
             # however long the anchor is taken
             "dupclip_in": c3[20000 + 500: 20000 + 3500] + _rand(400, rng)}
    with open(d / "reads.fa", "w") as f:
        for n, sq in reads.items():
            f.write(f">{n}\n{sq}\n")
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(d / "ref.fa"), str(d / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(d / "reads.bam"))
    return d


def test_other_contig_copy_is_not_a_repeat(two_contigs):
    d = two_contigs
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    a = next(x for x in pysam.AlignmentFile(str(d / "reads.bam")) if x.query_name == "clipped" and not x.is_secondary)
    row = _row(contig="c1", type="CLIP_L_ONLY", start=a.reference_start + 1, end=a.reference_start + 1, size=400, ins_size=400, reads="clipped")
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique", out
    assert out["refine_alt_contigs"] == "c2", out


def test_clip_whose_read_lies_entirely_in_a_duplicated_unit_is_repeat(two_contigs):
    """The read's whole alignment lies inside a duplicated 4 kb unit: no length of anchor tells copy 1 from copy 2,
    so the clip position carries no information whatever MAPQ minimap2 gave it."""
    d = two_contigs
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    a = next(x for x in pysam.AlignmentFile(str(d / "reads.bam")) if x.query_name == "dupclip_in" and not x.is_secondary)
    row = _row(contig="c3", type="CLIP_R_ONLY", start=a.reference_end, end=a.reference_end, size=400, ins_size=400, reads="dupclip_in")
    out = rf.refine_row(row)
    assert out["refine_status"] == "repeat", (out, a.mapq, a.cigarstring[:30], a.reference_start)
    assert out["refine_alt_locus"]


def test_clip_in_a_duplicated_unit_is_placed_by_the_unique_start_of_its_read(two_contigs):
    """Rule 3: the same clip, but this read begins 500 bp before the duplicated unit. Its 2 kb anchor is inside the
    unit and has a second copy, while its whole contiguous block (unique flank + 3.5 kb of the copy) has only one
    placement, so the junction is placed and the row survives."""
    d = two_contigs
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    a = next(x for x in pysam.AlignmentFile(str(d / "reads.bam")) if x.query_name == "dupclip" and not x.is_secondary)
    row = _row(contig="c3", type="CLIP_R_ONLY", start=a.reference_end, end=a.reference_end, size=400, ins_size=400, reads="dupclip")
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique" and out["start"] == a.reference_end, out
    assert Refiner(str(d / "ref.fa"), str(d / "reads.bam"), retest_full_anchor=False).refine_row(row)["refine_status"] == "repeat"


def test_inversion_keeps_outer_coordinates_and_reports_asymmetry(synth, monkeypatch):
    """An INV row's POS/END are not moved by refine; disagreeing junctions are reported as junction_asym."""
    d, ref, A, B = synth
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    from finddel.refine import JunctionResult
    monkeypatch.setattr(rf, "refine_junction", lambda contig, side, pos, names, check_tail, **kw:
                        JunctionResult(side, pos, "unique", read="x", refined=pos if side == "R" else pos - 15, tested=1))
    row = _row(type="INV", start=A + 1, end=B - 1, size=B - A - 1, support=4, reads="x")
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique" and "start" not in out and "end" not in out
    assert out["junction_asym"] == 15 and "INV junction bases" in out["refine_note"]


def _aln(cigar, pos, seq_len, header=None):
    h = header or pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "c1", "LN": 200000}]})
    a = pysam.AlignedSegment(h)
    a.query_name = "r"; a.reference_id = 0; a.reference_start = pos; a.mapping_quality = 60; a.cigarstring = cigar
    a.query_sequence = "A" * seq_len; a.set_tag("NM", 0)
    return a


def test_contiguous_anchor_stops_at_a_long_gap_inside_the_alignment(synth):
    """susan 604_C 159533->2465493: the far-side supplementary was `64M1D623M1764D725M`, two repeat pieces chained
    across a 1,764 bp reference gap. The anchor of a junction is the read sequence its own alignment places
    contiguously next to it: 700 bp here, not the 1,400 bp chain. Small indels (< 50 bp) do not cut it."""
    d, ref, A, B = synth
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    a = _aln("1000S700M1500D700M", 5000, 2400)          # query 1000-1699 -> ref 5000-5699, query 1700-2399 -> ref 7200-7899
    pairs = a.get_aligned_pairs(matches_only=True)
    assert rf._contiguous_anchor(pairs, 1000, "L") == 700      # anchor after the L junction at read index 1000 stops at the 1500 D
    assert rf._contiguous_anchor(pairs, 2400, "R") == 700      # anchor before an R junction at the alignment end
    b = _aln("1000S700M5D700M", 5000, 2400)
    assert rf._contiguous_anchor(b.get_aligned_pairs(matches_only=True), 1000, "L") == 1400
    c = _aln("3000M500S", 5000, 3500)
    assert rf._contiguous_anchor(c.get_aligned_pairs(matches_only=True), 3000, "R") == rf.W   # capped at anchor_len


def _tandem_fixture(tmp_path_factory, left_len: int, tag: str, right_len: int = 9000):
    """Reference: `left_len` unique | 150 bp x 60 tandem array | 20 kb unique. Two reads carry a deletion from the
    unique left flank (last kept base 10000) into unit 20 of the array: the R junction is unique, the L junction lies
    inside the array. With left_len = 20 kb the deletion is 12.85 kb and minimap2 aligns each read in ONE alignment
    with a CIGAR deletion (carrier); with 40 kb it is 32.85 kb and the reads are split (primary + supplementary).
    `right_len` is how far the read runs into the array: below 6,150 bp it stops inside the array (the L junction is
    unplaceable however long the anchor), above it the read leaves the array into the unique right flank and its own
    contiguous block places the junction (rule 3)."""
    d = tmp_path_factory.mktemp("refine_mixed_" + tag)
    rng = random.Random(31)
    left, unit, right = _rand(left_len, rng), _rand(150, rng), _rand(20000, rng)
    ref = left + unit * 60 + right
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    A = 10000                                   # last kept base (1-based)
    Bq = left_len + 150 * 19                     # 0-based index of the first kept base (unit 20)
    with open(d / "reads.fa", "w") as f:
        for k in range(2):
            f.write(f">mx{k}\n" + ref[A - 3000 - 200 * k:A] + ref[Bq:Bq + right_len + 300 * k] + "\n")
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(d / "ref.fa"), str(d / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(d / "reads.bam"))
    return d, ref, A, Bq + 1


def _interspersed_fixture(tmp_path_factory, left_len: int, tag: str):
    """Reference: `left_len` unique | R (6 kb) | 20 kb unique | R again | 20 kb unique. Two reads carry a deletion
    from the unique left flank (last kept base 10000) into a copy of R, 1 kb in, and stop 4 kb later, still inside
    the copy: that junction has no placement however long the anchor is (the read never leaves the copy, and the
    other copy explains it as well), while the left junction is unique. left_len 25 kb -> a ~16 kb deletion that
    minimap2 writes as one alignment (carrier); 40 kb -> ~31 kb, written as primary + supplementary."""
    d = tmp_path_factory.mktemp("refine_isp_" + tag)
    rng = random.Random(31)
    left, R, mid, right = _rand(left_len, rng), _rand(6000, rng), _rand(20000, rng), _rand(20000, rng)
    ref = left + R + mid + R + right
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    A = 10000                                          # last kept base (1-based), in the unique left flank
    Bq = left_len + 1000                               # 0-based first kept base, 1 kb into the first copy of R
    with open(d / "reads.fa", "w") as f:
        for k in range(2):
            f.write(f">mx{k}\n" + ref[A - 3000 - 200 * k:A] + ref[Bq:Bq + 4000 + 300 * k] + "\n")
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(d / "ref.fa"), str(d / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(d / "reads.bam"))
    return d, ref, A, _far_junction(d / "reads.bam")


def _far_junction(bam_path) -> int:
    """Where the aligner actually put the read's far side (1-based first kept base). Which copy of R it chose is
    arbitrary, and the candidate rows the pipeline builds carry ITS choice, so the fixture must use it too."""
    alns = [x for x in pysam.AlignmentFile(str(bam_path)) if x.query_name == "mx0" and not x.is_secondary]
    if len(alns) == 2:
        return max(a.reference_start for a in alns) + 1
    ref_pos, best = alns[0].reference_start, None
    for op, n in alns[0].cigartuples:
        if op == 2 and (best is None or n > best[0]):
            best = (n, ref_pos + n)
        if op in (0, 2, 3, 7, 8):
            ref_pos += n
    return best[1] + 1


@pytest.fixture(scope="module")
def mixed_del(tmp_path_factory):
    return _interspersed_fixture(tmp_path_factory, 40000, "split")


@pytest.fixture(scope="module")
def carrier_del(tmp_path_factory):
    return _interspersed_fixture(tmp_path_factory, 25000, "carrier")


@pytest.fixture(scope="module")
def out_of_array_del(tmp_path_factory):
    """Same site, but the reads run 9 kb from the junction: 6.15 kb of array and then out into the unique right
    flank, so their own contiguous block places the array-side junction (rule 3)."""
    return _tandem_fixture(tmp_path_factory, 40000, "outsplit", right_len=9000)


def test_a_carrier_read_whose_block_never_leaves_the_copy_does_not_pin_the_repeat_side_junction(carrier_del):
    """Rule 2 (2026-09-18, grid v1 DEL 1226612-1229611) pinned the copy-side junction of a deletion from a CIGAR
    carrier whose one alignment runs from the unique left flank through the deletion into the repeat copy and never
    leaves it. Reversed on 2026-09-23 (shuai, the CPR stress test, M27): that read's block on the copy side is
    anchored in no unique base, the aligner chose the copy among the element's copies, and the same read reads as an
    insertion of the element at the unique junction (s2 308295: four such reads made a 2,947 bp deletion out of an IS
    insertion). The row is `mixed` and becomes the one-sided clip at the unique junction; the pin still applies when
    the read's block reaches beyond the copy (`alt_covers` False)."""
    d, ref, A, B = carrier_del
    alns = [x for x in pysam.AlignmentFile(str(d / "reads.bam")) if x.query_name == "mx0" and not x.is_secondary]
    assert len(alns) == 1 and not alns[0].has_tag("SA") and any(op == 2 and n >= 15000 for op, n in alns[0].cigartuples)
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    row = _row(type="BIG_CIGAR_DEL", start=A + 1, end=B - 1, size=B - 1 - A, support=2, support_l=2, reads="mx0,mx1")
    out = rf.refine_row(row)
    assert out["refine_status"] == "one_sided", out
    assert out["type"] == "CLIP_R_ONLY" and "lies in a repeat" in out["refine_note"] and abs(out["start"] - A) <= 5, out


def test_deletion_with_one_junction_in_a_repeat_becomes_a_one_sided_breakpoint(mixed_del, tmp_path):
    """A two-sided SPLIT row whose far junction lies in a repeat is no longer dropped as `mixed`: the uniquely placed
    junction is reported as a one-sided breakpoint with the deciding read's tail, and the VCF writes it as a BND
    whose ALT carries that tail (shuai, 2026-09-18). Split segments are placed independently, so rule 2 does not apply."""
    d, ref, A, B = mixed_del
    alns = [x for x in pysam.AlignmentFile(str(d / "reads.bam")) if x.query_name == "mx0" and not x.is_secondary]
    assert len(alns) == 2, [a.cigarstring[:30] for a in alns]          # primary + supplementary
    Aj = min(alns, key=lambda a: a.reference_start).reference_end      # the aligner's own R junction (1-based)
    assert abs(Aj - A) <= 5
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    row = _row(type="BIG_SPLIT_DEL", start=A + 1, end=B - 1, size=B - 1 - A, support=2, support_l=2, reads="mx0,mx1")
    out = rf.refine_row(row)
    assert out["refine_status"] == "one_sided", out
    assert out["type"] == "CLIP_R_ONLY" and out["start"] == out["end"] == Aj and out["support_l"] == 2 and out["support_r"] == 0
    assert len(out["refine_tail"]) == out["size"] >= 4000 and out["refine_tail"][:200] in ref[B - 21:B + 220]
    assert "lies in a repeat" in out["refine_note"]
    # through refine_table -> VCF: one BND at A with the tail in ALT
    cols = list(_row().keys())
    tab = tmp_path / "t.tsv"
    pd.DataFrame([row], columns=cols).to_csv(tab, sep="\t", index=False)
    from finddel.refine import refine_table
    df = refine_table(str(tab), str(d / "ref.fa"), str(d / "reads.bam"), str(tmp_path / "r.tsv"))
    assert list(df["type"]) == ["CLIP_R_ONLY"] and int(df.iloc[0].start) == Aj
    out_vcf = tmp_path / "o.vcf"
    assert write_vcf(str(tmp_path / "r.tsv"), str(d / "ref.fa"), str(out_vcf), min_support=1) == 1
    rec = [l.split("\t") for l in out_vcf.read_text().splitlines() if not l.startswith("#")][0]
    assert int(rec[1]) == Aj and "SVTYPE=BND" in rec[7] and "ONE_SIDED=R" in rec[7] and "REFINE_STATUS=one_sided" in rec[7]
    assert rec[4].endswith(".") and len(rec[4]) == 1 + out["size"] + 1 and f"PARTIAL_R={out['size']}" in rec[7]


def test_a_partial_chain_of_the_anchor_on_its_own_diagonal_is_the_anchor_itself(out_of_array_del):
    """mappy returns, for a block that begins in a short tandem repeat, a PARTIAL chain of the block on its own
    diagonal (grid v4 seed 1 DEL 743248-743547 in the 60 bp x 60 array: the 8,055 bp block after the L junction
    chained from its 208th base, identity 0.985 in the window around the chain). Tested by its boundary alone that
    chain was another locus, so rule 3's retest called a block that runs 5 kb into unique sequence a repeat, and
    only rule (b) had rescued the row until round 17 gated the pin on `alt_covers` (2026-09-23). A same-strand hit
    on the anchor's own diagonal at the junction end is the anchor's own placement, whatever its extent; a copy one
    unit over has another diagonal and still counts."""
    from types import SimpleNamespace as H
    d, ref, A, B = out_of_array_del
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    anchor = ref[B - 1:B - 1 + 8000]                                          # L junction at B: 6.15 kb of array, then unique
    n = len(anchor)
    partial = H(ctg="c1", strand=1, r_st=B - 1 + 207, r_en=B - 1 + n, q_st=207, q_en=n, mlen=n - 207, blen=n - 207, mapq=0)
    unit_over = H(ctg="c1", strand=1, r_st=B - 1 + 150, r_en=B - 1 + 150 + n, q_st=0, q_en=n, mlen=n, blen=n, mapq=0)
    rf._loci = lambda seq: [(0.985, partial)]
    verdict, ident, alt, _, covers = rf._anchor_verdict(anchor, "c1", "L", B)
    assert verdict == "unique" and ident > 0.999 and alt is None and not covers, (verdict, ident, alt)
    anchor2 = ref[B - 1:B - 1 + 2000]                                         # inside the array: a copy one unit over
    partial2 = H(ctg="c1", strand=1, r_st=B - 1 + 207, r_en=B - 1 + 2000, q_st=207, q_en=2000, mlen=1793, blen=1793, mapq=0)
    unit_over = H(ctg="c1", strand=1, r_st=B - 1 + 150, r_en=B - 1 + 2150, q_st=0, q_en=2000, mlen=2000, blen=2000, mapq=0)
    rf._loci = lambda seq: [(0.985, partial2), (1.0, unit_over)]
    verdict, ident, alt, _, covers = rf._anchor_verdict(anchor2, "c1", "L", B)
    assert verdict == "repeat" and covers and ident > 0.999, (verdict, ident, alt)
    anchor_r = ref[A - 8000:A]                                                # an R junction at A: the same test at the other end
    partial_r = H(ctg="c1", strand=1, r_st=A - 8000, r_en=A - 300, q_st=0, q_en=8000 - 300, mlen=7700, blen=7700, mapq=0)
    rf._loci = lambda seq: [(0.96, partial_r)]
    assert rf._anchor_verdict(anchor_r, "c1", "R", A)[0] == "unique"


def test_read_leaving_the_array_places_the_junction_inside_it(out_of_array_del):
    """Rule 3 (shuai, 2026-09-18, simulation grid seed 2 REP 423949): the L junction lies inside a 9 kb tandem array,
    so every 2 kb anchor there has 59 copies, but each read's own alignment runs on out of the array into unique
    sequence. Tested over its whole contiguous block the junction is placed, and the row stays a complete deletion
    with exact coordinates instead of being dropped as `repeat` / reduced to a one-sided breakpoint."""
    d, ref, A, B = out_of_array_del
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    row = _row(type="BIG_SPLIT_DEL", start=A + 1, end=B - 1, size=B - 1 - A, support=2, support_l=2, reads="mx0,mx1")
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique", out
    assert out["start"] == A + 1 and out["end"] == B - 1 and out["size"] == B - 1 - A
    # the 2 kb window alone is ambiguous: without the retest the same row is `mixed` (one_sided)
    rf2 = Refiner(str(d / "ref.fa"), str(d / "reads.bam"), retest_full_anchor=False)
    assert rf2.refine_row(_row(type="BIG_SPLIT_DEL", start=A + 1, end=B - 1, size=B - 1 - A, support=2,
                               support_l=2, reads="mx0,mx1"))["refine_status"] == "one_sided"


@pytest.fixture(scope="module")
def inverted_copy(tmp_path_factory):
    """Reference: 20 kb unique | V (5 kb) | 10 kb unique | revcomp(V) | 20 kb unique. A read carries a 3 kb deletion
    whose left junction lies 1 kb inside V (its 2 kb left anchor is mostly V) and whose right junction is unique."""
    d = tmp_path_factory.mktemp("refine_invcopy")
    rng = random.Random(41)
    V = _rand(5000, rng)
    ref = _rand(20000, rng) + V + _rand(10000, rng) + V.translate(RC)[::-1] + _rand(20000, rng)
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    A = 24000                                    # last kept base, 4 kb into V (1-based)
    B = 27001                                    # first kept base (1-based), in the unique gap
    with open(d / "reads.fa", "w") as f:
        for k in range(2):
            f.write(f">iv{k}\n" + ref[A - 6000 - 300 * k:A] + ref[B - 1:B - 1 + 4000 + 200 * k] + "\n")
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(d / "ref.fa"), str(d / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(d / "reads.bam"))
    return d, ref, A, B


def test_opposite_strand_copy_is_not_a_repeat_for_a_same_strand_junction(inverted_copy):
    """Rule 1 (shuai, 2026-09-18, grid test case DEL 132863-142862 inside a 12 kb inverted repeat): the left anchor of
    the deletion has a reverse-complement copy 10 kb away. A|B cannot come from a locus holding revcomp(A), so that
    copy is no alternative placement: the junction is unique. For an inversion junction both strands still count."""
    d, ref, A, B = inverted_copy
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    row = _row(type="BIG_CIGAR_DEL", start=A + 1, end=B - 1, size=B - 1 - A, support=2, support_l=2, reads="iv0,iv1")
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique", out
    assert out["refine_alt_locus"] == "" and out["start"] == A + 1 and out["end"] == B - 1
    # the same anchor, judged as an inversion junction, sees the reverse-strand copy
    a = next(x for x in pysam.AlignmentFile(str(d / "reads.bam")) if x.query_name == "iv0" and not x.is_secondary)
    anchor = ref[A - 2000:A]
    assert rf._anchor_verdict(anchor, "c1", "R", A, same_strand_only=True)[0] == "unique"
    assert rf._anchor_verdict(anchor, "c1", "R", A, same_strand_only=False)[0] == "repeat"


def test_split_start_index_follows_the_left_segment(synth):
    """A split read's own part begins where its left segment ends on the read (the signals.py convention: left
    segment whole, right segment trimmed by the bases both aligned)."""
    from finddel.haplotype import split_start_index
    d, ref, A, B = synth
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    a = _aln("1000S1000M", 7000, 2000); a.set_tag("SA", "c1,1001,+,1097M903S,60,0;")     # overlap 97 on the read
    pairs = a.get_aligned_pairs(matches_only=True)
    assert split_start_index(a, pairs) == 1097
    assert rf._junction_query_index(a, "L", 7098, pairs) == 1097                          # ref key = base of read index 1097
    a = _aln("1000S1000M", 7000, 2000); a.set_tag("SA", "c1,1001,+,1000M1000S,60,0;")     # no overlap
    assert split_start_index(a, a.get_aligned_pairs(matches_only=True)) == 1000
    a = _aln("500S1000M500S", 7000, 2000); a.set_tag("SA", "c1,1001,+,2000M,60,0;")       # contained: no junction
    assert split_start_index(a, a.get_aligned_pairs(matches_only=True)) is None
    assert rf._junction_query_index(a, "L", 7001) is None
    a = _aln("1000H1000M", 7000, 1000); a.set_tag("SA", "c1,1001,+,1097M903H,60,0;")     # hard clip: query_sequence coordinates
    assert split_start_index(a, a.get_aligned_pairs(matches_only=True)) == 97
    a = _aln("1000S1000M", 7000, 2000); a.set_tag("SA", "c1,1001,-,1097M903S,60,0;")     # opposite strand: not the left segment
    assert split_start_index(a, a.get_aligned_pairs(matches_only=True)) == 1000
    # tandem-duplication junction: the read's left segment maps DOWNSTREAM (ref 8000-9500) and overlaps this alignment
    # on the read by the duplicated unit; that overlap is no homology to trim (fp_repeats d30_events 1001279)
    a = _aln("1000S1000M", 7000, 2000); a.set_tag("SA", "c1,8001,+,1500M500S,60,0;")
    assert split_start_index(a, a.get_aligned_pairs(matches_only=True)) == 1000
    a = _aln("1000S1000M", 7000, 2000)
    assert split_start_index(a, a.get_aligned_pairs(matches_only=True)) == 1000


@pytest.fixture(scope="module")
def homology_del(tmp_path_factory):
    """Unique 120 kb reference; a 32 kb deletion (last kept base A = 40000, first kept base B) whose first 40 deleted
    bases equal the first 40 kept bases after it: minimap2 aligns the homology in BOTH segments of the split reads
    (40 < max_shift 50: the leftmost placement is still within refine's shift limit; 543_C DEL_8 has 46)."""
    d = tmp_path_factory.mktemp("refine_homology")
    rng = random.Random(41)
    ref = list(_rand(120000, rng))
    A = 40000; B = A + 32001
    ref[B - 1:B - 1 + 40] = ref[A:A + 40]
    ref = "".join(ref)
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    with open(d / "reads.fa", "w") as f:
        for k in range(3):
            f.write(f">h{k}\n" + ref[A - 6000 - 300 * k:A] + ref[B - 1:B - 1 + 6000 + 200 * k] + "\n")
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(d / "ref.fa"), str(d / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(d / "reads.bam"))
    return d, ref, A, B


def test_split_deletion_with_junction_homology_is_refined_to_full_length(homology_del):
    from finddel.signals import iter_signals, SPLIT_DEL, _cigar_str_spans
    d, ref, A, B = homology_del
    sig = [s for s in iter_signals(str(d / "reads.bam")) if s.kind == SPLIT_DEL]
    assert sig and all(s.size == B - 1 - A and s.end - s.pos + 1 == s.size for s in sig), [(s.pos, s.end, s.size) for s in sig]
    # fixture sanity: the two segments overlap on the read
    bam = pysam.AlignmentFile(str(d / "reads.bam"))
    prim = [a for a in bam.fetch("c1") if not a.is_supplementary and not a.is_secondary]
    a = prim[0]; p_left, _, p_qry, _ = _cigar_str_spans(a.cigarstring)
    s_left, _, s_qry, _ = _cigar_str_spans(a.get_tag("SA").split(",")[3])
    assert min(p_left + p_qry, s_left + s_qry) - max(p_left, s_left) >= 30
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    out = rf.refine_row(_row(type="BIG_SPLIT_DEL", start=sig[0].pos, end=sig[0].end, size=sig[0].size, support=3, reads="h0,h1,h2"))
    assert out["refine_status"] == "unique", out
    assert out["size"] == B - 1 - A and out["end"] - out["start"] + 1 == out["size"] and int(out["homlen"]) >= 40, out


def test_deletion_pairs_r_and_l_from_the_same_read_before_the_mode(synth):
    """543_C DEL_8: a CIGAR carrier places the deletion left-aligned (A, B), split reads right-aligned (A+46, B+46)
    inside a 46 bp homology. The R mode came from the carrier and the L mode from the split reads: 9,616 bp reported
    as 9,662. Pairs are normalized per read first; the result is the common leftmost pair whatever the mix."""
    from finddel.refine import JunctionResult
    d, ref, A, B = synth
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    # synthetic homology-free positions: the leftmost pair of (A, B) is itself; a read shifted by +5 on both sides
    # is the same deletion only if the 5 bases match, so build the test on the synth deletion's real coordinates
    A0, B0, hom = rf._leftmost_deletion("c1", A, B)
    R = JunctionResult("R", A, "unique"); L = JunctionResult("L", B, "unique")
    R.by_read = {"cigar": A0, "split0": A0 + hom, "split1": A0 + hom}
    L.by_read = {"cigar": B0, "split0": B0 + hom, "split1": B0 + hom}
    # side modes would give (A0 + hom, B0 + hom) for L and R alike here, but the mixed case is (A0, B0 + hom):
    assert rf._paired_deletion("c1", [R, L], A0, B0 + hom)[:2] == (A0, B0)
    # no common read: the side values are normalized as before
    L.by_read = {"other": B0 + hom}
    assert rf._paired_deletion("c1", [R, L], A0 + hom, B0 + hom)[:2] == (A0, B0)


def test_read_whose_clip_continues_the_reference_has_no_junction(synth):
    """A soft clip whose bases are the reference continuing across the junction is an alignment artefact (the
    aligner ended the alignment inside a tandem array and re-placed the rest as a shifted segment), not a junction:
    grid seed 1 array 996195-1005194 produced a 5.5 kb 'duplication' from two such reads in 12 of 20 cases."""
    d, ref, A, B = synth
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    hdr = pysam.AlignmentFile(str(d / "reads.bam")).header
    arr0 = 30000                                        # the array starts here (0-based); unit 150 bp x 60
    j = arr0 + 150 * 30                                 # alignment begins 30 units into the array
    a = pysam.AlignedSegment(hdr)
    a.query_name, a.reference_id, a.reference_start, a.mapping_quality = "thru", 0, j, 60
    a.query_sequence = ref[j - 2000:j + 6000]           # 2 kb of array before j, then 6 kb through the array end
    a.cigartuples = [(4, 2000), (0, 6000)]
    assert rf._reads_through(a, "L", "c1", j + 1)       # the clip is exactly ref[j-2000:j]
    a.query_sequence = "".join("ACGT"[(i * 7) % 4] for i in range(2000)) + ref[j:j + 6000]
    assert not rf._reads_through(a, "L", "c1", j + 1)   # a novel prefix is a junction
    b = pysam.AlignedSegment(hdr)
    b.query_name, b.reference_id, b.reference_start, b.mapping_quality = "thru_r", 0, j - 6000, 60
    b.query_sequence = ref[j - 6000:j + 2000]
    b.cigartuples = [(0, 6000), (4, 2000)]
    assert rf._reads_through(b, "R", "c1", j)           # R junction = last aligned base (1-based) = j
    # through refine_row: a clip row carried only by such a read is a repeat-class artefact and leaves no record
    import tempfile, subprocess as sp
    bam = d / "thru.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as f:
        a.query_sequence = ref[j - 2000:j + 6000]
        f.write(a)
    pysam.index(str(bam))
    rf2 = Refiner(str(d / "ref.fa"), str(bam))
    out = rf2.refine_row(_row(type="CLIP_L_ONLY", start=j + 1, end=j + 1, size=2000, ins_size=2000, reads="thru"))
    assert out["refine_status"] == "repeat" and out["refine_alt_locus"].endswith("reads_through_junction"), out


@pytest.fixture(scope="module")
def inversion_in_repeat(tmp_path_factory):
    """Reference: 20 kb unique | R (6 kb) | 20 kb unique | R again | 20 kb unique. An 8 kb inversion starts 4 kb inside
    the first copy of R and ends 6 kb into the unique sequence after it, so its left junction's 2 kb anchor lies
    inside R (a second copy exists) while the right junction is unique. Three reads span the whole inversion."""
    d = tmp_path_factory.mktemp("refine_invrep")
    rng = random.Random(53)
    R = _rand(6000, rng)
    ref = _rand(20000, rng) + R + _rand(20000, rng) + R + _rand(20000, rng)
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    A, B = 24001, 32000                                 # first / last inverted base (1-based)
    donor = ref[:A - 1] + ref[A - 1:B].translate(RC)[::-1] + ref[B:]
    with open(d / "reads.fa", "w") as f:
        for k in range(3):
            f.write(f">inv{k}\n" + donor[A - 1 - 3000 - 200 * k:B + 3000 + 300 * k] + "\n")
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(d / "ref.fa"), str(d / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(d / "reads.bam"))
    return d, ref, A, B


def test_inversion_segment_placed_as_one_unit_pins_both_junctions(inversion_in_repeat, monkeypatch):
    """Rule 4 (shuai, 2026-09-18, grid seed 1 INV 51105-59104: 65 reads, dropped as `mixed`): the reads' inverted
    segment is ONE alignment covering the whole interval; it has no second placement (6 of its 8 kb are unique), so
    both junctions are placed by it although the left junction's own anchor lies in a repeat copy."""
    d, ref, A, B = inversion_in_repeat
    segs = [x for x in pysam.AlignmentFile(str(d / "reads.bam")) if x.query_name == "inv0" and not x.is_secondary]
    assert any(abs(x.reference_start + 1 - A) <= 5 and abs(x.reference_end - B) <= 5 and x.is_reverse for x in segs), \
        [(x.reference_start + 1, x.reference_end, x.is_reverse) for x in segs]
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    row = _row(type="INV", start=A, end=B, size=B - A + 1, support=3, reads="inv0,inv1,inv2")
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique", out
    assert "inverted segment" in out["refine_note"] and "lies in a repeat" in out["refine_note"], out
    monkeypatch.setattr(rf, "_inversion_segment_pin", lambda *a, **k: None)
    assert rf.refine_row(row)["refine_status"] == "mixed"


def test_deletion_ends_refined_by_different_reads_keep_the_reads_size(synth, monkeypatch):
    """Grid long seed 1: the R junction was decided by clip reads placed 1 bp right (inside the junction homology),
    the L junction by other clip reads placed leftmost; combining the two modes made a 99,999 bp deletion out of a
    100,000 bp one. Without a read that placed both ends the size the reads gave the row is kept and the interval is
    reported leftmost."""
    d, ref, A, B = synth                                        # deletion A+1 .. B-1, 2000 bp, micro-homology at the junction
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    from finddel.refine import JunctionResult
    hom_left = 0
    while ref[A - 1 - hom_left] == ref[B - 2 - hom_left]:
        hom_left += 1
    hom_right = 0
    while ref[A + hom_right] == ref[B - 1 + hom_right]:
        hom_right += 1
    assert hom_left >= 1                                        # (A, B) and (A - k, B - k), k <= hom_left, are the same deletion
    def fake(contig, side, pos, names, check_tail, **kw):
        # R placed at its rightmost representation (by one read), L at its leftmost (by another read)
        v = A if side == "R" else B - hom_left
        return JunctionResult(side, pos, "unique", read=side, tested=1, refined=v, by_read={side: v})
    monkeypatch.setattr(rf, "refine_junction", fake)
    out = rf.refine_row(_row(type="BIG_SPLIT_DEL", start=A + 1, end=B - 1, size=B - 1 - A, support=2, reads="R,L"))
    assert out["refine_status"] == "unique", out
    assert out["size"] == B - 1 - A and out["end"] - out["start"] + 1 == out["size"], out
    assert out["start"] == A + 1 - hom_left and out["homlen"] == hom_left + hom_right, out


@pytest.fixture(scope="module")
def tandem_dup(tmp_path_factory):
    """Unique reference; two reads carry a tandem duplication of [s, e] (25 kb: beyond minimap2's 20 kb long-join
    bandwidth, so the read is written as two segments and not as a CIGAR insertion): read = ref[..e] + ref[s..]."""
    d = tmp_path_factory.mktemp("refine_dup")
    rng = random.Random(61)
    ref = _rand(100000, rng)
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    s, e = 30001, 55000
    with open(d / "reads.fa", "w") as f:
        for k in range(2):
            f.write(f">dup{k}\n" + ref[s - 1 - 4000 - 300 * k:e] + ref[s - 1:e + 4000 + 200 * k] + "\n")
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(d / "ref.fa"), str(d / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(d / "reads.bam"))
    return d, ref, s, e


def test_duplication_junctions_are_taken_from_the_segment_that_ends_there(tandem_dup):
    """A DUP read's other segment runs straight through each junction; refine used to pick that segment for the read
    (carrier preference), find no junction in it and leave every DUP `short_anchor`. Only alignments with a junction
    at pos are candidates now, so a genuine tandem duplication in unique sequence refines to `unique` at its exact
    breakpoints."""
    d, ref, s, e = tandem_dup
    alns = [x for x in pysam.AlignmentFile(str(d / "reads.bam")) if x.query_name == "dup0" and not x.is_secondary]
    assert len(alns) == 2, [(a.reference_start + 1, a.reference_end, a.cigarstring[:20]) for a in alns]
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    out = rf.refine_row(_row(type="DUP", start=s, end=e, size=e - s + 1, support=2, support_l=2, reads="dup0,dup1"))
    assert out["refine_status"] == "unique", out
    assert out["start"] == s and out["end"] == e, out


def test_every_deletion_is_written_at_its_leftmost_placement(synth):
    """The last thing refine does: a deletion whose deleted block is a block of a tandem array is written at the
    array (the reads' own offset is the aligner's choice - see finddel/normalize.py and the four records of one
    event in grid v3 seed 1), a deletion in unique sequence is left where its reads put it."""
    from finddel.refine import canonical_deletions
    A0, A1 = 30001, 39000                      # the 150 bp x 60 array of the fixture
    df = pd.DataFrame([
        dict(contig="c1", start=A0 + 1207, end=A0 + 1207 + 448, type="BIG_CIGAR_DEL"),   # 449 bases, 3 units - 1
        dict(contig="c1", start=A0 + 3450, end=A0 + 3450 + 449, type="BIG_CIGAR_DEL"),   # 450 bases, 3 whole units
        dict(contig="c1", start=10001, end=12000, type="BIG_CIGAR_DEL"),                 # unique, 4 bp homology
        dict(contig="c1", start=A0 + 600, end=A0 + 600 + 448, type="CLIP_R_ONLY"),       # not a deletion
    ])
    d, _ref, _A, _B = synth
    out = canonical_deletions(df.copy(), str(d / "ref.fa"))
    assert (int(out.iloc[0].start), int(out.iloc[0].end)) == (A0, A0 + 448)
    arr = out.iloc[0]["array"]                 # the periodic walk may run a base or two into the flank by chance
    assert arr.startswith(f"{A0}-") and arr.endswith(":150") and abs(int(arr.split("-")[1].split(":")[0]) - A1) <= 3
    assert (int(out.iloc[1].start), int(out.iloc[1].end)) == (A0, A0 + 449)
    # this one moves by its micro-homology and by nothing else, and HOMLEN is that homology at the placement
    # reported (how far the interval could slide back to the right), measured here against the reference itself
    hom = 0
    while _ref[10000 - 1 - hom] == _ref[12000 - 1 - hom]:
        hom += 1
    assert (int(out.iloc[2].start), int(out.iloc[2].end)) == (10001 - hom, 12000 - hom)
    assert not out.iloc[2]["array"] and int(out.iloc[2]["homlen"]) == hom
    assert (int(out.iloc[3].start), int(out.iloc[3].end)) == (A0 + 600, A0 + 600 + 448)


@pytest.fixture(scope="module")
def is_copies(tmp_path_factory):
    """Reference: 20 kb | E1 | 15 kb | E2 | 15 kb | revcomp(E3) | 20 kb, three copies of a 1.4 kb element 2 % apart.
    Read `foreign`: 400 bp novel + a copy 0.3 % from E1 (a read of another genome whose copy is closest to E1).
    Read `host`: the same clip, then E1 and 2.5 kb of the unique flank after it."""
    d = tmp_path_factory.mktemp("refine_iscopies")
    rng = random.Random(61)
    elem = _rand(1400, rng)
    mut = lambda q, p: "".join(rng.choice("ACGT".replace(b, "")) if rng.random() < p else b for b in q)
    E1, E2, E3 = mut(elem, 0.01), mut(elem, 0.01), mut(elem, 0.01)
    ref = _rand(20000, rng) + E1 + _rand(15000, rng) + E2 + _rand(15000, rng) + E3.translate(RC)[::-1] + _rand(20000, rng)
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    novel = _rand(400, rng)
    with open(d / "reads.fa", "w") as f:
        f.write(">foreign\n" + novel + mut(E1, 0.003) + "\n")
        f.write(">host\n" + novel + ref[20000:20000 + 1400 + 2500] + "\n")
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(d / "ref.fa"), str(d / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(d / "reads.bam"))
    return d


def test_anchor_lying_inside_a_copy_of_a_diverged_element_is_a_repeat(is_copies):
    """Rule 5 (round 13). The foreign read's whole block is one copy of the element; the other copies are 2 % away,
    so the margin test (0.005) calls its placement unique and the junction would be reported in a genome the read
    never came from. A copy at identity >= 0.95 anywhere on the contig makes the anchor a repeat. The host read's
    contiguous block reaches 2.5 kb of unique flank: no copy covers it, rule 3's retest places it (unique)."""
    d = is_copies
    bam = pysam.AlignmentFile(str(d / "reads.bam"))
    al = {x.query_name: x for x in bam if not x.is_secondary and not x.is_supplementary}
    assert al["foreign"].mapping_quality >= 20 and abs(al["foreign"].reference_start - 20000) <= 5, (al["foreign"].mapping_quality, al["foreign"].reference_start)
    p = al["foreign"].reference_start + 1          # the clip's first aligned base, as the signals stage reports it
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    row = _row(type="CLIP_L_ONLY", start=p, end=p, size=400, ins_size=400, reads="foreign")
    out = rf.refine_row(row)
    assert out["refine_status"] == "repeat", out
    assert out["refine_alt_locus"].startswith("c1:"), out
    # the host read at the same junction is placed by its unique flank
    ph = al["host"].reference_start + 1
    out = rf.refine_row(_row(type="CLIP_L_ONLY", start=ph, end=ph, size=400, ins_size=400, reads="host"))
    assert out["refine_status"] == "unique" and abs(out["start"] - 20001) <= 5, out
    # without rule 5 (copy_identity above any real identity) the margin alone calls the foreign read unique: the old verdict
    old = Refiner(str(d / "ref.fa"), str(d / "reads.bam"), copy_identity=1.01)
    assert old.refine_row(row)["refine_status"] == "unique"


def test_a_tail_that_matches_a_copy_nearby_is_not_reference_flank(carrier_del):
    """2026-09-23 (stress test s2 311242): the tail test is directional. A tail that continues the reference from the
    junction on (R) or up to it (L) is reference flank; the same bases found 3 kb away are a copy, not a continuation,
    and the old window test (anywhere within len(tail) + 3 kb) called that "reference flank" and dropped an exact IS
    insertion beside a copy of its family."""
    d, ref, A, B = carrier_del
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    pos = 5000
    assert rf._tail_is_reference_flank(ref[pos:pos + 1500], "R", "c1", pos)            # continues from pos + 1 on
    assert rf._tail_is_reference_flank(ref[pos - 1 - 1500:pos - 1], "L", "c1", pos)   # continues up to pos - 1
    assert not rf._tail_is_reference_flank(ref[pos + 2900:pos + 4400], "R", "c1", pos)   # a copy 2.9 kb downstream
    assert not rf._tail_is_reference_flank(ref[pos + 2900:pos + 4400], "L", "c1", pos)
    assert not rf._tail_is_reference_flank(ref[pos - 4400:pos - 2900], "L", "c1", pos)


def _mapped(d, ref, reads: dict):
    """Write `ref` as c1 and `reads` ({name: sequence}) to `d`, map with minimap2, return the BAM path."""
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    (d / "reads.fa").write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(d / "ref.fa"), str(d / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(d / "reads.bam"))
    return str(d / "reads.bam")


def test_the_reads_that_decided_the_other_junction_do_not_use_up_the_read_budget(tmp_path):
    """Grid v4 seed 10 DEL 922423-922522 (2026-09-23): a 100 bp deletion inside an identical 2 kb interspersed copy,
    15 carriers. The three best-anchored reads of the R junction are the three that end soonest after it, inside
    the copy; tried first at the L junction (`prefer`, a deletion's R and L from one read) they were also the ONLY
    reads tried (max_reads 3), and the junction was `repeat` although other carriers leave the copy 3 kb into
    unique sequence. Preferred reads are tried first but do not use up the budget of the best-anchored reads."""
    rng = random.Random(7)
    left, cp, mid, right = _rand(20000, rng), _rand(2000, rng), _rand(20000, rng), _rand(20000, rng)
    ref = left + cp + mid + cp + right                      # the copy at 20000-21999 (0-based) and again at 42000
    A = 20000 + 900                                         # 0-based: deleted bases [A, A + 100)
    reads = {}
    for k in range(3):                                      # long left anchor, end 900 bp after the deletion, inside the copy
        reads[f"short{k}"] = ref[A - 12000 - 500 * k:A] + ref[A + 100:A + 100 + 900 + 30 * k]
    for k in range(2):                                      # 3 kb left anchor, leave the copy 3 kb into unique sequence
        reads[f"long{k}"] = ref[A - 3000 - 200 * k:A] + ref[A + 100:A + 100 + 4000 + 300 * k]
    bam = _mapped(tmp_path, ref, reads)
    rf = Refiner(str(tmp_path / "ref.fa"), bam)
    row = _row(type="BIG_CIGAR_DEL", start=A + 1, end=A + 100, size=100, support=5, support_l=5, reads=",".join(reads))
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique", out
    assert abs(out["start"] - (A + 1)) <= 5 and out["end"] - out["start"] == 99, out     # left-aligned by the homology


def test_an_insertion_carrier_whose_block_before_the_insert_lies_in_a_tandem_array_still_places_it(tmp_path):
    """Grid v4 seed 1 INS 974593 (2026-09-23): a 300 bp insertion inside a native 1,659 bp x 4 tandem array of the
    RHZ contig; the two carriers begin inside the array and leave it 1.5 kb beyond the insertion. Their block
    before the insert has a copy one unit over, so rule (b)'s `alt_covers` gate (made for a deletion up to a copy,
    M27) refused the pin and the exact CIGAR insertion was dropped as `mixed`. An insertion has one breakpoint:
    the I gap consumes no reference, the block inside the array names no far coordinate, and the unique side alone
    places it."""
    rng = random.Random(11)
    left, unit, right, novel = _rand(20000, rng), _rand(1600, rng), _rand(20000, rng), _rand(300, rng)
    ref = left + unit * 4 + right                           # array 20000-26399 (0-based)
    P = 20000 + 1600 * 3 + 200                              # 0-based index of the first base after the insertion (unit 4, 200 bp in)
    reads = {f"ins{k}": ref[P - 3000 - 400 * k:P] + novel + ref[P:P + 1400 + 2000 + 500 * k] for k in range(2)}   # 1.4 kb of array, then unique
    bam = _mapped(tmp_path, ref, reads)
    a = next(x for x in pysam.AlignmentFile(bam) if x.query_name == "ins0")
    assert any(op == 1 and n >= 290 for op, n in a.cigartuples), a.cigarstring
    rf = Refiner(str(tmp_path / "ref.fa"), bam)
    row = _row(type="INS", start=P, end=P, size=300, ins_size=300, support=2, support_l=2, reads="ins0,ins1")
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique", out
    assert abs(out["start"] - P) <= 5 and out["refine_note"] and "runs through both junctions" in out["refine_note"], out


def test_an_anchor_is_judged_at_the_reads_own_junction_not_the_rows(tmp_path):
    """Grid v4 seed 1 DEL 743248-743547 (2026-09-23): a 300 bp deletion in a 60 bp x 60 array, written by minimap2 at
    a different unit in every read (rounds 7 / 10). The array rule of `_candidate_alignments` accepts a read whose
    junction lies whole units from the row's placement, but the anchor cut at the read's junction was tested against
    the ROW's position, so its own placement, 205-437 bp away, was "another locus" and the 12-read deletion was
    repeat at both junctions. Every test of the anchor asks the read's own junction; the canonical placement is
    the last step of refine."""
    rng = random.Random(3)
    left, unit, right = _rand(20000, rng), _rand(60, rng), _rand(20000, rng)
    ref = left + unit * 60 + right                           # array 20000-23599 (0-based)
    D = 20000 + 60 * 30                                      # 0-based: 300 bp (5 units) deleted from unit 31
    reads = {f"arr{k}": ref[D - 6000 - 700 * k:D] + ref[D + 300:D + 300 + 5000 + 400 * k] for k in range(3)}
    bam = _mapped(tmp_path, ref, reads)
    placed = sorted({a.reference_start + sum(n for op, n in a.cigartuples[:i] if op in (0, 2, 7, 8)) for a in pysam.AlignmentFile(bam)
                     for i, (op, n) in enumerate(a.cigartuples) if op == 2 and n >= 250})
    assert placed, "no read carries the deletion"
    rf = Refiner(str(tmp_path / "ref.fa"), bam)
    A = placed[0] + 240                                      # the row four units right of the reads' placement (minimap2 left-aligns), inside the array
    row = _row(type="BIG_CIGAR_DEL", start=A + 1, end=A + 300, size=300, support=3, support_l=3, reads="arr0,arr1,arr2")
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique", out
    assert out["end"] - out["start"] == 299 and 20000 <= out["start"] <= 23600, out


def test_a_carrier_with_a_second_event_in_its_tail_still_pins_the_repeat_side(tmp_path):
    """Stress seeds 1-3 s2 202623 (round 18, 2026-09-24): cell 8 carries [IS_2540][878 bp host][IS_1448], the
    2,541 bp insertion sitting 221 bp inside an IS_1030 copy. The carrier's ONE alignment runs from unique flank
    through the 2544I into the 878 bp block (808 bp of the copy + 70 bp of host) and ends where IS_1448 begins,
    whose 454 bp tail gets a supplementary at another IS_1448 copy: an SA tag. `spans_event` demanded a read
    WITHOUT an SA, so the block after the insert (a repeat copy) was `repeat`, the row `mixed`, and the exact
    3-read insertion was dropped. The pin is a property of the deciding ALIGNMENT, which covers both junctions;
    what the rest of the read does elsewhere is another event of the same cell."""
    rng = random.Random(23)
    left, is1, spacer, right, novel, is2 = _rand(20000, rng), _rand(1000, rng), _rand(70, rng), _rand(30000, rng), _rand(2541, rng), _rand(1449, rng)
    ref = left + is1 + spacer + right[:10000] + is1 + right[10000:15000] + is2 + right[15000:]
    P = 20000 + 200                                          # 0-based first base after the insertion, 200 bp into copy A of is1
    reads = {f"cmp{k}": ref[P - 3000 - 400 * k:P] + novel + ref[P:P + 870] + is2[:454 + 100 * k] for k in range(2)}
    bam = _mapped(tmp_path, ref, reads)
    a = next(x for x in pysam.AlignmentFile(bam) if x.query_name == "cmp0" and not x.is_supplementary and not x.is_secondary)
    assert a.has_tag("SA") and any(op == 1 and n >= 2500 for op, n in a.cigartuples), a.cigarstring
    rf = Refiner(str(tmp_path / "ref.fa"), bam)
    row = _row(type="INS", start=P, end=P, size=2541, ins_size=2541, support=2, support_l=2, support_r=2, reads="cmp0,cmp1")
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique", out
    assert abs(out["start"] - P) <= 5 and "runs through both junctions" in out["refine_note"], out


# ---------------------------------------------------------------------------
# The M67 (net claim of one haplotype's operations), M64 (two placements of one
# deletion) and M78 (compound haplotypes) passes left refine on 2026-10-05: the
# junction graph decides them (tests/test_graph.py) and big-events writes the
# consensus walks. What stays here is the insertions' placement (haplotype.canonical_placement: M68 / M55).
# ---------------------------------------------------------------------------

def _mutate(seq, rate, rng):
    out = []
    for ch in seq:
        if rng.random() < rate:
            out.append(rng.choice([c for c in "ACGT" if c != ch]))
        else:
            out.append(ch)
    return "".join(out)


def test_an_insertion_inside_a_diverged_tandem_array_stays_at_the_reads_placement_m195(tmp_path):
    """M68 (HG002 chr20 59951039 and 6 siblings): the reads place an array expansion at some interior unit, GIAB
    writes it at the array's start, 518-670 bp left, and the exact left-shift is 0 because no unit is an exact copy.
    From 2026-09-29 to 2026-11-06 M68's band (the insert's 60 bp suffix against the reference before POS at >= 0.8,
    probe by probe) walked the record to the array's start with the ALT rotated: a haplotype that differs from the
    reads' by the units' divergence (M195: iso_pair_v1 sau INS_8, 47 substitutions against the relative where the
    reads' has 1). The record now stays at the reads' placement; the array is TANDEM_REPEAT's to name."""
    from finddel.haplotype import canonical_placement
    from finddel.vcf_out import _seq_id
    rng = random.Random(37)
    unit = _rand(100, rng)
    units = [_mutate(unit, 0.03, rng) for _ in range(8)]
    ref = _rand(30000, rng) + "".join(units) + _rand(30000, rng)     # array 30000-30799 (0-based)
    ins = "".join(_mutate(unit, 0.03, rng) for _ in range(6))        # 600 bp of array units
    (tmp_path / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(tmp_path / "ref.fa"))
    (tmp_path / "ins.fa").write_text(f">c1:30600-30600 INS\n{ins}\n")
    df = pd.DataFrame([
        dict(contig="c1", type="INS", start=30600, end=30600, size=600, ins_size=600, support=20, reads="r1,r2",
             id_median=0.999, id_min=0.998, refine_status="unique", refine_note="", alt_seq=_seq_id(ins),
             orig_start="", orig_end=""),
        # control: a novel insertion 5 kb away shares nothing with its left flank and must not move
        dict(contig="c1", type="INS", start=25000, end=25000, size=300, ins_size=300, support=5, reads="r3",
             id_median=0.999, id_min=0.998, refine_status="unique", refine_note="", alt_seq="",
             orig_start="", orig_end=""),
    ])
    rot = tmp_path / "rot.fa"
    out = canonical_placement(df.copy(), str(tmp_path / "ref.fa"), ins_fastas=[str(tmp_path / "ins.fa")], out_fasta=str(rot))
    k = 0                                                # the exact junction homology a 3 % unit may have by chance
    while ref[30600 - 1 - k] == ins[len(ins) - 1 - k]:
        k += 1
    assert int(out.at[0, "start"]) == 30600 - k and k < 100, out[["start", "refine_note"]]   # not at the array's start
    assert "array" not in str(out.at[0, "refine_note"])
    assert int(out.at[1, "start"]) == 25000                              # the novel insertion stays
    # the same expansion by EXACT copies of the units before the point is the same molecule written leftmost
    ins2 = ref[30000:30600]
    (tmp_path / "ins2.fa").write_text(f">c1:30600-30600 INS\n{ins2}\n")
    df2 = pd.DataFrame([dict(df.iloc[0].to_dict(), alt_seq=_seq_id(ins2))])
    out2 = canonical_placement(df2, str(tmp_path / "ref.fa"), ins_fastas=[str(tmp_path / "ins2.fa")], out_fasta=str(tmp_path / "rot2.fa"))
    pos2 = int(out2.at[0, "start"])
    alt2 = (tmp_path / "rot2.fa").read_text().split("\n")[1]
    assert pos2 <= 30000 and ref[:pos2] + alt2 + ref[pos2:] == ref[:30600] + ins2 + ref[30600:]


def test_a_block_and_novel_insertion_beside_its_own_block_stays_where_the_reads_put_it(tmp_path):
    """Host-block H5 (hostblock_s1 69564): the insert is [a copy of the block right before POS][689 novel bases].
    M68's probe ("the insert covers the reference left of POS anywhere") walked it into its own block, 1.0-1.3 kb off
    the truth. The suffix invariant: the insert's last bases are novel, no reference before POS equals them, the
    placement is the reads'."""
    from finddel.haplotype import canonical_placement
    from finddel.vcf_out import _seq_id
    rng = random.Random(69)
    ref = _rand(40000, rng)
    p = 20000
    ins = ref[p - 1700:p] + _rand(689, rng)
    (tmp_path / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(tmp_path / "ref.fa"))
    (tmp_path / "ins.fa").write_text(f">c1:{p}-{p} INS\n{ins}\n")
    row = dict(contig="c1", type="INS", start=p, end=p, size=len(ins), ins_size=len(ins), support=20, reads="r1",
               refine_status="unique", refine_note="", alt_seq=_seq_id(ins), orig_start="", orig_end="")
    out = canonical_placement(pd.DataFrame([row]), str(tmp_path / "ref.fa"), ins_fastas=[str(tmp_path / "ins.fa")],
                              out_fasta=str(tmp_path / "rot.fa"))
    k = 0                                                # the exact junction homology a random suffix may have
    while ref[p - 1 - k] == ins[len(ins) - 1 - k]:
        k += 1
    assert int(out.at[0, "start"]) == p - k and "array" not in str(out.at[0, "refine_note"]), out[["start", "refine_note"]]


def test_an_insertion_at_an_att_core_is_left_aligned_exactly_before_the_array_probes_m55(tmp_path):
    """M55: an element integrated at a 40 bp att core O is written after the R junction (the core's last base) as
    body + O. M68's 60 bp probes slid it 60 bp left over 20 host bases + O - the 0.8 band passes 20 random bases -
    and the record sat 20 bp left of the core with an ALT no read carries. With HOMLEN (the reads' junction
    homology) the insertion is first left-aligned exactly: it moves |O| bp to the base before the core with the ALT
    rotated to O + body, the reads' haplotype. Since 2026-10-05 the exact shift needs no HOMLEN: the common suffix of
    the reference and the ALT is the homology, measured on the sequence (haplotype.canonical_placement)."""
    from finddel.haplotype import canonical_placement
    from finddel.vcf_out import _seq_id
    rng = random.Random(55)
    ref = _rand(60000, rng)
    p, att = 30000, 40
    core, body = ref[p:p + att], _rand(5000, rng)
    ins = body + core                                         # as the walks + the core append write it after jr
    jr = p + att
    (tmp_path / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(tmp_path / "ref.fa"))
    (tmp_path / "ins.fa").write_text(f">c1:{jr}-{jr} INS\n{ins}\n")
    row = dict(contig="c1", type="INS", start=jr, end=jr, size=len(ins), ins_size=len(ins), support=20, reads="r1",
               id_median=0.999, id_min=0.998, refine_status="unique", refine_note="", alt_seq=_seq_id(ins),
               orig_start="", orig_end="", homlen=att)
    for homlen in (att, ""):
        rot = tmp_path / f"rot{homlen}.fa"
        out = canonical_placement(pd.DataFrame([dict(row, homlen=homlen)]), str(tmp_path / "ref.fa"),
                                  ins_fastas=[str(tmp_path / "ins.fa")], out_fasta=str(rot))
        pos = int(out.at[0, "start"])
        assert p - 5 <= pos <= p and int(out.at[0, "orig_start"]) == jr, out[["start", "orig_start", "refine_note"]]
        alt = rot.read_text().split("\n")[1]
        assert ref[:pos] + alt + ref[pos:] == ref[:p] + core + body + core + ref[p + att:]       # hl O body O hr


def test_refine_records_the_identity_of_every_uniquely_placed_read_per_junction(synth):
    """2026-10-03: `junction_ids` = R:...;L:... anchor identities of the uniquely placed reads refine tested, the
    evidence `finddel vcf` writes as JUNCTION_N995 / JUNCTION_ID (the audit's relative_strain / strain-mismatch
    reading, information only). Three exact carriers of the synth deletion: three identities >= 0.99 on each side."""
    d, ref, A, B = synth
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"))
    out = rf.refine_row(_row(type="BIG_CIGAR_DEL", start=A + 1, end=B - 1, size=2000, support=3, reads="del0,del1,del2"))
    assert out["refine_status"] == "unique"
    sides = dict(part.split(":") for part in out["junction_ids"].split(";"))
    assert set(sides) == {"R", "L"}
    for side, vals in sides.items():
        ids = [float(v) for v in vals.split(",")]
        assert 1 <= len(ids) <= 3 and all(v >= 0.99 for v in ids), (side, ids)




def test_a_replacement_whose_refined_interval_is_empty_is_an_insertion():
    """stress_circle s3 86372: a consensus described REP 86371-86372 by 1,999 bp, refine pinned the R junction at
    86372 and the L junction at 86373: nothing is replaced, the row is an INS after 86372 with the same insert."""
    from finddel.refine import empty_replacements
    df = pd.DataFrame([dict(type="REP", start=86373, end=86372, size=0, ins_size=1999, alt_seq="abc", refine_note=""),
                       dict(type="REP", start=1001, end=1100, size=100, ins_size=500, alt_seq="def", refine_note="")])
    out = empty_replacements(df)
    assert list(out["type"]) == ["INS", "REP"]
    assert (int(out.at[0, "start"]), int(out.at[0, "end"]), int(out.at[0, "size"]), out.at[0, "alt_seq"]) == (86372, 86372, 1999, "abc")


@pytest.fixture(scope="module")
def inplace_gap(tmp_path_factory):
    """A 20 kb deletion 20001-40000 (1-based). r2 is a split read whose supplementary begins 77 read bases after the
    primary ends, those bases being ref 40001-40077 (the supplementary's own in-place continuation; stress cpr_s3 /
    near_s3 DEL 401514-421513, read sim4274_c1). The other reads see one junction each (clips), so r2 is the only
    read deciding both junctions, as in the real case."""
    d = tmp_path_factory.mktemp("refine_inplace")
    rng = random.Random(77)
    ref = _rand(60000, rng)
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    h = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": 60000}]})
    recs = []

    def rec(name, seq, pos, cigar, flag=0, sa=None):
        a = pysam.AlignedSegment(h)
        a.query_name, a.flag, a.reference_id, a.reference_start = name, flag, 0, pos
        a.mapping_quality, a.cigarstring, a.query_sequence = 60, cigar, seq
        a.set_tag("NM", 0)
        if sa:
            a.set_tag("SA", sa)
        recs.append(a)
        return a

    r2 = ref[14000:20000] + ref[40000:47000]
    rec("r2", r2, 14000, "6000M7000S", sa="c1,40078,+,6077S6923M,60,0;")
    rec("r2", r2, 40077, "6077S6923M", flag=2048, sa="c1,14001,+,6000M7000S,60,0;")
    for k, st in enumerate((16000, 17000)):                    # R junction only: clipped at 20000
        rec(f"cr{k}", ref[st:20000] + _rand(800, rng), st, f"{20000 - st}M800S")
    for k, en in enumerate((44000, 45000)):                    # L junction only: re-enter at 40001
        rec(f"cl{k}", _rand(800, rng) + ref[40000:en], 40000, f"800S{en - 40000}M")
    with pysam.AlignmentFile(str(d / "u.bam"), "wb", header=h) as out:
        for a in recs:
            out.write(a)
    pysam.sort("-o", str(d / "reads.bam"), str(d / "u.bam"))
    pysam.index(str(d / "reads.bam"))
    return d, ref


def test_split_read_gap_continuing_its_segment_moves_the_junction(inplace_gap):
    """The read's L junction is where its own reference continuation begins (40001), not where the aligner started
    the supplementary (40078); the R junction of the primary stays at its last base. One reading rule
    (signals.continuation_owner) for signals, describe and the read-level junction."""
    from finddel.haplotype import junction_query
    d, ref = inplace_gap
    fetch = lambda c, s, e: ref[max(s, 0):e]
    bam = pysam.AlignmentFile(str(d / "reads.bam"))
    sup = next(a for a in bam.fetch("c1", 40000, 40200) if a.query_name == "r2" and a.is_supplementary)
    pri = next(a for a in bam.fetch("c1", 19000, 20000) if a.query_name == "r2" and not a.is_supplementary)
    assert junction_query(sup, "L", 40001, fetch=fetch) == (6000, 40001)
    assert junction_query(pri, "R", 20000, fetch=fetch) == (6000, 20000)
    # no reference: nothing to read the gap against
    assert junction_query(sup, "L", 40078) == (6077, 40078)
    # a neighbour signals.py pairs with nothing (MAPQ 0) gives the gap no reading
    sup.set_tag("SA", "c1,14001,+,6000M7000S,0,0;")
    assert junction_query(sup, "L", 40078, fetch=fetch, gap_rules=dict(min_mapq=20)) == (6077, 40078)
    # a segment of another contig between the two on the read does not decide what the bases are: the 127 read
    # bases after the c1 segment's end (19950) ARE ref 19951-20000 + ref 40001-40077, the two segments' own
    # continuations, whatever placement another contig offered 40 of them (an alternative contig holds host
    # sequence). The longer stretch is read first, so the 1 bp junction homology (ref 20000 = ref 40000) goes to
    # B's side: the junction at 40000, one base before HEAD's whole-gap reading puts it when the gap is B's alone
    sup.set_tag("SA", "c1,14001,+,5950M7050S,60,0;c2,101,+,5950S40M7010S,60,0;")
    assert junction_query(sup, "L", 40078, fetch=fetch) == (5999, 40000)


def test_refine_split_read_with_an_in_place_gap_is_consistent(inplace_gap):
    """cpr_s3 / near_s3 DEL 401514-421513: refine took sim4274_c1's L junction at the supplementary's first aligned
    base 77 bp past the truth, the only read deciding both junctions, and wrote the row `inconsistent`."""
    d, ref = inplace_gap
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"), min_identity=0.98)
    out = rf.refine_row(_row(type="DEL", start=20001, end=40000, size=20000, support=5, support_l=5,
                             reads="r2,cr0,cr1,cl0,cl1"))
    assert out["refine_status"] == "unique", out
    # 20001-40000 left-aligned over the 1 bp junction homology (ref 20000 = ref 40000 = G)
    assert (out["start"], out["end"], out["homlen"]) == (20000, 39999, 1), out


@pytest.fixture(scope="module")
def spacer_gap(tmp_path_factory):
    """near_s3 875261: a deletion 20001-39715 and a 1,446 bp insertion at 40000 on one haplotype. r2 is a split read
    whose supplementary begins at 40001, the 1,731 read bases before it being ref 39716-40000 (the 285 bp spacer, in
    place) and the insert; the aligner placed no segment on the spacer. The other reads see one junction each."""
    d = tmp_path_factory.mktemp("refine_spacer")
    rng = random.Random(79)
    ref = _rand(60000, rng)
    ins = _rand(1446, rng)
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    h = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": 60000}]})
    recs = []

    def rec(name, seq, pos, cigar, flag=0, sa=None):
        a = pysam.AlignedSegment(h)
        a.query_name, a.flag, a.reference_id, a.reference_start = name, flag, 0, pos
        a.mapping_quality, a.cigarstring, a.query_sequence = 60, cigar, seq
        a.set_tag("NM", 0)
        if sa:
            a.set_tag("SA", sa)
        recs.append(a)
        return a

    g = 285 + 1446
    r2 = ref[14000:20000] + ref[39715:40000] + ins + ref[40000:47000]
    rec("r2", r2, 14000, f"6000M{g + 7000}S", sa=f"c1,40001,+,{6000 + g}S7000M,60,0;")
    rec("r2", r2, 40000, f"{6000 + g}S7000M", flag=2048, sa=f"c1,14001,+,6000M{g + 7000}S,60,0;")
    for k, st in enumerate((16000, 17000)):                    # the deletion's R junction only: clipped at 20000
        rec(f"cr{k}", ref[st:20000] + _rand(800, rng), st, f"{20000 - st}M800S")
    for k, en in enumerate((41000, 42000)):                    # its L junction: the spacer and on, clipped before
        rec(f"cl{k}", _rand(800, rng) + ref[39715:en], 39715, f"800S{en - 39715}M")
    with pysam.AlignmentFile(str(d / "u.bam"), "wb", header=h) as out:
        for a in recs:
            out.write(a)
    pysam.sort("-o", str(d / "reads.bam"), str(d / "u.bam"))
    pysam.index(str(d / "reads.bam"))
    return d, ref


def test_a_split_read_with_a_reference_spacer_in_its_gap_has_the_spacers_junctions(spacer_gap):
    """The read's junctions are where it leaves and re-enters the reference: it re-enters at the spacer's first base
    (39716) after the deletion and leaves at its last (40000) before the insert. The supplementary's start (40001)
    is the insertion's L junction, not the deletion's."""
    from finddel.haplotype import junction_query
    d, ref = spacer_gap
    fetch = lambda c, s, e: ref[max(s, 0):e]
    bam = pysam.AlignmentFile(str(d / "reads.bam"))
    sup = next(a for a in bam.fetch("c1", 40000, 40200) if a.query_name == "r2" and a.is_supplementary)
    assert junction_query(sup, "L", 39716, fetch=fetch) == (6000, 39716)
    assert junction_query(sup, "R", 40000, fetch=fetch) == (6285, 40000)
    assert junction_query(sup, "L", 40001, fetch=fetch) == (6000 + 285 + 1446, 40001)


def test_refine_split_read_with_a_reference_spacer_is_consistent(spacer_gap):
    """near_s3 875261 was REFINE_INCONSISTENT: the deciding split read's L junction was taken at its supplementary's
    first base, 285 bp past the deletion's end, behind the spacer and the insert."""
    d, ref = spacer_gap
    rf = Refiner(str(d / "ref.fa"), str(d / "reads.bam"), min_identity=0.98)
    out = rf.refine_row(_row(type="DEL", start=20001, end=39715, size=19715, support=5, support_l=5,
                             reads="r2,cr0,cr1,cl0,cl1"))
    assert out["refine_status"] == "unique", out
    assert abs(out["start"] - 20001) <= 2 and abs(out["end"] - 39715) <= 2, out


def test_canonical_inversions_fold_the_placements_of_one_inversion(tmp_path):
    """Round 28, 5a (M160): big-events wrote the same inversion twice, once at the inner and once at the outer
    edge of the 3.6 kb inverted repeat that flanks it (sau_B1 INV_3 / INV_4), from reads that overlap. After
    canonical_deletions, refine writes every INV at its outermost placement (HOMLEN = the repeat slid over) and
    rows that then claim one inverted interval are one row: the better-supported row's identity, the union of the
    read names, support counted on distinct names, the fold named in the status. A plain INV and a DEL are untouched."""
    from finddel.refine import canonical_inversions
    rng = random.Random(160)
    X = _rand(600, rng)
    ref = _rand(5000, rng) + X + _rand(3000, rng) + X.translate(RC)[::-1] + _rand(5000, rng) + _rand(4000, rng)
    (tmp_path / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(tmp_path / "ref.fa"))
    df = pd.DataFrame([
        _row(type="INV", start=5601, end=8600, size=3000, support=4, reads="a,b,c,d", status="inner"),
        _row(type="INV", start=5001, end=9200, size=4200, support=5, reads="c,d,e,f,g", status="outer"),
        _row(type="INV", start=15001, end=16000, size=1000, support=3, reads="x,y,z", status="plain"),
        _row(type="BIG_CIGAR_DEL", start=5601, end=8600, size=3000, support=2, reads="p,q", status="del"),
    ])
    out = canonical_inversions(df.copy(), str(tmp_path / "ref.fa"))
    assert len(out) == 3 and list(out.type) == ["INV", "INV", "BIG_CIGAR_DEL"]
    folded = out.iloc[0]
    assert folded.status.startswith("outer") and "folded" in folded.status and "1 other placement" in folded.status
    assert 4990 <= int(folded.start) <= 5001 and int(folded.end) - int(folded.start) == 9200 - 5001 + 2 * (5001 - int(folded.start))
    assert int(folded.homlen) >= 600 and int(folded["size"]) == int(folded.end) - int(folded.start) + 1
    assert set(folded.reads.split(",")) == set("abcdefg") and int(folded.support) == 7
    plain = out.iloc[1]
    assert (int(plain.start), int(plain.end), plain.status) == (15001, 16000, "plain") or int(plain.start) >= 14990   # chance complement at most a base or two
    assert int(plain.homlen) <= 3 and plain.reads == "x,y,z" and int(plain.support) == 3
    dele = out.iloc[2]
    assert (int(dele.start), int(dele.end), dele.reads, dele.status) == (5601, 8600, "p,q", "del")


def test_canonical_inversions_fold_into_the_row_the_vcf_prints(tmp_path):
    """Round 28, 5a's fix: canonical_inversions runs AFTER the junction graph, which may already have judged one
    placement `graph_duplicate` (a verdict `finddel vcf` drops). Folding by support alone kept that dropped row when
    it had more reads, and the inversion vanished from the VCF. The fold merges placements INTO the printed row: the
    inner placement (5 reads, graph_duplicate) folds into the outer (4 reads, selected), which keeps its identity,
    the union of the reads and the support counted on distinct names."""
    from finddel.refine import canonical_inversions
    rng = random.Random(161)
    X = _rand(600, rng)
    ref = _rand(5000, rng) + X + _rand(3000, rng) + X.translate(RC)[::-1] + _rand(5000, rng)
    (tmp_path / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(tmp_path / "ref.fa"))
    df = pd.DataFrame([
        dict(_row(type="INV", start=5601, end=8600, size=3000, support=5, reads="a,b,c,d,e", status="inner"),
             refine_status="graph_duplicate", graph_status="duplicate"),
        dict(_row(type="INV", start=5001, end=9200, size=4200, support=4, reads="d,e,f,g", status="outer"),
             refine_status="unique", graph_status="selected"),
    ])
    out = canonical_inversions(df.copy(), str(tmp_path / "ref.fa"))
    assert len(out) == 1
    kept = out.iloc[0]
    assert kept.status.startswith("outer") and "1 other placement" in kept.status
    assert kept.refine_status == "unique" and kept.graph_status == "selected"
    assert set(kept.reads.split(",")) == set("abcdefg") and int(kept.support) == 7
    # both placements unprinted: the old order (the better-supported row) is kept
    df2 = df.copy()
    df2.loc[1, "refine_status"], df2.loc[1, "graph_status"] = "graph_unsupported", "unsupported"
    out2 = canonical_inversions(df2, str(tmp_path / "ref.fa"))
    assert len(out2) == 1 and out2.iloc[0].status.startswith("inner")


def test_a_mixed_replacement_is_annotated_for_the_graph_not_rewritten(tmp_path):
    """Round 28, 6a (M137: refine annotates, the graph decides). A REP whose R junction is unique and whose L junction
    lies inside a copy of a 6 kb repeat (the reads never leave the copy) was rewritten one-sided HERE, before the
    junction graph ran, so it could never join a compound walk its reads carry. refine_row now keeps the row's type
    and coordinates, leaves the verdict `mixed`, names the unique junction in `mixed_side` and keeps what the rewrite
    would have written (mixed_pos, refine_tail) for the graph's fallback. A mixed DEL still becomes the one-sided
    breakpoint (test_deletion_with_one_junction_in_a_repeat_becomes_a_one_sided_breakpoint): its two forms are one
    string within a read's reach."""
    rng = random.Random(61)
    left, R, mid, right, novel = _rand(40000, rng), _rand(6000, rng), _rand(20000, rng), _rand(20000, rng), _rand(300, rng)
    ref = left + R + mid + R + right
    (tmp_path / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(tmp_path / "ref.fa"))
    A, Bq = 10000, 40000 + 1000                            # last kept base (1-based); 0-based first kept base, 1 kb into copy 1 (split reads)
    with open(tmp_path / "reads.fa", "w") as f:
        for k in range(2):
            f.write(f">mx{k}\n" + ref[A - 3000 - 200 * k:A] + novel + ref[Bq:Bq + 4000 + 300 * k] + "\n")
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(tmp_path / "ref.fa"), str(tmp_path / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(tmp_path / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(tmp_path / "reads.bam"))
    far = _far_junction(tmp_path / "reads.bam")
    rf = Refiner(str(tmp_path / "ref.fa"), str(tmp_path / "reads.bam"))
    row = _row(type="REP", start=A + 1, end=far - 1, size=far - 1 - A, ins_size=300, support=2, support_l=2, support_r=2, reads="mx0,mx1")
    out = rf.refine_row(row)
    assert out["refine_status"] == "mixed", out
    assert "type" not in out and "start" not in out, out               # nothing rewritten
    assert out["mixed_side"] == "R" and abs(out["mixed_pos"] - A) <= 5, out
    assert out["refine_tail"][:200] == novel[:200] and "lies in a repeat" in out["refine_note"] and "the graph decides" in out["refine_note"]


def test_refine_table_passes_the_read_pool_on_many_threads(tmp_path, monkeypatch):
    """refine_table hands link_walks the READ pool also when > 200 rows run on > 1 thread. Up to 2026-11-16 the
    multiprocessing pool of that branch was bound to the same name `pool`, so link_walks got the finished worker pool
    and overlap_is_shared died with TypeError: 'Pool' object is not iterable (sludge_wwtp wwtp_slu3_1263_C)."""
    import finddel.candidates, finddel.graph, finddel.refine as R, finddel.tandem, finddel.translocation
    (tmp_path / "ref.fa").write_text(">c1\n" + "ACGT" * 500 + "\n")
    rows = pd.DataFrame({"contig": ["c1"] * 201, "start": range(1, 202), "end": range(2, 203)})
    monkeypatch.setattr(finddel.tandem, "require_trf", lambda: None)
    monkeypatch.setattr(finddel.candidates, "load_candidates", lambda path: rows.copy())
    monkeypatch.setattr(R, "_init_worker", lambda *a: None)
    monkeypatch.setattr(R, "_work", _no_change)
    monkeypatch.setattr(finddel.graph, "decide_table", lambda df, *a, **k: df)
    seen = {}

    class Stop(Exception):
        pass

    def link_walks(df, *a, pool=None, **k):
        seen["pool"] = pool
        raise Stop
    monkeypatch.setattr(finddel.translocation, "link_walks", link_walks)
    read_pool = {"read_1": "ACGT"}
    with pytest.raises(Stop):
        R.refine_table("unused.tsv", str(tmp_path / "ref.fa"), "unused.bam", str(tmp_path / "out.tsv"), threads=2,
                       pool=read_pool)
    assert seen["pool"] is read_pool


def _no_change(chunk):
    """refine worker stand-in (module level: the fork pool resolves it by name)."""
    return {i: {} for i, _ in chunk}


def _array_deletion_fixture(d, flank_after: int):
    """Reference: 20 kb unique | 75 bp x 60 tandem array (4.5 kb) | 25 kb unique. Three reads carry a deletion of 12
    units inside the array and run from 4 kb before the array to `flank_after` bases beyond it. Returns (bam, ref,
    row of the deletion as the reads' CIGAR writes it)."""
    rng = random.Random(212)
    left, unit, right = _rand(20000, rng), _rand(75, rng), _rand(25000, rng)
    ref = left + unit * 60 + right
    a0 = len(left)                                          # 0-based start of the array
    donor = ref[:a0 + 75 * 10] + ref[a0 + 75 * 22:]         # units 10..21 deleted
    reads = {}
    for k in range(3):
        s = a0 - 4000 - 300 * k
        e = a0 + 75 * 48 + flank_after + 500 * k
        reads[f"ad{k}"] = donor[s:e]
    bam = _mapped(d, ref, reads)
    dels = []
    for a in pysam.AlignmentFile(bam):
        p = a.reference_start
        for op, n in a.cigartuples:
            if op == 2 and n >= 800:
                dels.append((p + 1, p + n))
            if op in (0, 2, 7, 8):
                p += n
    assert len(dels) == 3 and len(set(dels)) == 1, dels     # one CIGAR deletion of 900 bp, written at one place
    s, e = dels[0]
    assert e - s + 1 == 900 and a0 < s and e <= a0 + 4500
    return bam, ref, _row(type="BIG_CIGAR_DEL", start=s, end=e, size=900, support=3, support_l=3, reads=",".join(reads))


def test_a_block_that_leaves_the_array_is_not_its_own_repeat_copy_however_long_it_is_m212(tmp_path):
    """HG002 chr20 DEL 60632660-60633542 (2026-12-04, M212): an 883 bp deletion inside an array of 73 bp units, 11
    reads carrying it as one CIGAR deletion, each running 15-18 kb beyond the array into unique sequence. The read's
    block after the deletion, re-placed one unit over with a one-unit gap where the array ends, lost 73 / 18,000 of
    its identity, inside `repeat_margin` (0.005): the block was called a repeat copy of itself, the deletion `mixed`
    and rewritten as a one-sided breakpoint that none of its carriers (no clip there) can be fitted to, and every
    other event on those reads (INS 74 bp at 60630318, a Tier1 false negative) lost them too. A placement that ends
    where the read's own alignment ends is the block itself with a detour through the array, not another locus."""
    bam, ref, row = _array_deletion_fixture(tmp_path, 16000)
    rf = Refiner(str(tmp_path / "ref.fa"), bam)
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique", out
    assert out.get("type", row["type"]) == "BIG_CIGAR_DEL" and out["end"] - out["start"] == 899, out



def test_a_block_re_placed_one_unit_over_with_a_gap_is_the_block_itself_m212(tmp_path):
    """The real site of M212: hs37d5 20:60628001-60652000 and two HG002 reads (Revio) carrying INS 74 bp at 60630318
    and the 883 bp deletion 60632660-60633542 inside the array of 73 bp units. Every placement the mapper returns for
    the 2 kb anchor after the deletion begins one or more units left or right of the junction and rejoins the
    read's own diagonal with a gap (207M75D...1501M): none began on the own diagonal, so the best of them was
    "another locus", the junction a repeat and the deletion a one-sided breakpoint."""
    import os
    seqs, name = {}, None
    for line in open(os.path.join(os.path.dirname(__file__), "fixtures", "m212_hg002_chr20_60628001_60652000.fa")):
        if line.startswith(">"):
            name = line[1:].split()[0]; seqs[name] = []
        else:
            seqs[name].append(line.strip())
    seqs = {k: "".join(v) for k, v in seqs.items()}
    bam = _mapped(tmp_path, seqs["ref"], {"r1": seqs["r1"], "r2": seqs["r2"]})
    dels = set()
    for a in pysam.AlignmentFile(bam):
        p = a.reference_start
        for op, n in a.cigartuples:
            if op == 2 and n >= 800:
                dels.add((p + 1, p + n))
            if op in (0, 2, 7, 8):
                p += n
    assert dels == {(4660, 5542)}, dels                     # 60632660-60633542 in the window's coordinates
    rf = Refiner(str(tmp_path / "ref.fa"), bam)
    out = rf.refine_row(_row(type="BIG_CIGAR_DEL", start=4660, end=5542, size=883, support=2, support_l=2, reads="r1,r2"))
    assert out["refine_status"] == "unique", out
    assert out.get("type", "BIG_CIGAR_DEL") == "BIG_CIGAR_DEL" and out["end"] - out["start"] == 882, out
    # the anchor's own interval is the read's alignment: a hit that starts shifted and ends there is no copy
    a = next(x for x in pysam.AlignmentFile(bam) if x.query_name == "r1")
    pairs = a.get_aligned_pairs(matches_only=True)
    j = next(q for q, r in pairs if r >= 5542)
    anchor = a.query_sequence[j:j + 2000]
    assert rf._anchor_verdict(anchor, "c1", "L", 5543, far_ref=rf._far_ref(pairs, j, 2000, "L"))[0] == "unique"
    assert rf._anchor_verdict(anchor, "c1", "L", 5543)[0] == "unique"



# ---------------------------------------------------------------------------
# M218 (2026-12-05): two placements that spell one haplotype are one record. In an imperfect tandem array a gain or
# loss of whole units can be written at any unit; the row and the deciding reads choose different units and the
# position test of refine_row read two spellings of one allele as `inconsistent` (HG002 chr20-22, 15 Tier1 events).
# A shifted placement is no disagreement when every deciding read lies end to end on the row's own haplotype.
# ---------------------------------------------------------------------------

def _m218_array(seed: int, unit_len: int, n_units: int = 20, rate: float = 0.04, flank: int = 20000):
    """Reference: unique | n_units units of `unit_len`, each mutated independently at `rate` from one unit (units
    ~92 % identical to each other) | unique. Returns (ref, array start (0-based), the base unit, rng)."""
    rng = random.Random(seed)
    unit = _rand(unit_len, rng)
    ref = _rand(flank, rng) + "".join(_mutate(unit, rate, rng) for _ in range(n_units)) + _rand(flank, rng)
    return ref, flank, unit, rng


def _m218_ins_row(tmp_path, s: int, alt: str, reads: str, n: int):
    from finddel.vcf_out import _seq_id
    (tmp_path / "ins.fa").write_text(f">c1:{s}-{s} INS\n{alt}\n")
    return _row(type="INS", start=s, end=s, size=len(alt), ins_size=len(alt), support=n, support_l=n, support_r=n,
                reads=reads, alt_seq=_seq_id(alt)), [str(tmp_path / "ins.fa")]


def test_a_unit_loss_written_at_another_unit_of_an_imperfect_array_is_consistent_m218(tmp_path):
    """HG002 20:37524548 DEL 54 (finddel_DEL_245, VNTR unit 27) and 20:17061886 DEL 71: the reads lose two units and
    place the loss at unit 13, the row writes it at unit 5 (360 bp left). The units differ by ~8 %, so the canonical
    comparison cannot join the placements; the reads lie on the row's haplotype end to end (a few substitutions,
    no structural difference) and the row keeps its own coordinates."""
    U = 45
    ref, a0, _, _ = _m218_array(5, U)
    P = a0 + U * 12                                          # the reads lose units 13-14 (0-based 12, 13)
    reads = {f"r{k}": ref[P - 6000 - 300 * k:P] + ref[P + 2 * U:P + 2 * U + 5000 + 200 * k] for k in range(3)}
    bam = _mapped(tmp_path, ref, reads)
    s = a0 + U * 4 + 1                                       # the row: units 5-6
    row = _row(type="BIG_CIGAR_DEL", start=s, end=s + 2 * U - 1, size=2 * U, support=3, support_l=3, reads="r0,r1,r2")
    out = Refiner(str(tmp_path / "ref.fa"), bam).refine_row(row)
    assert out["refine_status"] == "unique" and "M218" in out["refine_note"], out
    assert "start" not in out and "end" not in out           # the row's own spelling stands
    assert abs(int(out["refine_start"]) - s) > 50            # the reads' placement is recorded, not adopted


def test_a_unit_gain_written_at_another_unit_of_an_imperfect_array_is_consistent_m218(tmp_path):
    """The insertion form (HG002 REP / INS rows inside VNTRs): the reads gain two units at unit 13, the row writes
    the gain after unit 4 with the two units there as its ALT. Consistent; the row's position and ALT kept."""
    U = 45
    ref, a0, unit, rng = _m218_array(5, U)
    P = a0 + U * 12
    X = _mutate(unit, 0.04, rng) + _mutate(unit, 0.04, rng)
    reads = {f"r{k}": ref[P - 6000 - 300 * k:P] + X + ref[P:P + 5000 + 200 * k] for k in range(3)}
    bam = _mapped(tmp_path, ref, reads)
    s = a0 + U * 4
    row, fas = _m218_ins_row(tmp_path, s, ref[s - 2 * U:s], "r0,r1,r2", 3)
    out = Refiner(str(tmp_path / "ref.fa"), bam, ins_fastas=fas).refine_row(row)
    assert out["refine_status"] == "unique" and "M218" in out["refine_note"], out
    assert "start" not in out and "size" not in out, out
    # without the ALT the row's haplotype cannot be built and the position test stands
    out2 = Refiner(str(tmp_path / "ref.fa"), bam).refine_row(row)
    assert out2["refine_status"] == "inconsistent" and "no haplotype" in out2["refine_note"], out2


def test_a_row_whose_alt_has_one_more_unit_than_the_reads_allele_stays_inconsistent_m218(tmp_path):
    """Control: the reads gain two 60 bp units, the row writes three at another unit. Against the row's haplotype
    every read shows a 60 bp deletion (>= LARGE): another allele, the row stays `inconsistent`."""
    U = 60
    ref, a0, unit, rng = _m218_array(9, U)
    P = a0 + U * 12
    X = _mutate(unit, 0.04, rng) + _mutate(unit, 0.04, rng)
    reads = {f"r{k}": ref[P - 6000 - 300 * k:P] + X + ref[P:P + 5000 + 200 * k] for k in range(3)}
    bam = _mapped(tmp_path, ref, reads)
    s = a0 + U * 5
    row, fas = _m218_ins_row(tmp_path, s, ref[s - 3 * U:s], "r0,r1,r2", 3)
    out = Refiner(str(tmp_path / "ref.fa"), bam, ins_fastas=fas).refine_row(row)
    assert out["refine_status"] == "inconsistent", out
    assert "0 of" in out["refine_note"], out
    # the same row with the reads' own length of ALT (two units) is one allele
    row2, fas2 = _m218_ins_row(tmp_path, s, ref[s - 2 * U:s], "r0,r1,r2", 3)
    assert Refiner(str(tmp_path / "ref.fa"), bam, ins_fastas=fas2).refine_row(row2)["refine_status"] == "unique"


def test_a_deletion_the_reads_carry_300_bp_away_in_unique_sequence_stays_inconsistent_m218(tmp_path):
    """Control: no repeat, the reads carry a 500 bp deletion 300 bp right of where the row writes it. Against the
    row's haplotype each read shows the 500 bp the row removed and lacks the 500 bp it kept: not one allele."""
    rng = random.Random(13)
    ref = _rand(40000, rng)
    P = 20000                                                # 0-based: the reads delete [P, P + 500)
    reads = {f"u{k}": ref[P - 6000 - 300 * k:P] + ref[P + 500:P + 500 + 5000 + 200 * k] for k in range(3)}
    bam = _mapped(tmp_path, ref, reads)
    s = P - 300 + 1
    row = _row(type="BIG_CIGAR_DEL", start=s, end=s + 499, size=500, support=3, support_l=3, reads="u0,u1,u2")
    out = Refiner(str(tmp_path / "ref.fa"), bam).refine_row(row)
    assert out["refine_status"] == "inconsistent", out
    assert abs(int(out["refine_start"]) - (P + 1)) <= 5 and "0 of 3" in out["refine_note"], out   # leftmost by chance homology


def test_a_deletion_between_two_imperfect_direct_repeats_written_at_either_copy_is_consistent_m218(tmp_path):
    """HG002 20:32043887 DEL 682 (finddel_DEL_211, shift -301,-300): a deletion between two ~300 bp direct repeats
    90 % identical removes one copy and the sequence between them. The reads (left | R2 | right) place it from R1's
    start; the row writes it from R1's end (left | R1 | right), 300 bp right. One allele at the structural level:
    the reads fit the row's haplotype with R1/R2's substitutions only."""
    rng = random.Random(17)
    r1 = _rand(300, rng)
    r2 = _mutate(r1, 0.10, rng)
    left, mid, right = _rand(20000, rng), _rand(382, rng), _rand(20000, rng)
    ref = left + r1 + mid + r2 + right
    a = len(left)                                            # 0-based: the reads delete R1 + mid = [a, a + 682)
    reads = {f"d{k}": ref[a - 6000 - 300 * k:a] + ref[a + 682:a + 682 + 5000 + 200 * k] for k in range(3)}
    bam = _mapped(tmp_path, ref, reads)
    s = a + 300 + 1                                          # the row: mid + R2
    row = _row(type="BIG_CIGAR_DEL", start=s, end=s + 681, size=682, support=3, support_l=3, reads="d0,d1,d2")
    out = Refiner(str(tmp_path / "ref.fa"), bam).refine_row(row)
    assert out["refine_status"] == "unique" and "M218" in out["refine_note"], out
    assert "start" not in out and abs(int(out["refine_start"]) - s) >= 250, out


def test_a_read_carrying_a_second_event_kilobases_away_still_makes_the_row_consistent_m218(tmp_path):
    """HG002 20:44367561 REP_285, 21:44007816 DEL_242 and 26 more rows: the deciding reads also carry another event
    of their molecule kilobases away (a neighbouring deletion, another VNTR allele), which the row's haplotype does not
    hold. The question is whether the reads support THIS record: the test spans the stretch holding both placements
    (plus MARGIN), so the far event is another row's business. End to end, every read showed the far 300 bp gap and
    the row stayed `inconsistent`."""
    U = 45
    ref, a0, _, _ = _m218_array(5, U)
    P = a0 + U * 12                                          # the reads lose units 13-14
    Q = a0 - 5000                                            # and 300 bp of unique flank 5 kb left of the array
    reads = {f"r{k}": ref[P - 9000 - 300 * k:Q] + ref[Q + 300:P] + ref[P + 2 * U:P + 2 * U + 5000 + 200 * k] for k in range(3)}
    bam = _mapped(tmp_path, ref, reads)
    assert all(any(op == 2 and n >= 290 for op, n in a.cigartuples) for a in pysam.AlignmentFile(bam))
    s = a0 + U * 4 + 1
    row = _row(type="BIG_CIGAR_DEL", start=s, end=s + 2 * U - 1, size=2 * U, support=3, support_l=3, reads="r0,r1,r2")
    rf = Refiner(str(tmp_path / "ref.fa"), bam)
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique" and "M218" in out["refine_note"], out
    assert "start" not in out, out
    # the end-to-end form (haplotype.reads_on_molecule on the same haplotype) refuses every one of these reads
    from finddel.haplotype import reads_on_molecule
    seqs = {a.query_name: a.query_sequence for a in pysam.AlignmentFile(bam) if not a.is_supplementary}
    assert not reads_on_molecule(seqs, rf._row_haplotype(row, "c1", "BIG_CIGAR_DEL"))[0]


def test_a_unit_gain_beside_a_contraction_elsewhere_in_the_same_array_is_its_own_record_m218(tmp_path):
    """HG002 20:60521691 REP_461 (+54) and 20:60518569 DEL_460 (1527 bp), both in one 5.9 kb VNTR of 0.79-identical
    50 bp units, carried by the same reads: against each read's array segment the two events as written cost 50-73
    edits, one net contraction of 1473 bp at its best place 157-178, the deletion alone 110-131. So the gain is no
    alignment by-product of the contraction: it is supported as written, and the contraction 1.4 kb away is the other
    row's business. Shape: 60 units of 50 bp (10 % per unit, ~0.8 between units); the reads lose units 4-23 and gain
    two units after unit 50; the row writes the gain after unit 46 (200 bp left). Consistent, row kept."""
    U = 50
    ref, a0, unit, rng = _m218_array(29, U, n_units=60, rate=0.10)
    Dl, Dr = a0 + U * 3, a0 + U * 23                         # 0-based: units 4-23 lost (1,000 bp)
    P = a0 + U * 50                                          # two new units after unit 50
    X = _mutate(unit, 0.10, rng) + _mutate(unit, 0.10, rng)
    reads = {f"r{k}": ref[Dl - 6000 - 300 * k:Dl] + ref[Dr:P] + X + ref[P:P + 5000 + 200 * k] for k in range(3)}
    bam = _mapped(tmp_path, ref, reads)
    s = a0 + U * 46
    row, fas = _m218_ins_row(tmp_path, s, ref[s - 2 * U:s], "r0,r1,r2", 3)
    rf = Refiner(str(tmp_path / "ref.fa"), bam, ins_fastas=fas)
    out = rf.refine_row(row)
    assert out["refine_status"] == "unique" and "M218" in out["refine_note"], out
    assert "start" not in out and abs(int(out["refine_start"]) - s) > 50, out
