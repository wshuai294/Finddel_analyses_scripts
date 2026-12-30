import pysam
from finddel.signals import (signals_from_read, iter_signals, CIGAR_DEL, CIGAR_INS, CLIP_L, CLIP_R,
                            SPLIT_DEL, SPLIT_INS, _cigar_str_spans)


def _make(cigar, pos=1000, seq_len=None, reverse=False, sa=None, nm=0):
    h = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "c1", "LN": 100000}]})
    a = pysam.AlignedSegment(h)
    a.query_name = "r1"
    a.reference_id = 0
    a.reference_start = pos
    a.mapping_quality = 60
    a.cigarstring = cigar
    a.is_reverse = reverse
    qlen = sum(int(n) for n, op in __import__("re").findall(r"(\d+)([MIS=X])", cigar))
    a.query_sequence = "A" * qlen
    if sa:
        a.set_tag("SA", sa)
    if nm is not None:
        a.set_tag("NM", nm)
    return a


def test_cigar_spans():
    assert _cigar_str_spans("100S200M50D300M20S") == (100, 550, 500, 20)


def test_cigar_del_and_ins():
    a = _make("500M120D500M80I500M")
    sig = list(signals_from_read(a, min_size=50, min_clip=200))
    kinds = {s.kind: s for s in sig}
    assert kinds[CIGAR_DEL].pos == 1501 and kinds[CIGAR_DEL].end == 1620 and kinds[CIGAR_DEL].size == 120  # 1-based closed
    assert kinds[CIGAR_INS].pos == 2120 and kinds[CIGAR_INS].size == 80 and len(kinds[CIGAR_INS].clip_seq) == 80


def test_clips():
    a = _make("300S1000M400S")
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200)}
    assert sig[CLIP_L].pos == 1001 and sig[CLIP_L].size == 300  # first aligned base and len(sig[CLIP_L].clip_seq) == 300
    assert sig[CLIP_R].pos == 2000 and sig[CLIP_R].size == 400 and len(sig[CLIP_R].clip_seq) == 400


def test_short_alignment_skipped():
    # 150 bp aligned in a 5 kb read: spurious hit on a conserved element, no signals
    a = _make("2400S150M2450S")
    assert list(signals_from_read(a, min_clip=200)) == []
    assert len(list(signals_from_read(a, min_clip=200, min_aligned=100))) == 2
    # a 1,090 bp anchor with a 7,938 bp novel tail (RHZ 936 kb read 4724005) must be kept
    b = _make("1090M7938S")
    assert [s.kind for s in signals_from_read(b, min_clip=200)] == [CLIP_R]
    # a 576 bp anchor with a 6,850 bp novel tail (RHZ 677 kb read 18420628) is kept since min_aligned = 500 (shuai, 2026-09-15)
    c = _make("576M6850S")
    assert [s.kind for s in signals_from_read(c, min_clip=200)] == [CLIP_R]
    assert list(signals_from_read(c, min_clip=200, min_aligned=1000)) == []
    # the optional fraction rule drops anchors below 2 x min_aligned when switched on
    assert list(signals_from_read(c, min_clip=200, min_aligned_frac=0.2)) == []


def test_identity_excludes_event_gap():
    from finddel.signals import read_identity
    # 1000 M + 10 kb deletion + 1000 M, NM = 10000 (the gap) + 3 mismatches -> identity 1997/2000
    a = _make("1000M10000D1000M", nm=10003)
    assert abs(read_identity(a) - 0.9985) < 1e-6
    sig = list(signals_from_read(a))
    assert sig[0].kind == CIGAR_DEL and abs(sig[0].identity - 0.9985) < 1e-6
    # small indels count against identity: 1000M 5I 1000M with NM=5 -> (2005-5)/2005
    assert abs(read_identity(_make("1000M5I1000M", nm=5)) - 2000 / 2005) < 1e-4  # identity is rounded to 5 decimals


def test_identity_without_nm_from_eqx_cigar():
    from finddel.signals import read_identity, _edit_distance
    # =/X CIGAR without NM: the edit distance is derived as X + I + D bases (= what calmd writes)
    with_nm = _make("500=3X497=5I1000=", nm=8)
    without = _make("500=3X497=5I1000=", nm=None)
    assert _edit_distance(without) == 8
    assert read_identity(without) == read_identity(with_nm)
    # an M op hides its mismatches: no derivation, identity stays untested (None)
    assert read_identity(_make("500=3X497=5I1000M", nm=None)) is None
    assert read_identity(_make("1000M", nm=None)) is None
    # the event gap is excluded from the derived NM's identity exactly as from the tag's
    assert read_identity(_make("1000=10000D1000=", nm=None)) == 1.0
    # an explicit NM tag always wins over the CIGAR (byte-neutral for tagged BAMs)
    assert read_identity(_make("1000=", nm=7)) == read_identity(_make("1000M", nm=7))


def test_check_identity_evidence(tmp_path):
    from finddel.signals import check_identity_evidence
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "c1", "LN": 100000}]})

    def write(path, alns):
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as f:
            for a in alns:
                f.write(a)

    # M-form without NM: every record unusable -> the signals preflight must refuse the BAM
    bad = tmp_path / "bad.bam"
    write(bad, [_make("1000M", nm=None) for _ in range(3)])
    assert check_identity_evidence(str(bad)) == (3, 3)
    # =/X without NM is fine (derivable), and an NM tag is fine whatever the CIGAR
    ok = tmp_path / "ok.bam"
    write(ok, [_make("1000=", nm=None), _make("1000M", nm=2)])
    assert check_identity_evidence(str(ok)) == (2, 0)
    # a shared multi-contig BAM is sampled on the contigs under analysis, not whatever sorts first
    h2 = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"},
                                          "SQ": [{"SN": "c1", "LN": 100000}, {"SN": "c2", "LN": 100000}]})
    mixed = tmp_path / "mixed.bam"
    alns = []
    for rid, nm in ((0, None), (1, 3)):        # c1: M-form without NM; c2: tagged
        a = pysam.AlignedSegment(h2)
        a.query_name = f"r{rid}"; a.reference_id = rid; a.reference_start = 1000; a.mapping_quality = 60
        a.cigarstring = "1000M"; a.query_sequence = "A" * 1000
        if nm is not None:
            a.set_tag("NM", nm)
        alns.append(a)
    with pysam.AlignmentFile(str(mixed), "wb", header=h2) as f:
        for a in alns:
            f.write(a)
    pysam.index(str(mixed))
    assert check_identity_evidence(str(mixed)) == (2, 1)
    assert check_identity_evidence(str(mixed), contigs=["c2"]) == (1, 0)
    assert check_identity_evidence(str(mixed), contigs=["c1"]) == (1, 1)


def test_signals_cli_refuses_bam_without_identity_evidence(tmp_path):
    import pytest
    from finddel.cli import main
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "c1", "LN": 100000}]})
    bad = tmp_path / "bad.bam"
    with pysam.AlignmentFile(str(bad), "wb", header=hdr) as f:
        f.write(_make("1000M", nm=None))
    with pytest.raises(SystemExit, match="calmd"):
        main(["signals", str(bad), "-o", str(tmp_path / "out.tsv")])


def test_small_ops_ignored():
    a = _make("10S1000M20D1000M30I1000M10S")
    assert list(signals_from_read(a)) == []


def test_split_deletion_forward():
    # primary covers query 0-1000 at ref 1000-2000; supplementary covers query 1000-2000 at ref 7000-8000
    a = _make("1000M1000S", pos=1000, sa="c1,7001,+,1000S1000M,60,0;")
    sig = [s for s in signals_from_read(a, min_clip=200) if s.kind == SPLIT_DEL]
    assert len(sig) == 1
    assert sig[0].pos == 2001 and sig[0].end == 7000 and sig[0].size == 5000


def test_split_insertion_reverse_strand():
    # sim1947: primary '-' at 208175 with 9205 bp left clip; SA '-' 1209M10835S at 206968 (0-based 206967).
    # Query coords from both CIGARs are in the same stored orientation, so no swap: SPLIT_INS of ~7996 bp.
    # The two segments share reference base 208176 (the SA segment ends on it, the primary starts on it: a 1-base
    # junction homology), so the insert slice begins one read base before the first segment's end and the
    # insertion is written after 208175, the frame a CIGAR carrier would be left-aligned to (round 18 (s)); before,
    # the position stayed 208176 while the slice already held that base.
    a = _make("9205S2839M", pos=208175, reverse=True, sa="c1,206968,-,1209M10835S,60,2;")
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200)}
    assert SPLIT_INS in sig and abs(sig[SPLIT_INS].size - 7996) <= 2 and sig[SPLIT_INS].pos == 208175
    # the left clip is trimmed to its novel part (9205 - 1209 covered by the SA segment)
    assert sig[CLIP_L].size == 9205 - 1209


def test_split_deletion_reverse_strand():
    # sim217: primary '-' 905217-911168 (5952M1753S), SA '-' 5952S1752M1I at 936169 -> 25 kb deletion
    a = _make("5952M1753S", pos=905216, reverse=True, sa="c1,936169,-,5952S1752M1I,60,2;")
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200)}
    assert SPLIT_DEL in sig and sig[SPLIT_DEL].size == 25000 and sig[SPLIT_DEL].pos == 911169 and sig[SPLIT_DEL].end == 936168
    assert CLIP_R not in sig  # the 1753 bp clip is fully explained by the SA segment


def test_real_slice_runs(slice_bam):
    bam, ctg = slice_bam
    n = 0
    for s in iter_signals(bam, ctg):
        assert s.contig == ctg and (s.size >= 50 or s.kind == "SPLIT_XCTG")
        n += 1
        if n > 5000:
            break
    assert n >= 0


def test_split_replacement_both_gaps():
    from finddel.signals import SPLIT_REP
    # primary + covers query 0-5000 at ref 1000-6000; SA covers query 13000-18000 at ref 16000-21000:
    # 10 kb deleted (6000..16000), 8 kb inserted (query 5000..13000)
    a = _make("5000M13000S", pos=1000, sa="c1,16001,+,13000S5000M,60,0;")
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200)}
    assert SPLIT_REP in sig and sig[SPLIT_REP].size == 10000 and sig[SPLIT_REP].ins_size == 8000
    assert sig[SPLIT_REP].pos == 6001 and sig[SPLIT_REP].end == 16000
    # the right clip is trimmed to the 8 kb of novel sequence
    assert sig[CLIP_R].size == 8000


def test_split_replacement_insertion_larger_than_deletion():
    from finddel.signals import SPLIT_REP
    # 2 kb deleted, 30 kb inserted: previously invisible (SPLIT_INS required |ref_gap| <= 100)
    a = _make("4000M32000S", pos=1000, sa="c1,7001,+,34000S2000M,60,0;")
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200)}
    assert SPLIT_REP in sig and sig[SPLIT_REP].size == 2000 and sig[SPLIT_REP].ins_size == 30000


def test_cigar_replacement_adjacent_del_ins():
    from finddel.signals import CIGAR_REP
    a = _make("1000M2000D3000I1000M")
    sig = list(signals_from_read(a))
    kinds = [s.kind for s in sig]
    assert kinds == [CIGAR_REP]
    r = sig[0]
    assert r.pos == 2001 and r.end == 4000 and r.size == 2000 and r.ins_size == 3000 and len(r.clip_seq) == 3000
    # I then D, with a short M between, is also one replacement
    b = _make("1000M3000I20M2000D1000M")
    sig = list(signals_from_read(b))
    assert [s.kind for s in sig] == [CIGAR_REP] and sig[0].size == 2000 and sig[0].ins_size == 3000


def test_reversed_segment_order_is_duplication_not_insertion():
    from finddel.signals import SPLIT_DUP, SPLIT_INS
    # primary covers query 0-6000 at ref 500000-506000; SA covers query 6000-12000 at ref 300000-306000 (upstream):
    # the read carries the 300000-506000 region twice -> tandem duplication / circular junction, not a 200 kb insertion
    a = _make("6000M6000S", pos=500000, sa="c1,300001,+,6000S6000M,60,0;")
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200)}
    assert SPLIT_INS not in sig and SPLIT_DUP in sig and sig[SPLIT_DUP].size == 206000
    # pos = first duplicated base (1-based), end = last: the interval IS the size
    assert sig[SPLIT_DUP].pos == 300001 and sig[SPLIT_DUP].end == 506000 and sig[SPLIT_DUP].end - sig[SPLIT_DUP].pos + 1 == 206000
    assert sig[SPLIT_DUP].partner == "seg:500001"     # where the end-side segment (the read's first) begins


def test_alignment_ok_rejects_secondary_alignments():
    """The evidence rule (2026-11-04): a primary at MAPQ >= 20 and identity >= the analysis cutoff is evidence; a
    secondary never is, whatever its identity or MAPQ (Finddel maps all reads to one genome and records none; one in a
    legacy BAM is the read's re-placement in another repeat copy); unmapped never."""
    from finddel.signals import alignment_ok
    a = _make("5000M3000S", nm=10)                        # primary, 99.8% identity
    assert alignment_ok(a)
    b = _make("5000M3000S", nm=150)                       # primary, 97% identity -> other strain
    assert not alignment_ok(b) and alignment_ok(b, min_identity=0.95)
    c = _make("5000M3000S", nm=10); c.is_secondary = True; c.mapping_quality = 0
    assert not alignment_ok(c) and not alignment_ok(c, min_identity=0.9)
    e = _make("5000M3000S", nm=0); e.is_secondary = True; e.mapping_quality = 60
    assert not alignment_ok(e)                                             # the flag alone decides
    d = _make("5000M3000S", nm=10); d.mapping_quality = 5
    assert not alignment_ok(d)                                             # primary below MAPQ 20
    u = _make("5000M3000S", nm=0); u.is_unmapped = True
    assert not alignment_ok(u)


def test_split_insertion_carries_the_inserted_sequence():
    """A split read's SPLIT_INS / SPLIT_REP signal carries the read sequence between its two aligned segments, so an
    exact allele seen only by split reads has a representative sequence (fp_events 485127 was reported twice)."""
    from finddel.signals import SPLIT_REP
    import random
    rng = random.Random(5)
    # primary + covers query 0-5000 at ref 1000-6000; SA covers query 17000-22000 at ref 6000-11000: 12 kb inserted
    a = _make("5000M17000S", pos=1000, sa="c1,6001,+,17000S5000M,60,0;")
    q = "".join(rng.choice("ACGT") for _ in range(22000))
    a.query_sequence = q
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200)}
    assert SPLIT_INS in sig and sig[SPLIT_INS].size == 12000
    assert sig[SPLIT_INS].clip_seq == q[5000:17000]
    # replacement: 10 kb deleted, 8 kb inserted -> the 8 kb of query between the segments
    a = _make("5000M13000S", pos=1000, sa="c1,16001,+,13000S5000M,60,0;")
    q = "".join(rng.choice("ACGT") for _ in range(18000)); a.query_sequence = q
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200)}
    assert sig[SPLIT_REP].clip_seq == q[5000:13000]
    # reverse-strand read: the same slice of the stored (aligned-orientation) sequence
    a = _make("5000M17000S", pos=1000, reverse=True, sa="c1,6001,-,17000S5000M,60,0;")
    q = "".join(rng.choice("ACGT") for _ in range(22000)); a.query_sequence = q
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200)}
    assert sig[SPLIT_INS].clip_seq == q[5000:17000]


def test_low_mapq_supplementary_defines_no_junction():
    """susan 3_C / 4_C / 604_C (2026-09-18): the SA segment is a 6-copy IS-like repeat placed with MAPQ 0 on a copy
    1-2 Mb away; "primary at X + supplementary at Y" became a 2 Mb SPLIT_DEL. A supplementary below min_mapq defines
    no junction and does not explain the clip: the read yields CLIP_R at the primary's last base with the WHOLE
    remainder as tail, exactly like a read whose remainder got no supplementary alignment."""
    a = _make("1000M1000S", pos=1000, sa="c1,7001,+,1000S1000M,0,0;")
    sig = list(signals_from_read(a, min_clip=200))
    assert [s.kind for s in sig] == [CLIP_R]
    assert sig[0].pos == 2000 and sig[0].size == 1000 and len(sig[0].clip_seq) == 1000 and sig[0].mapq == 60
    # the same read with a placed supplementary (MAPQ 60) is a split deletion and the clip is explained
    sig = list(signals_from_read(_make("1000M1000S", pos=1000, sa="c1,7001,+,1000S1000M,60,0;"), min_clip=200))
    assert [s.kind for s in sig] == [SPLIT_DEL]
    # MAPQ 19 is below the default of 20; the cutoff is the caller's min_mapq
    a = _make("1000M1000S", pos=1000, sa="c1,7001,+,1000S1000M,19,0;")
    assert [s.kind for s in signals_from_read(a, min_clip=200)] == [CLIP_R]
    assert [s.kind for s in signals_from_read(a, min_clip=200, min_mapq=10)] == [SPLIT_DEL]


def test_low_mapq_cross_contig_supplementary_is_no_link():
    from finddel.signals import SPLIT_XCTG
    h = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "c1", "LN": 100000}, {"SN": "c2", "LN": 100000}]})
    a = pysam.AlignedSegment(h); a.query_name = "r"; a.reference_id = 0; a.reference_start = 40000; a.mapping_quality = 60
    a.cigarstring = "6000M4000S"; a.query_sequence = "A" * 10000; a.set_tag("NM", 0)
    a.set_tag("SA", "c2,20001,+,6000S4000M,0,0;")
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200)}
    assert SPLIT_XCTG not in sig and CLIP_R in sig and sig[CLIP_R].size == 4000 and sig[CLIP_R].pos == 46000


def test_split_deletion_query_overlap_moves_the_end():
    """susan 543_C 1802416: a 97 bp near-identical copy at each end of a 9,616 bp deletion. minimap2 aligns the copy in
    both segments (primary ends 97 bp later on the read than the supplementary starts), so the reference gap between
    the segments is 97 bp short of the deletion. The later segment is trimmed by the overlap and the END moves with
    it: pos / end must span exactly the size, or candidates._finish (size = end - start + 1) shrinks it again."""
    # primary ref 1000-2097 (1097 query bases), SA ref 7000-8000 for query 1000-2000: query overlap 97
    a = _make("1097M903S", pos=1000, sa="c1,7001,+,1000S1000M,60,0;")
    s = [x for x in signals_from_read(a, min_clip=200) if x.kind == SPLIT_DEL][0]
    assert (s.pos, s.end, s.size) == (2098, 7097, 5000) and s.end - s.pos + 1 == s.size
    # the trimmed bases are walked through the later segment's CIGAR: an insertion inside them covers no reference
    a = _make("1097M903S", pos=1000, sa="c1,7001,+,1000S50M2I48M900M,60,0;")
    s = [x for x in signals_from_read(a, min_clip=200) if x.kind == SPLIT_DEL][0]
    assert (s.pos, s.end, s.size) == (2098, 7095, 4998)
    # no overlap: unchanged
    a = _make("1000M1000S", pos=1000, sa="c1,7001,+,1000S1000M,60,0;")
    s = [x for x in signals_from_read(a, min_clip=200) if x.kind == SPLIT_DEL][0]
    assert (s.pos, s.end, s.size) == (2001, 7000, 5000)


def test_split_deletion_with_the_primary_as_later_segment_and_contained_segment():
    """The end shift walks the LATER segment's CIGAR whichever alignment it is: here the primary is the right-hand
    segment (SA covers query 0-1097, primary query 1000-2000). A segment lying entirely inside the other on the read
    defines no junction."""
    a = _make("1000S1000M", pos=7000, sa="c1,1001,+,1097M903S,60,0;")
    s = [x for x in signals_from_read(a, min_clip=200) if x.kind == SPLIT_DEL][0]
    assert (s.pos, s.end, s.size) == (2098, 7097, 5000)
    a = _make("2000M", pos=1000, sa="c1,7001,+,500S1000M500S,60,0;")
    assert not [x for x in signals_from_read(a, min_clip=200) if x.kind == SPLIT_DEL]


def _rand_seq(n, seed=5):
    import random
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _with_seq(a):
    a.query_sequence = _rand_seq(len(a.query_sequence))
    return a


def test_cigar_deletion_and_replacement_carry_the_junction_segment():
    """The read's own bases JUNCTION_FLANK on each side of the junction; a replacement spans the D / M / I run."""
    from finddel.signals import CIGAR_REP, JUNCTION_FLANK
    assert JUNCTION_FLANK == 500
    a = _with_seq(_make("1000M120D1000M")); q = a.query_sequence
    s = [x for x in signals_from_read(a, min_size=100) if x.kind == CIGAR_DEL][0]
    assert s.junction_seq == q[500:1500]
    a = _with_seq(_make("100M2000D1000M")); q = a.query_sequence
    assert [x for x in signals_from_read(a, min_size=100) if x.kind == CIGAR_DEL][0].junction_seq == q[0:600]
    for cigar, stop in (("1000M2000D3000I1000M", 4500), ("1000M2000D20M3000I1000M", 4520), ("1000M3000I20M2000D1000M", 4520)):
        a = _with_seq(_make(cigar)); q = a.query_sequence
        s = [x for x in signals_from_read(a, min_size=100) if x.kind == CIGAR_REP][0]
        assert s.junction_seq == q[500:stop], cigar
    a = _with_seq(_make("1000M3000I1000M"))
    assert [x for x in signals_from_read(a, min_size=100) if x.kind == CIGAR_INS][0].junction_seq is None


def test_split_junction_segment_ends_the_left_segment():
    """Junction index = end of the left segment on the read (a_qe), whichever alignment is the primary, also when the
    segments overlap on the read; a hard-clipped primary yields no sequence."""
    from finddel.signals import SPLIT_REP
    a = _with_seq(_make("1000M1000S", pos=1000, sa="c1,7001,+,1000S1000M,60,0;")); q = a.query_sequence
    assert [x for x in signals_from_read(a, min_clip=200) if x.kind == SPLIT_DEL][0].junction_seq == q[500:1500]
    a = _with_seq(_make("1097M903S", pos=1000, sa="c1,7001,+,1000S1000M,60,0;")); q = a.query_sequence
    assert [x for x in signals_from_read(a, min_clip=200) if x.kind == SPLIT_DEL][0].junction_seq == q[597:1597]
    a = _with_seq(_make("1000S1000M", pos=7000, sa="c1,1001,+,1097M903S,60,0;")); q = a.query_sequence   # primary is the right segment
    assert [x for x in signals_from_read(a, min_clip=200) if x.kind == SPLIT_DEL][0].junction_seq == q[597:1597]
    a = _with_seq(_make("1000M1000S", pos=1000, reverse=True, sa="c1,7001,-,1000S1000M,60,0;")); q = a.query_sequence
    assert [x for x in signals_from_read(a, min_clip=200) if x.kind == SPLIT_DEL][0].junction_seq == q[500:1500]
    a = _with_seq(_make("5000M13000S", pos=1000, sa="c1,20001,+,13000S5000M,60,0;")); q = a.query_sequence   # 8 kb insert, 14 kb deletion
    s = [x for x in signals_from_read(a, min_clip=200) if x.kind == SPLIT_REP][0]
    assert s.junction_seq == q[4500:13500] and s.clip_seq == q[5000:13000]
    a = _make("1000H1000M", pos=7000, seq_len=None, sa="c1,1001,+,1097M903H,60,0;"); a.query_sequence = _rand_seq(1000)
    assert [x for x in signals_from_read(a, min_clip=200) if x.kind == SPLIT_DEL][0].junction_seq is None
    # the window stays inside the two segments' aligned read bases: a 300 bp left segment gives a 300 bp left flank
    # (4_C read 99420448: 327 bp left piece, then a MAPQ 0 segment of another locus that must not enter the segment)
    a = _with_seq(_make("1000S1000M", pos=7000, sa="c1,1001,+,700S300M1000S,60,0;")); q = a.query_sequence
    assert [x for x in signals_from_read(a, min_clip=200) if x.kind == SPLIT_DEL][0].junction_seq == q[700:1500]
    a = _with_seq(_make("1000M1000S", pos=1000, sa="c1,7001,+,1000S300M700S,60,0;")); q = a.query_sequence
    assert [x for x in signals_from_read(a, min_clip=200) if x.kind == SPLIT_DEL][0].junction_seq == q[500:1300]


def test_signals_tsv_writes_the_junction_column(tmp_path):
    from finddel.signals import write_signals_tsv, Signal
    from finddel.candidates import load_signals
    p = tmp_path / "s.tsv"
    write_signals_tsv([Signal("c1", 10, CIGAR_DEL, 200, "r", "+", 60, end=209, junction_seq="ACGT")], str(p), with_seq=True)
    assert p.read_text().splitlines()[0].split("\t")[-2:] == ["clip_seq", "junction_seq"]
    df = load_signals(str(p))
    assert list(df.junction_seq) == ["ACGT"] and "clip_seq" not in df.columns


def test_supplementary_segment_inside_a_repeat_copy_defines_no_junction():
    """Round 13 (IS-family simulation): a foreign read's two segments each lie inside one copy of a family whose
    copies are 1-3 % apart, both at MAPQ 60, and "primary in copy A + supplementary in copy B" became a SPLIT_REP of
    182 kb. A supplementary whose placed block has another copy on the contig (`block_is_repeat`) is treated like one
    below min_mapq: no SPLIT_* signal, the clip stays with the whole remainder. Cross-contig segments are not tested."""
    in_copy = lambda c, s, e: (c, s, e) == ("c1", 7000, 8000)
    a = _make("1000M1000S", pos=1000, sa="c1,7001,+,1000S1000M,60,0;")
    assert [s.kind for s in signals_from_read(a, min_clip=200)] == [SPLIT_DEL]
    sig = list(signals_from_read(a, min_clip=200, block_is_repeat=in_copy))
    assert [s.kind for s in sig] == [CLIP_R]
    assert sig[0].pos == 2000 and sig[0].size == 1000 and len(sig[0].clip_seq) == 1000
    # a block the test does not know is placed as before
    assert [s.kind for s in signals_from_read(a, min_clip=200, block_is_repeat=lambda c, s, e: False)] == [SPLIT_DEL]
    # the same for an opposite-strand segment (an inversion junction inside an inverted copy)
    a = _make("1000M1000S", pos=1000, sa="c1,7001,-,1000M1000S,60,0;")
    kinds = [s.kind for s in signals_from_read(a, min_clip=200)]
    assert "SPLIT_INV_A" in kinds, kinds        # (the clip is kept beside it: an opposite-strand segment never covers a clip)
    assert [s.kind for s in signals_from_read(a, min_clip=200, block_is_repeat=in_copy)] == [CLIP_R]
    # a cross-contig segment keeps its link whatever the test says about c2 (the primary's own block on c1 is unique)
    a = _make("1000M1000S", pos=1000, sa="c2,7001,+,1000S1000M,60,0;")
    assert "SPLIT_XCTG" in [s.kind for s in signals_from_read(a, min_clip=200, block_is_repeat=lambda c, s, e: c == "c2")]


def test_a_terminal_block_inside_a_repeat_copy_anchors_nothing():
    """shuai 2026-09-23 (the CPR stress test, FP_CATALOG M27 / M28): a block at either end of the primary alignment
    whose reference span has another copy on the contig is stripped into the clip. (1) A read of another genome
    carrying the element aligns inside one host copy at MAPQ 60 with its own flanks clipped: no signal. (2) A read
    that begins inside an IS copy inserted 2,947 bp from a copy of its family is aligned with the element on that
    copy and the host between as a CIGAR deletion: it is a clip of the element at the insertion site. (3) With its
    true flank as a supplementary it is a SPLIT_INS crossing the whole insertion. A block that reaches beyond the
    copy is kept as it was."""
    in_copy = lambda c, s, e: c == "c1" and 6900 <= s and e <= 8100         # the copy is 7000-8000 (0-based), slack 100
    a = _make("800S1000M900S", pos=7000)
    assert [x.kind for x in signals_from_read(a, min_clip=200)] == [CLIP_L, CLIP_R]
    assert list(signals_from_read(a, min_clip=200, block_is_repeat=in_copy)) == []
    a = _make("800S1300M900S", pos=7000)                                      # reaches 300 bp beyond the copy
    assert [x.kind for x in signals_from_read(a, min_clip=200, block_is_repeat=in_copy)] == [CLIP_L, CLIP_R]
    a = _make("900M2947D1500M", pos=7100)                                     # block 7100-8000 inside the copy, then the host
    assert [x.kind for x in signals_from_read(a, min_clip=200, min_size=50)] == [CIGAR_DEL]
    sig = list(signals_from_read(a, min_clip=200, min_size=50, block_is_repeat=in_copy))
    assert [x.kind for x in sig] == [CLIP_L], sig
    assert sig[0].pos == 8000 + 2947 + 1 and sig[0].size == 900 and len(sig[0].clip_seq) == 900   # first aligned base after the gap
    a = _make("224S1000M2947D1500M", pos=7000, sa="c1,10724,+,224M2500S,60,0;")   # the 224 bp true flank ends at 10947
    sig = list(signals_from_read(a, min_clip=200, min_size=50, block_is_repeat=in_copy))
    kinds = {x.kind: x for x in sig}
    assert SPLIT_INS in kinds and kinds[SPLIT_INS].pos == 10947 and kinds[SPLIT_INS].ins_size == 1000, sig
    assert CIGAR_DEL not in kinds and kinds[CLIP_L].size == 1000                  # the element itself is the novel clip
    # M61 (round 23, 1230_C DEL_1 / DEL_4): a repeat block in the MIDDLE, between two D gaps, is the aligner's
    # choice among the element's copies exactly like a terminal one - "placed by its neighbours" (the 2026-09-23
    # reading) held only for the block's existence in the read, not for its reference placement. Two gaps around
    # an all-copy block are ONE junction: [unique][copy][unique] = a replacement of the interval by the copy.
    from finddel.signals import CIGAR_REP
    a = _make("500M100D1000M100D500M", pos=6400)                                 # blocks 6400-6900, 7000-8000, 8100-8600
    sig = list(signals_from_read(a, min_clip=200, min_size=50, block_is_repeat=in_copy))
    assert [x.kind for x in sig] == [CIGAR_REP], sig
    assert sig[0].pos == 6901 and sig[0].end == 8100 and sig[0].size == 1200 and sig[0].ins_size == 1000
    assert len(sig[0].clip_seq) == 1000
    # every block a repeat copy: nothing
    a = _make("300S1000M", pos=7000)
    assert list(signals_from_read(a, min_clip=200, block_is_repeat=in_copy)) == []
    # a block joined to the rest by an INSERTION is placed by its neighbour, not chosen among copies: the 1,000 bp
    # of copy before a 300 bp insertion at 8000 stay, the insertion is exact (grid v4 seed 1 INS 974593 inside a
    # native 1,659 bp x 4 array; 2026-09-23). The same block before a DELETION is the aligner's choice of copy
    # (M27) and is stripped.
    a = _make("1000M300I3000M", pos=7000)
    sig = list(signals_from_read(a, min_clip=200, min_size=50, block_is_repeat=in_copy))
    assert [x.kind for x in sig] == [CIGAR_INS] and sig[0].pos == 8000 and sig[0].ins_size == 300, sig
    a = _make("1000M300D3000M", pos=7000)
    sig = list(signals_from_read(a, min_clip=200, min_size=50, block_is_repeat=in_copy))
    assert [x.kind for x in sig] == [CLIP_L] and sig[0].pos == 8301 and sig[0].size == 1000, sig
    a = _make("1000M300I200M2947D1500M", pos=7000)                              # copy + insertion + copy, then the host
    sig = list(signals_from_read(a, min_clip=200, min_size=50, block_is_repeat=lambda c, s, e: c == "c1" and 6900 <= s and e <= 8500))
    assert [x.kind for x in sig] == [CLIP_L] and sig[0].size == 1500, sig


def test_a_supplementary_whose_primary_is_a_repeat_copy_is_the_reads_anchor():
    """Grid v4 seed 6 REP 1111123 (2026-09-23): two split reads whose left (primary) segment is one of six
    identical copies of a native 3.1 kb repeat and whose right segment is unique. The primary yields nothing (every
    block a copy); the supplementary, skipped until now because its primary is on the same contig, is the read's
    anchor: a clip at its junction with the whole remainder as tail. With a primary that reaches beyond the copy
    the supplementary stays silent (the primary speaks, as before)."""
    from finddel.signals import alignment_ok, primary_in_repeat
    in_copy = lambda c, s, e: c == "c1" and 6900 <= s and e <= 8100         # the copy is 7000-8000 (0-based)
    a = _make("3000S1276M", pos=13000, sa="c1,7101,+,900M4000S,60,0;")       # primary 7100-8000 inside the copy
    a.is_supplementary = True
    assert list(signals_from_read(a, min_clip=300)) == []                    # without the reference: skipped as before
    assert primary_in_repeat(a, in_copy) and alignment_ok(a, block_is_repeat=in_copy)
    sig = list(signals_from_read(a, min_clip=300, block_is_repeat=in_copy))
    assert [x.kind for x in sig] == [CLIP_L] and sig[0].pos == 13001 and sig[0].size == 3000, sig
    b = _make("3000S1276M", pos=13000, sa="c1,6701,+,1300M4000S,60,0;")      # primary 6700-8000 reaches beyond the copy
    b.is_supplementary = True
    assert not primary_in_repeat(b, in_copy) and list(signals_from_read(b, min_clip=300, block_is_repeat=in_copy)) == []


def test_a_stripped_read_is_scored_by_the_identity_of_what_is_left():
    """The stripped block is a copy of another locus and its divergence (an inserted IS aligned onto a copy 1 % away)
    is why it was stripped; the read's identity to THIS genome is the kept part's. 900 bp of copy at 1 % + 1,500 bp
    of host at 0 % scored 0.9963 as one alignment; with the block taken out (its 9 errors measured against the copy's
    reference bases) the read is 1.0. Without a reference fetch the alignment's identity is kept."""
    import random
    rng = random.Random(5)
    host = "".join(rng.choice("ACGT") for _ in range(1500))
    copy = "".join(rng.choice("ACGT") for _ in range(900))
    read_copy = list(copy)
    for i in range(0, 900, 100):
        read_copy[i] = "A" if copy[i] != "A" else "C"          # 9 mismatches in the block
    a = _make("900M2947D1500M", pos=7100, nm=9 + 2947)                 # minimap2's NM counts the deleted bases
    a.query_sequence = "".join(read_copy) + host
    in_copy = lambda c, s, e: c == "c1" and 6900 <= s and e <= 8100
    fetch = lambda c, s, e: copy if (s, e) == (7100, 8000) else host
    sig = list(signals_from_read(a, min_clip=200, min_size=50, block_is_repeat=in_copy, block_seq=fetch))
    assert [x.kind for x in sig] == [CLIP_L] and sig[0].identity == 1.0, sig
    sig = list(signals_from_read(a, min_clip=200, min_size=50, block_is_repeat=in_copy))
    from finddel.signals import read_identity
    assert sig[0].identity == read_identity(a) and abs(read_identity(a) - (1 - 9 / 2400)) < 1e-3


def test_a_supplementary_whose_primary_is_on_another_contig_is_this_contigs_evidence():
    """Round 14 (DESIGN.md 2026-09-22, 4_C): a read of unique 4_C flank + IS has its primary on the IS contig and a
    MAPQ 60 supplementary on 4_C ending at the flank with the IS as its clip. Supplementaries were skipped outright,
    so 4_C had no record of that read. A supplementary whose primary is elsewhere counts like a primary (its clips
    and, once per read, the split signals to same-contig segments); one whose primary is on this contig is still
    read through that primary's SA tag only."""
    from finddel.signals import alignment_ok, primary_elsewhere, CLIP_R, SPLIT_DEL, SPLIT_XCTG
    a = _make("1400M1549S", pos=5000, sa="other,1,+,1400S1549M,60,0;")
    a.is_supplementary = True
    assert primary_elsewhere(a) and alignment_ok(a)
    sig = list(signals_from_read(a, min_clip=200))
    assert [s.kind for s in sig] == [CLIP_R, SPLIT_XCTG] or sig[0].kind == CLIP_R, [s.kind for s in sig]
    assert sig[0].pos == 6400 and sig[0].size == 1549
    same = _make("1400M1549S", pos=5000, sa="c1,20001,+,1400S1549M,60,0;")
    same.is_supplementary = True
    assert not primary_elsewhere(same) and not alignment_ok(same) and list(signals_from_read(same)) == []
    low = _make("1400M1549S", pos=5000, sa="other,1,+,1400S1549M,60,0;"); low.is_supplementary = True; low.mapping_quality = 5
    assert not alignment_ok(low)
    assert not alignment_ok(a, use_supplementary=False)
    # two supplementaries of one read on this contig, primary elsewhere: the split deletion between them is emitted
    # once, by the leftmost segment; the right one keeps its own clip only (the read begins on `other` and enters c1
    # at its first base: a fragmented assembly's continuation)
    left = _make("500S1000M1000S", pos=0, sa="other,1,+,500M2000S,60,0;c1,6001,+,1500S1000M,60,0;")
    right = _make("1500S1000M", pos=6000, sa="other,1,+,500M2000S,60,0;c1,1,+,500S1000M1000S,60,0;")
    left.is_supplementary = right.is_supplementary = True
    kinds_l = [s.kind for s in signals_from_read(left, min_clip=200)]
    kinds_r = [s.kind for s in signals_from_read(right, min_clip=200)]
    assert SPLIT_DEL in kinds_l and SPLIT_DEL not in kinds_r, (kinds_l, kinds_r)


def test_a_supplementary_below_the_analysis_identity_defines_no_junction():
    """Round 18 (2026-09-24, the near stress set): two reads carrying an inserted IS had their clipped remainder placed
    as a supplementary 233 kb away at MAPQ 60 with NM 334 over 1,863 bases (82 % identity: nothing else matched) and
    became a 2-read SPLIT_DEL. A segment whose own identity is below the analysis identity is no junction: the read
    keeps its clip with the whole remainder as tail, like a segment below MAPQ 20."""
    a = _make("1500M688S", pos=1000, sa="", nm=3)
    ctg = a.reference_name
    a.set_tag("SA", f"{ctg},60001,+,300S1813M204D,60,334;")
    kinds = [s.kind for s in signals_from_read(a, min_size=50, min_clip=200, sa_min_identity=0.98)]
    assert "SPLIT_DEL" not in kinds and "CLIP_R" in kinds, kinds
    kinds_no_rule = [s.kind for s in signals_from_read(a, min_size=50, min_clip=200)]
    assert "SPLIT_DEL" in kinds_no_rule, kinds_no_rule
    a.set_tag("SA", f"{ctg},60001,+,300S1813M204D,60,12;")            # the same placement at 99.3 %: a junction
    assert "SPLIT_DEL" in [s.kind for s in signals_from_read(a, min_size=50, min_clip=200, sa_min_identity=0.98)]


def test_a_split_insertion_whose_segments_overlap_on_the_reference_is_placed_where_its_insert_begins():
    """2678_C 279278 / 279288 (round 18 (s), 2026-09-24): an 861 bp insertion with a 10 bp target-site duplication.
    The CIGAR carrier writes it at 279278 as [TSD][851 novel]; the two split reads' primary aligns through the
    first TSD copy to 279288 and their supplementary starts at 279279 on the second, a 10 bp reference overlap.
    The insert slice starts 10 read bases before the primary's end (it is the same [TSD][novel] string, edit
    distance 0 to the CIGAR reading) but the position stayed at the primary's end, 279288: one molecule written
    10 bp apart, which no rotation joins, and two records once the 1-read allele lived (l). The position moves
    back with the slice: the insert begins at the reference base its first read base is aligned to."""
    a = _with_seq(_make("1000M3000S", pos=10000, sa="c1,10991,+,2000S1000M1000S,60,0;")); q = a.query_sequence
    s = {x.kind: x for x in signals_from_read(a, min_size=50, min_clip=200)}
    assert SPLIT_INS in s and s[SPLIT_INS].size == 1010, s
    assert s[SPLIT_INS].pos == 10990 and s[SPLIT_INS].end == 10990, (s[SPLIT_INS].pos, s[SPLIT_INS].end)
    assert s[SPLIT_INS].clip_seq == q[990:2000]


def test_an_internal_all_repeat_block_is_one_replacement_junction_not_two_deletions():
    """M61 (round 23, 1230_C DEL_1 5,679 bp + DEL_4 12,072 bp, the rp operon): two carrier reads kept a 1,256 bp
    multi-copy element between two "deletions"; both were FALSE (the haplotype is natively assembled on other
    contigs) and the audit found 0 own reads at either junction. The read's honest claim is one junction:
    [unique L][element copy][unique R], a replacement of the interval by the copy the read carries - the copy's
    reference placement was the aligner's choice among the family. The rewrite is D (the whole interval) + I (the
    copy's read bases), which the CIGAR_REP extractor already pairs; the copy's bases become the insert, so the
    downstream sequence machinery (decompose, alleles) reads them like any insert."""
    from finddel.signals import CIGAR_REP
    in_copy = lambda c, s, e: c == "c1" and 22900 <= s and e <= 24400          # the copy block at 23000-24256, slack 100
    a = _make("3000M5679D1256M12072D3000M", pos=14321)                          # uL ends 17321; copy 23000-24256; uR starts 36328
    sig = list(signals_from_read(a, min_clip=200, min_size=50, block_is_repeat=in_copy))
    assert [x.kind for x in sig] == [CIGAR_REP], sig
    s = sig[0]
    assert s.pos == 17322 and s.end == 17321 + 5679 + 1256 + 12072 and s.size == 5679 + 1256 + 12072
    assert s.ins_size == 1256 and len(s.clip_seq) == 1256
    # two internal repeat units in one read: each run is its own replacement junction
    in_two = lambda c, s0, e0: c == "c1" and ((22900 <= s0 and e0 <= 24400) or (41200 <= s0 and e0 <= 42450))
    b = _make("3000M5679D1256M12072D3000M2000D1000M2000D3000M", pos=14321)
    kinds = [x.kind for x in signals_from_read(b, min_clip=200, min_size=50, block_is_repeat=in_two)]
    assert kinds == [CIGAR_REP, CIGAR_REP], kinds



def _inplace_case(gap_kind: str):
    """A 20 kb deletion 20001-40000 (1-based) read by a split read whose two segments leave 77 read bases unaligned
    between them (cpr_s3 / near_s3 sim4274_c1: primary ends at ref 401513, supplementary begins at 421591, the 77
    bases = ref 421514-421590 with 0 edits: minimap2 did not extend the supplementary's chain to its start)."""
    import random
    rng = random.Random(77)
    ref = "".join(rng.choice("ACGT") for _ in range(60000))
    gap = {"b": ref[40000:40077],                                       # B's in-place continuation (the case)
           "a": ref[20000:20077],                                       # A's in-place continuation
           "novel": "".join(rng.choice("ACGT") for _ in range(77)),     # novel bases: a real replacement
           "copy": ref[50000:50077]}[gap_kind]                          # a copy of sequence elsewhere on the contig
    read = ref[15000:20000] + gap + ref[40077:46000]
    a = _make("5000M6000S", pos=15000, sa="c1,40078,+,5077S5923M,60,0;")
    a.query_sequence = read
    fetch = lambda c, s, e: ref[max(s, 0):e]
    return a, fetch


def test_split_gap_that_continues_a_segment_in_place_belongs_to_that_segment():
    """Query bases between two segments of one read that spell one segment's in-place reference continuation are
    that segment's bases: the read is a 20 kb deletion 20001-40000, not a REP with a 77 bp insert."""
    from finddel.signals import SPLIT_REP
    a, fetch = _inplace_case("b")
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200, block_seq=fetch)}
    assert SPLIT_REP not in sig, sig
    assert sig[SPLIT_DEL].pos == 20001 and sig[SPLIT_DEL].end == 40000 and sig[SPLIT_DEL].size == 20000
    # the left segment's continuation: the deletion begins 77 bases later
    a, fetch = _inplace_case("a")
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200, block_seq=fetch)}
    assert SPLIT_REP not in sig and sig[SPLIT_DEL].pos == 20078 and sig[SPLIT_DEL].end == 40077


def test_split_gap_that_is_novel_or_a_copy_elsewhere_stays_an_insert():
    from finddel.signals import SPLIT_REP
    for kind in ("novel", "copy"):
        a, fetch = _inplace_case(kind)
        sig = {s.kind: s for s in signals_from_read(a, min_clip=200, block_seq=fetch)}
        assert SPLIT_DEL not in sig and sig[SPLIT_REP].pos == 20001 and sig[SPLIT_REP].end == 40077, kind
        assert sig[SPLIT_REP].ins_size == 77


def test_split_gap_reading_on_the_minus_strand_and_beside_an_unpaired_segment():
    """The same reading for a minus-strand read (CIGARs and the stored sequence are in reference orientation), and
    none when the neighbour is a segment signals.py pairs with nothing (MAPQ 0)."""
    a, fetch = _inplace_case("b")
    a.is_reverse = True
    a.set_tag("SA", "c1,40078,-,5077S5923M,60,0;")
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200, block_seq=fetch)}
    assert sig[SPLIT_DEL].pos == 20001 and sig[SPLIT_DEL].end == 40000
    a, fetch = _inplace_case("b")
    a.set_tag("SA", "c1,40078,+,5077S5923M,0,0;")
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200, block_seq=fetch)}
    assert SPLIT_DEL not in sig and sig[CLIP_R].size == 6000          # the clip keeps the gap and the rest


def test_continuation_owner_takes_the_reading_with_fewer_edits():
    """Material that continues BOTH blocks within their budgets (a junction homology with an error on one side) is
    the block's it fits better; on a tie B's (the reading describe used before the rule was shared)."""
    import random
    from finddel.signals import continuation_owner
    rng = random.Random(5)
    ref = list("".join(rng.choice("ACGT") for _ in range(4000)))
    m = "".join(ref[1000:1020])                       # A's continuation after a_last = 1000, exact
    ref[2980:3000] = list(m)                          # the 20 bases before b_first = 3001 equal it ...
    ref[2990] = "A" if ref[2990] != "A" else "C"      # ... but one
    fetch = lambda c, s, e: "".join(ref[max(s, 0):e])
    assert continuation_owner(m, "c1", 1000, 3001, 0.99, 0.99, fetch) == ("A", 20)
    ref[2990] = m[10]                                 # now both exact: B
    assert continuation_owner(m, "c1", 1000, 3001, 0.99, 0.99, fetch) == ("B", 20)
    assert continuation_owner("".join(rng.choice("ACGT") for _ in range(20)), "c1", 1000, 3001, 0.99, 0.99, fetch) is None


def _spacer_case(form: str):
    """A split read [A = ref 15001-20000][gap][B = ref 40001-46000] whose gap holds reference bases in place between
    the two segments, too short for the aligner to place (stress prophage_s3 401514, near_s3 875261):
    "middle": the gap is ref 30001-30093 (a spacer between two deletions, 20001-30000 and 30094-40000);
    "end_ins": the gap is ref 39716-40000 (285 bp, the end of the interval) followed by a 1,446 bp novel insert
    (a deletion 20001-39715 and an insertion at 40000 on one haplotype)."""
    import random
    rng = random.Random(78)
    ref = "".join(rng.choice("ACGT") for _ in range(60000))
    ins = "".join(rng.choice("ACGT") for _ in range(1446))
    gap = {"middle": ref[30000:30093], "end_ins": ref[39715:40000] + ins}[form]
    read = ref[15000:20000] + gap + ref[40000:46000]
    g = len(gap)
    a = _make(f"5000M{g + 6000}S", pos=15000, sa=f"c1,40001,+,{5000 + g}S6000M,60,0;", nm=10)   # identity 0.998
    a.query_sequence = read
    fetch = lambda c, s, e: ref[max(s, 0):e]
    return a, fetch, ins


def test_a_reference_spacer_in_a_split_gap_makes_two_split_signals():
    """The gap between two segments of one read holds reference bases that lie in order strictly between the two
    segments: the read reads that spacer in place, and it is two events of one molecule (two deletions; a deletion
    and an insertion), not one replacement whose insert is the spacer (and the insert)."""
    from finddel.signals import SPLIT_REP
    a, fetch, _ = _spacer_case("middle")
    sig = [s for s in signals_from_read(a, min_clip=200, block_seq=fetch) if s.kind.startswith("SPLIT")]
    assert [(s.kind, s.pos, s.end) for s in sig] == [(SPLIT_DEL, 20001, 30000), (SPLIT_DEL, 30094, 40000)], sig
    a, fetch, ins = _spacer_case("end_ins")
    sig = list(signals_from_read(a, min_clip=200, block_seq=fetch))
    split = [s for s in sig if s.kind.startswith("SPLIT")]
    assert [(s.kind, s.pos, s.end) for s in split] == [(SPLIT_DEL, 20001, 39715), (SPLIT_INS, 40000, 40000)], split
    assert split[1].ins_size == 1446 and split[1].clip_seq == ins and SPLIT_REP not in {s.kind for s in sig}
    assert CLIP_R not in {s.kind for s in sig}                    # the gap is read: no clip of unexplained bases
    # the same read on the minus strand (CIGARs and the stored sequence in reference orientation)
    a, fetch, _ = _spacer_case("middle")
    a.is_reverse = True
    a.set_tag("SA", a.get_tag("SA").replace(",+,", ",-,"))
    sig = [s for s in signals_from_read(a, min_clip=200, block_seq=fetch) if s.kind.startswith("SPLIT")]
    assert [(s.kind, s.pos, s.end) for s in sig] == [(SPLIT_DEL, 20001, 30000), (SPLIT_DEL, 30094, 40000)], sig


def test_a_read_error_in_a_spacers_last_bases_does_not_end_the_spacer():
    """The spacer is grown from its anchored end by map-hifi's scoring, whose peak lies before a mismatch in the
    last bases; a spacer whose end is a boundary (here the end of the reference gap, before the insert) is carried
    to it while the whole stretch stays within its budget: the insertion stays at 40000 with its 1,446 bases."""
    for back in (1, 3, 5):
        a, fetch, ins = _spacer_case("end_ins")
        q = list(a.query_sequence)
        k = 5000 + 285 - back                                      # a substitution `back` bases before the spacer's end
        q[k] = "A" if q[k] != "A" else "C"
        a.query_sequence = "".join(q)
        split = [s for s in signals_from_read(a, min_clip=200, block_seq=fetch) if s.kind.startswith("SPLIT")]
        assert [(s.kind, s.pos, s.end, s.ins_size) for s in split] == [(SPLIT_DEL, 20001, 39715, 0),
                                                                        (SPLIT_INS, 40000, 40000, 1446)], (back, split)


def test_a_third_segment_between_two_on_the_read_is_not_read_as_their_spacer():
    """[A][M][B] with all three placed: the (A, M) and (M, B) pairs are the read's junctions; the gap of the (A, B)
    pair holds M's own bases, and reading them as a spacer would emit the (A, M) signal a second time."""
    import random
    rng = random.Random(81)
    ref = "".join(rng.choice("ACGT") for _ in range(60000))
    read = ref[15000:20000] + ref[30000:31000] + ref[40000:46000]
    a = _make("5000M7000S", pos=15000, sa="c1,30001,+,5000S1000M6000S,60,0;c1,40001,+,6000S6000M,60,0;")
    a.query_sequence = read
    fetch = lambda c, s, e: ref[max(s, 0):e]
    sig = [(s.kind, s.pos, s.end) for s in signals_from_read(a, min_clip=200, block_seq=fetch) if s.kind.startswith("SPLIT")]
    assert sig.count((SPLIT_DEL, 20001, 30000)) == 1, sig


def test_a_stretch_is_not_placed_in_the_reference_gap_by_chance():
    """The spacer search tries every place of a reference gap up to megabases long; a stretch is placed only when
    no random string reaches the placement (`by_chance`) and when it is at least the piece floor (REP_MIN). Random
    50-60 bp material between two blocks 400 kb apart is not placed; a 40 bp exact copy of gap sequence inside
    novel material is below the floor; an exact 60 bp spacer is placed. The bound: 50 bp with 4 edits in 10 Mb is
    ~1e-14, a 12 bp exact stretch tried at 2 million places is ~0.12."""
    import random
    from finddel.signals import by_chance, in_place_pieces
    assert not by_chance(50, 4, 2 * 10_000_000) and by_chance(12, 0, 2 * 1_000_000)
    rng = random.Random(9)
    rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    ref = rnd(420000)
    fetch = lambda c, s, e: ref[max(s, 0):e]
    a_last, b_first = 10000, 410001
    for k in range(20):
        assert in_place_pieces(rnd(50 + k % 11), "c1", a_last, b_first, 0.99, 0.99, fetch) == []
    assert in_place_pieces(rnd(300) + ref[200000:200040] + rnd(300), "c1", a_last, b_first, 0.99, 0.99, fetch) == []
    assert in_place_pieces(ref[200000:200060], "c1", a_last, b_first, 0.99, 0.99, fetch) == [(0, 60, 200001, 200060)]


def test_the_signals_table_carries_its_analysis_identity_to_big_events(tmp_path):
    # M122: big-events reads the BAM a second time (molecules' read windows) and must apply the SA rules signals
    # applied, the analysis identity among them; the identity is a property of the signals table, written by
    # `finddel signals --min-identity` and read back by every stage that re-reads the BAM
    from finddel.signals import write_signals_tsv, Signal, junction_rules
    from finddel.candidates import load_signals, analysis_identity
    p = tmp_path / "s.tsv"
    write_signals_tsv([Signal("c1", 10, CIGAR_DEL, 200, "r", "+", 60, end=209)], str(p), min_identity=0.98)
    assert analysis_identity(load_signals(str(p))) == 0.98
    assert junction_rules(0.98)["sa_min_identity"] == 0.98 and junction_rules(0.98)["min_mapq"] == 20
    q = tmp_path / "old.tsv"                              # a table written before the column: no identity rule
    write_signals_tsv([Signal("c1", 10, CIGAR_DEL, 200, "r", "+", 60, end=209)], str(q))
    assert analysis_identity(load_signals(str(q))) is None


def test_an_sa_segments_identity_excludes_its_own_event_gaps():
    """M148 (stress_circle, found verifying M122): the SA identity was 1 - NM / aligned query bases, counting the
    segment's OWN event gaps (>= 50 bp I / D) as errors, while `read_identity` (the project's identity) excludes them.
    s3's sim18828_c9 carries the 2,541 bp deletion 1190201-1192741 inside its supplementary (`...97M2541D199M...`,
    NM 2548): identity -0.002, refused as a junction, and with M122 its window was dropped too. One formula."""
    from finddel.signals import segment_identity, read_identity
    assert abs(segment_identity(2548, "4245S674M1D696M1D97M2541D199M1I55M1I539M") - read_identity(
        _make("4245S674M1D696M1D97M2541D199M1I55M1I539M", nm=2548))) < 1e-4
    assert segment_identity(2548, "4245S674M1D696M1D97M2541D199M1I55M1I539M") > 0.99
    assert segment_identity(334, "300S1813M204D") < 0.95          # round 18 (e)'s 82 % segment stays below the bar
    a = _make("1500M688S", pos=1000, sa="", nm=3)
    a.set_tag("SA", f"{a.reference_name},60001,+,300S700M3000D1113M,60,3004;")   # a 3 kb deletion inside the segment
    assert "SPLIT_DEL" in [s.kind for s in signals_from_read(a, min_size=50, min_clip=200, sa_min_identity=0.98)]


# ------------------------------------------------------------------ M118: SA segments pair in read order
def _split_sigs(a, **kw):
    return sorted((s.kind, s.pos, s.end) for s in signals_from_read(a, min_clip=200, **kw) if s.kind.startswith("SPLIT"))


def test_three_same_strand_segments_pair_in_read_order():
    """M118: a read [seg1 ref 10000-12000][seg2 20000-22000][seg3 30000-32000] (0-based, all +, MAPQ 60) has two
    junctions, seg1 -> seg2 and seg2 -> seg3, whichever segment the aligner made primary. The primary used to be
    paired with EVERY SA entry: with seg1 primary that gave the seg1 -> seg2 deletion plus a SPLIT_REP 12001-30000
    (seg2 read as a 2 kb insert of a junction no two adjacent read bases support) and never the seg2 -> seg3
    junction (REVIEW_bigevents_path.md finding 2)."""
    want = [(SPLIT_DEL, 12001, 20000), (SPLIT_DEL, 22001, 30000)]
    first = _make("2000M4000S", pos=10000, sa="c1,20001,+,2000S2000M2000S,60,0;c1,30001,+,4000S2000M,60,0;")
    middle = _make("2000S2000M2000S", pos=20000, sa="c1,10001,+,2000M4000S,60,0;c1,30001,+,4000S2000M,60,0;")
    last = _make("4000S2000M", pos=30000, sa="c1,10001,+,2000M4000S,60,0;c1,20001,+,2000S2000M2000S,60,0;")
    for a in (first, middle, last):
        assert _split_sigs(a) == want, _split_sigs(a)
    # the same read on the minus strand: the stored CIGARs are in reference orientation, the chain is the same
    minus = _make("2000M4000S", pos=10000, reverse=True, sa="c1,20001,-,2000S2000M2000S,60,0;c1,30001,-,4000S2000M,60,0;")
    assert _split_sigs(minus) == want
    # a two-segment read is what it was
    two = _make("2000M2000S", pos=10000, sa="c1,20001,+,2000S2000M,60,0;")
    assert _split_sigs(two) == [(SPLIT_DEL, 12001, 20000)]


def test_a_segment_inside_another_on_the_read_is_no_segment_of_the_chain():
    """A placement whose read bases another segment already aligns is not a segment the read passes through: it
    neither defines a junction (as before, for two segments) nor breaks the chain of the segments that do."""
    a = _make("2000M4000S", pos=10000, sa="c1,20001,+,2000S2000M2000S,60,0;c1,30001,+,4000S2000M,60,0;"
                                            "c1,50001,+,2500S500M3000S,60,0;")
    assert _split_sigs(a) == [(SPLIT_DEL, 12001, 20000), (SPLIT_DEL, 22001, 30000)]


def test_a_chain_of_supplementaries_whose_primary_is_elsewhere_is_emitted_once():
    """Three same-contig supplementaries of a read whose primary is on another contig: the leftmost record on the
    read writes the chain's junctions, the others none (the pair was already emitted once per read; now the chain)."""
    sa = {1: "c2,1,+,6000S2000M,60,0;c1,20001,+,2000S2000M2000S,60,0;c1,30001,+,4000S2000M,60,0;",
          2: "c2,1,+,6000S2000M,60,0;c1,10001,+,2000M4000S,60,0;c1,30001,+,4000S2000M,60,0;",
          3: "c2,1,+,6000S2000M,60,0;c1,10001,+,2000M4000S,60,0;c1,20001,+,2000S2000M2000S,60,0;"}
    recs = {1: _make("2000M4000S", pos=10000, sa=sa[1]), 2: _make("2000S2000M2000S", pos=20000, sa=sa[2]),
            3: _make("4000S2000M", pos=30000, sa=sa[3])}
    for r in recs.values():
        r.is_supplementary = True
    got = [s for r in recs.values() for s in _split_sigs(r) if s[0] != "SPLIT_XCTG"]
    assert got == [(SPLIT_DEL, 12001, 20000), (SPLIT_DEL, 22001, 30000)], got


def test_the_fixture_slice_signals_are_unchanged_by_read_order_pairing(slice_bam):
    """The pin of the single-SA case: the signals of the small fixture BAM (81 rows, 77 primaries with one SA entry,
    4 with two, none with a same-strand chain of three) are byte for byte what main b7dd054 wrote (the hash of the
    rows in table column order, computed there on 2026-10-14; recomputed 2026-11-04 without the `secondary` column,
    the slice has no secondary alignment and the 81 rows are unchanged). The column list is the Signal's fields,
    so the pin cannot drift silently when a field comes or goes."""
    import hashlib
    bam, ctg = slice_bam
    cols = ["contig", "pos", "end", "kind", "size", "ins_size", "read_id", "strand", "mapq", "identity", "partner",
            "clip_seq", "junction_seq"]
    rows = []
    for s in iter_signals(bam, ctg):
        r = s.to_row()
        assert set(r) == set(cols)
        rows.append("\t".join("" if r[c] is None else str(r[c]) for c in cols))
    assert len(rows) == 81
    assert hashlib.sha256("\n".join(rows).encode()).hexdigest() == "518f91553c4eea83093d6184162fb992cfc3879cd838ee3bcf3baacc94a540ef"


def test_the_chance_sum_is_the_triple_sum_in_closed_form():
    """`_log_chance_sum` = log sum over i + s + dl <= e of C(L, i) C(L, s) C(L + dl, dl) 4^-(L - i - s), taken in
    e + 1 terms (Vandermonde on the query side, the hockey-stick identity on the text side). The triple sum listed
    ~e^3 / 6 terms: 2.9e9 for the 23.6 kb stretch at 0.87 identity of a Nanopore read (eco AJ6 x AF44, held-out
    pairs), 116 GB in one big-events worker. Same value on a grid, and the large call answers at once."""
    import math
    import time
    from finddel.signals import _LOG4, _lc, _log_chance_sum, by_chance

    def triple(L, e):
        terms = [_lc(L, i) + _lc(L, sb) + _lc(L + dl, dl) - (L - i - sb) * _LOG4
                 for i in range(min(e, L) + 1) for sb in range(min(e - i, L - i) + 1) for dl in range(e - i - sb + 1)]
        top = max(terms)
        return top + math.log(sum(math.exp(t - top) for t in terms))

    for L, e in [(0, 0), (0, 3), (1, 0), (1, 5), (5, 2), (5, 9), (12, 0), (50, 4), (50, 16), (50, 60), (200, 30),
                 (333, 111), (1000, 40), (1000, 130)]:
        assert math.isclose(_log_chance_sum(L, e), triple(L, e), rel_tol=1e-9, abs_tol=1e-9), (L, e)
    t0 = time.perf_counter()
    assert not by_chance(23601, 2603, 289016)
    assert time.perf_counter() - t0 < 5.0
