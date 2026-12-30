import random
import pandas as pd
import pysam
from finddel.pair import RefIndex


def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_reference_reentry_locates_junction(tmp_path):
    rng = random.Random(31)
    ref = _rand(200000, rng)
    A, B = 80000, 95000                        # 15 kb deleted
    ins = _rand(30000, rng)                    # 30 kb inserted
    fa = tmp_path / "ref.fa"; fa.write_text(f">c1\n{ref}\n")
    idx = RefIndex(str(fa))
    # an R extension that crossed the whole insertion and appended 4 kb of the downstream flank
    ext_r = ref[A - 2000:A] + ins + ref[B:B + 4000]
    hit = idx.reentry_right(ext_r, "c1", A)
    assert hit is not None and abs(hit[0] - B) <= 5 and abs(hit[1] - (2000 + 30000)) <= 5
    # an L extension (reference orientation) that crossed back to A and appended 4 kb of upstream flank
    ext_l = ref[A - 4000:A] + ins + ref[B:B + 2000]
    hit = idx.reentry_left(ext_l, "c1", B)
    assert hit is not None and abs(hit[0] - A) <= 5 and abs(hit[1] - (30000 + 2000)) <= 5
    # a tail still inside the insertion does not re-enter
    assert idx.reentry_right(ref[A - 2000:A] + ins[:12000], "c1", A) is None


def test_a_tip_inside_a_multi_copy_element_is_not_a_reference_reentry(tmp_path):
    """The extension's tip test (`_junction`) and the whole-extension self-scan (`scan_reference`) apply the same
    rule as `tail_reentry`: a block the aligner places with MAPQ < 20 is one copy of a repeat the contig holds
    several times and neither stops the walk nor names a position. Before, a walk whose tip entered an IS with
    other copies on the contig stopped as `enters_reference@<some copy>` (2026-09-20 diagnosis: the reported
    position was usually a short repeat copy inside the tail, not where the walk was)."""
    rng = random.Random(33)
    ref = _rand(200000, rng)
    elem = _rand(2500, rng)
    rc = elem.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    for at, cp in ((170000, rc), (130000, elem), (90000, rc), (40000, elem)):
        ref = ref[:at] + cp + ref[at + 2500:]
    A = 60000
    fa = tmp_path / "ref.fa"; fa.write_text(f">c1\n{ref}\n")
    idx = RefIndex(str(fa))
    ext = ref[A - 3000:A] + _rand(5000, rng) + elem              # the walk has entered a multi-copy element
    assert idx.reentry_right(ext, "c1", A) is None
    assert idx.scan_reference(ext[3000:], "R", contig="c1") is None      # the scan reports the earliest block, so no leading flank
    old = RefIndex(str(fa), min_mapq=0, repeat_check=False)
    assert old.reentry_right(ext, "c1", A) is not None, "without the two conditions a copy stops the walk"
    assert old.scan_reference(ext[3000:], "R", contig="c1") is not None
    B = 75000                                                     # a real return into unique host sequence
    ext2 = ref[A - 3000:A] + _rand(5000, rng) + ref[B:B + 2500]
    hit = idx.reentry_right(ext2, "c1", A)
    assert hit is not None and abs(hit[0] - (B + 1)) <= 5 and abs(hit[1] - 8000) <= 5
    scan = idx.scan_reference(ext2[3000:], "R", contig="c1")      # the scan reports the EARLIEST block: without the leading flank
    assert scan is not None and abs(scan[2] - (B + 1)) <= 5 and abs(scan[0] - 5000) <= 5


def test_block_is_repeat_is_public_and_cached(tmp_path):
    """Round 13: signals.py asks `RefIndex.block_is_repeat` for every supplementary segment's placed block. Two copies
    of a 1.4 kb element 2 % apart: a block inside either copy has another copy, a unique block has none, and the
    answer is cached (many reads share one placement)."""
    import random
    from finddel.pair import RefIndex
    rng = random.Random(9)
    rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    elem = rnd(1400)
    mut = lambda q: "".join(rng.choice("ACGT".replace(b, "")) if rng.random() < 0.01 else b for b in q)
    ref = rnd(20000) + mut(elem) + rnd(15000) + mut(elem) + rnd(20000)
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    ri = RefIndex(str(fa))
    assert ri.block_is_repeat("c1", 20000, 21400) is True
    assert ri.block_is_repeat("c1", 36400 + 200, 36400 + 1300) is True       # a piece of copy 2
    assert ri.block_is_repeat("c1", 5000, 8000) is False
    assert ri.block_is_repeat("c1", 19000, 21400) is False                     # 1 kb of unique flank: no copy covers it
    assert ("c1", 20000, 21400, 0.95, 100) in ri._block_cache and ri.block_is_repeat("c1", 20000, 21400) is True


def test_seq_is_repeat_counts_placements_of_a_query_on_the_contig(tmp_path):
    """Round 14 (2256_C): a QUERY sequence (a seed, an overlap) lying wholly inside a block the contig carries
    twice or more names no position; a unique one does. Either strand counts."""
    import random, pysam
    from finddel.pair import RefIndex
    rng = random.Random(61)
    E = "".join(rng.choice("ACGT") for _ in range(2400))
    rc = E.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    uniq = "".join(rng.choice("ACGT") for _ in range(30000))
    genome = uniq[:10000] + E + uniq[10000:20000] + rc + uniq[20000:]
    ref = tmp_path / "ref.fa"; ref.write_text(">c1\n" + genome + "\n"); pysam.faidx(str(ref))
    idx = RefIndex(str(ref))
    assert idx.seq_is_repeat(E, "c1") and idx.seq_is_repeat(rc[100:2300], "c1")
    assert not idx.seq_is_repeat(uniq[5000:7000], "c1")
    assert not idx.seq_is_repeat(uniq[8500:10000] + E[:1500], "c1")     # half flank, half element: one placement covers it


def test_a_partial_chain_of_the_block_itself_is_not_another_copy(tmp_path):
    """2026-09-23 (Sacchari-3 936453): a block holding a short tandem repeat is returned by mappy twice, once whole
    and once as a sub-chain starting a few units in, on the SAME diagonal. That is the block itself, not a copy; the
    self-hit test asked for both ends within 50 bp and took the sub-chain as another copy, and the read whose tail
    was a 7,938 bp curated sequence lost its anchor. A true shifted copy inside a tandem array (another diagonal)
    still counts."""
    import random
    rng = random.Random(3)
    unit = "".join(rng.choice("ACGT") for _ in range(57))
    left = "".join(rng.choice("ACGT") for _ in range(20000))
    right = "".join(rng.choice("ACGT") for _ in range(20000))
    ref = left + unit * 18 + right                               # a 1,026 bp array of a 57 bp unit
    fa = tmp_path / "r.fa"; fa.write_text(">c1\n" + ref + "\n")
    ri = RefIndex(str(fa))
    A = len(left)
    assert ri.block_is_repeat("c1", A - 60, A + 1026) is False       # 60 bp of unique flank + the whole array: itself only
    assert ri.block_is_repeat("c1", A + 57, A + 1026) is True         # inside the array: the copy one unit over counts
    assert ri.block_is_repeat("c1", 5000, 8000) is False


def test_the_self_scan_sees_a_divergent_relatives_chromosome(tmp_path):
    """M17 (round 24, susan 108_C 540848 / 2678_C 591585 / 1230_C 501317 / 4_C 1267078 / 928_C 376230): a walk
    that entered a divergent RELATIVE's version of this contig (0.67-0.87 identity) recruited that relative's own
    self-consistent reads at 0.99+ per round, and the map-hifi self-scan, tuned for same-strain reads, saw
    nothing: 40-137 kb false "insertions" closed by overlap inside the relative. The scan now runs on the asm20
    index with no identity ceiling: a >= min_block chain on this contig outside any repeat copy stops the walk
    whatever its divergence, and the crossing point is where the novel sequence ends."""
    rng = random.Random(17)
    ref = _rand(200000, rng)
    mut = lambda q, p: "".join(rng.choice("ACGT".replace(b, "")) if rng.random() < p else b for b in q)
    relative = mut(ref[80000:110000], 0.20)                       # a relative's chromosome at ~0.80 identity
    ext = _rand(6000, rng) + relative                             # 6 kb of real insert, then the walk-off
    fa = tmp_path / "ref.fa"; fa.write_text(f">c1\n{ref}\n")
    idx = RefIndex(str(fa))
    scan = idx.scan_reference(ext, "R", contig="c1")
    assert scan is not None, "the divergent block must stop the walk"
    novel, ctg, pos = scan
    # at 20 % divergence the chain anchors ~1 kb into the block: the crossing is named within that slack
    assert ctg == "c1" and 5800 <= novel <= 8500 and 80001 - 200 <= pos <= 83500, scan
    # the same-strain runaway (the original 94_C case) still stops
    ext2 = _rand(6000, rng) + ref[80000:90000]
    scan2 = idx.scan_reference(ext2, "R", contig="c1")
    assert scan2 is not None and abs(scan2[0] - 6000) <= 100 and abs(scan2[2] - 80001) <= 100
    # a fully novel extension stops nothing
    assert idx.scan_reference(_rand(30000, rng), "R", contig="c1") is None


def test_seq_is_repeat_answers_are_cached_by_content_and_a_no_is_cached_too(tmp_path):
    # 49541dc: the answer is a pure function of (sequence, contig, bars) and is kept under a digest of the sequence;
    # a cached True and a cached False are returned without mapping the query again
    import random, pysam, pytest
    from finddel.pair import RefIndex
    rng = random.Random(62)
    E = "".join(rng.choice("ACGT") for _ in range(2400))
    uniq = "".join(rng.choice("ACGT") for _ in range(30000))
    genome = uniq[:10000] + E + uniq[10000:20000] + E + uniq[20000:]
    ref = tmp_path / "ref.fa"; ref.write_text(">c1\n" + genome + "\n"); pysam.faidx(str(ref))
    idx = RefIndex(str(ref))
    yes, no = E[100:2300], uniq[5000:7000]
    assert idx.seq_is_repeat(yes, "c1") is True and idx.seq_is_repeat(no, "c1") is False
    assert sorted(idx._seq_cache.values()) == [False, True]

    class Boom:
        def map(self, *a, **k):
            raise AssertionError("mapped again")
    idx._all = Boom()
    assert idx.seq_is_repeat("".join(yes), "c1") is True and idx.seq_is_repeat(no[:] + "", "c1") is False
    # another bar is another question, answered from the memoized placements of the same query (round 28: the
    # mapping is a pure function of the sequence and the scope, the bars are applied per call); no second mapping
    assert idx.seq_is_repeat(yes, "c1", min_identity=0.9) is True
    assert idx.count_copies(no, "contig", "c1") == 1 and idx.count_copies(yes, "contig", "c1") == 2
    with pytest.raises(AssertionError):                     # a new query maps
        idx.seq_is_repeat(uniq[7000:9000], "c1")
    fresh = RefIndex(str(ref))
    assert fresh.seq_is_repeat(yes, "c1") is True and fresh.seq_is_repeat(no, "c1") is False


def test_block_is_repeat_maps_one_block_sequence_once(tmp_path):
    """Inside an exact tandem array blocks at different positions are the same string, and a block may be asked again
    with other bars: the all-chains mapping is memoized by the block's sequence while the coordinate tests (the
    block itself, its own diagonal) are applied per call, so every answer equals a fresh index's."""
    rng = random.Random(8)
    unit = _rand(150, rng)
    ref = _rand(20000, rng) + unit * 30 + _rand(20000, rng)
    fa = tmp_path / "r.fa"; fa.write_text(">c1\n" + ref + "\n")
    A = 20000
    qs = [("c1", A + 150, A + 1350), ("c1", A + 300, A + 1500), ("c1", A + 450, A + 1650),   # one string, three places
          ("c1", A - 100, A + 1100), ("c1", 5000, 6200)]
    want = []
    for q in qs:
        want.append(RefIndex(str(fa))._block_is_repeat(*q))
        want.append(RefIndex(str(fa))._block_is_repeat(*q, min_identity=0.99, slack=20))
    ri = RefIndex(str(fa))
    calls = []
    orig = ri.all_chains

    class Spy:
        def map(self, seq, **kw):
            calls.append(seq)
            return orig.map(seq, **kw)
    ri._all = Spy()
    got = []
    for q in qs:
        got.append(ri._block_is_repeat(*q))
        got.append(ri._block_is_repeat(*q, min_identity=0.99, slack=20))
    assert got == want
    assert want[:6] == [True] * 6 and want[8] is False
    assert len(calls) == 3                         # the array string, the flank-crossing block, the unique block


def _multicopy_fasta(tmp_path, name, copies_c1, copies_c2, elem_len=1600, seed=145):
    """c1 (the analysed contig, 200 kb) and c2 (another contig of the assembly, 120 kb) with `copies_c1` /
    `copies_c2` copies of one element E inserted; returns (fasta, c1, E)."""
    rng = random.Random(seed)
    c1, c2, E = _rand(200000, rng), _rand(120000, rng), _rand(elem_len, rng)
    for k in range(copies_c1):
        at = 20000 + 30000 * k
        c1 = c1[:at] + E + c1[at:]
    for k in range(copies_c2):
        at = 10000 + 25000 * k
        c2 = c2[:at] + E + c2[at:]
    fa = tmp_path / name
    fa.write_text(">c1\n" + c1 + "\n>c2\n" + c2 + "\n"); pysam.faidx(str(fa))
    return str(fa), c1, E


