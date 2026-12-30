import random
from finddel.extend import extend_insertion, revcomp


def _reads(seq, n, rng, lo=6000, hi=12000):
    out = {}
    for i in range(n):
        L = rng.randint(lo, hi); s = rng.randrange(0, len(seq) - L)
        r = seq[s:s + L]
        out[f"r{i}"] = r if rng.random() < 0.5 else revcomp(r)
    return out


def test_extend_bridges_long_insertion():
    rng = random.Random(11)
    ins = "".join(rng.choice("ACGT") for _ in range(40000))
    seed_r, seed_l = ins[:5000], ins[-5000:]
    pool = _reads(ins, 120, rng)          # ~25x of the insertion interior, both strands
    res = extend_insertion(seed_r, seed_l, pool, min_support=2)
    assert res.bridged is not None
    assert abs(res.size - 40000) <= 5 and res.bridged.seq == ins
    assert res.rounds >= 1 and res.log


def test_extend_stops_without_reads():
    rng = random.Random(12)
    ins = "".join(rng.choice("ACGT") for _ in range(30000))
    res = extend_insertion(ins[:4000], ins[-4000:], {}, min_support=2)
    assert res.bridged is None and res.rounds == 1 and res.lower_bound == 8000


def test_a_single_read_extends():
    """shuai, 2026-09-17: one read per side per round, no confirming read."""
    rng = random.Random(13)
    ins = "".join(rng.choice("ACGT") for _ in range(20000))
    one = ins[3000:12000]
    res = extend_insertion(ins[:5000], ins[-5000:], {"one": one}, max_rounds=1)
    assert len(res.seed_r) == 12000 and res.seed_r == ins[:12000]
    assert res.log[0][5] == 1 and res.log[0][3] == 0   # one overhang; it starts inside the tip, so no whole-tip match


def test_read_with_unaligned_prefix_inside_the_overlap_is_rejected():
    """A read whose first 2 kb disagree with the seed and whose last 1.5 kb match the tip is another haplotype:
    it is dropped even though its matching part passes length and identity. A read that STARTS inside the tip
    (no prefix at all) is accepted."""
    rng = random.Random(21)
    ins = "".join(rng.choice("ACGT") for _ in range(20000))
    seed = ins[:5000]
    other = "".join(rng.choice("ACGT") for _ in range(2000)) + ins[3500:5000] + "".join(rng.choice("ACGT") for _ in range(4000))
    res = extend_insertion(seed, ins[-3000:], {"other": other}, max_rounds=1)
    assert len(res.seed_r) == 5000, res.log                       # rejected, nothing grew on R
    inside = ins[3500:11000]                                       # starts inside the tip, no prefix
    res = extend_insertion(seed, ins[-3000:], {"inside": inside}, max_rounds=1)
    assert res.seed_r == ins[:11000], res.log


def test_whole_tip_match_beats_a_longer_partial_match():
    rng = random.Random(22)
    ins = "".join(rng.choice("ACGT") for _ in range(30000))
    seed = ins[:8000]
    full = ins[2500:12000]        # covers the whole 5 kb tip (3000-8000), overhang 4 kb
    partial = ins[6000:20000]     # starts inside the tip, overhang 12 kb
    res = extend_insertion(seed, ins[-3000:], {"full": full, "partial": partial}, max_rounds=1)
    assert res.seed_r == ins[:12000], (len(res.seed_r), res.log)
    assert res.used == {"full"}


def test_higher_identity_wins_among_whole_tip_matches():
    rng = random.Random(23)
    ins = "".join(rng.choice("ACGT") for _ in range(30000))
    seed = ins[:8000]

    def diverge(seq, rate):
        out = list(seq)
        for i in range(len(out)):
            if rng.random() < rate:
                out[i] = rng.choice("ACGT".replace(out[i], ""))
        return "".join(out)

    exact = ins[2500:12000]
    near = diverge(ins[2500:8000], 0.005) + "".join(rng.choice("ACGT") for _ in range(9000))   # 99.5 %, longer
    res = extend_insertion(seed, ins[-3000:], {"exact": exact, "near": near}, max_rounds=1)
    assert res.used == {"exact"}, res.log
    assert res.seed_r == ins[:12000]


def test_shared_sequence_stop_uses_the_measured_carrier_depth():
    """40 reads match the whole tip while the carrier depth (reads spanning the breakpoint junction) is 3: the tip
    exists in far more genomes than the carrier, the side stops with shared_sequence. With the ratio disabled the
    same reads extend."""
    rng = random.Random(24)
    ins = "".join(rng.choice("ACGT") for _ in range(30000))
    seed = ins[:8000]
    pool = {f"m{i}": ins[2000 + 10 * i:14000 + 10 * i] for i in range(40)}
    res = extend_insertion(seed, ins[-3000:], pool, max_rounds=1, carrier={"R": 3, "L": 3}, depth_ratio=5)
    assert res.status.startswith("shared_sequence"), res.status
    assert len(res.seed_r) == 8000 and res.log[0][3] == 40
    res = extend_insertion(seed, ins[-3000:], pool, max_rounds=1, carrier={"R": 3, "L": 3}, depth_ratio=0)
    assert len(res.seed_r) > 8000


def test_carrier_depth_counts_reads_spanning_the_junction(tmp_path):
    import pysam
    from finddel.extend import carrier_depth
    from finddel.pool import ReadPool
    from finddel.pair import RefIndex
    rng = random.Random(25)
    genome = "".join(rng.choice("ACGT") for _ in range(60000))
    ins = "".join(rng.choice("ACGT") for _ in range(20000))
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    a_pos = 30000                                   # 1-based last reference base before the insertion
    carrier = genome[:a_pos] + ins + genome[a_pos:]
    reads = {}
    for i in range(4):                              # span the junction (>= 500 bp on both sides)
        reads[f"span{i}"] = carrier[a_pos - 3000 - 200 * i:a_pos + 4000 + 200 * i]
    for i in range(6):                              # inside the insertion only
        reads[f"inner{i}"] = ins[1000 + 300 * i:9000 + 300 * i]
    for i in range(5):                              # reference flank only, stopping short of the junction
        reads[f"flank{i}"] = genome[a_pos - 9000 - 100 * i:a_pos - 200]
    for i in range(30):                             # unrelated
        reads[f"decoy{i}"] = "".join(rng.choice("ACGT") for _ in range(8000))
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    assert carrier_depth(pool, RefIndex(str(ref)), "c1", a_pos, ins[:6000], "R") == 4
    # L side: junction = end of the insertion + reference after the insertion (first reference base = a_pos + 1)
    for i in range(3):
        reads[f"spanL{i}"] = carrier[a_pos + len(ins) - 3000 - 100 * i:a_pos + len(ins) + 3000 + 100 * i]
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool2"))
    assert carrier_depth(pool, RefIndex(str(ref)), "c1", a_pos + 1, ins[-6000:], "L") == 3


def test_extension_follows_the_best_matching_read_not_the_longest():
    """shuai, 2026-09-16: the extending read is chosen by its identity to the seed, not by overhang length.
    A long overhang from a related strain (3 % divergent over the overlap) must lose to a shorter, identical one."""
    import random
    from finddel.extend import extend_insertion
    rng = random.Random(31)
    ins = "".join(rng.choice("ACGT") for _ in range(20000))
    seed_r, seed_l = ins[:4000], ins[-4000:]

    def diverge(seq, rate):
        out = list(seq)
        for i in range(len(out)):
            if rng.random() < rate:
                out[i] = rng.choice("ACGT".replace(out[i], ""))
        return "".join(out)

    pool = {}
    # carrier reads: identical to the true insertion, overhang 2 kb past the seed
    for i in range(3):
        pool[f"carrier{i}"] = ins[1000 + 100 * i:6000 + 100 * i]
    # related strain: longer overhang (5 kb past the seed) but 3 % divergent, and its continuation differs
    other = diverge(ins[1000:9000], 0.03)[:4000] + "".join(rng.choice("ACGT") for _ in range(5000))
    for i in range(3):
        pool[f"strain{i}"] = other[100 * i:]
    res = extend_insertion(seed_r, seed_l, pool, min_support=2, max_rounds=1, min_ext=100)
    assert res.log, res.status
    ext_bp, support, _, _, identity = res.log[0][2], res.log[0][3], res.log[0][4], res.log[0][5], res.log[0][6]
    assert identity > 0.99, res.log          # the chosen read matches the seed, not the 97 % strain read
    grown = res.seed_r[4000:4000 + ext_bp]
    assert ins[4000:4000 + len(grown)] == grown   # the extension follows the carrier sequence exactly


def test_one_side_branching_does_not_stop_the_other():
    """susan 94_C:837308 at 300x: the L tail sits in shared sequence and forks while the R side is still growing
    cleanly, short of the overlap. A stop must apply to its own side only, so the bridge can still be found."""
    import random
    from finddel.extend import extend_insertion
    rng = random.Random(77)
    ins = "".join(rng.choice("ACGT") for _ in range(20000))
    seed_r, seed_l = ins[:4000], ins[-1500:]
    pool = {f"walk{i}": ins[900 * i:900 * i + 7000] for i in range(20)}       # carry R across the insertion
    # two groups of reads entering the L seed from different upstream sequences: the L side must fork
    for g in range(2):
        up = "".join(rng.choice("ACGT") for _ in range(3000)) + seed_l[:1500]
        for i in range(3):
            pool[f"fork{g}_{i}"] = up[300 * i:300 * i + 4000]
    res = extend_insertion(seed_r, seed_l, pool, min_support=2, max_rounds=40, min_ext=100)
    assert res.bridged, (res.status, res.log)
    assert abs(res.bridged.size - len(ins)) <= 50, (res.bridged.size, len(ins))
    assert not any(r.startswith("fork") for r in res.used), res.used   # the foreign haplotypes were not followed


def test_short_seed_can_still_extend():
    """A seed shorter than min_overlap used to be unextendable (no read can align 1 kb to it); the overlap floor
    now scales with the seed (susan 94_C at 300x: 6 of 15 sites had a seed below 1 kb)."""
    import random
    from finddel.extend import extend_insertion
    rng = random.Random(78)
    ins = "".join(rng.choice("ACGT") for _ in range(9000))
    seed_r, seed_l = ins[:700], ins[-700:]        # both seeds well below min_overlap = 1000
    pool = {f"r{i}": ins[600 * i:600 * i + 5000] for i in range(13)}
    res = extend_insertion(seed_r, seed_l, pool, min_support=2, max_rounds=30, min_ext=100)
    assert res.bridged, (res.status, res.log)
    assert abs(res.bridged.size - len(ins)) <= 50


def test_extension_stops_where_it_runs_into_reference_sequence(tmp_path):
    """susan 94_C:265664 assembled 91 kb + 120 kb of the contig itself because a crossing buried in the middle of a
    round is invisible to the tip test. The whole extension is now scanned against the reference."""
    import random, subprocess
    import pysam
    from finddel.extend import extend_insertion
    from finddel.pair import RefIndex
    rng = random.Random(91)
    genome = "".join(rng.choice("ACGT") for _ in range(120000))
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    ins = "".join(rng.choice("ACGT") for _ in range(4000))          # the true novel sequence
    # reads walk the insertion and then continue into the genome at position 60000: without the scan the extension
    # would follow the genome for as long as reads exist
    pool = {}
    carrier = ins + genome[60000:]
    for i, st in enumerate((0, 100, 200, 300, 1500, 2500, 3500, 4500, 6000, 8000, 10000)):
        pool[f"walk{i}"] = carrier[st:st + 9000]
    res = extend_insertion(ins[:800], "".join(rng.choice("ACGT") for _ in range(800)), pool, min_support=2,
                           max_rounds=6, min_ext=100, ref=RefIndex(str(ref)), contig="c1", a_pos=10, b_pos=100000)
    assert res.status.startswith("enters_reference"), (res.status, len(res.seed_r), res.log)
    assert abs(len(res.seed_r) - len(ins)) <= 200, (len(res.seed_r), len(ins))   # cut at the crossing, not later


def test_a_walk_cut_at_a_reference_crossing_is_still_bridged_by_the_other_seed(tmp_path):
    """The overlap grid's SJL:869:3967 site at AF 0.1 (round 15): the R walk grew from 2,996 to 4,059 bp in one round,
    crossing into the reference 92 bp past the element's end, and was cut to the 3,966 novel bases; the L seed of
    529 bp overlaps those by 528 bp, but the cut seeds were never tested and the row was a LOWER_BOUND of 4,495 bp
    for a 3,967 bp element. The cut walk is the same evidence as before the round: tested once. (The pool's reads
    carry the element into the genome at 60000, one other context of its end: M145's read form refuses an element
    with >= 2 other contexts per side, so this meeting stands, 2026-11-04.)"""
    import pysam
    from finddel.pair import RefIndex
    rng = random.Random(92)
    genome = "".join(rng.choice("ACGT") for _ in range(120000))
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    ins = "".join(rng.choice("ACGT") for _ in range(4000))
    carrier = ins + genome[60000:]          # reads leave the element into the genome at 60000 (the other allele's junction)
    pool = {f"walk{i}": carrier[st:st + 9000] for i, st in enumerate((0, 100, 200, 300, 1500, 2500, 3500, 4500, 6000, 8000, 10000))}
    res = extend_insertion(ins[:800], ins[-600:], pool, min_support=2, max_rounds=6, min_ext=100,
                           ref=RefIndex(str(ref)), contig="c1", a_pos=10, b_pos=100000)
    assert res.status == "bridged" and res.bridged is not None, (res.status, len(res.seed_r), res.log)
    assert abs(res.bridged.size - len(ins)) <= 50 and res.refused and res.refused[-1][0] == "R" and "that side stops" in res.refused[-1][2]
    assert "runs into reference" in res.refused[-1][2]


def test_extension_follows_the_carrier_not_the_more_abundant_strain():
    """The site's clipped reads are the carrier genome; every accepted read joins that set, so the carrier identity
    travels with the extension. A related strain carrying the same element 4x more abundantly must not take over,
    even though its reads are the majority (shuai, 2026-09-16: fix the mechanism, not the threshold)."""
    import random
    from finddel.extend import extend_insertion
    rng = random.Random(41)
    ins = "".join(rng.choice("ACGT") for _ in range(16000))

    def strain_copy(seq, rate=0.02):
        out = list(seq)
        for i in range(len(out)):
            if rng.random() < rate:
                out[i] = rng.choice("ACGT".replace(out[i], ""))
        return "".join(out)

    other = strain_copy(ins)                       # the same element in a related strain, 2 % divergent
    pool, site = {}, {}
    # the site's own clipped reads: carriers, anchored at the breakpoint, reaching 3 kb into the insertion
    for i in range(3):
        site[f"tail:t{i}"] = ins[:3000 - 100 * i]
    for i in range(6):                             # carrier reads walking the insertion
        pool[f"carrier{i}"] = ins[1500 * i:1500 * i + 7000]
    for i in range(24):                            # the abundant related strain: 4x as many reads
        pool[f"other{i}"] = other[400 * i:400 * i + 7000]
    res = extend_insertion(ins[:2500], ins[-2500:], pool, site_reads=site, min_support=2, max_rounds=8, min_ext=100)
    assert res.bridged, (res.status, res.log)
    assert abs(res.bridged.size - len(ins)) <= 100, (res.bridged.size, len(ins))
    # the assembled sequence is the carrier's, not the related strain's
    import edlib
    assert edlib.align(res.bridged.seq, ins, mode="NW", task="distance")["editDistance"] <= 60
    assert edlib.align(res.bridged.seq, other, mode="NW", task="distance")["editDistance"] > 200


def test_every_qualifying_read_is_recorded_with_the_chosen_flag():
    """shuai, 2026-09-17: the reads recruited for a site are saved once by `finddel extend` so nobody has to find
    them again. Every read that qualified as an overhang in some round is in res.recruited, the extending read is
    flagged chosen, reads that never qualified are absent."""
    import random
    from finddel.extend import extend_insertion
    rng = random.Random(90)
    ins = "".join(rng.choice("ACGT") for _ in range(20000))
    pool = {f"walk{i}": ins[1500 * i:1500 * i + 9000] for i in range(12)}
    pool["unrelated"] = "".join(rng.choice("ACGT") for _ in range(8000))
    res = extend_insertion(ins[:5000], ins[-5000:], pool, max_rounds=10, min_ext=100)
    assert res.bridged
    assert "unrelated" not in res.recruited
    chosen = {r for r, v in res.recruited.items() if v["chosen"]}
    assert chosen == res.used and len(res.recruited) > len(chosen)
    v = next(iter(res.recruited.values()))
    assert set(v) == {"side", "round", "identity", "match_len", "full_tip", "chosen"} and v["side"] in ("R", "L")


def _reentry_case(tmp_path, seed, other_version=True):
    """Round 14, the susan 3589_C:295710 pattern. An insertion V1 = X + b1 + Y sits between A and A+1 of a 120 kb
    genome; carrier reads walk it from the left and run into the genome, so the R walk lands at the partner
    breakpoint. The L side is seeded with another version of the element (V2 = X + b2 + Y, `other_version`) and
    has reads of that version only, so its walk contradicts the R walk over the block; with `other_version=False`
    the L side is the same element and agrees. `bridge_min_overlap` is out of reach so that only the re-entry path
    can close the site."""
    import random
    import pysam
    from finddel.pair import RefIndex
    rng = random.Random(seed)
    genome = "".join(rng.choice("ACGT") for _ in range(120000))
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    A = 50000
    X = "".join(rng.choice("ACGT") for _ in range(6000))
    b1 = "".join(rng.choice("ACGT") for _ in range(3000)); b2 = "".join(rng.choice("ACGT") for _ in range(3000))
    Y = "".join(rng.choice("ACGT") for _ in range(4000))
    V1 = X + b1 + Y; V2 = X + b2 + Y if other_version else V1
    carrier1 = genome[:A] + V1 + genome[A:]
    pool = {}
    # 8 kb reads 3 kb apart from A-500: the R walk. None ends inside X's last 2 kb without reaching b1, so none can
    # extend an L seed of the other version (a read with unaligned sequence inside its overlap is dropped)
    for i, st in enumerate(range(A - 500, A + len(V1) + 6000, 3000)):
        pool[f"c1_{i}"] = carrier1[st:st + 8000]
    other = X[-2000:] + V2[6000:]                                            # the L side's reads: X tail + b2 + Y
    pool["c2_0"] = other; pool["c2_1"] = other[:7000]; pool["c2_2"] = other[1000:]
    site = {"tailR:r1": V1[:4000], "tailL:l1": V2[-4500:], "tailL:l2": V2[-3000:]}
    return genome, V1, V2, pool, site, RefIndex(str(ref)), A


def test_reentry_is_refused_when_the_other_walk_differs(tmp_path):
    _, V1, V2, pool, site, ref, A = _reentry_case(tmp_path, 141)
    res = extend_insertion(V1[:4000], V2[-4500:], pool, site_reads=site, max_rounds=12, min_ext=100,
                           bridge_min_overlap=10**6, ref=ref, contig="c1", a_pos=A, b_pos=A + 1, depth_ratio=0)
    assert res.bridged is None and res.reentry_seq is None, res.status
    assert "landed(R)" in res.status, (res.status, res.log)
    assert res.refused and res.refused[0][0] == "R" and "differs before" in res.refused[0][2], res.refused
    assert "a closure needs the L walk to re-enter as well" in res.refused[0][2], res.refused
    assert abs(len(res.seed_r) - len(V1)) <= 50, len(res.seed_r)           # cut at the landing, like enters_reference
    # the bound must hold under either version: never above the truth, and at least the L walk of the other version
    assert len(res.seed_l) <= res.lower_bound <= len(V1), (res.lower_bound, len(res.seed_r), len(res.seed_l))


def test_reentry_closes_only_when_both_walks_land_and_agree(tmp_path):
    """shuai (2026-09-22): the corroboration must reach the closure. Same element on both sides, reads through it
    from both ends: the R walk lands first and closes nothing; the L walk lands at the R breakpoint, the two
    closed sequences agree end to end, and the site closes as `reentry_both` with both sides' fitting tails."""
    _, V1, _, pool, site, ref, A = _reentry_case(tmp_path, 142, other_version=False)
    res = extend_insertion(V1[:4000], V1[-4500:], pool, site_reads=site, max_rounds=12, min_ext=100,
                           bridge_min_overlap=10**6, ref=ref, contig="c1", a_pos=A, b_pos=A + 1, depth_ratio=0)
    assert res.status == "reentry_both" and res.reentry_side == "both" and not res.refused, (res.status, res.refused, res.log)
    assert abs(len(res.reentry_seq) - len(V1)) <= 5
    assert set(res.reentry_support) == {"r1", "l1", "l2"}, res.reentry_support
    assert "both walks re-enter" in res.reentry_note and "agree" in res.reentry_note, res.reentry_note


def test_a_walk_that_agrees_but_does_not_land_closes_nothing(tmp_path):
    """susan 3589_C:295710 after the second part: the R walk lands, the L walk agrees over the 9.8 kb it covers and
    stops (brake) - 75 kb of the closed sequence corroborated by nothing. Here the L walk runs out of reads 2.5 kb
    before the R breakpoint (the read covering X's first bases is removed; the R walk's seed already holds them):
    the landing is refused, the row is a lower bound of the shorter walk, and the note says what was missing."""
    _, V1, _, pool, site, ref, A = _reentry_case(tmp_path, 144, other_version=False)
    pool = {k: v for k, v in pool.items() if k != "c1_0"}
    site = {k: v for k, v in site.items() if k.startswith("tailL:")}     # the site's R tail would fill the gap too
    res = extend_insertion(V1[:4000], V1[-4500:], pool, site_reads=site, max_rounds=12, min_ext=100,
                           bridge_min_overlap=10**6, ref=ref, contig="c1", a_pos=A, b_pos=A + 1, depth_ratio=0)
    assert res.bridged is None and res.reentry_seq is None and "landed(R)" in res.status, (res.status, res.log)
    assert res.refused and res.refused[0][0] == "R", res.refused
    note = res.refused[0][2]
    assert "2 L tails fit" in note and "agrees over insert" in note and "a closure needs the L walk to re-enter as well" in note, note
    assert abs(len(res.seed_r) - len(V1)) <= 50 and len(res.seed_l) < len(V1) - 2000, (len(res.seed_r), len(res.seed_l))
    assert res.lower_bound == min(len(res.seed_r), len(res.seed_l)), (res.lower_bound, len(res.seed_r), len(res.seed_l))


def test_a_landing_without_fitting_tails_still_closes_when_the_other_walk_lands(tmp_path):
    """The R walk lands first and no L site tail fits the closed sequence (noted); the L side (same element, reads
    of its own) then lands at the R breakpoint and the two closed sequences agree: `reentry_both`, the earlier
    note superseded, the support the R tail alone."""
    import random
    _, V1, _, pool, site, ref, A = _reentry_case(tmp_path, 143, other_version=False)
    rng = random.Random(5)
    site = {"tailR:r1": V1[:4000], "tailL:l1": "".join(rng.choice("ACGT") for _ in range(3000))}
    res = extend_insertion(V1[:4000], V1[-4500:], pool, site_reads=site, max_rounds=12, min_ext=100,
                           bridge_min_overlap=10**6, ref=ref, contig="c1", a_pos=A, b_pos=A + 1, depth_ratio=0)
    assert res.status == "reentry_both" and res.reentry_side == "both" and not res.refused, (res.status, res.refused)
    assert res.reentry_support == ["r1"] and "0 L tails fit" in res.reentry_note, (res.reentry_support, res.reentry_note)
    assert abs(len(res.reentry_seq) - len(V1)) <= 5


def _repeat_seed_case(tmp_path, seed, anchoring_reads):
    """Round 14 (a): the susan 2256_C pattern. Element E (2.4 kb) has copies on the contig; at A the carrier has
    [E-][cargo][E+] inserted, so both seeds are E. A foreign molecule [E-][foreign cargo][E+] exists in the pool
    at high depth. Without a read spanning flank + E + true cargo the walk must not start; with such reads
    (`anchoring_reads`) it walks into the true cargo."""
    import random, pysam
    from finddel.pair import RefIndex
    rng = random.Random(seed)
    E = "".join(rng.choice("ACGT") for _ in range(2400)); Erc = revcomp(E)
    uniq = "".join(rng.choice("ACGT") for _ in range(160000))
    genome = uniq[:30000] + E + uniq[30000:60000] + Erc + uniq[60000:90000] + E + uniq[90000:]
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n"); pysam.faidx(str(ref))
    A = 120000
    cargo = "".join(rng.choice("ACGT") for _ in range(12000)); V = Erc + cargo + E
    foreign_cargo = "".join(rng.choice("ACGT") for _ in range(30000)); F = Erc + foreign_cargo + E
    pool = {}
    for i in range(0, len(F) - 2400, 400):                         # the foreign molecule at high depth, 2.4 kb reads
        pool[f"f{i}"] = F[i:i + 2400]
    if anchoring_reads:
        carrier = genome[:A] + V + genome[A:]
        for i, st in enumerate(range(A - 2500, A + len(V) + 3000, 700)):
            pool[f"c{i}"] = carrier[st:st + 8000]
    site = {"tailR:r1": Erc, "tailL:l1": E}
    return E, Erc, cargo, V, pool, site, RefIndex(str(ref)), A


def test_a_repeat_seed_does_not_walk_without_a_read_anchored_in_the_flank(tmp_path):
    E, Erc, cargo, V, pool, site, ref, A = _repeat_seed_case(tmp_path, 151, anchoring_reads=False)
    res = extend_insertion(Erc, E, pool, site_reads=site, max_rounds=8, min_ext=100, ref=ref, contig="c1",
                           a_pos=A, b_pos=A + 1, depth_ratio=0)
    assert set(res.anchored) == {"R", "L"}
    assert res.bridged is None and "repeat_seed_unanchored" in res.status, (res.status, res.log)
    assert len(res.seed_r) == len(Erc) and len(res.seed_l) == len(E)      # nothing assembled along the foreign molecule


def test_a_repeat_seed_walks_once_anchored_and_closes_the_true_cargo(tmp_path):
    E, Erc, cargo, V, pool, site, ref, A = _repeat_seed_case(tmp_path, 152, anchoring_reads=True)
    res = extend_insertion(Erc, E, pool, site_reads=site, max_rounds=12, min_ext=100, ref=ref, contig="c1",
                           a_pos=A, b_pos=A + 1, depth_ratio=0)
    assert res.bridged is not None, (res.status, res.log)
    assert abs(len(res.bridged.seq) - len(V)) <= 10 and cargo[1000:5000] in res.bridged.seq, len(res.bridged.seq)
    assert not any(r.startswith("f") for r in res.used), res.used     # no foreign read chosen


def test_an_overlap_inside_a_repeat_copy_is_refused(tmp_path):
    """Round 14 (b): two walks that meet inside an element the contig carries twice have not met at a junction."""
    E, Erc, cargo, V, pool, site, ref, A = _repeat_seed_case(tmp_path, 153, anchoring_reads=False)
    uniq_r = "".join(random.Random(9).choice("ACGT") for _ in range(3000))
    uniq_l = "".join(random.Random(10).choice("ACGT") for _ in range(3000))
    res = extend_insertion(uniq_r + E, E + uniq_l, {}, site_reads={}, max_rounds=1, ref=ref, contig="c1",
                           a_pos=A, b_pos=A + 1, depth_ratio=0)
    assert res.bridged is None and res.refused_overlaps and res.refused_overlaps[0][1] >= 2300, (res.status, res.refused_overlaps)
    # the two walks overlap over E: the shortest molecule both fit is the merged one, not the sum (round 14)
    assert res.lower_bound == len(uniq_r) + len(E) + len(uniq_l), (res.lower_bound, res.refused_overlaps)
    # sequence the walks add AFTER the refusal is no part of that overlap and counts in full (code review)
    res.seed_r, res.seed_l = res.seed_r + "A" * 700, "C" * 300 + res.seed_l
    assert res.lower_bound == len(uniq_r) + len(E) + len(uniq_l) + 1000, res.lower_bound
    res2 = extend_insertion(uniq_r + E, E + uniq_l, {}, site_reads={}, max_rounds=1)          # without a reference: as before
    assert res2.bridged is not None


def test_the_brake_counts_reads_over_a_window_the_reads_can_cover():
    """Round 14 (c): with 2.4 kb reads and a 5 kb tip no read covers the whole tip, so the shared-sequence brake
    counted 0 every round (susan 2256_C, 32 rounds along a foreign molecule). The window is min(tip_len, the
    pool's 25th-percentile read length): dozens of reads over the window against carrier depth 2 fire it."""
    rng = random.Random(77)
    shared = "".join(rng.choice("ACGT") for _ in range(20000))
    seed = shared[:6000]
    # 60 short reads (1.5-4 kb, median ~2.7 kb) all over the seed end: none covers the 5 kb tip, most cover the window
    pool = {f"s{i}": shared[i:i + rng.randint(1500, 4000)] for i in range(2500, 5500, 50)}
    res = extend_insertion(seed, "".join(rng.choice("ACGT") for _ in range(2000)), pool, max_rounds=3, min_ext=100,
                           carrier={"R": 2, "L": 2}, depth_ratio=5.0)
    assert "shared_sequence" in res.status, (res.status, res.log)
    res_old = extend_insertion(seed, "".join(rng.choice("ACGT") for _ in range(2000)), pool, max_rounds=3, min_ext=100,
                               carrier={"R": 2, "L": 2}, depth_ratio=5.0, brake_quantile=0)
    assert "shared_sequence" not in res_old.status, res_old.status


def _brake_meeting_case(seed_l_len: int, n_shared: int = 40):
    """The susan 3589_C pattern in miniature: the L walk's tip is covered by `n_shared` reads of other genomes
    (carrier depth 3, cap 15) and stops by the brake in round 1; the R walk, whose own tip those reads do not cover,
    grows with two carrier reads until its end overlaps the L seed."""
    rng = random.Random(3589)
    V = "".join(rng.choice("ACGT") for _ in range(20000))
    seed_r, seed_l = V[:8000], V[-seed_l_len:]
    pool = {"r1": V[5000:13000], "r2": V[9000:20000]}
    pool.update({f"s{i}": V[20000 - seed_l_len - 7000 - 10 * i:20000] for i in range(n_shared)})
    return V, seed_r, seed_l, pool


def test_an_overlap_with_a_brake_stopped_walk_is_no_meeting_without_crossing_reads():
    """The brake's verdict on a tip ("more genomes than the carrier") stops the walk; whether the walks met is the
    reads' to prove (round 28, item 3; before, shuai 2026-09-22: every overlap with a brake-stopped walk was refused).
    Here no read crosses the meeting window with 200 bp on each side (the shared reads and the L seed end together at
    the insert's end, there is no host flank), so the overlap is no meeting whether it covers 3 kb or 8 kb of the
    stopped walk (susan 3589_C: refused at 1 kb in round 38, the R walk grew and overlapped 2.5 kb in round 39). The
    shorter walk is the bound; with the brake off the same walks bridge."""
    for seed_l_len in (3000, 8000):
        V, seed_r, seed_l, pool = _brake_meeting_case(seed_l_len)
        res = extend_insertion(seed_r, seed_l, pool, max_rounds=4, min_ext=100, carrier={"R": 3, "L": 3}, depth_ratio=5)
        assert res.bridged is None and "shared_sequence(L)" in res.status, (seed_l_len, res.status, res.log)
        assert "L" in res.braked and res.braked["L"][1] >= 40 and res.braked["L"][2] == 15, res.braked   # the 40 shared reads (+ r2, which covers the tip too)
        assert res.refused and res.refused[0][:2] == ("bridge", "L") and "brake-stopped tip" in res.refused[0][2], res.refused
        assert "0 reads of this genome cross the meeting" in res.refused[0][2], res.refused
        assert len(res.refused) == 1 and f"overlap of {seed_l_len} bp" in res.refused[0][2] and not res.refused_overlaps, (res.refused, res.refused_overlaps)
        assert res.lower_bound == min(len(res.seed_r), len(res.seed_l)) == seed_l_len, (res.lower_bound, len(res.seed_r))
        res_off = extend_insertion(seed_r, seed_l, pool, max_rounds=4, min_ext=100, carrier={"R": 3, "L": 3}, depth_ratio=0)
        assert res_off.bridged is not None and len(res_off.bridged.seq) == len(V), res_off.status
    # the same walks with host flanks on the joined allele and three reads through the meeting: a meeting (M162's
    # shape: the insert's interior is also another genome's, the brake trips, the carriers and the crossing reads decide)
    V, seed_r, seed_l, pool = _brake_meeting_case(3000)
    rng = random.Random(162)
    hl, hr = _rs(2000, rng), _rs(2000, rng)
    pool.update({f"c{i}": V[16000 - 300 * i:] + hr[:1500] for i in range(3)})
    res = extend_insertion(seed_r, seed_l, pool, max_rounds=4, min_ext=100, carrier={"R": 3, "L": 3}, depth_ratio=5)
    assert "L" in res.braked and res.bridged is None, res.status          # no reference: no flank, no window margin at the end
    from finddel.extend import meeting_evidence
    n_here, n_all = meeting_evidence(V, (17000, 20000), pool, hl, hr, ref=None)
    assert (n_here, n_all) == (3, 3)


def _rs(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_an_allele_that_holds_itself_twice_is_not_closed():
    """M57 (run2 soil_2 1331_L, 65,758 bp = 2 x 32,876): the R walk went past the element's end into its start again
    (the element's circle reads continue there), and its overlap with the L walk makes the allele E + E. No read spans a
    copy with non-repeated sequence on both sides, so one copy or two is not proven: no closure; each walk is cut where
    it enters the copy it already holds and the site is a lower bound of the shorter cut walk."""
    from finddel.extend import unproven_self_copy
    rng = random.Random(31)
    E = _rs(8000, rng)
    pool = _reads(E * 3, 40, rng, 3000, 6000)          # reads of the element's circle
    assert unproven_self_copy(E + E, pool) is not None
    # both walks went round: R = E + E[:6000], L = E[1000:] + E; they overlap by 13 kb, longer than one copy, as
    # 1331_L's did (19.4 kb over 32.9 kb copies at 0.998)
    res = extend_insertion((E + E)[:14000], (E + E)[1000:], pool, max_rounds=0)
    assert res.bridged is None and res.status == "self_copy"
    assert res.seed_r == E and res.seed_l == E and res.lower_bound == 8000
    assert "holds a copy of itself" in res.refused[-1][2]


def test_a_repeat_the_reads_span_is_proven():
    """An element that carries a 1.5 kb IS at two places 5 kb apart: reads of 6-8 kb span each copy with unique
    sequence on both sides, the copy number is proven and the allele closes. With reads shorter than a copy plus
    500 bp on each side nothing proves it."""
    from finddel.extend import unproven_self_copy
    rng = random.Random(32)
    X = _rs(1500, rng)
    A = _rs(4000, rng) + X + _rs(5000, rng) + X + _rs(4000, rng)
    pool = _reads(A, 60, rng, 6000, 8000)
    assert unproven_self_copy(A, pool) is None
    res = extend_insertion(A[:9000], A[7000:], pool, max_rounds=0)
    assert res.bridged is not None and res.bridged.seq == A
    assert unproven_self_copy(A, _reads(A, 60, rng, 1000, 1800)) is not None


def test_a_dimer_spanned_from_flank_to_flank_is_proven():
    """A tandem dimer insert X X is proven only by a read that runs from the host flank through both copies into the
    other flank (the copy next to the other copy has no unique sequence on that side)."""
    from finddel.extend import unproven_self_copy
    rng = random.Random(33)
    X, fl, fr = _rs(1500, rng), _rs(2000, rng), _rs(2000, rng)
    hap = fl + X + X + fr
    inside = {f"in{i}": (X + X)[i * 100:i * 100 + 2000] for i in range(8)}
    assert unproven_self_copy(X + X, inside, fl, fr) is not None
    spanning = dict(inside, span=hap[1300:len(hap) - 1300])
    assert unproven_self_copy(X + X, spanning, fl, fr) is None


def test_a_tandem_array_is_proven_only_by_a_read_through_all_its_units():
    """The repeat arena's A1 (2026-09-26): an array of 1.2 kb units closed one unit short keeps three units, and the
    longest disjoint copy pair is unit 1 ~ unit 3. The 500 bp beside unit 1 is unit 2, a repeat too, so a stretch taken
    from the pair alone lies inside the array, any read of the true (six-unit) array spans it, and the lost units were
    "proven" (af1.0_s3 155736, 20,406 bp for 24,000). Every repeat interval of the allele widens the stretch: only a
    read from unique sequence through all the units into unique sequence proves the count."""
    from finddel.extend import unproven_self_copy
    rng = random.Random(34)
    U, a, b = _rs(1200, rng), _rs(3000, rng), _rs(3000, rng)
    truth, closed = a + U * 6 + b, a + U * 3 + b
    in_array = {f"in{i}": (U * 6)[i * 300:i * 300 + 2400] for i in range(10)}        # reads inside the true array
    assert unproven_self_copy(closed, in_array) is not None
    across = dict(in_array, x=truth[2000:truth.index(b) + 1000])                     # one read of the truth, a to b
    assert unproven_self_copy(closed, across) is not None                            # it does not fit three units
    assert unproven_self_copy(truth, across) is None                                 # and proves six


def test_two_copies_with_unique_sequence_between_are_placed_by_reads_through_it():
    """Near set s3 227955 (2026-09-26): two IS copies 0.98 alike, 294 bp of unique sequence between them. That
    sequence places each copy: a read through [flank][copy 1][spacer] and one through [spacer][copy 2][flank] prove
    the arrangement, no read through both copies is needed. A spacer shorter than the alignment slack anchors nothing
    and the copies form one region (a dimer)."""
    from finddel.extend import unproven_self_copy
    rng = random.Random(35)
    A, sp, fl, fr = _rs(2500, rng), _rs(300, rng), _rs(2000, rng), _rs(2000, rng)
    B = "".join(c if rng.random() > 0.018 else rng.choice("ACGT".replace(c, "")) for c in A)
    allele = A + sp + B
    reads = {"r": (fl + allele)[1500:2000 + 2500 + 300], "l": (allele + fr)[2500:2500 + 300 + 2500 + 500]}
    assert unproven_self_copy(allele, reads, fl, fr) is None
    assert unproven_self_copy(allele, {"r": reads["r"]}, fl, fr) is not None       # the second copy unread
    tight = A + sp[:20] + B
    reads2 = {"r": (fl + tight)[1500:2000 + 2520], "l": (tight + fr)[2500:]}
    assert unproven_self_copy(tight, reads2, fl, fr) is not None                   # 20 bp: one region, spanned by none


def test_a_walk_off_stops_its_own_side_and_the_other_keeps_walking(tmp_path):
    """M17 (round 24): a detected crossing used to freeze BOTH walks (`return _frozen()`), so one side's walk-off
    ended sites whose other side was still collecting real evidence (2077_C 192970 bridges with the scan off;
    arena A5: a true insert can contain a block of the host). Now the crossing stops ITS side, cut at the point
    the novel sequence ends, and the other side keeps walking to its own stop."""
    import pysam
    from finddel.pair import RefIndex
    rng = random.Random(93)
    genome = "".join(rng.choice("ACGT") for _ in range(120000))
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    ins_r = "".join(rng.choice("ACGT") for _ in range(3000))
    ins_l = "".join(rng.choice("ACGT") for _ in range(14000))
    # R-side reads walk 3 kb of novel then into the genome at 60000 (a walk-off); L-side reads are pure novel
    carrier_r = ins_r + genome[60000:80000]
    pool = {f"r{i}": carrier_r[st:st + 6000] for i, st in enumerate((0, 400, 800, 1200, 1600))}
    pool.update({f"l{i}": ins_l[st:st + 6000] for i, st in enumerate((8000, 6000, 4000, 2000, 0))})
    res = extend_insertion(ins_r[:800], ins_l[-600:], pool, min_support=2, max_rounds=8, min_ext=100,
                           ref=RefIndex(str(ref)), contig="c1", a_pos=10, b_pos=110000)
    assert "enters_reference" in res.status and "R" in res.status, (res.status, res.log)
    assert abs(len(res.seed_r) - 3000) <= 300, len(res.seed_r)          # cut at the crossing
    assert len(res.seed_l) > 5000, (len(res.seed_l), res.status)        # the L walk went on after the R stop


def test_a_walk_that_crossed_the_insert_into_the_flank_is_joined_over_the_contained_walk(tmp_path):
    """M34 (2026-10-01): stress s6 INS 686293. The L walk crossed the whole 2.5 kb element and entered the host
    flank by 105 bp, below the landing test's 500 bp, so no side landed; the R walk (2.4 kb of the element) is
    CONTAINED in it, the suffix-prefix test saw 105 unaligned bases at the L tail's start and refused the join,
    and the bound was the SUM of the seeds (5,042 for 2,541). With the host flanks the dangle is recognised as
    flank and cut: a unique insert closes, an element the contig carries elsewhere is still refused by round 14
    (b) but bounded by the merged length."""
    import pysam
    from finddel.pair import RefIndex
    rng = random.Random(21)
    genome = _rs(150000, rng)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n"); pysam.faidx(str(ref))
    A = 70000
    X = _rs(2541, rng)
    seed_r, seed_l = X[:2399], genome[A - 105:A] + X
    res0 = extend_insertion(seed_r, seed_l, {}, max_rounds=0)                   # as before: no flank known
    assert res0.bridged is None and res0.lower_bound == len(seed_r) + len(seed_l) == 5045
    res = extend_insertion(seed_r, seed_l, {}, max_rounds=0, ref=RefIndex(str(ref)), contig="c1", a_pos=A, b_pos=A + 1, depth_ratio=0)
    assert res.bridged is not None and res.status == "bridged", (res.status, res.log)
    assert res.bridged.seq == X and res.bridged.flank_dangle_l == 105 and res.bridged.overlap == 2399
    # the element has another copy on the contig: the overlap lies inside a repeat copy (round 14 (b)) and the
    # site stays a lower bound, now of the element's length instead of the sum
    genome2 = genome[:20000] + X + genome[20000:40000] + X + genome[40000:]       # copies of X at 20000 and 42541
    ref2 = tmp_path / "ref2.fa"
    ref2.write_text(">c1\n" + "\n".join(genome2[i:i + 80] for i in range(0, len(genome2), 80)) + "\n"); pysam.faidx(str(ref2))
    A2 = A + 2 * len(X)
    res2 = extend_insertion(seed_r, genome2[A2 - 105:A2] + X, {}, max_rounds=0, ref=RefIndex(str(ref2)), contig="c1",
                            a_pos=A2, b_pos=A2 + 1, depth_ratio=0)
    assert res2.bridged is None and res2.refused_overlaps and res2.refused_overlaps[0][2] == len(X), (res2.status, res2.refused_overlaps)
    assert res2.lower_bound == len(X), res2.lower_bound


def _att_core_case(tmp_path, att, n_l=4, seed=31):
    """A host hl O hr whose carrier reads hl O body O hr (an element integrated at an att core O of `att` bp)."""
    import pysam
    rng = random.Random(seed + att)
    genome = "".join(rng.choice("ACGT") for _ in range(60000))
    body = "".join(rng.choice("ACGT") for _ in range(20000))
    p = 30000                                         # 1-based base before O
    core = genome[p:p + att]
    carrier = genome[:p] + core + body + genome[p:]   # hl O body O hr
    ref = tmp_path / f"ref{att}.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    e2 = p + att + len(body)                          # 0-based carrier index where the second O begins
    reads = {f"spanL{i}": carrier[e2 - 3000 - 100 * i:e2 + att + 3000 + 100 * i] for i in range(n_l)}
    for i in range(20):
        reads[f"decoy{i}"] = "".join(rng.choice("ACGT") for _ in range(8000))
    return genome, body, core, p, ref, reads


def test_the_l_carrier_probe_starts_where_the_l_reads_re_enter_m55(tmp_path):
    """M55: with an att core O the L reads re-enter at the FIRST base of O (jl = p + 1) while the pair row's END is
    the R junction, the LAST base of O (jr = p + |O|). Probing from END skips O: every carrier aligns with an
    |O| - 1 bp gap and misses the 0.99 bar once |O| is a few tens of bp (L depth 0, the brake's cap at its floor).
    Probing from the base before jl (`l_junction`, = END without a core) counts every carrier at every core length."""
    from finddel.extend import carrier_depth
    from finddel.pool import ReadPool
    from finddel.pair import RefIndex
    for att in (12, 40, 100):
        genome, body, core, p, ref, reads = _att_core_case(tmp_path, att)
        pool = ReadPool.from_dict(reads, str(tmp_path / f"pool{att}"))
        R = RefIndex(str(ref))
        jl, jr = p + 1, p + att
        assert carrier_depth(pool, R, "c1", jl - 1, body[-6000:], "L") == 4, att
        if att == 100:      # error-free reads still pass at 40; with HiFi errors the stress sets lose them from ~30 bp
            assert carrier_depth(pool, R, "c1", jr, body[-6000:], "L") == 0, att     # the pre-M55 probe
        res = extend_insertion(body[:3000], body[-3000:], pool, max_rounds=0, ref=R, contig="c1",
                               a_pos=jr, b_pos=jr, l_junction=jl - 1, depth_ratio=5)
        assert res.carrier_depth["L"] == 4, (att, res.carrier_depth)


def _circle_case(tmp_path, circle_x, foreign_x, seed=41, att=20):
    """Host hl O hr; 6x of carrier reads hl O body O hr; the element O + body also as a free circle read at
    circle_x; a foreign genome sharing the body's first 8 kb (and nothing else) read at foreign_x."""
    import pysam
    rng = random.Random(seed)
    genome = "".join(rng.choice("ACGT") for _ in range(60000))
    body = "".join(rng.choice("ACGT") for _ in range(16000))
    p = 30000
    core = genome[p:p + att]
    carrier = genome[:p] + core + body + genome[p:]
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    reads = {}
    win = carrier[p - 8000:p + att + len(body) + att + 8000]
    for k in range(int(6 * len(win) / 7000)):
        s = rng.randrange(0, len(win) - 7000); reads[f"car{k}"] = win[s:s + 7000]
    circ = core + body
    for k in range(int(circle_x * len(circ) / 7000)):
        s = rng.randrange(0, len(circ)); reads[f"circ{k}"] = (circ * 2)[s:s + 7000]
    foreign = "".join(rng.choice("ACGT") for _ in range(10000)) + body[:8000] + "".join(rng.choice("ACGT") for _ in range(10000))
    for k in range(int(foreign_x * len(foreign) / 7000)):
        s = rng.randrange(0, len(foreign) - 7000); reads[f"for{k}"] = foreign[s:s + 7000]
    return genome, body, core, p, ref, reads


def test_the_brake_counts_the_elements_own_circle_copies_m56(tmp_path, monkeypatch):
    """M56: a free circle of the inserted element covers it at cn x the host depth. Its reads cross the element's
    END -> core -> START junction, which only the element's own copies carry: they are this molecule's depth, not
    other genomes sharing the sequence. Counted (element_circle_depth) and added to the carrier depth, the walks are
    not braked and close; without the count the same reads stop the R walk in round 1 (shared_sequence)."""
    from finddel.extend import element_circle_depth
    from finddel.pool import ReadPool
    from finddel.pair import RefIndex
    genome, body, core, p, ref, reads = _circle_case(tmp_path, circle_x=40, foreign_x=0)
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    R = RefIndex(str(ref))
    n = element_circle_depth(pool, body[:3000], body[-3000:], core)
    assert n is not None and n >= 15, n
    jr, jl = p + len(core), p + 1
    res = extend_insertion(body[:3000], body[-3000:], pool, max_rounds=12, ref=R, contig="c1",
                           a_pos=jr, b_pos=jr, l_junction=jl - 1, core=core, depth_ratio=5)
    assert res.circle_depth == n and not res.braked, (res.circle_depth, res.braked, res.status)
    assert res.bridged is not None and res.bridged.seq == body, res.status
    import finddel.extend as fe
    monkeypatch.setattr(fe, "element_circle_depth", lambda *a_, **k_: None)        # the pre-M56 depth
    pre = extend_insertion(body[:3000], body[-3000:], pool, max_rounds=12, ref=R, contig="c1",
                           a_pos=jr, b_pos=jr, l_junction=jl - 1, core=core, depth_ratio=5)
    assert pre.braked and pre.bridged is None, pre.status


def test_a_genome_sharing_part_of_the_element_still_trips_the_brake_m56(tmp_path):
    """Reads of another genome that carries only the element's first 8 kb never cross END -> core -> START: the
    circle count is 0 and the brake stops the R walk as before."""
    from finddel.extend import element_circle_depth
    from finddel.pool import ReadPool
    from finddel.pair import RefIndex
    genome, body, core, p, ref, reads = _circle_case(tmp_path, circle_x=0, foreign_x=60, seed=43)
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    assert element_circle_depth(pool, body[:3000], body[-3000:], core) == 0
    jr, jl = p + len(core), p + 1
    res = extend_insertion(body[:3000], body[-3000:], pool, max_rounds=12, ref=RefIndex(str(ref)), contig="c1",
                           a_pos=jr, b_pos=jr, l_junction=jl - 1, core=core, depth_ratio=5)
    assert "R" in res.braked, (res.braked, res.status)


def _walk_off_ref(tmp_path, seed):
    import pysam
    from finddel.pair import RefIndex
    rng = random.Random(seed)
    genome = _rs(120000, rng)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n"); pysam.faidx(str(ref))
    return rng, genome, RefIndex(str(ref))


def test_a_host_block_inside_the_insert_does_not_stop_the_walk(tmp_path):
    """Haplotype first (2026-10-05): an insert can carry a block of its own host ([novel][block][novel]: the host-block
    set's H2 / H3, arena A5, 2077_C 192970). The whole-extension scan stopped the walk at the EARLIEST host block it
    held, so such an insert was cut at its block. `walk_off` asks whether the walk's TIP is host: the reads go on
    past the block into material that is not, and the walk follows them."""
    rng, genome, ri = _walk_off_ref(tmp_path, 71)
    ins = _rs(3000, rng) + genome[60000:63000] + _rs(8000, rng)
    pool = {f"w{i}": ins[st:st + 6000] for i, st in enumerate(range(0, len(ins) - 5000, 1000))}
    res = extend_insertion(ins[:800], _rs(800, rng), pool, max_rounds=12, min_ext=100, ref=ri, contig="c1",
                           a_pos=10, b_pos=110000, depth_ratio=0)
    assert "enters_reference" not in res.status, (res.status, res.refused)
    assert len(res.seed_r) >= len(ins) - 200, (len(res.seed_r), len(ins), res.status)
    assert ri.scan_reference(res.seed_r, "R", contig="c1") is not None


def test_a_walk_into_the_host_stops_after_a_tip_length_and_keeps_its_far_anchor(tmp_path):
    """A walk that leaves the insert into its own host stops once a tip length of it is host, cut where the
    insert's material ends; the host it walked into is its far anchor (what `translocation.link_walks` pairs)."""
    from finddel.extend import walk_off
    rng, genome, ri = _walk_off_ref(tmp_path, 72)
    novel = _rs(3000, rng)
    assert walk_off(novel + genome[60000:61500], "R", ri, "c1", tip_len=5000) is None      # shorter than a tip length
    hit = walk_off(novel + genome[60000:68000], "R", ri, "c1", tip_len=5000)
    assert hit is not None and abs(hit[0] - 3000) <= 50 and abs(hit[2] - 60001) <= 50, hit
    assert hit[3][0] == "c1" and abs(hit[3][1] - 60001) <= 50 and abs(hit[3][2] - 68000) <= 50 and hit[3][3] == "+", hit
    # the L side, reference orientation: host then the insert's material
    hit_l = walk_off(genome[40000:48000] + novel, "L", ri, "c1", tip_len=5000)
    assert hit_l is not None and abs(hit_l[0] - 3000) <= 50 and abs(hit_l[2] - 48000) <= 50 and hit_l[3][3] == "+", hit_l
    # through extend_insertion: the side stops, its far anchor is kept, the other side goes on
    carrier = novel + genome[60000:80000]
    pool = {f"r{i}": carrier[st:st + 6000] for i, st in enumerate(range(0, 14000, 800))}
    res = extend_insertion(novel[:800], _rs(800, rng), pool, max_rounds=10, min_ext=100, ref=ri, contig="c1",
                           a_pos=10, b_pos=110000, depth_ratio=0)
    assert "enters_reference" in res.status and abs(len(res.seed_r) - 3000) <= 200, (res.status, len(res.seed_r))
    assert res.far_anchor.get("R") and abs(res.far_anchor["R"][1] - 60001) <= 200, res.far_anchor


def test_a_divergent_relative_at_the_tip_is_a_walk_off_after_a_tip_length(tmp_path):
    """M17: a walk into a divergent RELATIVE's version of the host (13-33 % in susan) recruits that relative's own
    self-consistent reads; asm20 sees the relative's chromosome, so the walk stops a tip length in. The relative's
    chain names no position of this genome: no far anchor."""
    from finddel.extend import walk_off
    rng, genome, ri = _walk_off_ref(tmp_path, 73)
    mut = lambda q, p: "".join(rng.choice("ACGT".replace(b, "")) if rng.random() < p else b for b in q)
    ext = _rs(3000, rng) + mut(genome[60000:75000], 0.12)
    hit = walk_off(ext, "R", ri, "c1", tip_len=5000)
    assert hit is not None and 2800 <= hit[0] <= 4500 and hit[3] is None, hit


def test_a_walk_that_reached_the_partner_breakpoint_lands_whatever_its_tip_holds(tmp_path):
    """prophage_s1 750566 (2026-10-06): the L walk of an IS insertion entered the host at the partner breakpoint,
    the brake stopped it before it had walked a tip length of host, and the site the whole-extension scan had closed
    became a one-sided BND. A placed host block of the walk that begins (R) / ends (L) at the partner breakpoint is
    the landing, wherever the walk's tip is: here the L reads carry 300 foreign bases beyond 2.2 kb of host, so
    neither the tip re-entry test nor walk_off sees the host."""
    rng, genome, ri = _walk_off_ref(tmp_path, 74)
    A = 60000
    E = _rs(2500, rng)
    X = _rs(300, rng)
    pool = {f"r{i}": E[st:] + genome[A:A + 3000] for i, st in enumerate((0, 300, 600))}
    pool.update({f"l{i}": X + genome[A - 2200:A] + E[:len(E) - st] for i, st in enumerate((0, 300, 600))})
    res = extend_insertion(E[:800], E[-800:], pool, max_rounds=6, min_ext=100, ref=ri, contig="c1", a_pos=A, b_pos=A,
                           depth_ratio=0)
    assert "L" in res.landed and "R" in res.landed, (res.status, res.refused)
    assert res.status == "reentry_both" and abs(len(res.reentry_seq) - len(E)) <= 20, (res.status, len(res.reentry_seq or ""))


def _relative_junction_case(tmp_path, n_snps, seed=146):
    """Host c1 = hl + hr (no insertion). A relative carries the insert E beside its own version of hr, hr' (n_snps
    substitutions in its first 2 kb), assembled as contig c2 = E[-6000:] + hr'[:6000]; six of its reads span E | hr'.
    Six host reads span hl | hr. The L junction probe E[-flank:] + hr is what carrier_depth builds at the host."""
    import pysam
    rng = random.Random(seed)
    genome = "".join(rng.choice("ACGT") for _ in range(60000))
    ins = "".join(rng.choice("ACGT") for _ in range(20000))
    p = 30000                                        # 0-based start of hr = 1-based first base after the junction - 1
    hr_rel = list(genome[p:])
    for k in range(n_snps):                          # fixed differences of the relative's flank, 300 bp apart
        i = 150 + 300 * k
        hr_rel[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[hr_rel[i]]
    hr_rel = "".join(hr_rel)
    rel = ins + hr_rel
    ref = tmp_path / "ref.fa"
    c2 = ins[-6000:] + hr_rel[:6000]
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n"
                   + ">c2\n" + "\n".join(c2[i:i + 80] for i in range(0, len(c2), 80)) + "\n")
    pysam.faidx(str(ref))
    reads = {}
    j = len(ins)
    for k in range(6):
        reads[f"rel{k}"] = rel[j - 3000 - 150 * k:j + 3000 + 150 * k]
        reads[f"host{k}"] = genome[p - 3000 - 150 * k:p + 3000 + 150 * k]
    for k in range(20):
        reads[f"decoy{k}"] = "".join(rng.choice("ACGT") for _ in range(6000))
    return genome, ins, p, ref, reads


def test_a_relatives_reads_at_its_own_version_of_the_junction_are_no_carriers_m146(tmp_path):
    """M146 (susan 3589_C 295680): the relative's reads span E | hr' at >= 0.99 to the probe E | hr, but hr' is
    assembled as another contig (c2) that explains their host-side bases with fewer edits: they are the relative's,
    and the host has no carrier at this junction (depth 0, the brake's cap at its floor). Pre-M146 they counted 6."""
    from finddel.extend import carrier_depth
    from finddel.pool import ReadPool
    from finddel.pair import RefIndex
    genome, ins, p, ref, reads = _relative_junction_case(tmp_path, n_snps=5)
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    R = RefIndex(str(ref))
    assert carrier_depth(pool, R, "c1", p + 1, ins[-6000:], "L") == 0
    # the same reads on a minus-strand hit decide the same way
    from finddel.extend import revcomp
    pool2 = ReadPool.from_dict({k: revcomp(v) for k, v in reads.items()}, str(tmp_path / "pool2"))
    assert carrier_depth(pool2, R, "c1", p + 1, ins[-6000:], "L") == 0


def test_a_copy_that_fits_equally_leaves_the_carriers_counted_m146(tmp_path):
    """The control: c2 carries the host's own flank (a hifiasm bubble of the same strain, round 25 D); the
    carriers fit c1 and c2 with the same edits and stay carriers."""
    from finddel.extend import carrier_depth
    from finddel.pool import ReadPool
    from finddel.pair import RefIndex
    genome, ins, p, ref, reads = _relative_junction_case(tmp_path, n_snps=0)
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    assert carrier_depth(pool, RefIndex(str(ref)), "c1", p + 1, ins[-6000:], "L") == 6


def test_the_relatives_junction_walk_is_brake_stopped_and_not_bridged_m146(tmp_path):
    """The round-14 rule restored on the 3589_C geometry: with no host carrier at the L junction the L walk's tip,
    covered by the relative's reads, trips the brake in round 1, and the R walk's later overlap with it is refused
    (`_overlap_ok`): a lower bound, not a closure. Pre-M146 the six relative reads made L depth 6, cap 30."""
    from finddel.pool import ReadPool
    from finddel.pair import RefIndex
    genome, ins, p, ref, reads = _relative_junction_case(tmp_path, n_snps=5)
    rng = random.Random(7)
    carrier = genome[:p] + ins + genome[p:]          # the host-side R junction exists (hl | E start), the R walk's reads
    for k in range(int(8 * len(ins) / 6000)):
        s = rng.randrange(0, len(ins) - 6000); reads[f"inner{k}"] = ins[s:s + 6000]
    for k in range(6):
        reads[f"carR{k}"] = carrier[p - 3000 - 150 * k:p + 3000 + 150 * k]
    pool = ReadPool.from_dict(reads, str(tmp_path / "poolw"))
    R = RefIndex(str(ref))
    res = extend_insertion(ins[:2500], ins[-2500:], pool, max_rounds=60, ref=R, contig="c1", a_pos=p, b_pos=p + 1,
                           l_junction=p + 1, depth_ratio=5)
    assert res.carrier_depth["L"] == 0, res.carrier_depth
    assert "L" in res.braked, (res.status, res.log[:4])
    assert res.bridged is None, res.status
    # round 28: the meeting through the stopped tip is refused for the reason that names the mechanism, the junction
    # has no host carrier (the relative's reads are not this contig's), whatever reads cross the meeting window
    assert res.refused and "0 host carriers at the stopped junction" in res.refused[-1][2], res.refused


def test_an_overlap_inside_an_element_whose_reads_show_another_context_is_refused(tmp_path):
    """M145 in read form (susan 2678_C 48228 / 983293, 543_C 1484906; 2026-11-04): two walks whose overlap lies inside
    an element that the pool's reads carry between OTHER flanks (another copy, in another genome) have not met: the
    overlap is the element's own sequence, which any molecule carrying the element holds. Refused like round 14 (b)'s
    overlap inside a repeat copy of the contig; with the pool holding reads of the joined molecule alone (the element
    once, or novel) the walks still meet. The walks' own material around the overlap is what the window carries, so
    a read of another copy is found and judged at the element's edges, not at the overlap's."""
    import pysam
    from finddel.pair import RefIndex
    rng = random.Random(1452)
    c1 = "".join(rng.choice("ACGT") for _ in range(160000))
    E = "".join(rng.choice("ACGT") for _ in range(1600))
    A = 80000
    fa = tmp_path / "ref.fa"; fa.write_text(">c1\n" + c1 + "\n"); pysam.faidx(str(fa))
    ref = RefIndex(str(fa))
    mol = c1[:A] + E + c1[A:]
    own = {f"m{i}": mol[st:st + 6000] for i, st in enumerate(range(A - 4000, A + 1000, 800))}
    other = {}
    for k in range(3):
        C = "".join(rng.choice("ACGT") for _ in range(3000)); D = "".join(rng.choice("ACGT") for _ in range(3000))
        other[f"o{k}"] = C + E + D
    for pool, refused in ((dict(own, **other), True), (own, False)):
        # the walks meet only inside E: R = E[:1100] (after the R junction), L = E[600:] (before the L junction)
        res = extend_insertion(E[:1100], E[600:], pool, site_reads={}, max_rounds=1, ref=ref, contig="c1",
                               a_pos=A, b_pos=A + 1, depth_ratio=0)
        if refused:
            assert res.bridged is None and res.refused_overlaps and res.refused_overlaps[0][1] >= 450, (res.status, res.refused_overlaps)
        else:
            assert res.bridged is not None and res.bridged.overlap >= 450, (res.status, res.refused_overlaps)


# ------------------------------------------------------------------ one-sided walks (part A, 2026-10-09)
def test_a_one_sided_walk_stops_at_its_walk_off_and_names_the_host_it_entered(tmp_path):
    """A one-sided breakpoint walks like a pair's side (shuai, 2026-10-09): the walk-off guard stops it a tip length
    into the host, cut where its material ends; the host it entered is its far anchor AND the position the pairing
    pass looks for a partner at (`reentry_at`). Mirror for an L breakpoint (reference orientation)."""
    from finddel.extend import walk_off
    rng, genome, ri = _walk_off_ref(tmp_path, 172)
    novel = _rs(3000, rng)
    carrier = novel + genome[60000:80000]
    pool = {f"r{i}": carrier[st:st + 6000] for i, st in enumerate(range(0, 14000, 800))}
    res = extend_insertion(novel[:800], "", pool, max_rounds=10, min_ext=100, ref=ri, contig="c1", a_pos=10,
                           depth_ratio=0, one_sided="R")
    assert res.seed_l == "" and res.bridged is None and res.reentry_seq is None, res.status
    assert res.status.startswith("enters_reference") and abs(len(res.seed_r) - 3000) <= 200, (res.status, len(res.seed_r))
    assert res.far_anchor.get("R") and abs(res.far_anchor["R"][1] - 60001) <= 200, res.far_anchor
    assert res.reentry_at.get("R") and res.reentry_at["R"][0] == "c1" and abs(res.reentry_at["R"][1] - 60001) <= 200, res.reentry_at
    assert res.lower_bound == len(res.seed_r), res.lower_bound
    # the L mirror: host (40000-60000) then the material, the walk grows leftwards into the host
    carrier_l = genome[40000:60000] + novel
    pool_l = {f"l{i}": carrier_l[max(0, st - 6000):st] for i, st in enumerate(range(len(carrier_l), 9000, -800))}
    res_l = extend_insertion("", novel[-800:], pool_l, max_rounds=10, min_ext=100, ref=ri, contig="c1",
                             b_pos=110000, l_junction=110000, depth_ratio=0, one_sided="L")
    assert res_l.seed_r == "" and res_l.status.startswith("enters_reference"), (res_l.status, res_l.log)
    assert abs(len(res_l.seed_l) - 3000) <= 200, len(res_l.seed_l)
    assert res_l.reentry_at.get("L") and abs(res_l.reentry_at["L"][1] - 60000) <= 200, res_l.reentry_at


def test_a_one_sided_walk_never_closes_by_its_own_re_entry(tmp_path):
    """A one-sided walk that crosses a whole insertion and re-enters the host at its OWN breakpoint closes nothing by
    itself (shuai, 2026-10-09: "a one-sided walk never closes by itself"): there is no partner walk to agree with,
    so no landing, no re-entry closure; the re-entry is recorded for the pairing pass and the side is a lower bound."""
    rng, genome, ri = _walk_off_ref(tmp_path, 173)
    A = 60000
    E = _rs(2500, rng)
    carrier = genome[A - 3000:A] + E + genome[A:A + 12000]
    pool = {f"r{i}": carrier[st:st + 6000] for i, st in enumerate(range(1500, len(carrier) - 6000, 700))}
    res = extend_insertion(E[:800], "", pool, max_rounds=12, min_ext=100, ref=ri, contig="c1", a_pos=A,
                           b_pos=A, depth_ratio=0, one_sided="R")
    assert res.bridged is None and res.reentry_seq is None and not res.landed, (res.status, res.landed)
    assert res.status != "reentry_both" and res.status.startswith("enters_reference"), res.status
    assert abs(len(res.seed_r) - len(E)) <= 200 and res.reentry_at.get("R"), (len(res.seed_r), res.reentry_at)
    assert abs(res.reentry_at["R"][1] - (A + 1)) <= 200, res.reentry_at


def test_a_one_sided_walk_is_braked_like_a_pairs_side():
    """The high-copy brake applies to a one-sided walk exactly as to a pair's side (round 14 (c) case)."""
    rng = random.Random(77)
    shared = "".join(rng.choice("ACGT") for _ in range(20000))
    seed = shared[:6000]
    pool = {f"s{i}": shared[i:i + rng.randint(1500, 4000)] for i in range(2500, 5500, 50)}
    res = extend_insertion(seed, "", pool, max_rounds=3, min_ext=100, carrier={"R": 2, "L": None}, depth_ratio=5.0,
                           one_sided="R")
    assert res.status == "shared_sequence" and "R" in res.braked and "L" not in res.braked, (res.status, res.braked)
    assert res.lower_bound == len(res.seed_r) == 6000, res.lower_bound
