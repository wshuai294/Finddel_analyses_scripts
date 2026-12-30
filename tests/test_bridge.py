import random
from finddel.bridge import bridge_tails


def test_bridge_overlapping_tails():
    rng = random.Random(3)
    ins = "".join(rng.choice("ACGT") for _ in range(12000))
    r_tail = ins[:9000]           # read leaving the reference carries the first 9 kb of the insertion
    l_tail = ins[3000:]           # read re-entering carries the last 9 kb -> 6 kb overlap
    b = bridge_tails({"r1": r_tail}, {"l1": l_tail})
    assert b is not None and b.size == 12000 and b.overlap >= 5900 and b.seq == ins


def test_no_bridge_when_tails_do_not_overlap():
    rng = random.Random(4)
    ins = "".join(rng.choice("ACGT") for _ in range(30000))
    assert bridge_tails({"r1": ins[:8000]}, {"l1": ins[20000:]}) is None


def test_cluster_tails_separates_alleles():
    import random
    from finddel.bridge import cluster_tails
    random.seed(3)
    a = "".join(random.choice("ACGT") for _ in range(4000))
    b = "".join(random.choice("ACGT") for _ in range(3000))
    # side R: tails start at the breakpoint; nested prefixes of the same allele cluster together
    tails = {"r1": a, "r2": a[:2500], "r3": b, "r4": b[:1200]}
    cl = cluster_tails(tails, "R")
    assert sorted(sorted(c) for c in cl) == [["r1", "r2"], ["r3", "r4"]]
    assert cl[0][0] in ("r1", "r3") and len(tails[cl[0][0]]) >= len(tails[cl[0][1]])
    # side L: tails end at the breakpoint; suffixes cluster
    tails_l = {"l1": a, "l2": a[-2000:], "l3": b[-2500:]}
    assert sorted(sorted(c) for c in cluster_tails(tails_l, "L")) == [["l1", "l2"], ["l3"]]


def test_cluster_tails_attaches_short_tails():
    """A 50-199 bp tail is below map-hifi's seeds; it joins the allele whose breakpoint end it matches (prophage s1
    881357: 95-188 bp clips of a 29.7 kb prophage's carriers were one-read alleles, paired into 2-read rows)."""
    from finddel.bridge import cluster_tails
    rng = random.Random(7)
    a = "".join(rng.choice("ACGT") for _ in range(3000))
    b = "".join(rng.choice("ACGT") for _ in range(3000))
    err = a[:40] + ("C" if a[40] != "C" else "G") + a[41:120]          # one sequencing error in 120 bp
    tails = {"r1": a, "r2": a[:2000], "s1": a[:95], "s2": err, "s3": b[:150], "s4": a[:30]}
    cl = cluster_tails(tails, "R")
    assert sorted(sorted(c) for c in cl) == [["r1", "r2", "s1", "s2"], ["s3"], ["s4"]]
    tails_l = {"l1": a, "l2": a[-143:], "l3": b[-188:]}
    assert sorted(sorted(c) for c in cluster_tails(tails_l, "L")) == [["l1", "l2"], ["l3"]]


def _ref_fa(tmp_path, n=200000, seed=101):
    """A random reference c1 of n bases: big-events describes every haplotype against it."""
    import pysam
    rng = random.Random(seed)
    ref = "".join(rng.choice("ACGT") for _ in range(n))
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, n, 80)) + "\n")
    pysam.faidx(str(fa))
    return str(fa)


def test_bridge_candidates_separates_two_alleles(tmp_path):
    """Site with a 5 kb allele spanned by reads and an 8 kb allele seen only as clipped tails: after bridging the
    table holds two INS allele rows of one site, the 8 kb one bridged from its own tails, and clipped reads whose
    tail matches the 5 kb sequence join that allele (finddel/molecules.py: the clips' consensus lies inside the
    spanned allele's haplotype)."""
    import random
    import pandas as pd
    from finddel.candidates import big_events
    from finddel.signals import CIGAR_INS, CLIP_R, CLIP_L, write_signals_tsv, Signal
    rng = random.Random(3)
    a5 = "".join(rng.choice("ACGT") for _ in range(5000)); a8 = "".join(rng.choice("ACGT") for _ in range(8000))
    sig = []
    for i in range(3):
        sig.append(Signal("c1", 50000, CIGAR_INS, 5000, f"sp{i}", "+", 60, end=None, clip_seq=a5, identity=0.999, ins_size=5000))
    # clips of the 5 kb allele (prefix / suffix of a5) and of the 8 kb allele (prefix / suffix of a8, overlapping by 3 kb)
    sig.append(Signal("c1", 50000, CLIP_R, 3000, "c5r", "+", 60, end=None, clip_seq=a5[:3000], identity=0.999))
    sig.append(Signal("c1", 50001, CLIP_L, 2500, "c5l", "+", 60, end=None, clip_seq=a5[-2500:], identity=0.999))
    for i in range(2):
        sig.append(Signal("c1", 50000, CLIP_R, 5500, f"c8r{i}", "+", 60, end=None, clip_seq=a8[:5500 - 100 * i], identity=0.999))
        sig.append(Signal("c1", 50001, CLIP_L, 5500, f"c8l{i}", "+", 60, end=None, clip_seq=a8[-(5500 - 100 * i):], identity=0.999))
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    df = pd.read_csv(tsv, sep="\t")
    out = big_events(df, {"c1": 200000}, min_size=1000, min_support=2, min_clip=1000, min_clip_support=1,
                     ref_fasta=_ref_fa(tmp_path), fasta_out=str(tmp_path / "ins.fa"))
    ins = out[out["type"] == "INS"].sort_values("size")
    assert list(ins["size"].astype(int)) == [5000, 8000], out[["type", "start", "size", "support", "status"]]
    assert list(ins.support) == [5, 4]                    # 3 spanning + 2 assigned clips; 2 + 2 bridged tails
    assert set(ins.allele) == {"1/2", "2/2"} and ins.site_id.nunique() == 1
    assert not (out["type"] == "INS_PAIR").any()
    heads = [l for l in open(tmp_path / "ins.fa") if l.startswith(">") and "PARTIAL" not in l]
    assert len(heads) == 2


def test_two_same_length_alleles_split_by_sequence(tmp_path):
    """Two different 8 kb elements at one site, both spanned by reads: size cannot separate them, the inserted
    sequences can. Reads of one element with sequencing errors stay one allele."""
    import random
    import pandas as pd
    from finddel.candidates import big_events
    from finddel.signals import CIGAR_INS, write_signals_tsv, Signal

    rng = random.Random(9)
    a1 = "".join(rng.choice("ACGT") for _ in range(8000))
    a2 = "".join(rng.choice("ACGT") for _ in range(8000))          # same length, unrelated sequence

    def errors(seq, n):
        s = list(seq)
        for _ in range(n):
            j = rng.randrange(len(s))
            s[j] = rng.choice("ACGT".replace(s[j], ""))
        return "".join(s)

    sig = []
    for i in range(4):
        sig.append(Signal("c1", 50000, CIGAR_INS, 8000, f"x{i}", "+", 60, end=None, clip_seq=errors(a1, 12), identity=0.999, ins_size=8000))
    for i in range(3):
        sig.append(Signal("c1", 50000, CIGAR_INS, 8000, f"y{i}", "+", 60, end=None, clip_seq=errors(a2, 12), identity=0.999, ins_size=8000))
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    df = pd.read_csv(tsv, sep="\t")
    out = big_events(df, {"c1": 200000}, min_size=1000, min_support=2, ref_fasta=_ref_fa(tmp_path),
                     fasta_out=str(tmp_path / "ins.fa"))
    ins = out[out["type"] == "INS"]
    assert len(ins) == 2, out[["type", "start", "size", "support", "status"]]
    assert sorted(ins.support) == [3, 4] and set(ins.allele) == {"1/2", "2/2"}
    assert len([l for l in open(tmp_path / "ins.fa") if l.startswith(">")]) == 2


def test_same_element_with_read_errors_stays_one_allele(tmp_path):
    import random
    import pandas as pd
    from finddel.candidates import big_events
    from finddel.signals import CIGAR_INS, write_signals_tsv, Signal
    rng = random.Random(10)
    a1 = "".join(rng.choice("ACGT") for _ in range(6000))
    sig = []
    for i in range(5):
        s = list(a1)
        for _ in range(20):                                        # 0.3 % errors, far above HiFi but below 2 %
            j = rng.randrange(len(s)); s[j] = rng.choice("ACGT".replace(s[j], ""))
        sig.append(Signal("c1", 40000, CIGAR_INS, 6000, f"r{i}", "+", 60, end=None, clip_seq="".join(s), identity=0.999, ins_size=6000))
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    out = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 200000}, min_size=1000, min_support=2, ref_fasta=_ref_fa(tmp_path))
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and int(ins.iloc[0].support) == 5 and ins.iloc[0].allele == ""


def test_overlap_must_sit_at_the_tail_edges():
    """shuai, 2026-09-17: a bridge is only the suffix of the R tail against the prefix of the L tail; a match that
    lies inside either tail (a shared repeat) is not a join, however long. _suffix_prefix allows 50 bp of dangling
    sequence at each edge for read-end noise, no more (was 200; shuai tightened it the same day)."""
    import random
    rng = random.Random(5); rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    X, A, B, C = rnd(800), rnd(5000), rnd(5000), rnd(3000)
    assert bridge_tails({"r": A + X}, {"l": X + B}).overlap == 800          # X at R's end and L's start
    assert bridge_tails({"r": A + X + C}, {"l": X + B}) is None            # X inside R
    assert bridge_tails({"r": A + X}, {"l": C + X + B}) is None            # X inside L
    b = bridge_tails({"r": A + X}, {"l": rnd(30) + X + B})
    assert b is not None and b.dangle_r <= 2 and abs(b.dangle_l - 30) <= 2   # 30 bp of noise before X: tolerated, reported
    assert bridge_tails({"r": A + X}, {"l": rnd(150) + X + B}) is None      # 150 bp: not an edge any more


def _mutate(seq, rng, n):
    """n single-base sequencing errors (substitution / insertion / deletion) in `seq`."""
    s = list(seq)
    for _ in range(n):
        i = rng.randrange(len(s))
        k = rng.random()
        if k < 0.5:
            s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
        elif k < 0.75:
            s[i] = s[i] + rng.choice("ACGT")
        else:
            s[i] = ""
    return "".join(s)


def test_reads_of_one_short_element_are_one_allele():
    """Two reads of ONE element differ only by sequencing error, and on a short element that difference is larger
    than a constant fraction of the length allows: 23 reads of one 100 bp insertion were measured pairwise 0 to 3
    bases apart (grid v3 main_af0.5_d50_s1) against a 0.98 bar of 2.0 differences, and Finddel reported the site as
    two alleles whose ALTs were byte-identical. The bar is the reads' own identity instead."""
    import random
    from finddel.bridge import cluster_sequences, error_budget
    rng = random.Random(7)
    element = "".join(rng.choice("ACGT") for _ in range(100))
    reads = {f"r{i}": _mutate(element, rng, rng.choice([0, 1, 1, 2, 2, 3])) for i in range(20)}
    assert len(cluster_sequences(reads, 0.98)) > 1                              # the constant bar alone splits them
    assert len(cluster_sequences(reads, 0.98, read_identity=0.99)) == 1
    # and the answer may not depend on the order the reads arrive in (a greedy pass left 22 + 3 reads of one
    # 100 bp insertion in two clusters although 296 of their 300 pairs were within the bar, grid v4 s8 707069)
    shuffled = dict(sorted(reads.items(), key=lambda kv: kv[0][::-1]))
    assert len(cluster_sequences(shuffled, 0.98, read_identity=0.99)) == 1
    # the floor is what sequencing error demands, so it exceeds the constant fraction exactly where that fraction
    # is too small to hold it: on a short element always, on a long one only if the reads themselves are that bad
    assert error_budget(100, 0.99) > 0.02 * 100
    assert error_budget(30000, 0.998) < 0.02 * 30000 < error_budget(30000, 0.99)


def test_two_elements_of_the_same_length_stay_two_alleles():
    """The two scales are far apart: reads of one element differ by a few bases, two elements by a majority of
    theirs, so widening the bar to cover sequencing error does not merge different elements."""
    import random
    from finddel.bridge import cluster_sequences
    rng = random.Random(11)
    a = "".join(rng.choice("ACGT") for _ in range(100))
    b = "".join(rng.choice("ACGT") for _ in range(100))
    reads = {f"a{i}": _mutate(a, rng, 2) for i in range(6)}
    reads.update({f"b{i}": _mutate(b, rng, 2) for i in range(4)})
    cl = cluster_sequences(reads, 0.98, read_identity=0.99)
    assert sorted(len(c) for c in cl) == [4, 6]
    assert all(len({x[0] for x in c}) == 1 for c in cl)     # no cluster mixes the two elements


def test_two_variants_of_one_element_stay_two_alleles_at_hifi_identity():
    """The floor is the READS' error, so it separates what the reads can separate: two variants of one element
    2 % apart are two alleles for HiFi reads (which differ by ~0.2 %), and the bar says so. The same bar at a read
    identity of 0.95 would not, and should not: reads that bad cannot tell those two variants apart."""
    import random
    from finddel.bridge import cluster_sequences
    rng = random.Random(23)
    a = "".join(rng.choice("ACGT") for _ in range(100))
    b = list(a)
    for i in rng.sample(range(100), 20):
        b[i] = rng.choice([x for x in "ACGT" if x != b[i]])
    b = "".join(b)
    reads = {f"a{i}": _mutate(a, rng, 1) for i in range(5)}
    reads.update({f"b{i}": _mutate(b, rng, 1) for i in range(5)})
    cl = cluster_sequences(reads, 0.98, read_identity=0.998)
    assert sorted(len(c) for c in cl) == [5, 5] and all(len({x[0] for x in c}) == 1 for c in cl)


def test_one_insertion_written_at_two_offsets_of_its_micro_homology_is_one_allele(tmp_path):
    """grid v4 main_af1.0_d20_s6, the fourth of the six wrong records. A 300 bp insertion whose last 7 bases are the
    7 reference bases before the insertion point can be written at either offset, and the aligner does both: 22
    reads at 961286, one read (and two clipped reads) 7 bases earlier. In that frame the inserted sequence is the
    same molecule ROTATED, 13 edits from the others, so `cluster_sequences` made it a second allele and the clipped
    tails, which lack the allele's last 7 bases, went with it: two records of one insertion. The reads are now
    compared in one frame, the row's (finddel/normalize.insert_at), and the tails know the offset."""
    import random
    import pandas as pd
    from finddel.candidates import big_events
    from finddel.signals import CIGAR_INS, CLIP_L, write_signals_tsv, Signal
    rng = random.Random(17)
    ref = "".join(rng.choice("ACGT") for _ in range(120000))
    p, k = 50000, 7
    ins = "".join(rng.choice("ACGT") for _ in range(293)) + ref[p - k:p]       # ... ending in the traded bases
    shifted = ref[p - k:p] + ins[:-k]                                          # the same insertion, 7 bases earlier
    other = "".join(rng.choice("ACGT") for _ in range(300))                    # a different element at the same site
    fa = tmp_path / "ref.fa"
    fa.write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    import pysam
    pysam.faidx(str(fa))
    sig = [Signal("c1", p, CIGAR_INS, 300, f"m{i}", "+", 60, end=p, clip_seq=ins, identity=0.998, ins_size=300) for i in range(6)]
    sig.append(Signal("c1", p - k, CIGAR_INS, 300, "early", "+", 60, end=p - k, clip_seq=shifted, identity=0.998, ins_size=300))
    sig += [Signal("c1", p - k + 1, CLIP_L, 900, f"cl{i}", "+", 60, clip_seq=ref[p - 600:p - k] + ins[:-k], identity=0.998)
            for i in range(2)]
    sig += [Signal("c1", p, CIGAR_INS, 300, f"o{i}", "+", 60, end=p, clip_seq=other, identity=0.998, ins_size=300) for i in range(3)]
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    df = pd.read_csv(tsv, sep="\t")
    out = big_events(df, {"c1": 120000}, min_size=50, min_support=2, min_clip=300, min_clip_support=1, ref_fasta=str(fa))
    ins_rows = out[out["type"] == "INS"].sort_values("support", ascending=False)
    assert len(ins_rows) == 2, out[["type", "start", "size", "support", "status"]]        # the element and the other one
    first = ins_rows.iloc[0]
    assert int(first["size"]) == 300 and int(first.support) == 9                          # 6 + the early read + 2 tails
    assert "early" in first.reads and "cl0" in first.reads and "cl1" in first.reads
    assert int(ins_rows.iloc[1].support) == 3 and "o0" in ins_rows.iloc[1].reads          # a real second allele stays


def _rand(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_walk_agrees_over_what_it_covers_and_past_the_other_breakpoint():
    """Round 14. An L walk is a suffix of the closed insertion (it ends at the right breakpoint), an R walk a prefix;
    either may stop short of the other breakpoint (tested over what it covers) or run past it into the flank."""
    from finddel.bridge import walk_agrees
    closed = _rand(30000, 21); flank = _rand(5000, 22)
    ok, note = walk_agrees(closed, closed[-12000:], "L")
    assert ok and "insert 18001-30000" in note, note
    ok, note = walk_agrees(closed, flank + closed, "L")
    assert ok and "insert 1-30000" in note, note
    ok, note = walk_agrees(closed, closed[:12000], "R")
    assert ok and "insert 1-12000" in note, note
    ok, note = walk_agrees(closed, closed + flank, "R")
    assert ok, note
    ok, note = walk_agrees(closed, closed[-250:], "L")
    assert ok and "too short" in note


def test_walk_agrees_refuses_another_version_of_the_element():
    """susan 3589_C:295710: the L walk carried a 722 bp IS the R walk lacks (and 2 % divergence elsewhere would fail
    the walk's own bar too); a walk that diverges before some point agrees only over the rest."""
    from finddel.bridge import walk_agrees
    closed = _rand(30000, 23)
    with_is = closed[:20000] + _rand(722, 24) + closed[20000:]
    ok, note = walk_agrees(closed, with_is[-25000:], "L")
    assert not ok and "722 bp insertion" in note and "insert 200" in note, note
    ok, note = walk_agrees(closed, closed[:20000] + closed[20722:], "L")     # the mirror: 722 bp missing
    assert not ok and "722 bp deletion" in note, note
    diverged = _rand(6000, 25) + closed[16000:]
    ok, note = walk_agrees(closed, diverged, "L")
    assert not ok and "differs before insert 160" in note, note
    ok, note = walk_agrees(closed, _rand(6000, 26) + closed[-4000:] , "L", min_identity=0.99)
    assert not ok
    rng = random.Random(27)
    noisy = "".join(rng.choice("ACGT") if rng.random() < 0.03 else b for b in closed[-15000:])
    ok, note = walk_agrees(closed, noisy, "L")
    assert not ok and "identity" in note, note
    ok, note = walk_agrees(closed, _rand(8000, 28), "L")
    assert not ok and "does not align" in note, note


def test_walk_agrees_tolerates_tandem_array_phase_at_the_breakpoint_end():
    """grid v4 long_af0.3_d30_s1: a 100 kb insertion whose L breakpoint lies in a 60 bp x 60 array. The R walk's
    landing and the L tail's trimming are each placed to within an array unit, so the closed sequence ended 103
    bases (array units) past the L walk's end and the closure was refused as "does not align at its breakpoint
    end". An overhang that recurs in the sequence next to it is phase, not content; an overhang of other sequence
    still refuses."""
    from finddel.bridge import walk_agrees
    unit = _rand(60, 31); body = _rand(30000, 32)
    closed = body + unit * 20 + unit[:43]          # the closed sequence ends 1.7 units further into the array
    walk = (body + unit * 20)[-12000:]              # the L walk ends at an earlier unit
    ok, note = walk_agrees(closed, walk, "L")
    assert ok, note
    ok, note = walk_agrees(closed, walk + _rand(103, 33), "L")     # 103 foreign bases at the walk's end: not phase
    assert not ok, note
    r_closed = unit[:43] + unit * 20 + body; r_walk = (unit * 20 + body)[:12000]
    ok, note = walk_agrees(r_closed, r_walk, "R")
    assert ok, note


def test_error_budget_has_no_underflow_cap():
    """M73 (2026-10-01): the Poisson tail was summed from exp(-m), which is 0.0 in a double once m > ~745, so the
    cdf never reached 1 - p and the loop returned its cap 100,000: above ~37 kb at identity 0.99 (two reads) ANY
    two sequences were one element and any read fitted any haplotype (a 41 kb HG002 insertion, m = 826). The sum
    is in log space now; below the underflow it is the old value to the base, above it the quantile the normal
    approximation predicts."""
    import math
    import random
    from finddel.bridge import cluster_sequences, error_budget

    def old(length, read_identity, p=1e-3, reads=2):      # the loop as it was, for the comparison
        m = max(0.0, reads * (1.0 - read_identity) * length)
        term = cdf = math.exp(-m)
        k = 0
        while cdf < 1.0 - p and k < 100000:
            k += 1
            term *= m / k
            cdf += term
        return float(k)

    for L in (1, 100, 1000, 10000, 30000):
        for idv in (1.0, 0.999, 0.995, 0.99, 0.95):
            for reads in (1, 2):
                if reads * (1 - idv) * L < 700:
                    assert error_budget(L, idv, reads=reads) == old(L, idv, reads=reads), (L, idv, reads)
    assert old(50000, 0.99) == 100000.0                     # the defect
    b = error_budget(50000, 0.99)                           # m = 1000
    assert 1000 < b < 1200 and abs(b - (1000 + 3.09 * math.sqrt(1000))) < 10
    b = error_budget(200000, 0.995)                         # m = 2000
    assert abs(b - (2000 + 3.09 * math.sqrt(2000))) < 10
    # two 45 kb elements 5 % apart (2,250 edits against a budget of ~990 at identity 0.99) are two alleles; the
    # cap had made them one (2 % apart they ARE within what two reads' errors produce, and stay one: by design)
    rng = random.Random(3)
    a = "".join(rng.choice("ACGT") for _ in range(45000))
    assert len(cluster_sequences({"a": a, "b": _mutate(a, rng, 2250)}, 0.98, read_identity=0.99)) == 2
    assert len(cluster_sequences({"a": a, "b": _mutate(a, rng, 900)}, 0.98, read_identity=0.99)) == 1


def test_a_dangle_that_is_host_flank_is_a_join_not_a_refusal():
    """M34 (2026-10-01): the overlap test allowed 50 bp of unaligned bases at the outer edges (read-end noise). A
    walk that crossed the WHOLE insert carries host flank beyond the overlap instead (stress s6 INS 686293: the L
    walk entered the left flank by 105 bp, below the 500 bp landing test), the join was refused and the bound was
    the sum of the two seeds (5,042 for a 2,541 bp element). With the host flanks known, a dangle that IS the flank
    at the other breakpoint is cut and the walks are joined; a dangle that is neither noise nor flank stays refused."""
    import random
    from finddel.bridge import bridge_tails
    rng = random.Random(11)
    _rs = lambda n, r: "".join(r.choice("ACGT") for _ in range(n))
    A, X, B = _rs(2000, rng), _rs(2541, rng), _rs(2000, rng)
    r, l = X[:2400], A[-105:] + X                       # the L walk contains the R walk and 105 bp of left flank
    assert bridge_tails({"r": r}, {"l": l}) is None                              # the pin of 2026-09-17 stands
    br = bridge_tails({"r": r}, {"l": l}, flank_l=A, flank_r=B)
    assert br is not None and br.seq == X and br.flank_dangle_l == 105 and br.dangle_l == 105 and br.flank_dangle_r == 0
    assert br.overlap_seq == X[:2400] and br.l_end == 2400
    # the mirror: the R walk crossed the insert and entered the right flank by 120 bp; the L walk is inside it
    r2, l2 = X + B[:120], X[200:]
    assert bridge_tails({"r": r2}, {"l": l2}) is None
    br = bridge_tails({"r": r2}, {"l": l2}, flank_l=A, flank_r=B)
    assert br is not None and br.seq == X and br.flank_dangle_r == 120 and br.flank_dangle_l == 0
    # a dangle of random bases is not the flank: refused as before (another allele, a chimera)
    assert bridge_tails({"r": r}, {"l": _rs(105, rng) + X}, flank_l=A, flank_r=B) is None
    # a flank dangle with a few read errors is still the flank (one read's error budget)
    noisy = list(A[-105:]); noisy[30] = "A" if noisy[30] != "A" else "C"
    br = bridge_tails({"r": r}, {"l": "".join(noisy) + X}, flank_l=A, flank_r=B, min_identity=0.98)
    assert br is not None and br.flank_dangle_l == 105 and br.seq == X


def test_same_allele_memo_answers_as_the_uncached_test_and_judges_each_pair_once(monkeypatch):
    """`_same_allele` is memoized by its arguments: a pair judged again (the same reads' tails at another breakend of
    the group) returns the uncached answer without a second alignment, True and False answers alike."""
    from finddel import bridge
    rng = random.Random(11)
    a = "".join(rng.choice("ACGT") for _ in range(3000))
    b = "".join(rng.choice("ACGT") for _ in range(2500))
    pairs = [(a, a[:2000], "R"), (a, b, "R"), (a, a[-150:], "L"), (b[:120], a, "R"), (a[:40], a, "R")]
    want = [bridge._same_allele_uncached(x, y, s, 0.98, 100) for x, y, s in pairs]
    assert want == [True, False, True, False, False]
    bridge._SAME_ALLELE_MEMO.clear()
    calls = []
    orig = bridge._same_allele_uncached
    monkeypatch.setattr(bridge, "_same_allele_uncached", lambda *x: calls.append(x) or orig(*x))
    for _ in range(3):
        assert [bridge._same_allele(x, y, s, 0.98, 100) for x, y, s in pairs] == want
    assert len(calls) == len(pairs)
    # the arguments are part of the key: another side or bar is judged afresh
    bridge._same_allele(a, a[:2000], "L", 0.98, 100)
    bridge._same_allele(a, a[:2000], "R", 0.99, 100)
    assert len(calls) == len(pairs) + 2


def test_the_l_tails_unaligned_head_is_not_part_of_the_joined_allele():
    """M173 (2026-10-14): `bridge_tails` joined `r[:r_start] + l[flank_dangle_l:]`, so the L tail's unaligned HEAD below
    `slack` (read-end junk before the overlap starts) stayed inside the allele between the R part and the overlap while
    the R tail's dangle was cut: a 6,000 bp insert came out 6,010 / 6,029 / 6,045 bp with 10 / 30 / 45 bp of junk, and
    `overlap_seq` / `r_start` pointed that many bases too early (the M145 repeat-copy window and the M147 meeting window
    looked at junk). The junction is the aligned overlap: the join is r up to the overlap's start, then l FROM it."""
    import random
    from finddel.bridge import bridge_tails
    rng = random.Random(3)
    rs = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    ins = rs(6000)
    r = ins[:3500]
    for junk in (0, 10, 45):
        l = rs(junk) + ins[3000:]
        b = bridge_tails({"r": r}, {"l": l}, min_overlap=300)
        assert b is not None
        assert b.size == 6000 and b.seq == ins, (junk, b.size)
        assert b.dangle_l == junk and b.dangle_r == 0 and b.flank_dangle_l == 0
        assert b.r_start + b.overlap == len(r)                                   # the overlap runs to the R tail's end
        assert b.overlap_seq == l[junk + b.r_start - 3000:junk + b.r_start - 3000 + b.overlap]   # the L tail's reading
        assert b.seq[b.r_start + b.l_end:] == l[junk + b.overlap:]               # l_end: where the overlap ends on the kept L part
