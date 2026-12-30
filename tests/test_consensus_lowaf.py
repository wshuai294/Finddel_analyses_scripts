"""Round 28, item 2 (shuai 2026-10-11; M161): at a site whose frequency the pool estimates below 0.30, the inserted
sequence is decided by the site's own reads - the chosen read's overhang must agree with the other qualifying
overhangs (`_choose_agreeing`), and the final ALT is voted by every read holding the haplotype except those with a
better placement elsewhere in --ref (`polish_assembled(ref=)`), while the meeting's crossing reads are counted over
all of them. Frequent sites are walked exactly as before. A per-round vote over each appended stretch (`polish_region`,
the first form) was removed: measured on 172 INS / REP truth events it moved no ALT toward the truth and one away."""
import random

import pysam

from finddel.extend import extend_insertion, polish_assembled, site_frequency, _overhang_agrees, Overhang
from finddel.pool import ReadPool
from finddel.pair import RefIndex


def _rs(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(seq, rate, rng):
    out = list(seq)
    for i in range(len(out)):
        if rng.random() < rate:
            out[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[out[i]]
    return "".join(out)


def _m161_case(tmp_path, n_ref_reads):
    """A 12 kb insertion V at A of a 60 kb host; three R junction carriers, the first of which (`bad`) is clean over
    the seed and 1.1 % wrong over the 10 kb it would append; clean carriers and interior reads tile V; `n_ref_reads`
    reads span the reference junction (the frequency estimate's denominator)."""
    rng = random.Random(161)
    genome = _rs(60000, rng)
    A = 30000
    V = _rs(12000, rng)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    bad = genome[A - 2500:A] + V[:2000] + _mutate(V[2000:], 0.011, random.Random(7))
    pool = {"bad": bad}
    pool.update({f"jr{k}": genome[A - 2500:A] + V[:3000 + 300 * k] for k in range(2)})
    pool.update({f"jl{k}": V[-3000 - 300 * k:] + genome[A:A + 2500] for k in range(3)})
    pool.update({f"in{k}": V[s:s + 5000] for k, s in enumerate(range(0, 8000, 700))})
    pool.update({f"ref{k}": genome[A - 3000 - 50 * k:A + 3000 + 50 * k] for k in range(n_ref_reads)})
    return genome, V, A, ref, pool


def test_a_low_frequency_walk_takes_the_read_the_other_reads_corroborate_m161(tmp_path):
    """M161: at HEAD the walk appends the bad read's 10 kb (clean over the tip, 1.1 % wrong beyond it), the two walks'
    overlap falls below the 0.99 bridge bar and the next round's recruits fail the identity bar against the erroneous
    tip: unbridged. With the site at 3 / 11 = 0.27 the chosen read's overhang must agree with the others' (`bad` is
    contradicted by the two clean carriers over 1 kb): the walks meet and the allele is V, base for base."""
    genome, V, A, ref, pool = _m161_case(tmp_path, n_ref_reads=8)
    R = RefIndex(str(ref))
    kw = dict(pool=pool, max_rounds=12, min_ext=100, ref=R, contig="c1", a_pos=A, b_pos=A + 1, depth_ratio=0,
              carrier={"R": 3, "L": 3})
    head = extend_insertion(V[:2000], V[-2000:], consensus_af=0, **kw)
    assert head.bridged is None, head.status                             # the M161 shape reproduced
    assert head.seed_r != V[:len(head.seed_r)]                           # the bad read's errors in the walk
    new = extend_insertion(V[:2000], V[-2000:], consensus_af=0.30, **kw)
    assert new.freq_est is not None and abs(new.freq_est - 3 / 11) < 1e-6, new.freq_est
    assert new.bridged is not None and new.bridged.seq == V, (new.status, len(new.bridged.seq) if new.bridged else None)
    assert "bad" not in new.used, new.used


def test_a_frequent_site_is_walked_exactly_as_before(tmp_path):
    """The same reads at 10 / 18 = 0.56: no agreement test, no vote; the walk is byte-identical to a run with the
    consensus disabled (here both append the bad read and stay unbridged)."""
    genome, V, A, ref, pool = _m161_case(tmp_path, n_ref_reads=8)
    R = RefIndex(str(ref))
    kw = dict(pool=pool, max_rounds=12, min_ext=100, ref=R, contig="c1", a_pos=A, b_pos=A + 1, depth_ratio=0,
              carrier={"R": 10, "L": 10})
    off = extend_insertion(V[:2000], V[-2000:], consensus_af=0, **kw)
    on = extend_insertion(V[:2000], V[-2000:], consensus_af=0.30, **kw)
    assert on.freq_est is not None and on.freq_est > 0.5
    assert (on.seed_r, on.seed_l, on.status, on.used) == (off.seed_r, off.seed_l, off.status, off.used)


def test_site_frequency_is_carriers_over_carriers_plus_reference_reads(tmp_path):
    genome, V, A, ref, pool = _m161_case(tmp_path, n_ref_reads=7)
    R = RefIndex(str(ref))
    f = site_frequency(pool, R, "c1", A, A + 1, {"R": 3, "L": 3})
    assert abs(f - 0.3) < 1e-6, f
    assert site_frequency(pool, R, "c1", A, A + 1, {"R": None, "L": None}) is None
    assert site_frequency(pool, None, "c1", A, A + 1, {"R": 3, "L": 3}) is None


def test_an_overhang_contradicted_by_the_others_is_not_chosen():
    rng = random.Random(11)
    truth = _rs(8000, rng)
    bad = Overhang("bad", _mutate(truth, 0.011, random.Random(2)), 1.0, 2000, True)
    good = [Overhang(f"g{k}", truth[:3000 + 500 * k], 1.0, 2000, True) for k in range(2)]
    assert not _overhang_agrees(bad, [bad] + good, 0.99)
    assert _overhang_agrees(good[0], [bad] + good, 0.99)                   # the median over {bad, g1} is the clean one
    lone = Overhang("lone", _rs(3000, rng), 1.0, 2000, True)
    assert _overhang_agrees(lone, [lone], 0.99)                            # nobody covers it: not contradicted


def test_a_relatives_reads_assembled_in_ref_do_not_vote_the_alt_but_count_for_the_meeting(tmp_path):
    """The final polish of a low-frequency site: every read of the pool holding the haplotype is recruited; a read with
    a better placement elsewhere in --ref (a relative's version of the insert, assembled as c2) does not vote, so three
    relative reads cannot outvote two carriers at the relative's SNP columns (without --ref the majority follows them).
    The meeting's crossing count is the closure's evidence and comes from every recruited read, the non-voters
    included: the same with and without --ref (item 2 had counted it from the walk's few overhang reads only, which
    turned PASS closures into WEAK_CLOSURE: stress_hostblock s1 927872 3 -> 1, repeat_arena 952765 3 -> 0)."""
    rng = random.Random(3)
    genome = _rs(40000, rng)
    A = 20000
    V = _rs(6000, rng)
    Vrel = list(V)
    for i in range(300, 6000, 500):
        Vrel[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[Vrel[i]]
    Vrel = "".join(Vrel)
    ref = tmp_path / "ref.fa"
    c2 = _rs(3000, rng) + Vrel + _rs(3000, rng)
    ref.write_text(">c1\n" + genome + "\n>c2\n" + c2 + "\n"); pysam.faidx(str(ref))
    R = RefIndex(str(ref))
    fl, fr = genome[A - 2000:A], genome[A:A + 2000]
    reads = {f"car{k}": genome[A - 1500:A] + V + genome[A:A + 1500] for k in range(2)}
    reads.update({f"rel{k}": c2[1500:1500 + 6000 + 3000] for k in range(3)})
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    meet = (2500, 3000)
    polished, note, crossing = polish_assembled(V, pool, fl, fr, meet=meet, ref=R)
    assert polished == V, note
    polished2, note2, crossing2 = polish_assembled(V, pool, fl, fr, meet=meet)
    assert polished2 == Vrel, note2
    assert crossing == crossing2 == 5, (crossing, crossing2)

