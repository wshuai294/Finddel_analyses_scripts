"""Round 28, 5b (M12's fractional form; the repeat arena's A2): a walk through a tandem array longer than the reads
lands a unit short and the allele holds fewer units than the molecule. `unproven_self_copy` (M57) refused only an
allele still holding two disjoint UNPROVEN copies of itself; a 1.5-unit allele holds a proven pair (the half unit,
twice: every read spans it) and the collapse was silent. The site's own reads placed on flank + allele + flank show
the unit junction the allele lacks: a back-jump inside the allele (two chains, consecutive on the read, the second
landing before the first) or an inserted copy of the adjacent allele sequence (one chain, an insertion >= 50 bp
equal to the allele's bases beside it); >= closure_min such reads make the allele a lower bound. Stated limit: a
jump from the allele's END to its START is not counted (a free circle of the element gives the same reads, M56;
M12's one-unit form stays open)."""
import random

from finddel.extend import collapsed_array, revcomp, unproven_self_copy


def _rs(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _site(seed=281, unit=2000):
    rng = random.Random(seed)
    return _rs(unit, rng), _rs(2000, rng), _rs(2000, rng), rng


def _junction_reads(U, n=3):
    """Reads of the true array across a unit junction U|U, none reaching a host flank."""
    return {f"j{i}": U[-1500 + 10 * i:] + U[:1500 - 10 * i] for i in range(n)}


def _flank_reads(allele, fl, fr):
    return {"f1": fl[-1500:] + allele[:1500], "f2": allele[-1500:] + fr[:1500]}


def test_a_fractional_allele_whose_reads_carry_the_unit_junction_is_a_lower_bound():
    """Allele = 1.5 units: the half unit is a proven disjoint copy pair for M57 (the flank reads span it), yet three
    reads jump back one unit inside the allele. The verdict names no copies to cut ((0, 0), (len, len)): the walks
    stand as written and the site is a lower bound."""
    U, fl, fr, _ = _site()
    allele = U + U[:1000]
    reads = dict(_junction_reads(U), **_flank_reads(allele, fl, fr))
    sc = unproven_self_copy(allele, reads, fl, fr)
    assert sc is not None and "array_collapsed" in sc[0] and "3 reads" in sc[0], sc
    assert sc[1:] == ((0, 0), (len(allele), len(allele)))
    # the same reads on the other strand: the chains are read in the orientation of the allele, whatever the strand
    minus = {k: revcomp(v) for k, v in _junction_reads(U).items()}
    assert collapsed_array(allele, dict(minus, **_flank_reads(allele, fl, fr)), fl, fr) is not None
    # the flank reads alone say nothing about more units: proven half unit, no junction the allele lacks
    assert unproven_self_copy(allele, _flank_reads(allele, fl, fr), fl, fr) is None
    # one junction read is below closure_min
    one = dict(list(_junction_reads(U).items())[:1], **_flank_reads(allele, fl, fr))
    assert unproven_self_copy(allele, one, fl, fr) is None


def test_a_jump_from_the_alleles_end_to_its_start_is_not_counted():
    """Allele = exactly one unit: the junction reads jump from its END to its START, which a free circle of the
    element (M56) produces as well. The stated limit: not counted, M12's one-unit form stays open."""
    U, fl, fr, _ = _site()
    reads = dict(_junction_reads(U), **_flank_reads(U, fl, fr))
    assert unproven_self_copy(U, reads, fl, fr) is None
    assert collapsed_array(U, reads, fl, fr) is None


def test_a_novel_insert_tiled_by_its_reads_is_not_a_collapsed_array():
    U, fl, fr, rng = _site()
    N = _rs(3000, rng)
    hap = fl + N + fr
    tiling = {f"t{i}": hap[500 + 400 * i:500 + 400 * i + 3000] for i in range(10)}
    assert unproven_self_copy(N, tiling, fl, fr) is None
    assert collapsed_array(N, tiling, fl, fr) is None


def test_an_inserted_copy_of_the_adjacent_allele_sequence_is_the_unit_the_walk_did_not_write():
    """The insertion form: reads from the host flank through TWO units into the other flank, placed on the one-unit
    allele, carry the second unit as a 2 kb insertion whose bases are the allele's own (mappy: 1000M2000I3000M). The
    hit's identity is taken without that indel (the project's rule for indels >= 50 bp) or the hit would be lost."""
    U, fl, fr, _ = _site()
    hap2 = fl + U + U + fr
    reads = {f"d{i}": hap2[1000 - 100 * i:1000 - 100 * i + 6000] for i in range(4)}
    sc = unproven_self_copy(U, reads, fl, fr)
    assert sc is not None and "array_collapsed" in sc[0] and "4 reads" in sc[0], sc
    assert sc[1:] == ((0, 0), (len(U), len(U)))


def test_a_forward_gap_inside_the_allele_is_not_a_back_jump():
    """Reads carrying a 400 bp deletion inside the allele align in two chains that are consecutive on the read and
    FORWARD on the allele (another allele of the site, not a missing unit), on either strand: never counted. The
    minus-strand chains are read in the allele's orientation, so the jump formula is the same on both strands."""
    U, fl, fr, _ = _site()
    allele = U + U[:1000]
    hap = fl + allele + fr
    plus = {f"g{i}": hap[2300 + 50 * i:3200] + hap[3600:5300 + 50 * i] for i in range(3)}
    minus = {k: revcomp(v) for k, v in plus.items()}
    for gap in (plus, minus):
        assert collapsed_array(allele, dict(gap, **_flank_reads(allele, fl, fr)), fl, fr) is None
