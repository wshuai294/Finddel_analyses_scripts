"""The assembled allele's bases are decided by the reads that carry it (M14, the bridged form).

A walk's sequence is a mosaic of single chosen reads, so any base only the chosen read got wrong (or a junction
copy only the chosen read lacks) survives into the ALT: susan 543_C INS_6's walk took a relative's read at the
right junction and the ALT lost the 10-nt att-core copy TGGCTCCCCG. `polish_assembled` maps the pool's fitting
reads back onto flank + allele + flank and lets a strict majority (>= 2 votes) decide every column; where the
reads do not decide, the assembled base stands. An indel >= 50 bp in a read's alignment is another allele, not
an error: it is excluded from the read's identity AND from the vote.
"""
import random

import pytest

from finddel.extend import polish_assembled
from finddel.pool import ReadPool


def _seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(rng, seq, n_sub):
    out = list(seq)
    for i in rng.sample(range(len(seq)), n_sub):
        out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


@pytest.fixture()
def site(tmp_path):
    rng = random.Random(7)
    fl, fr = _seq(rng, 2000), _seq(rng, 2000)
    truth = _seq(rng, 3000)
    reads = {f"carrier{i}": fl[-1200:] + truth + fr[:1200] for i in range(6)}
    def pool(extra=None):
        d = dict(reads)
        if extra:
            d.update(extra)
        return ReadPool.from_dict(d, str(tmp_path / "pool"))
    return rng, fl, fr, truth, pool


def test_the_assembled_alleles_bases_are_decided_by_its_carriers(site):
    rng, fl, fr, truth, pool = site
    # the walk's mosaic: one wrong base mid-allele, one extra base, and the 10-bp junction copy missing
    assembled = list(truth)
    assembled[1500] = {"A": "C", "C": "G", "G": "T", "T": "A"}[assembled[1500]]
    assembled.insert(700, "A")
    assembled = "".join(assembled)[:-10]
    polished, note, _ = polish_assembled(assembled, pool(), fl, fr)
    assert polished == truth
    assert note and "polished" in note


def test_a_divergent_relatives_reads_do_not_vote(site):
    rng, fl, fr, truth, pool = site
    # three reads of a relative at 2 % divergence over the allele: below the 0.99 bar, no vote
    relative = _mutate(rng, truth, 60)
    extra = {f"rel{i}": fl[-1200:] + relative + fr[:1200] for i in range(3)}
    assembled = list(truth)
    assembled[1500] = {"A": "C", "C": "G", "G": "T", "T": "A"}[assembled[1500]]
    assembled = "".join(assembled)
    polished, _, _ = polish_assembled(assembled, pool(extra), fl, fr)
    assert polished == truth


def test_below_two_reads_the_assembly_stands(tmp_path):
    rng = random.Random(11)
    fl, fr = _seq(rng, 2000), _seq(rng, 2000)
    truth = _seq(rng, 3000)
    pool = ReadPool.from_dict({"one": fl[-1200:] + truth + fr[:1200]}, str(tmp_path / "pool1"))
    assembled = truth[:-10]
    polished, note, _ = polish_assembled(assembled, pool, fl, fr)
    assert polished == assembled
    assert not note


def test_another_alleles_big_indel_is_not_an_error_vote(site):
    rng, fl, fr, truth, pool = site
    # four reads of a second allele lacking 200 bp: their big deletion must not delete the majority's bases
    other = truth[:1400] + truth[1600:]
    extra = {f"oth{i}": fl[-1200:] + other + fr[:1200] for i in range(4)}
    polished, _, _ = polish_assembled(truth, pool(extra), fl, fr)
    assert polished == truth


def test_a_replacements_flanks_follow_its_interval(site):
    rng, fl, fr, truth, pool = site
    # same reads, flanks handed over as a REP's (the caller cuts them at the interval): identical outcome
    assembled = truth[:-10]
    polished, _, _ = polish_assembled(assembled, pool(), fl, fr)
    assert polished == truth


def test_host_reads_entering_the_junction_copy_do_not_vote_the_alleles_bases_m195(tmp_path):
    """M195 part 3b (iso_pair_v1 kpn E0019 / E0020, sau E0014): cmd_extend assembles the closed allele as the walk's
    material + the reference's copy of the junction overlap (M55's core, ref[b..a]) and lets the pool vote it. A host
    read anchored in the right flank aligns on through the core (its own bases) and stops at the material with the
    rest of the read clipped: it does not carry the allele, yet it voted the core's columns, 21 host reads out-voted
    9 carriers, the ALT kept the host's copy where the relative's has 5 sites, and the exact suffix then wrote the
    record 166 bp left of every read. A read whose alignment leaves the haplotype inside the allele votes nothing."""
    rng = random.Random(21)
    fl, fr = _seq(rng, 2000), _seq(rng, 2000)
    M, h = _seq(rng, 8000), 166                              # > minimap2's chaining gap: a host read's two halves are two hits
    core = fl[-h:]
    x2 = _mutate(rng, core, 5)                               # the relative's copy of the core: what every carrier has
    allele = M + core                                        # assembled: material + the reference's core
    hap, host = fl + M + x2 + fr, fl + fr
    reads = {f"carrier{i}": hap[300 + 41 * i:300 + 41 * i + 10200] for i in range(4)}
    reads.update({f"host{i}": host[1000 + 23 * i:1000 + 23 * i + 2500] for i in range(12)})
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    seq, note, _ = polish_assembled(allele, pool, fl, fr)
    assert seq == M + x2, note
