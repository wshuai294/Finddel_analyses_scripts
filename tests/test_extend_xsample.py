"""Cross-sample recruitment (part C4, 2026-10-09): other samples' reads extend a walk but never vote.

C4: every census the extension makes - the carrier depth at a junction (the brake's depth), the reads over the tip
the high-copy brake counts, the reads that polish an assembled allele and cross its meeting window, the reads that
prove a self copy - counts only the pool's OWN reads (`ReadPool.own`). A foreign read may still be the chosen
extension. A pool without provenance (every read own, a plain dict in unit tests) counts exactly as before.
The cmd_extend side (C3 / C5) is tests/test_extend_xsample_cli.py.
"""
import random

from finddel.extend import extend_insertion, revcomp


def _seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


class ProvDict(dict):
    """A dict pool with provenance: reads named in `foreign` belong to another sample."""
    def __init__(self, reads, foreign=()):
        super().__init__(reads)
        self.foreign = set(foreign)

    def own(self, rid):
        return rid not in self.foreign


# ---------------------------------------------------------------------------------------------- C4, unit level
def test_foreign_reads_over_the_tip_do_not_trip_the_brake_and_still_extend():
    """The brake's premise is "more reads over the tip than this molecule's own depth = other genomes share it". A
    foreign read is by construction a read of another sample; counting it would stop every walk whose tip other
    samples cover. 40 reads over the tip against carrier depth 3: as own reads they stop the walk (shared_sequence),
    as foreign reads they count for nothing and the walk extends through one of them."""
    rng = random.Random(24)
    ins = _seq(rng, 30000)
    seed = ins[:8000]
    reads = {f"m{i}": ins[2000 + 10 * i:14000 + 10 * i] for i in range(40)}
    own = extend_insertion(seed, ins[-3000:], ProvDict(reads), max_rounds=1, carrier={"R": 3, "L": 3}, depth_ratio=5)
    assert own.status.startswith("shared_sequence"), own.status
    fo = extend_insertion(seed, ins[-3000:], ProvDict(reads, foreign=reads), max_rounds=1, carrier={"R": 3, "L": 3},
                          depth_ratio=5)
    assert "shared_sequence" not in fo.status and len(fo.seed_r) > 8000, (fo.status, fo.log)
    assert fo.log[0][3] == 0, fo.log          # the brake window holds no own read
    assert fo.used and fo.used <= set(reads)  # the chosen extension is a foreign read


def test_a_pool_without_provenance_counts_every_read_as_before():
    """Default path: a plain dict and a provenance pool whose reads are all own give the same walk, field by field."""
    rng = random.Random(24)
    ins = _seq(rng, 30000)
    reads = {f"m{i}": ins[2000 + 10 * i:14000 + 10 * i] for i in range(40)}
    for ratio in (5, 0):
        a = extend_insertion(ins[:8000], ins[-3000:], reads, max_rounds=3, carrier={"R": 3, "L": 3}, depth_ratio=ratio)
        b = extend_insertion(ins[:8000], ins[-3000:], ProvDict(reads), max_rounds=3, carrier={"R": 3, "L": 3},
                             depth_ratio=ratio)
        assert (a.status, a.seed_r, a.seed_l, a.log, a.used, a.braked) == (b.status, b.seed_r, b.seed_l, b.log, b.used, b.braked)


def _junction_case(tmp_path):
    import pysam
    from finddel.pair import RefIndex
    rng = random.Random(25)
    genome = _seq(rng, 60000)
    ins = _seq(rng, 20000)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    a_pos = 30000
    carrier = genome[:a_pos] + ins + genome[a_pos:]
    own = {f"span{i}": carrier[a_pos - 3000 - 200 * i:a_pos + 4000 + 200 * i] for i in range(4)}
    own.update({f"decoy{i}": _seq(rng, 8000) for i in range(10)})
    foreign = {f"fspan{i}": carrier[a_pos - 3100 - 150 * i:a_pos + 4100 + 150 * i] for i in range(5)}
    return RefIndex(str(ref)), a_pos, ins, own, foreign


def _pool_with_foreign(tmp_path, own, foreign, name="pool"):
    from finddel.pool import ReadPool
    pool = ReadPool.from_dict(own, str(tmp_path / name))
    fa = tmp_path / f"{name}_S2.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in foreign.items()))
    pool.add_foreign_fasta("S2", str(fa))
    return pool


def test_carrier_depth_counts_own_reads_only(tmp_path):
    """The carrier depth is this sample's molecule depth at the junction; five other-sample reads spanning the same
    junction are recruited (they may extend) and counted by nothing."""
    from finddel.extend import carrier_depth
    ref, a_pos, ins, own, foreign = _junction_case(tmp_path)
    pool = _pool_with_foreign(tmp_path, own, foreign)
    assert {r for r, _ in pool.recruit(ins[:3000], min_match=500)} & set(foreign)     # recruited ...
    assert carrier_depth(pool, ref, "c1", a_pos, ins[:6000], "R") == 4                   # ... but not counted


def _polish_case(rng_seed=77):
    rng = random.Random(rng_seed)
    fl, fr = _seq(rng, 2000), _seq(rng, 2000)
    allele = _seq(rng, 9000)
    k = 6000
    alt_b = "A" if allele[k] != "A" else "C"
    truth = allele[:k] + alt_b + allele[k + 1:]          # the assembled allele carries one wrong base at column k
    return fl, fr, allele, truth, k


def test_polish_foreign_reads_vote_where_no_own_read_covers(tmp_path):
    """Decision 4 (shuai, 2026-10-09): a column no read of this sample covers is voted by the other samples' reads,
    under the same majority rule (>= 2 votes, strict majority). Three foreign reads carry the true base at column k,
    which no own read reaches (own reads cover the left part only): the assembled base (one read's error) is
    corrected, and the note says which share of the allele the own and the foreign reads decided."""
    from finddel.extend import polish_assembled
    fl, fr, allele, truth, k = _polish_case()
    hap = fl + truth + fr
    reads = {f"f{i}": hap[2000 + 3000 + 100 * i:2000 + 3000 + 100 * i + 5000] for i in range(3)}   # cover k only
    own_cov = {f"o{i}": (fl + allele + fr)[100 * i:4000 + 100 * i] for i in range(3)}             # left part only
    pool_f = _pool_with_foreign(tmp_path, own_cov, reads, "pf")
    seq, note, _ = polish_assembled(allele, pool_f, fl, fr)
    assert seq == truth, note
    assert "decided by own reads" in note and "by other-sample reads" in note, note


def test_polish_an_own_covered_column_ignores_foreign_reads(tmp_path):
    """Foreign reads never outvote own reads: where two own reads cover column k with the assembled base, three
    foreign reads carrying another base change nothing."""
    from finddel.extend import polish_assembled
    fl, fr, allele, truth, k = _polish_case()
    hap_f, hap_o = fl + truth + fr, fl + allele + fr
    foreign = {f"f{i}": hap_f[2000 + 3000 + 100 * i:2000 + 3000 + 100 * i + 5000] for i in range(3)}
    own = {f"o{i}": hap_o[2000 + 4000 + 150 * i:2000 + 4000 + 150 * i + 5000] for i in range(2)}  # cover k too
    pool = _pool_with_foreign(tmp_path, own, foreign, "pk")
    seq, note, _ = polish_assembled(allele, pool, fl, fr)
    assert seq == allele, note


def test_polish_counts_own_and_foreign_reads_crossing_the_meeting_window(tmp_path):
    """Decision 3 (shuai, 2026-10-09: "算"): the reads crossing the walks' meeting window are the closure's evidence
    whoever's sample they come from; the census rules (carrier depth, the brake, circle depth) stay own-only. The
    returned count is own + foreign, `counts` splits it (CROSS_SAMPLE reports who corroborated the meeting)."""
    from finddel.extend import polish_assembled
    fl, fr, allele, _, _ = _polish_case()
    hap = fl + allele + fr
    foreign = {f"f{i}": hap[2000 + 2000 + 200 * i:2000 + 2000 + 200 * i + 6000] for i in range(3)}  # over 5000-5400
    own = {f"o{i}": hap[100 * i:3000 + 100 * i] for i in range(3)}                                 # far from it
    pool = _pool_with_foreign(tmp_path, own, foreign, "pm")
    counts = {}
    _, _, crossing = polish_assembled(allele, pool, fl, fr, meet=(5000, 5400), counts=counts)
    assert counts == {"own": 0, "foreign": 3, "foreign_reads": {"f0", "f1", "f2"}} and crossing == 3, (counts, crossing)


def test_a_foreign_read_does_not_prove_a_self_copy():
    """M57's proof of a copy number is a read of THIS sample spanning the copy with unique sequence on both sides."""
    from finddel.extend import unproven_self_copy
    rng = random.Random(32)
    X = _seq(rng, 1500)
    A = _seq(rng, 4000) + X + _seq(rng, 5000) + X + _seq(rng, 4000)
    reads = {}
    for i in range(60):
        L = rng.randint(6000, 8000); s = rng.randrange(0, len(A) - L)
        reads[f"r{i}"] = A[s:s + L] if rng.random() < 0.5 else revcomp(A[s:s + L])
    assert unproven_self_copy(A, ProvDict(reads)) is None
    assert unproven_self_copy(A, ProvDict(reads, foreign=reads)) is not None




class _SamplePool:
    def __init__(self, own):
        self._own = set(own)

    def own(self, rid):
        return rid in self._own

    def sample_of(self, rid):
        return "S1" if rid in self._own else rid.split("_")[0]


def test_cross_sample_is_written_when_foreign_reads_polish_or_cross_the_meeting_only():
    """Review M3: CROSS_SAMPLE was written only when the WALK used a foreign read. A closure whose walk used own reads
    only, while other samples' reads crossed its meeting window (CLOSURE_READS = own + foreign) or decided polish
    columns no own read covers, printed nothing, and the record lost the one marker that its closure evidence rests on
    other samples. The field is written whenever a foreign read contributed: walk, polish or meeting window; its first
    two numbers count those reads and their samples."""
    from finddel.cli import cross_sample_field
    pool = _SamplePool({"o1", "o2"})
    assert cross_sample_field({"o1", "o2"}, pool, crossing=3, crossing_f=0) == ""
    assert cross_sample_field({"o1"}, pool, crossing=0, crossing_f=4, polish_foreign={"S2_a", "S2_b", "S3_c", "S2_d"}) == "4,2,0,4"
    assert cross_sample_field({"o1", "S2_a"}, pool, crossing=None, crossing_f=None, carrier_depth={"R": 7, "L": 5},
                              polish_foreign={"S3_c"}) == "2,2,5,."


def test_cross_sample_writes_a_dot_when_no_carrier_depth_exists():
    """Review L1: CROSS_SAMPLE is Number=4 Integer; a walk with no meeting window and no carrier depth wrote an empty
    third field ("n,k,,."), an invalid VCF value. A missing number is '.'."""
    from finddel.cli import cross_sample_field
    pool = _SamplePool({"o1"})
    assert cross_sample_field({"S2_a"}, pool, carrier_depth={}) == "1,1,.,."
    assert cross_sample_field({"S2_a"}, pool, carrier_depth={"R": None}) == "1,1,.,."


def test_the_brake_counts_own_reads_only_through_a_read_pool(tmp_path):
    """Review M6: the brake's own-read census was tested through a dict with an `.own` method; here the production
    path, a ReadPool whose other-sample reads come from its foreign store (`ReadPool.own` -> the store's sample
    table). 40 reads over the tip against carrier depth 3 trip the brake as own reads and do not as foreign reads,
    which still extend the walk."""
    rng = random.Random(24)
    ins = _seq(rng, 30000)
    reads = {f"m{i}": ins[2000 + 10 * i:14000 + 10 * i] for i in range(40)}
    decoys = {f"d{i}": _seq(rng, 3000) for i in range(3)}
    from finddel.pool import ReadPool
    own_pool = ReadPool.from_dict({**reads, **decoys}, str(tmp_path / "own"))
    a = extend_insertion(ins[:8000], ins[-3000:], own_pool, max_rounds=1, carrier={"R": 3, "L": 3}, depth_ratio=5)
    assert a.status.startswith("shared_sequence"), a.status
    pool = _pool_with_foreign(tmp_path, decoys, reads, "brk")
    assert not any(pool.own(r) for r in reads) and all(pool.own(r) for r in decoys)
    b = extend_insertion(ins[:8000], ins[-3000:], pool, max_rounds=1, carrier={"R": 3, "L": 3}, depth_ratio=5)
    assert "shared_sequence" not in b.status and len(b.seed_r) > 8000 and b.log[0][3] == 0, (b.status, b.log)
