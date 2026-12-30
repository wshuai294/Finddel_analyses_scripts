"""M147: an overlap closure's strength is the number of reads that cross the meeting window of the two walks, not
the overlap's length.

The two walks of an insertion are tested for an overlap after every round and the first overlap >= 300 bp ends the
walk, so OVERLAP is fixed by where single-read walk steps happen to end: susan 543_C INS_6 (12,280 bp, gold) closed
with a 1,514 bp overlap in one arm and 421 bp in another (one walk one read step behind), the ALT byte-identical and
polished by the same 155 reads, and the 1,000 bp floor on OVERLAP wrote WEAK_CLOSURE in the second arm only.
`polish_assembled` maps the pool's fitting reads onto flank + allele + flank anyway; the reads that cross every base
of the meeting window (haplotype.crosses: MARGIN bases placed on each side, fewer than LARGE indel bases there) are
what shows the join, and a closure with fewer than min_support of them is WEAK_CLOSURE.
"""
import random

import pysam

from finddel.extend import polish_assembled
from finddel.haplotype import meeting_reads, MARGIN
from finddel.pool import ReadPool


def _seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _site(seed=7):
    rng = random.Random(seed)
    return rng, _seq(rng, 2000), _seq(rng, 2000), _seq(rng, 6000)


def test_a_short_overlap_crossed_by_many_reads_counts_them(tmp_path):
    # 543_C INS_6's shape: a 421 bp meeting window (the overlap of two walks one step out of phase) inside an allele
    # that eight reads carry across: the closure is shown by eight reads, whatever the overlap's length
    rng, fl, fr, allele = _site()
    reads = {f"c{i}": allele[1500 + 100 * i: 4500 + 100 * i] for i in range(8)}     # 3 kb reads over the meeting
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    polished, _, crossing = polish_assembled(allele, pool, fl, fr, meet=(2800, 3221))
    assert polished == allele
    assert crossing == 8


def test_a_meeting_no_read_crosses_counts_none(tmp_path):
    # the R walk's reads end where the L walk's reads begin: each base of the window is held by one side's reads
    # only as far as MARGIN reaches, and the middle of the join is crossed by no read
    rng, fl, fr, allele = _site(8)
    reads = {f"r{i}": allele[600 * i: 3000] for i in range(4)}
    reads.update({f"l{i}": allele[3000: 6000 - 600 * i] for i in range(4)})
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    _, _, crossing = polish_assembled(allele, pool, fl, fr, meet=(2800, 3200))
    assert crossing == 0
    # one read across the join: one crossing read, below min support 2
    reads["x"] = allele[1500:4500]
    pool1 = ReadPool.from_dict(reads, str(tmp_path / "pool1"))
    _, _, crossing1 = polish_assembled(allele, pool1, fl, fr, meet=(2800, 3200))
    assert crossing1 == 1


def test_the_count_does_not_fall_with_the_overlap_length(tmp_path):
    # a long overlap (two walks that went far past each other in one step) is crossed base by base by the reads
    # tiling it: the count is the weakest base's crossing reads, not the reads spanning the whole overlap
    rng, fl, fr, allele = _site(9)
    reads = {f"t{i}": allele[250 * i: 250 * i + 2500] for i in range(15)}
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    _, _, short = polish_assembled(allele, pool, fl, fr, meet=(2800, 3221))
    _, _, long_ = polish_assembled(allele, pool, fl, fr, meet=(1500, 4500))
    assert short >= 2 and long_ >= 2
    assert long_ <= short                       # a longer window is a superset: its weakest base is no stronger


def test_meeting_reads_is_crosses_at_every_base():
    # the one crossing definition (haplotype.crosses) applied at every base of the window; the minimum is the count
    placed = {"a": [(0, 1000, "1000M", False, False)],            # crosses 200..800
              "b": [(500, 1500, "1000M", False, False)],          # crosses 700..1300
              "c": [(0, 1500, "600M60D840M", False, False)]}      # a 60 bp deletion at 600: no crossing at 400..859
    assert meeting_reads(placed, 700, 801) == 2                   # a, b; c's deletion lies within MARGIN of 700..801
    assert meeting_reads(placed, 900, 1000) == 2                  # b, c
    assert meeting_reads(placed, 300, 1000) == 1
    assert MARGIN == 200


def _vcf(tmp_path, rows, min_support=2):
    from finddel.vcf_out import write_vcf
    rng = random.Random(9)
    ref = _seq(rng, 50000)
    (tmp_path / "ref.fa").write_text(">c1\n" + ref + "\n"); pysam.faidx(str(tmp_path / "ref.fa"))
    fa = tmp_path / "ins.fa"
    fa.write_text("".join(f">c1:{r[1]}-{r[1]} INS\n{_seq(rng, r[4])}\n" for r in rows))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median",
            "id_min", "id_max", "status", "closure_reads"]
    t = tmp_path / "t.tsv"; t.write_text("\t".join(cols) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n")
    write_vcf(str(t), str(tmp_path / "ref.fa"), str(tmp_path / "o.vcf"), min_support=min_support, ins_fastas=[str(fa)])
    return {l.split("\t")[1]: l.split("\t") for l in open(tmp_path / "o.vcf") if not l.startswith("#")}


def test_weak_closure_is_decided_by_the_crossing_reads_not_the_overlap(tmp_path):
    rows = [["c1", 10000, 10000, "INS", 12280, 12280, 27, 12, 15, 0, 0.999, 0.998, 1.0,
             "bridged after 2 rounds (overlap 421 dangle=0,0; alt polished by 155 reads, seeds 6647+6041)", 31],
            ["c1", 30000, 30000, "INS", 9000, 9000, 4, 2, 2, 0, 0.999, 0.998, 1.0,
             "bridged after 1 rounds (overlap 5000 dangle=0,0, seeds 7000+7000)", 1],
            ["c1", 40000, 40000, "INS", 3000, 3000, 4, 2, 2, 0, 0.999, 0.998, 1.0,
             "bridged after 1 rounds (overlap 2000 dangle=0,0, seeds 2500+2500)", ""]]
    recs = _vcf(tmp_path, rows)
    # a 421 bp overlap crossed by 31 reads: PASS; OVERLAP stays as information, CLOSURE_READS carries the evidence
    assert recs["10000"][6] == "PASS"
    assert "OVERLAP=421" in recs["10000"][7] and "CLOSURE_READS=31" in recs["10000"][7]
    # a 5 kb overlap crossed by one read: WEAK_CLOSURE
    assert "WEAK_CLOSURE" in recs["30000"][6] and "CLOSURE_READS=1" in recs["30000"][7]
    # an overlap closure whose crossing reads were never counted shows no read evidence for the join
    assert "WEAK_CLOSURE" in recs["40000"][6] and "CLOSURE_READS" not in recs["40000"][7]


def test_big_events_counts_the_crossing_reads_of_an_allele_it_bridges(tmp_path):
    # big-events bridges two clip alleles whose tails overlap (here 1,300 bp of a 1,500 bp insert): the closure's
    # evidence is counted from the two alleles' own reads placed on the joined haplotype, and written beside it
    from test_candidates import _S, _rand, _ref_and_df
    from finddel.candidates import big_events
    from finddel.signals import CLIP_L, CLIP_R
    ref = _rand(200000, 101)
    X = _rand(1500, 102)
    sig = [_S("c1", 150000, CLIP_R, 1400, f"r{i}", clip_seq=X[:1400]) for i in range(2)]
    sig += [_S("c1", 150001, CLIP_L, 1400, f"l{i}", clip_seq=X[-1400:]) for i in range(2)]
    _, fa, tsv, df = _ref_and_df(tmp_path, sig, ref=ref)
    out = big_events(df, {"c1": len(ref)}, min_size=100, min_support=2, min_clip=1000, min_clip_support=1, signals_tsv=tsv, ref_fasta=fa)
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and "bridged overlap" in ins.iloc[0].status
    # each base of the meeting window is crossed by the two reads of at least one side
    assert int(float(ins.iloc[0].closure_reads)) == 2
