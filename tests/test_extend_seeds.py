"""The extension seeds are the clipped tails of the signals table.

Every row of the table comes from a primary (or an accepted supplementary) alignment: signals.alignment_ok refuses
secondary alignments for every reader (2026-11-04; before, 2026-09-18 for big-events and round 8 for the seeds,
when in the non-competitive susan BAM 84 % of the tails at the long unresolved insertions were the rest of reads
placed on other contigs, one site split into up to 68 "tail alleles"). The table carries no `secondary` column.
"""
import random

import pandas as pd
import pytest

from finddel.candidates import big_events
from finddel.cli import main
from finddel.signals import CLIP_L, CLIP_R, Signal, write_signals_tsv


def _seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _case(tmp_path, sig):
    """Write signals + big-events candidates + a one-read pool, run `finddel extend`, return the output table."""
    rng = random.Random(99)
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + _seq(random.Random(98), 200000) + "\n")
    cand = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 200000}, min_size=1000, min_support=1,
                      min_clip=1000, min_clip_support=1, signals_tsv=str(tsv), ref_fasta=str(ref), fasta_out=str(tmp_path / "ins.fa"))
    cand_tsv = tmp_path / "cand.tsv"
    cand.to_csv(cand_tsv, sep="\t", index=False)
    pool = tmp_path / "pool.fq"
    pool.write_text(f">decoy\n{_seq(rng, 1200)}\n")
    out = tmp_path / "extended.tsv"
    assert main(["extend", str(cand_tsv), str(tsv), "--seeds-fasta", str(tmp_path / "ins.fa"), "--bam", str(tmp_path / "unused.bam"),
                 "--pool-fastq", str(pool), "--min-support", "1", "-o", str(out)]) == 0
    return pd.read_csv(out, sep="\t")


def _site(rng, ins, n_reads=2):
    """One INS_PAIR site: `n_reads` reads per side whose tails overlap by 2 kb."""
    sig = []
    for i in range(n_reads):
        sig.append(Signal("c1", 50000, CLIP_R, 4000, f"pr{i}", "+", 60, end=None, clip_seq=ins[:4000 - 5 * i],
                          identity=0.999))
        sig.append(Signal("c1", 50001, CLIP_L, 4000, f"pl{i}", "+", 60, end=None, clip_seq=ins[2000 + 5 * i:],
                          identity=0.999))
    return sig


def test_signals_tsv_has_no_secondary_column_and_the_tails_close_the_site(tmp_path):
    """The table written by signals has no `secondary` column (2026-11-04), and the two sides' tails bridge the
    insertion at once (the seeds are every clip of the row's reads)."""
    rng = random.Random(13)
    ins = _seq(rng, 6000)
    sig = _site(rng, ins)
    tsv = tmp_path / "probe.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    assert "secondary" not in pd.read_csv(tsv, sep="\t", nrows=1).columns
    out = _case(tmp_path, sig)
    row = out.iloc[0]
    assert row["type"] == "INS" and int(row["size"]) == 6000 and str(row["status"]).startswith("bridged")


def _reentry_site(tmp_path, seed, other_version=True):
    """Round 14 through the CLI (the allele branch): the susan 3589_C:295710 pattern of tests/test_extend.py with
    two R tail clusters (the element's, 2 reads, and an unrelated 1-read one) so that every cluster is walked
    alone; the L cluster carries another version of the element (`other_version`) or the same one."""
    import pysam
    rng = random.Random(seed)
    genome = _seq(rng, 120000)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    A = 50000
    X, b1, b2, Y = _seq(rng, 6000), _seq(rng, 3000), _seq(rng, 3000), _seq(rng, 4000)
    V1 = X + b1 + Y; V2 = X + b2 + Y if other_version else V1
    carrier1 = genome[:A] + V1 + genome[A:]
    reads = {f"c1_{i}": carrier1[st:st + 8000] for i, st in enumerate(range(A - 500, A + len(V1) + 6000, 3000))}
    other = X[-2000:] + V2[6000:]
    reads.update({"c2_0": other, "c2_1": other[:7000], "c2_2": other[1000:], "decoy": _seq(rng, 1200)})
    sig = [Signal("c1", A, CLIP_R, 4000, "pr0", "+", 60, end=None, clip_seq=V1[:4000], identity=0.999),
           Signal("c1", A, CLIP_R, 3800, "pr1", "+", 60, end=None, clip_seq=V1[:3800], identity=0.999),
           Signal("c1", A, CLIP_R, 1500, "px", "+", 60, end=None, clip_seq=_seq(rng, 1500), identity=0.999),
           Signal("c1", A + 1, CLIP_L, 4500, "pl0", "+", 60, end=None, clip_seq=V2[-4500:], identity=0.999),
           Signal("c1", A + 1, CLIP_L, 3000, "pl1", "+", 60, end=None, clip_seq=V2[-3000:], identity=0.999)]
    tsv = tmp_path / "sig.tsv"; write_signals_tsv(sig, str(tsv), with_seq=True)
    cand = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 120000}, min_size=1000, min_support=1, min_clip=1000, min_clip_support=1,
                      signals_tsv=str(tsv), ref_fasta=str(ref), fasta_out=str(tmp_path / "ins.fa"))
    cand_tsv = tmp_path / "cand.tsv"; cand.to_csv(cand_tsv, sep="\t", index=False)
    pool = tmp_path / "pool.fa"; pool.write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    out = tmp_path / "extended.tsv"; fa = tmp_path / "extended.fa"
    assert main(["extend", str(cand_tsv), str(tsv), "--seeds-fasta", str(tmp_path / "ins.fa"), "--bam", str(tmp_path / "unused.bam"), "--pool-fastq", str(pool),
                 "--min-support", "1", "--ref", str(ref), "--depth-ratio", "0", "--max-rounds", "12",
                 "--fasta", str(fa), "-o", str(out)]) == 0
    return pd.read_csv(out, sep="\t"), fa.read_text(), ref, V1


def test_allele_reentry_closure_needs_the_other_side(tmp_path):
    """The R walk lands at the L breakpoint; the L walk carries another version of the element. No closure: the site
    keeps its reads as a lower bound, the status names the contradiction, the refused sequence is in the FASTA for
    review and never becomes an ALT. The unrelated 1-read tail px is an allele of its own (haplotype first): paired
    with the shared L junction as a hypothesis, no walk of its own joins it, so it is its own one-sided breakpoint."""
    from finddel.vcf_out import write_vcf
    out, fa, ref, V1 = _reentry_site(tmp_path, 31)
    pair = out[out["type"] == "INS_PAIR"]
    assert len(pair) == 1, out[["type", "size", "support", "status"]]
    row = pair.iloc[0]
    st = str(row["status"])
    assert "refused: " in st and "differs before" in st and "R walk re-enters" in st, st
    assert int(row["support"]) == 4 and all(r in str(row["reads"]) for r in ("pr0", "pr1", "pl0", "pl1")), row
    px = out[out["reads"] == "px"]
    assert list(px["type"]) == ["CLIP_R_ONLY"] and "no walk joins the two junctions" in str(px.iloc[0]["status"]), px
    assert fa.count("INS REFUSED side=R") >= 1 and "PARTIAL side=L" in fa, fa[:500]
    vcf = tmp_path / "o.vcf"
    write_vcf(str(tmp_path / "extended.tsv"), str(ref), str(vcf), min_support=1, ins_fastas=[str(tmp_path / "extended.fa")])
    recs = [l.split("\t") for l in vcf.read_text().splitlines() if not l.startswith("#")]
    ins = [r for r in recs if "SVTYPE=INS" in r[7]]
    assert len(ins) == 1 and "LOWER_BOUND" in ins[0][6] and ins[0][4] == "<INS>", recs


def test_allele_reentry_closure_counts_the_other_sides_tails(tmp_path):
    """Same site, same element on both sides: the walks close it and the row carries the reads of BOTH sides (a
    reentry_one row used to carry one side's reads only)."""
    out, fa, _, V1 = _reentry_site(tmp_path, 32, other_version=False)
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1, out[["type", "size", "support", "status"]]
    row = ins.iloc[0]
    assert abs(int(row["size"]) - len(V1)) <= 5
    st = str(row["status"])
    assert st.startswith("bridged after") and "INS from the described haplotype" in st, st
    assert int(row["support"]) == 4 and int(row["support_r"]) == 2 and int(row["support_l"]) == 2, row
    assert "REFUSED side=R" not in fa                    # px's shared pair may refuse its borrowed L landing, nothing else
    # the closure is written as a column by the extension itself (review fix 4 of C12): the graph's R1 reads it
    from finddel.graph import closure_evidence
    assert row["closed_by"] == "extension", row
    assert closure_evidence(row["status"], row["closed_by"]) == "extension"


def test_a_walk_that_belongs_to_another_allele_does_not_refuse_this_one(tmp_path):
    """susan 2678_C:970482: two R alleles of one element (with and without a 1.7 kb block) share one L cluster whose
    tails fit both ends. big-events pairs one R allele with the L cluster by distance and the second with the same
    L junction (a `shared` pair). The first pair's walks meet and close the long allele. The second's R walk lands
    at the partner, but the L walk from the shared seed takes the long version again and lands with it: both walks
    re-enter and disagree, and since shuai's rule of 2026-09-22 (the corroboration must reach the closure) that is
    no closure - the short allele stays a lower bound (the price of the rule, recorded)."""
    import pysam
    rng = random.Random(41)
    genome = _seq(rng, 120000)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    A = 50000
    X, blk, Y = _seq(rng, 5000), _seq(rng, 1700), _seq(rng, 6000)
    long_, short = X + blk + Y, X + Y
    reads = {}
    for tag, v in (("a", long_), ("b", short)):
        carrier = genome[:A] + v + genome[A:]
        reads.update({f"{tag}_{i}": carrier[st:st + 8000] for i, st in enumerate(range(A - 500, A + len(v) + 6000, 3000))})
    reads["decoy"] = _seq(rng, 1200)
    sig = [Signal("c1", A, CLIP_R, 6500, "ra0", "+", 60, end=None, clip_seq=long_[:6500], identity=0.999),
           Signal("c1", A, CLIP_R, 6300, "ra1", "+", 60, end=None, clip_seq=long_[:6300], identity=0.999),
           Signal("c1", A, CLIP_R, 6500, "rb0", "+", 60, end=None, clip_seq=short[:6500], identity=0.999),
           Signal("c1", A, CLIP_R, 6300, "rb1", "+", 60, end=None, clip_seq=short[:6300], identity=0.999),
           Signal("c1", A + 1, CLIP_L, 4500, "pl0", "+", 60, end=None, clip_seq=Y[-4500:], identity=0.999),
           Signal("c1", A + 1, CLIP_L, 3000, "pl1", "+", 60, end=None, clip_seq=Y[-3000:], identity=0.999)]
    tsv = tmp_path / "sig.tsv"; write_signals_tsv(sig, str(tsv), with_seq=True)
    cand = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 120000}, min_size=1000, min_support=1, min_clip=1000, min_clip_support=1,
                      signals_tsv=str(tsv), ref_fasta=str(ref), fasta_out=str(tmp_path / "ins.fa"))
    cand_tsv = tmp_path / "cand.tsv"; cand.to_csv(cand_tsv, sep="\t", index=False)
    pool = tmp_path / "pool.fa"; pool.write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    out = tmp_path / "extended.tsv"; fa = tmp_path / "extended.fa"
    assert main(["extend", str(cand_tsv), str(tsv), "--seeds-fasta", str(tmp_path / "ins.fa"), "--bam", str(tmp_path / "unused.bam"), "--pool-fastq", str(pool),
                 "--min-support", "1", "--ref", str(ref), "--depth-ratio", "0", "--max-rounds", "12",
                 "--fasta", str(fa), "-o", str(out)]) == 0
    out = pd.read_csv(out, sep="\t")
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and abs(int(ins.iloc[0]["size"]) - len(long_)) <= 5, out[["type", "size", "support", "status"]]
    assert str(ins.iloc[0]["status"]).startswith("bridged after") and int(ins.iloc[0]["support"]) == 4, ins[["size", "support", "status"]]
    rest = out[out["type"] == "INS_PAIR"]
    assert len(rest) == 1 and {"rb0", "rb1"} <= set(str(rest.iloc[0]["reads"]).split(",")), out[["type", "size", "support", "status"]]
    assert "disagree" in str(rest.iloc[0]["status"]), rest.iloc[0]["status"]
    assert f"REFUSED side=R len={len(short)}" in fa.read_text()


def test_a_third_clusters_contradiction_does_not_veto_a_mutual_closure(tmp_path):
    """Code review of the 2026-09-22 rule: two R alleles carry two versions of the element (b1 or b2 after a shared
    6 kb start; each allele's tails carry a strain's few substitutions in their first 1.1 kb, so they are two
    alleles while both fit either version's start) and share one L junction. The version the L walk reaches closes;
    the other pair's contradiction with that L walk is its own business (a lower bound whose walks disagree), not
    a veto of the closure."""
    import pysam
    rng = random.Random(43)
    genome = _seq(rng, 120000)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    A = 50000
    X, b1, b2, Y = _seq(rng, 6000), _seq(rng, 3000), _seq(rng, 2600), _seq(rng, 4000)
    V1, V2 = X + b1 + Y, X + b2 + Y

    def _mutate(s, n):
        s = list(s)
        for i in rng.sample(range(len(s)), n):
            s[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[s[i]]
        return "".join(s)
    tail1 = _mutate(X[:1100], 70) + X[1100:] + b1[:30]      # fits V1 (70 edits / 6,130) and V2's start
    tail2 = _mutate(X[:1100], 70) + X[1100:] + b2[:30]      # 140 + 30 edits from tail1: another cluster
    reads = {}
    for tag, v in (("c1", V1), ("c2", V2)):
        carrier = genome[:A] + v + genome[A:]
        reads.update({f"{tag}_{i}": carrier[st:st + 8000] for i, st in enumerate(range(A - 500, A + len(v) + 6000, 3000))})
    reads["decoy"] = _seq(rng, 1200)
    sig = [Signal("c1", A, CLIP_R, len(tail1), "ra0", "+", 60, end=None, clip_seq=tail1, identity=0.999),
           Signal("c1", A, CLIP_R, len(tail1) - 200, "ra1", "+", 60, end=None, clip_seq=tail1[:-200], identity=0.999),
           Signal("c1", A, CLIP_R, len(tail2), "rb0", "+", 60, end=None, clip_seq=tail2, identity=0.999),
           Signal("c1", A, CLIP_R, len(tail2) - 200, "rb1", "+", 60, end=None, clip_seq=tail2[:-200], identity=0.999),
           Signal("c1", A + 1, CLIP_L, 3500, "pl0", "+", 60, end=None, clip_seq=Y[-3500:], identity=0.999),
           Signal("c1", A + 1, CLIP_L, 3000, "pl1", "+", 60, end=None, clip_seq=Y[-3000:], identity=0.999)]
    tsv = tmp_path / "sig.tsv"; write_signals_tsv(sig, str(tsv), with_seq=True)
    cand = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 120000}, min_size=1000, min_support=1, min_clip=1000, min_clip_support=1,
                      signals_tsv=str(tsv), ref_fasta=str(ref), fasta_out=str(tmp_path / "ins.fa"))
    cand_tsv = tmp_path / "cand.tsv"; cand.to_csv(cand_tsv, sep="\t", index=False)
    pool = tmp_path / "pool.fa"; pool.write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    out = tmp_path / "extended.tsv"; fa = tmp_path / "extended.fa"
    assert main(["extend", str(cand_tsv), str(tsv), "--seeds-fasta", str(tmp_path / "ins.fa"), "--bam", str(tmp_path / "unused.bam"), "--pool-fastq", str(pool),
                 "--min-support", "1", "--ref", str(ref), "--depth-ratio", "0", "--max-rounds", "12",
                 "--fasta", str(fa), "-o", str(out)]) == 0
    out = pd.read_csv(out, sep="\t")
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1, out[["type", "size", "support", "status"]]
    size = int(ins.iloc[0]["size"])
    closed, other = (V1, V2) if abs(size - len(V1)) <= 5 else (V2, V1)
    assert abs(size - len(closed)) <= 5, (size, len(V1), len(V2))
    assert str(ins.iloc[0]["status"]).startswith("bridged after") and int(ins.iloc[0]["support"]) == 4, ins[["size", "support", "status"]]
    rest = out[out["type"] == "INS_PAIR"]
    assert len(rest) == 1 and "disagree" in str(rest.iloc[0]["status"]), out[["type", "size", "support", "status"]]
    assert not set(str(rest.iloc[0]["reads"]).split(",")) & set(str(ins.iloc[0]["reads"]).split(",")) - {"pl0", "pl1"}


def test_a_rep_pair_allele_is_a_replacement_not_an_insertion(tmp_path):
    """M62 (susan 32_C INS_17 at 492620): a REP_PAIR site with two R tail clusters enters the allele branch, whose
    `_emit` wrote every closure as `type="INS", end=st` whatever the site row was: the replaced reference interval
    [st, en] was dropped, the record became a pure insertion at st whose haplotype keeps the replaced sequence, and
    refine (testing an INS at POS only) never asked the L cluster's reads, which clip en - st bp downstream. Since
    2026-10-05 every closed walk is described against the reference once (haplotype.describe): the haplotype
    flank + insert + flank over a replaced interval IS a REP over that interval, whatever path closed it. The insert
    is 12 kb so that big-events cannot bridge the 3 kb tails and the walks must close it."""
    import pysam
    from finddel.vcf_out import write_vcf
    rng = random.Random(62)
    genome = _seq(rng, 120000)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    A, D = 50000, 2000                            # replaced interval A+1 .. A+D
    V = _seq(rng, 12000)                          # the insert
    carrier = genome[:A] + V + genome[A + D:]
    reads = {f"c1_{i}": carrier[st:st + 8000] for i, st in enumerate(range(A - 500, A + len(V) + 6000, 3000))}
    reads["decoy"] = _seq(rng, 1200)
    sig = [Signal("c1", A, CLIP_R, 3000, "pr0", "+", 60, end=None, clip_seq=V[:3000], identity=0.999),
           Signal("c1", A, CLIP_R, 2800, "pr1", "+", 60, end=None, clip_seq=V[:2800], identity=0.999),
           Signal("c1", A, CLIP_R, 1500, "px", "+", 60, end=None, clip_seq=_seq(rng, 1500), identity=0.999),
           Signal("c1", A + D + 1, CLIP_L, 3000, "pl0", "+", 60, end=None, clip_seq=V[-3000:], identity=0.999),
           Signal("c1", A + D + 1, CLIP_L, 2800, "pl1", "+", 60, end=None, clip_seq=V[-2800:], identity=0.999)]
    tsv = tmp_path / "sig.tsv"; write_signals_tsv(sig, str(tsv), with_seq=True)
    cand = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 120000}, min_size=1000, min_support=1, min_clip=1000, min_clip_support=1,
                      signals_tsv=str(tsv), ref_fasta=str(ref), fasta_out=str(tmp_path / "ins.fa"))
    rp = cand[cand["type"] == "REP_PAIR"]
    assert ((rp["start"] == A + 1) & (rp["end"] == A + D) & (rp["paired_by"] == "distance")).any(), cand[["type", "start", "end", "paired_by"]]
    cand_tsv = tmp_path / "cand.tsv"; cand.to_csv(cand_tsv, sep="\t", index=False)
    pool = tmp_path / "pool.fa"; pool.write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    out_tsv = tmp_path / "extended.tsv"; fa = tmp_path / "extended.fa"
    assert main(["extend", str(cand_tsv), str(tsv), "--seeds-fasta", str(tmp_path / "ins.fa"), "--bam", str(tmp_path / "unused.bam"), "--pool-fastq", str(pool),
                 "--min-support", "1", "--ref", str(ref), "--depth-ratio", "0", "--max-rounds", "12",
                 "--fasta", str(fa), "-o", str(out_tsv)]) == 0
    out = pd.read_csv(out_tsv, sep="\t")
    rep = out[out["type"] == "REP"]
    assert len(rep) == 1, out[["type", "start", "end", "size", "ins_size", "status"]]
    row = rep.iloc[0]
    # the replaced interval and insert as described (commit 7 decides the canonical spelling inside junction homology)
    assert int(row["start"]) == A + 1 and abs(int(row["end"]) - (A + D)) <= 5, row
    assert abs(int(row["ins_size"]) - len(V)) <= 5, row["ins_size"]
    assert str(row["status"]).startswith("bridged after") and "REP from the described haplotype" in str(row["status"]), row["status"]
    assert f">c1:{A + 1}-{int(row['end'])} REP" in fa.read_text(), fa.read_text()[:400]
    assert not ((out["type"] == "INS") & (out["start"] == A + 1)).any()
    vcf = tmp_path / "o.vcf"
    assert write_vcf(str(out_tsv), str(ref), str(vcf), min_support=1, ins_fastas=[str(fa)]) >= 1
    recs = [l.split("\t") for l in vcf.read_text().splitlines() if not l.startswith("#")]
    # the site row's leftover (px, one unexplained tail) stays a LOWER_BOUND record at min_support 1; the closed
    # allele is the complete REP record with the interval and the full insert as its ALT
    rep_rec = [r for r in recs if "SVTYPE=REP" in r[7] and "LOWER_BOUND" not in r[7]]
    assert len(rep_rec) == 1, recs
    r = rep_rec[0]
    # SVLEN of a sequenced replacement is the REF/ALT length difference (VCF 4.2; changed with M67 - the old
    # -interval convention made truvari read every net-positive REP as a deletion), INSLEN the insert
    import re as _re
    end = int(_re.search(r"END=(\d+)", r[7]).group(1))
    svlen = int(_re.search(r"SVLEN=(-?\d+)", r[7]).group(1))
    inslen = int(_re.search(r"INSLEN=(\d+)", r[7]).group(1))
    assert svlen == inslen - (end - int(r[1])) and abs(inslen - len(V)) <= 5, r[7]
    assert r[4] != "<REP>" and abs((len(r[4]) - 1) - len(V)) <= 5, (len(r[4]), r[7])
    pos = int(r[1])                                    # the record rebuilds the carrier's haplotype exactly
    assert genome[:pos - 1] + r[4] + genome[pos - 1 + len(r[3]):] == carrier


def test_a_meeting_through_a_brake_stopped_tip_is_decided_by_the_reads(tmp_path):
    """Round 28, item 3 (M162; before: shuai 2026-09-22, no meeting inside a brake-stopped tip). The L walk is stopped
    by the brake in its first round (40 reads of other genomes over its tip, 2 host carriers at the L junction), the
    R walk grows to the insert's end and overlaps the L seed. The brake only stopped the walk: the meeting stands
    when the stopped side's junction has >= 2 host carriers (M146's placement) and >= 2 reads cross the meeting
    window (here the two L junction carriers at the window's end): a complete INS with CLOSURE_READS and the brake
    note in STATUS. With NO host carrier at the L junction (3589_C's shape after M146) the same walks do not meet:
    the site stays an INS_PAIR lower bound and no closed sequence is written."""
    import pysam
    rng = random.Random(3589)
    genome = _seq(rng, 120000)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    A = 50000
    V = _seq(rng, 20000)
    base = {"r1": V[1000:9000], "r2": V[6000:20000],                          # the R walk's two carrier reads
            "decoy": _seq(rng, 1200)}
    base.update({f"s{i}": V[10000 - 10 * i:20000] for i in range(40)})   # other genomes' copies of the L tip
    carriers = {"j1": V[-2000:] + genome[A:A + 2000], "j2": V[-2500:] + genome[A:A + 1500]}   # L junction carriers (depth 2)
    sig = [Signal("c1", A, CLIP_R, 4000, "pr0", "+", 60, end=None, clip_seq=V[:4000], identity=0.999),
           Signal("c1", A, CLIP_R, 3800, "pr1", "+", 60, end=None, clip_seq=V[:3800], identity=0.999),
           Signal("c1", A, CLIP_R, 1500, "px", "+", 60, end=None, clip_seq=_seq(rng, 1500), identity=0.999),
           Signal("c1", A + 1, CLIP_L, 3000, "pl0", "+", 60, end=None, clip_seq=V[-3000:], identity=0.999),
           Signal("c1", A + 1, CLIP_L, 2800, "pl1", "+", 60, end=None, clip_seq=V[-2800:], identity=0.999)]
    tsv = tmp_path / "sig.tsv"; write_signals_tsv(sig, str(tsv), with_seq=True)
    cand = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 120000}, min_size=1000, min_support=1, min_clip=1000, min_clip_support=1,
                      signals_tsv=str(tsv), ref_fasta=str(ref), fasta_out=str(tmp_path / "ins.fa"))
    cand_tsv = tmp_path / "cand.tsv"; cand.to_csv(cand_tsv, sep="\t", index=False)

    def run(reads, tag):
        pool = tmp_path / f"pool_{tag}.fa"; pool.write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
        out = tmp_path / f"extended_{tag}.tsv"; fa = tmp_path / f"extended_{tag}.fa"
        assert main(["extend", str(cand_tsv), str(tsv), "--seeds-fasta", str(tmp_path / "ins.fa"), "--bam", str(tmp_path / "unused.bam"),
                     "--pool-fastq", str(pool), "--min-support", "1", "--ref", str(ref), "--depth-ratio", "5", "--max-rounds", "6",
                     "--fasta", str(fa), "-o", str(out)]) == 0
        return pd.read_csv(out, sep="\t"), fa.read_text()
    out, fa_text = run({**base, **carriers}, "met")
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and not out["type"].isin(["INS_PAIR"]).any(), out[["type", "size", "support", "status"]]
    st = str(ins.iloc[0]["status"])
    assert "brake-stopped tip: a meeting" in st and "2 reads of this genome cross it" in st, st
    assert int(ins.iloc[0]["closure_reads"]) == 2 and abs(int(ins.iloc[0]["size"]) - len(V)) <= 5, ins.iloc[0][["closure_reads", "size"]]
    assert "by=extension" in fa_text, fa_text[:400]
    out, fa_text = run(base, "nocarrier")
    pair = out[out["type"] == "INS_PAIR"]
    assert len(pair) == 1 and not out["type"].isin(["INS", "REP"]).any(), out[["type", "size", "support", "status"]]
    st = str(pair.iloc[0]["status"])
    assert "shared_sequence(L)" in st, st
    assert "PARTIAL side=R" in fa_text and "by=extension" not in fa_text, fa_text[:400]


def test_a_clip_beside_a_bridged_allele_borrows_none_of_its_reads(tmp_path):
    """Round 18 (v) (2678_C 228014 / 873004 / 616758 / 869113): an insertion Y at A is bridged from two R and two L
    tails; a third L read at A + 1 carries an unrelated tail W; a single R clip 9 bp downstream (A + 9) carries an
    unrelated tail Z. Before (v) the clip at A + 9 shared the L junction by geometry and borrowed Y's carriers. Since
    2026-10-05 big-events separates the breakend's reads into alleles first: Y keeps its four reads, and Z and W are
    one-read alleles of their own whatever they are paired with (the graph judges them per junction)."""
    import pysam
    rng = random.Random(7)
    A = 100000
    genome = _seq(rng, 200000)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    Y, W, Z = _seq(rng, 6000), _seq(rng, 2500), _seq(rng, 1500)
    sig = [Signal("c1", A, CLIP_R, 4000, "r0", "+", 60, end=None, clip_seq=Y[:4000], identity=0.999),
           Signal("c1", A, CLIP_R, 3800, "r1", "+", 60, end=None, clip_seq=Y[:3800], identity=0.999),
           Signal("c1", A + 1, CLIP_L, 4000, "l0", "+", 60, end=None, clip_seq=Y[-4000:], identity=0.999),
           Signal("c1", A + 1, CLIP_L, 3500, "l1", "+", 60, end=None, clip_seq=Y[-3500:], identity=0.999),
           Signal("c1", A + 1, CLIP_L, 2500, "lw", "+", 60, end=None, clip_seq=W, identity=0.999),
           Signal("c1", A + 9, CLIP_R, 1500, "rz", "+", 60, end=None, clip_seq=Z, identity=0.999)]
    tsv = tmp_path / "sig.tsv"; write_signals_tsv(sig, str(tsv), with_seq=True)
    cand = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 200000}, min_size=1000, min_support=1, min_clip=1000, min_clip_support=1,
                      signals_tsv=str(tsv), ref_fasta=str(ref), fasta_out=str(tmp_path / "ins.fa"))
    ins = cand[(cand.type == "INS") & ((cand.start - A).abs() <= 5) & (cand["size"] == 6000)]
    assert len(ins) == 1 and int(ins.iloc[0]["support"]) == 4 and str(ins.iloc[0]["status"]).startswith("bridged")
    cand_tsv = tmp_path / "cand.tsv"; cand.to_csv(cand_tsv, sep="\t", index=False)
    pool = tmp_path / "pool.fa"; pool.write_text(f">decoy\n{_seq(rng, 1200)}\n")
    out = tmp_path / "extended.tsv"; fa = tmp_path / "extended.fa"
    assert main(["extend", str(cand_tsv), str(tsv), "--seeds-fasta", str(tmp_path / "ins.fa"), "--bam", str(tmp_path / "unused.bam"), "--pool-fastq", str(pool),
                 "--min-support", "1", "--ref", str(ref), "--depth-ratio", "0", "--max-rounds", "3", "--fasta", str(fa), "-o", str(out)]) == 0
    ext = pd.read_csv(out, sep="\t")
    ins = ext[(ext.type == "INS") & ((ext.start - A).abs() <= 5) & (ext["size"] == 6000)]
    assert len(ins) == 1 and int(ins.iloc[0]["support"]) == 4 and str(ins.iloc[0]["status"]).startswith("bridged")
    carriers = {"r0", "r1", "l0", "l1"}
    for _, r in ext.iterrows():
        if r.name != ins.index[0]:
            assert not carriers & set(str(r["reads"]).split(",")), (r["type"], r["start"], r["reads"])
    assert {frozenset(str(x).split(",")) for x in ext[ext.index != ins.index[0]]["reads"]} <= {frozenset({"rz", "lw"}), frozenset({"rz"}), frozenset({"lw"})}


def test_a_second_allele_at_a_junction_closes_and_its_neighbours_tail_stays_its_own(tmp_path):
    """Round 18 (v), mins f_40k_45k: two alleles at one junction, Y (6 kb) bridged in big-events from the pair
    R A / L A + 1, Z (12 kb) whose R clips the aligner put 2 bases into the insert (A + 2) and whose L tails sit at
    Y's L junction. big-events separates the alleles: Z's R and L alleles pair by distance and the walks close Z
    from their own tails; the unrelated R tail rq at A + 2 is paired with Z's L junction (a `shared` pair) and no
    walk of its own joins it, so it comes back alone as a one-sided breakpoint, and Z's L tails are never
    re-emitted as a one-sided row (the first version of (v) wrote them as a 6-read BND beside the 45 kb allele)."""
    import pysam
    rng = random.Random(11)
    genome = _seq(rng, 120000)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    A = 50000
    Y = _seq(rng, 6000); Z = genome[A:A + 2] + _seq(rng, 11998); Q = _seq(rng, 1500)
    carrier2 = genome[:A] + Z + genome[A:]
    reads = {f"c2_{i}": carrier2[st:st + 8000] for i, st in enumerate(range(A - 500, A + len(Z) + 6000, 3000))}
    reads["decoy"] = _seq(rng, 1200)
    sig = [Signal("c1", A, CLIP_R, 4000, "ry0", "+", 60, end=None, clip_seq=Y[:4000], identity=0.999),
           Signal("c1", A, CLIP_R, 3800, "ry1", "+", 60, end=None, clip_seq=Y[:3800], identity=0.999),
           Signal("c1", A + 1, CLIP_L, 4000, "ly0", "+", 60, end=None, clip_seq=Y[-4000:], identity=0.999),
           Signal("c1", A + 1, CLIP_L, 3500, "ly1", "+", 60, end=None, clip_seq=Y[-3500:], identity=0.999)]
    sig += [Signal("c1", A + 1, CLIP_L, 4000 - 100 * k, f"lz{k}", "+", 60, end=None, clip_seq=Z[-(4000 - 100 * k):], identity=0.999) for k in range(3)]
    sig += [Signal("c1", A + 2, CLIP_R, 4000 - 100 * k, f"rz{k}", "+", 60, end=None, clip_seq=Z[2:2 + 4000 - 100 * k], identity=0.999) for k in range(2)]
    sig += [Signal("c1", A + 2, CLIP_R, 1500, "rq", "+", 60, end=None, clip_seq=Q, identity=0.999)]
    tsv = tmp_path / "sig.tsv"; write_signals_tsv(sig, str(tsv), with_seq=True)
    cand = big_events(pd.read_csv(tsv, sep="\t"), {"c1": 120000}, min_size=1000, min_support=1, min_clip=1000, min_clip_support=1,
                      signals_tsv=str(tsv), ref_fasta=str(ref), fasta_out=str(tmp_path / "ins.fa"))
    y = cand[(cand.type == "INS") & ((cand.start - A).abs() <= 5) & (cand["size"] == 6000)]
    assert len(y) == 1 and int(y.iloc[0]["support"]) == 4
    cand_tsv = tmp_path / "cand.tsv"; cand.to_csv(cand_tsv, sep="\t", index=False)
    pool = tmp_path / "pool.fa"; pool.write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    out = tmp_path / "extended.tsv"
    assert main(["extend", str(cand_tsv), str(tsv), "--seeds-fasta", str(tmp_path / "ins.fa"), "--bam", str(tmp_path / "unused.bam"), "--pool-fastq", str(pool),
                 "--min-support", "1", "--ref", str(ref), "--depth-ratio", "0", "--max-rounds", "12", "-o", str(out)]) == 0
    ext = pd.read_csv(out, sep="\t")
    z = ext[(ext.type == "INS") & ((ext.start - A).abs() <= 5) & (ext["size"] > 10000)]
    assert len(z) == 1 and abs(int(z.iloc[0]["size"]) - len(Z)) <= 10 and int(z.iloc[0]["support"]) == 5, ext[["type", "start", "size", "support", "status"]]
    assert not (ext.type == "CLIP_L_ONLY").any()                       # Z's L tails are the allele's, not a BND
    rq = ext[ext["reads"] == "rq"]
    assert list(rq["type"]) == ["CLIP_R_ONLY"] and int(rq.iloc[0]["support"]) == 1, ext[["type", "start", "reads", "status"]]
    assert not (ext.type == "INS_PAIR").any()


def test_numeric_contig_name_survives_the_candidates_reader(tmp_path):
    """A purely numeric contig name ("20", human b37) was dtype-inferred as int64 by cmd_extend's
    bare read_csv: `row.contig == c` never matched a tail and the first mappy call on the int
    crashed. The candidates loader forces the name columns to str, so the site bridges exactly
    as it does on "c1"."""
    from finddel.candidates import load_signals
    rng = random.Random(7)
    ins = _seq(rng, 6000)
    sig = []
    for i in range(2):
        sig.append(Signal("20", 50000, CLIP_R, 4000, f"pr{i}", "+", 60, end=None,
                          clip_seq=ins[:4000 - 5 * i], identity=0.999))
        sig.append(Signal("20", 50001, CLIP_L, 4000, f"pl{i}", "+", 60, end=None,
                          clip_seq=ins[2000 + 5 * i:], identity=0.999))
    tsv = tmp_path / "sig.tsv"
    write_signals_tsv(sig, str(tsv), with_seq=True)
    ref = tmp_path / "ref.fa"
    ref.write_text(">20\n" + _seq(random.Random(98), 200000) + "\n")
    cand = big_events(load_signals(str(tsv)), {"20": 200000}, min_size=1000, min_support=1,
                      min_clip=1000, min_clip_support=1, signals_tsv=str(tsv), ref_fasta=str(ref), fasta_out=str(tmp_path / "ins.fa"))
    cand_tsv = tmp_path / "cand.tsv"
    cand.to_csv(cand_tsv, sep="\t", index=False)                     # writes the contig as bare "20"
    pool = tmp_path / "pool.fq"
    pool.write_text(f">decoy\n{_seq(rng, 1200)}\n")
    out = tmp_path / "extended.tsv"
    assert main(["extend", str(cand_tsv), str(tsv), "--seeds-fasta", str(tmp_path / "ins.fa"), "--bam", str(tmp_path / "unused.bam"),
                 "--pool-fastq", str(pool), "--min-support", "1", "-o", str(out)]) == 0
    res = pd.read_csv(out, sep="\t", dtype={"contig": str})
    assert len(res) == 1, res[["contig", "type", "size", "status"]]
    row = res.iloc[0]
    assert row["contig"] == "20" and row["type"] == "INS" and int(row["size"]) == 6000
    assert "bridged" in str(row["status"]), row["status"]


def test_a_pair_of_cigar_carriers_split_back_keeps_its_reads(tmp_path):
    """stress_circle s1 1059412 (2026-10-06): six reads carry a 1,447 bp deletion as one CIGAR D, big-events wrote a
    REP_PAIR by distance (the bases after the deletion are a repeat copy), its seed tails trim to reference flank and no
    walk runs. The split back into one-sided breakpoints took each side's reads from the clip tails, and CIGAR carriers
    have none: both rows had no read and the breakpoints vanished. A side without clip tails is the row's own reads."""
    import pysam
    rng = random.Random(1059)
    genome = _seq(rng, 60000)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    st, en = 30001, 31447
    cand = pd.DataFrame([dict(contig="c1", start=st, end=en, type="REP_PAIR", size=en - st + 1, ins_size=0, support=6,
                              support_l=6, support_r=6, edge=0, id_median=0.999, id_min=0.998, id_max=1.0,
                              reads=",".join(f"d{k}" for k in range(6)), status="breakpoints paired by distance",
                              paired_by="distance", junction_r=st - 1, junction_l=en + 1, shared_free="")])
    cand_tsv = tmp_path / "cand.tsv"; cand.to_csv(cand_tsv, sep="\t", index=False)
    seeds = tmp_path / "ins.fa"                     # the consensus tails: plain reference flank across the deletion
    seeds.write_text(f">c1:{st}-{en} REP_PAIR PARTIAL side=R allele=1/1 reads=6 len=1500 read=d0 by=consensus\n{genome[en:en + 1500]}\n"
                     f">c1:{st}-{en} REP_PAIR PARTIAL side=L allele=1/1 reads=6 len=1500 read=d0 by=consensus\n{genome[st - 1501:st - 1]}\n")
    write_signals_tsv([], str(tmp_path / "sig.tsv"), with_seq=True)
    pool = tmp_path / "pool.fa"; pool.write_text(f">decoy\n{_seq(rng, 1200)}\n")
    out = tmp_path / "extended.tsv"
    assert main(["extend", str(cand_tsv), str(tmp_path / "sig.tsv"), "--seeds-fasta", str(seeds), "--bam", str(tmp_path / "unused.bam"),
                 "--pool-fastq", str(pool), "--min-support", "1", "--ref", str(ref), "-o", str(out)]) == 0
    ext = pd.read_csv(out, sep="\t")
    assert sorted(ext["type"]) == ["CLIP_L_ONLY", "CLIP_R_ONLY"], ext[["type", "start", "reads", "status"]]
    assert all(set(str(r).split(",")) == {f"d{k}" for k in range(6)} for r in ext["reads"])


def test_a_split_back_side_whose_seed_is_reference_flank_carries_no_tail(tmp_path):
    """M13 per side (shuai, 2026-10-06): a pair no walk joined is split into one-sided rows, and vcf_out keeps a row
    with a tail of its own and drops one without. A side whose seed trimming took below 200 bp IS the reference
    flank: the bases left before the re-entry block are the clip's unaligned edge, not novel sequence, so its row
    carries no tail (it carried that remainder before, and vcf_out would now print it). The other side's 400 bp
    seed is its own and stays (the pair's "tails are reference flank" status said nothing about it)."""
    import pysam
    rng = random.Random(2600)
    genome = _seq(rng, 60000)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    st, en = 30001, 31447
    cand = pd.DataFrame([dict(contig="c1", start=st, end=en, type="REP_PAIR", size=en - st + 1, ins_size=0, support=6,
                              support_l=6, support_r=6, edge=0, id_median=0.999, id_min=0.998, id_max=1.0,
                              reads=",".join(f"d{k}" for k in range(6)), status="breakpoints paired by distance",
                              paired_by="distance", junction_r=st - 1, junction_l=en + 1, shared_free="")])
    cand_tsv = tmp_path / "cand.tsv"; cand.to_csv(cand_tsv, sep="\t", index=False)
    edge, novel = _seq(rng, 30), _seq(rng, 400)
    seeds = tmp_path / "ins.fa"                     # R: 30 unaligned bases, then the reference after the deletion
    seeds.write_text(f">c1:{st}-{en} REP_PAIR PARTIAL side=R allele=1/1 reads=6 len=1530 read=d0 by=consensus\n{edge + genome[en:en + 1500]}\n"
                     f">c1:{st}-{en} REP_PAIR PARTIAL side=L allele=1/1 reads=6 len=400 read=d0 by=consensus\n{novel}\n")
    write_signals_tsv([], str(tmp_path / "sig.tsv"), with_seq=True)
    pool = tmp_path / "pool.fa"; pool.write_text(f">decoy\n{_seq(rng, 1200)}\n")
    out = tmp_path / "extended.tsv"
    assert main(["extend", str(cand_tsv), str(tmp_path / "sig.tsv"), "--seeds-fasta", str(seeds), "--bam", str(tmp_path / "unused.bam"),
                 "--pool-fastq", str(pool), "--min-support", "1", "--ref", str(ref), "--fasta", str(tmp_path / "ext.fa"), "-o", str(out)]) == 0
    ext = pd.read_csv(out, sep="\t").set_index("type")
    assert sorted(ext.index) == ["CLIP_L_ONLY", "CLIP_R_ONLY"], ext[["start", "size", "status"]]
    assert int(ext.at["CLIP_R_ONLY", "size"]) == 0 and int(ext.at["CLIP_L_ONLY", "size"]) == 400
    walk_tails = [l for l in (tmp_path / "ext.fa").read_text().splitlines() if l.startswith(">") and "by=walk" in l]
    assert len(walk_tails) == 1 and "side=L" in walk_tails[0], walk_tails


def _repair_case(tmp_path, elements: dict, pairs: list, paired_by: str = "distance", shared_free: str = ""):
    """One insertion site at A with every element of `elements` carried by its own reads; `pairs` = the pair rows
    big-events wrote, each (R allele, L allele) by element name. Runs `finddel extend`; returns (table, FASTA heads)."""
    import pysam
    rng = random.Random(4045)
    genome = _seq(rng, 120000)
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "\n".join(genome[i:i + 80] for i in range(0, len(genome), 80)) + "\n")
    pysam.faidx(str(ref))
    A = 50000
    V = {tag: _seq(random.Random(n), n) for tag, n in elements.items()}
    reads = {"decoy": _seq(rng, 1200)}
    for tag, v in V.items():
        carrier = genome[:A] + v + genome[A:]
        reads.update({f"{tag}_{i}": carrier[st:st + 8000] for i, st in enumerate(range(A - 3000, A + len(v) + 3000, 1500))})
    rows, seeds = [], []
    for r, l in pairs:
        names = [f"r{r}0", f"r{r}1", f"l{l}0", f"l{l}1"]
        rows.append(dict(contig="c1", start=A, end=A, type="INS_PAIR", size=10000, ins_size=10000, support=4,
                         support_l=2, support_r=2, edge=0, id_median=0.999, id_min=0.998, id_max=1.0,
                         reads=",".join(names), status="breakpoints paired by distance; the walks must join the two junctions",
                         paired_by=paired_by, junction_r=A, junction_l=A + 1, shared_free=shared_free, site_id="", allele=""))
        seeds.append(f">c1:{A}-{A} INS_PAIR PARTIAL side=R allele=1/1 reads=2 len=5000 read=r{r}0 by=consensus\n{V[r][:5000]}\n")
        seeds.append(f">c1:{A}-{A} INS_PAIR PARTIAL side=L allele=1/1 reads=2 len=5000 read=l{l}0 by=consensus\n{V[l][-5000:]}\n")
    cand_tsv = tmp_path / "cand.tsv"; pd.DataFrame(rows).to_csv(cand_tsv, sep="\t", index=False)
    (tmp_path / "ins.fa").write_text("".join(seeds))
    sig = []
    for tag, v in V.items():
        for k in range(2):
            n = 5000 - 100 * k
            sig.append(Signal("c1", A, CLIP_R, n, f"r{tag}{k}", "+", 60, end=None, clip_seq=v[:n], identity=0.999))
            sig.append(Signal("c1", A + 1, CLIP_L, n, f"l{tag}{k}", "+", 60, end=None, clip_seq=v[-n:], identity=0.999))
    tsv = tmp_path / "sig.tsv"; write_signals_tsv(sig, str(tsv), with_seq=True)
    pool = tmp_path / "pool.fa"; pool.write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    out = tmp_path / "extended.tsv"
    assert main(["extend", str(cand_tsv), str(tsv), "--seeds-fasta", str(tmp_path / "ins.fa"), "--bam", str(tmp_path / "unused.bam"),
                 "--pool-fastq", str(pool), "--min-support", "1", "--ref", str(ref), "--depth-ratio", "0", "--max-rounds", "30",
                 "--fasta", str(tmp_path / "ext.fa"), "-o", str(out)]) == 0
    heads = [l for l in (tmp_path / "ext.fa").read_text().splitlines() if l.startswith(">")]
    return pd.read_csv(out, sep="\t"), heads, V


def test_alleles_paired_by_distance_are_re_paired_by_their_walks(tmp_path):
    """mins f_40k_45k / repeat arena A7 (2026-10-07): two insertion alleles at ONE site, each seen from both junctions.
    Big-events pairs them by distance, which is 0 for every combination, and the tie paired the R allele of one
    element with the L allele of the other. Each pair's walks then land at their partner breakpoints and disagree,
    and both alleles were lower bounds. The walks themselves are the evidence: the R walk of each row agrees end to
    end with the L walk of the other row, so the site closes twice, each allele with its own two sides' reads."""
    # crossed pairs: row 0 = R allele of x + L allele of y, row 1 = R allele of y + L allele of x
    out, heads, V = _repair_case(tmp_path, {"x": 20000, "y": 22000}, [("x", "y"), ("y", "x")])
    ins = out[out["type"] == "INS"].sort_values("size")
    assert len(ins) == 2 and len(out) == 2, out[["type", "size", "support", "status"]]
    for (_, row), tag in zip(ins.iterrows(), ("x", "y")):
        assert abs(int(row["size"]) - len(V[tag])) <= 5, row[["size", "status"]]
        assert set(str(row["reads"]).split(",")) == {f"r{tag}0", f"r{tag}1", f"l{tag}0", f"l{tag}1"}, row["reads"]
        assert "re-paired" in str(row["status"]), row["status"]
    # every walk is part of a closure: none is left in the FASTA as a refused landing or a partial seed
    assert not [h for h in heads if "REFUSED" in h or "PARTIAL" in h], heads


def test_a_re_paired_rows_own_untaken_L_walk_stays_a_one_sided_breakpoint(tmp_path):
    """The re-pairing is symmetric (D7 review, 2026-10-08): row 0 = (R of x, L of y), row 1 = (R of z, L of x). Row 0's
    R walk closes with row 1's L walk (element x); row 1's R walk (z) and row 0's L walk (y) close with nothing. Row 1
    keeps its R side as a one-sided breakpoint; row 0, which now holds the x closure, must keep its L side too: its L
    reads and walk are the y allele's, no closure took them, and they were dropped (left only as a REFUSED landing)."""
    out, heads, V = _repair_case(tmp_path, {"x": 20000, "y": 21000, "z": 22000}, [("x", "y"), ("z", "x")])
    ins = out[out["type"] == "INS"]
    assert len(ins) == 1 and abs(int(ins.iloc[0]["size"]) - len(V["x"])) <= 5, out[["type", "size", "reads", "status"]]
    assert set(str(ins.iloc[0]["reads"]).split(",")) == {"rx0", "rx1", "lx0", "lx1"}, ins.iloc[0]["reads"]
    r_only = out[out["type"] == "CLIP_R_ONLY"]
    l_only = out[out["type"] == "CLIP_L_ONLY"]
    assert len(r_only) == 1 and set(str(r_only.iloc[0]["reads"]).split(",")) == {"rz0", "rz1"}, out[["type", "reads"]]
    assert len(l_only) == 1 and set(str(l_only.iloc[0]["reads"]).split(",")) == {"ly0", "ly1"}, out[["type", "reads"]]
    assert len(out) == 3, out[["type", "size", "reads", "status"]]


def test_pairs_made_by_tail_evidence_are_not_re_paired(tmp_path):
    """Only a pair big-events made by distance is a tie the walks may re-pair (D7 review, 2026-10-08). A pair made by
    tail-overlap evidence (`shared`: a free tail lying at its end of a bridged allele) is a claim of that evidence:
    re-pairing it would join one element's walks across several such rows and write the element once per row."""
    out, heads, V = _repair_case(tmp_path, {"x": 20000, "y": 22000}, [("x", "y"), ("y", "x")],
                                 paired_by="shared", shared_free="R")
    assert not (out["type"] == "INS").any(), out[["type", "size", "status"]]
    assert not out["status"].astype(str).str.contains("re-paired").any(), out[["type", "status"]]
