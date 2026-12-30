"""The curated susan truth set (bench/raw_signal_scan.py, truth_candidates.py, build_truth.py, score_truth.py)."""
import os
import subprocess
import sys

import pandas as pd
import pysam

BENCH = os.path.join(os.path.dirname(__file__), "..", "bench")
sys.path.insert(0, BENCH)

import raw_signal_scan as rs  # noqa: E402
import score_truth as st  # noqa: E402
import truth_candidates as tc  # noqa: E402


def test_query_span_reads_the_original_read_orientation():
    # 100 bases clipped before, 300 aligned, 50 after: on '+' the segment is read bases 100-400,
    # on '-' the leading clip of the alignment is the read's END, so the segment is 50-350
    assert rs.query_span("100S300M50S", "+") == (100, 400, 300)
    assert rs.query_span("100S300M50S", "-") == (50, 350, 300)
    assert rs.query_span("10H200M5D100M", "+") == (10, 310, 305)


def test_cluster_groups_one_event_and_separates_two_sizes():
    ev = [("DEL", 1000, 2000, 1000, "", "r1"), ("DEL", 1003, 2003, 1000, "", "r2"),
          ("DEL", 1001, 1501, 500, "", "r3"), ("INS", 1000, 1000, 800, "A" * 800, "r4")]
    groups = rs.cluster(ev, 500)
    sizes = sorted((t, len(g)) for t, g in groups)
    assert sizes == [("DEL", 1), ("DEL", 2), ("INS", 1)]


def _h(t, pos, end, size, seq="", callers=("x",)):
    return dict(type=t, pos=pos, end=end, size=size, seq=seq, reads=[], hap=None, callers=set(callers))


def test_same_edit_merges_callers_and_keeps_different_alleles_apart():
    s = "ACGTTGCA" * 100
    t = s[:400] + "G" + s[401:]                          # one substitution in 800 bp
    u = "TTGACCAG" * 100                                 # another sequence of the same length
    hyps = [_h("INS", 5000, 5000, 800, s, ("cuteSV",)), _h("INS", 5004, 5004, 800, t, ("finddel",)),
            _h("INS", 5000, 5000, 800, u, ("SVIM",)), _h("DEL", 9000, 10000, 1000, callers=("finddel",)),
            _h("DEL", 9010, 10010, 1000, callers=("sniffles2",)), _h("DEL", 9000, 10300, 1300, callers=("cuteSV",))]
    m = tc.merge_hyps(hyps, 20)
    callers = sorted(",".join(sorted(h["callers"])) for h in m)
    assert callers == ["SVIM", "cuteSV", "cuteSV,finddel", "finddel,sniffles2"]


def test_neutral_vcf_names_no_caller(tmp_path):
    ref = tmp_path / "ref.fa"
    seq = "ACGT" * 5000
    ref.write_text(">ctg1\n" + seq + "\n")
    pysam.faidx(str(ref))
    d = tmp_path / "out" / "c1"
    (d / "tools2" / "ms1").mkdir(parents=True)
    hdr = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    (d / "c1.finddel.vcf").write_text(hdr + f"ctg1\t1000\tfinddel_DEL_1\tN\tN\t.\tPASS\tSVTYPE=DEL;END=2000;SVLEN=-1000;READS=r1|r2\n")
    (d / "tools2" / "ms1" / "cutesv.vcf").write_text(hdr + "ctg1\t1002\tcuteSV.DEL.0\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2002;SVLEN=-1000\n"
                                                    + "other\t5\tcuteSV.BND.1\tN\tN]ctg1:7]\t.\tPASS\tSVTYPE=BND\n")
    out = tmp_path / "cand"
    subprocess.run([sys.executable, os.path.join(BENCH, "truth_candidates.py"), "--contig-dir", str(d), "--short", "c1",
                    "--full", "ctg1", "--ref", str(ref), "--out", str(out)], check=True)
    vcf = (out / "neutral.vcf").read_text()
    for name in ("finddel", "cuteSV", "sniffles", "SVIM"):
        assert name not in vcf
    body = [l for l in vcf.splitlines() if not l.startswith("#")]
    assert len(body) == 1 and "\tT1_1\t" in body[0] and "READS=r1|r2" in body[0]
    cmap = pd.read_csv(out / "caller_map.tsv", sep="\t")
    assert cmap.callers.tolist() == ["cuteSV,finddel"]
    sites = pd.read_csv(out / "sites.tsv", sep="\t")
    assert len(sites) == 1            # the BND written on the partner contig is not a site of ctg1


def test_rep_is_scored_as_its_two_operations():
    t = pd.DataFrame([dict(contig="c", type="REP", start=1001, end=2000, size=1000, ins_size=700, tier=1)])
    s = st.split_rep_truth(t)
    assert s[["type", "start", "end", "size"]].values.tolist() == [["DEL", 1001, 2000, 1000], ["INS", 1000, 1000, 700]]
    c = pd.DataFrame([dict(contig="c", pos=1000, end=2000, type="REP", size=1000, ins_size=700, has_size=True, filter="PASS",
                           support=3, id="x", side="")])
    sc = st.split_rep_calls(c)
    assert sc[["type", "pos", "end", "size"]].values.tolist() == [["DEL", 1000, 2000, 1000], ["INS", 1000, 1000, 700]]


import build_truth as bt  # noqa: E402


def test_same_event_needs_the_sequence_and_accepts_equivalent_placements():
    a = dict(type="INS", pos=1000, end=1000, size=1134, seq="ACGT" * 283 + "AC")
    b = dict(type="INS", pos=1004, end=1004, size=1134, seq="TTGCA" * 226 + "TTGC")
    assert not bt.same_event(a, b, 50)            # one length, another sequence: two alleles (4911_L)
    c = dict(a, pos=1010, end=1010)
    assert bt.same_event(a, c, 50)
    # a deletion inside a tandem repeat: two placements, one haplotype, whatever their distance
    R = "G" * 500 + "ACGTTGCA" * 40 + "C" * 500
    d1 = dict(type="DEL", pos=500, end=580, size=80, seq="")
    d2 = dict(type="DEL", pos=660, end=740, size=80, seq="")
    assert bt.same_event(d1, d2, 50, R)
    assert not bt.same_event(d1, d2, 50, None)


def test_find_hyp_matches_by_sequence_and_takes_the_best_verdict():
    s1, s2 = "ACGT" * 250, "TTGCA" * 200
    hyps = pd.DataFrame([dict(contig="c", hyp="T1_1", type="INS", pos=100, end=100, size=1000, seq=s1, verdict="CREDIBLE"),
                         dict(contig="c", hyp="T1_2", type="INS", pos=102, end=102, size=1000, seq=s2, verdict="FALSE"),
                         dict(contig="c", hyp="T2_1", type="DEL", pos=500, end=646, size=146, seq="", verdict="FALSE"),
                         dict(contig="c", hyp="T2_c1a", type="DEL", pos=500, end=646, size=146, seq="", verdict="WRONG_DETAIL")])
    call = dict(contig="c", type="INS", pos=101, end=101, size=1000, seq=s2)
    assert st.find_hyp(call, hyps, 50)["hyp"] == "T1_2"
    dcall = dict(contig="c", type="DEL", pos=500, end=646, size=146, seq="")
    assert st.find_hyp(dcall, hyps, 50)["hyp"] == "T2_c1a"   # the operation inside the compound, not FALSE alone
