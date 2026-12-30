"""Unit tests of bench/compare_metabg.py (pure logic, synthetic VCFs and tables)."""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bench"))
import compare_metabg as cm  # noqa: E402


def rec(id="r", contig="c", pos=1000, end=None, type="DEL", size=500, filter="PASS", alt="A", af=0.3, support=10, reads5=()):
    return dict(id=id, contig=contig, pos=pos, end=pos + (size or 0) if end is None and type != "INS" else (pos if end is None else end), type=type,
                size=size, filter=filter, alt=alt, af=af, support=support, reads5=list(reads5))


def test_parse_vcf_all_keeps_every_record(tmp_path):
    p = tmp_path / "a.vcf"
    p.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                 "c\t100\tf1\tA\tACGT\t.\tLOW_IDENTITY;REFINE_INCONSISTENT\tSVTYPE=INS;END=100;SVLEN=3;AF=0.4;SUPPORT=7;READS=host_a|rel_b\n"
                 "c\t200\tf2\tAAAA\tA\t.\tPASS\tSVTYPE=DEL;END=203;SVLEN=-3\n"
                 "c\t300\tf3\tA\tA]c:900]\t.\tPASS\tSVTYPE=BND\n"
                 "c\t400\tf4\tA\t<INS>\t.\tLOWER_BOUND\tSVTYPE=INS;END=400\n")
    r = cm.parse_vcf_all(str(p))
    assert [x["id"] for x in r] == ["f1", "f2", "f3", "f4"]
    assert r[0]["filter"] == "LOW_IDENTITY;REFINE_INCONSISTENT" and r[0]["size"] == 3 and r[0]["reads5"] == ["host_a", "rel_b"]
    assert r[1]["end"] == 203 and r[1]["size"] == 3
    assert r[2]["size"] is None and r[2]["type"] == "BND"
    assert r[3]["size"] is None and r[3]["filter"] == "LOWER_BOUND"


def test_match_one_to_one_greedy_smallest_distance():
    old = [rec("o1", pos=1000, size=500), rec("o2", pos=1030, size=500)]
    new = [rec("n1", pos=1010, size=500)]               # both old records are within 50 bp; o1 is closer (30 vs 40 incl. END)
    m = cm.match_records(old, new)
    assert m == [(0, 0)]


def test_match_requires_type_contig_size_ratio():
    old = [rec("o", pos=1000, size=1000)]
    assert cm.match_records(old, [rec("n", pos=1000, size=600)]) == []            # ratio 0.6 < 0.7 (and END differs)
    assert cm.match_records(old, [rec("n", pos=1000, size=800, end=2000)]) == [(0, 0)]
    assert cm.match_records(old, [rec("n", pos=1000, size=1000, type="REP")]) == []
    assert cm.match_records(old, [rec("n", contig="d", pos=1000, size=1000)]) == []
    assert cm.match_records(old, [rec("n", pos=1060, size=1000)]) == []            # 60 bp away


def test_match_without_size_uses_position_only():
    old = [rec("o", type="BND", size=None, pos=500)]
    assert cm.match_records(old, [rec("n", type="BND", size=None, pos=520)]) == [(0, 0)]
    assert cm.match_records(old, [rec("n", type="BND", size=None, pos=580)]) == []


def test_compare_identical_and_changed_fields():
    a = rec(size=500, alt="ACGT", af=0.30, support=10)
    assert cm.compare_pair(a, dict(a))["cls"] == "identical"
    b = dict(a, pos=1003, filter="LOW_IDENTITY", alt="ACGA", size=490, end=a["end"] - 7, af=0.5, support=12)
    c = cm.compare_pair(a, b)
    assert c["cls"] == "changed" and c["changed_fields"] == "pos,end,size,filter,alt" and c["minor_changes"] == "af,support"
    assert "filter:PASS->LOW_IDENTITY" in c["changes"]
    # af / support alone do not make a record changed; they are minor and visible
    d = cm.compare_pair(a, dict(a, af=0.31, support=11))
    assert d["cls"] == "identical" and d["minor_changes"] == "support" and d["identical_af_support_same"] is False
    # symbolic ALTs are not compared
    e = cm.compare_pair(rec(alt="<DEL>"), rec(alt="<DUP>"))
    assert e["cls"] == "identical"


def test_concordance_classes_and_counts():
    old = [rec("o1", pos=1000), rec("o2", pos=5000), rec("o3", pos=9000)]
    new = [rec("n1", pos=1000), rec("n2", pos=5000, filter="LOW_IDENTITY"), rec("n4", pos=20000)]
    rows = cm.concordance(old, new)
    cls = {(r["ctrl_id"], r["bg_id"]): r["class"] for r in rows}
    assert cls[("o1", "n1")] == "identical" and cls[("o2", "n2")] == "changed" and cls[("o3", "")] == "lost" and cls[("", "n4")] == "gained"
    cnt = cm.concordance_counts(rows, len(old), len(new))
    assert (cnt["identical"], cnt["changed"], cnt["lost"], cnt["gained"]) == (1, 1, 1, 1)


def test_count_sources():
    c = cm.count_sources(["host_x/1", "rel_y/2", "rel_y/3", "bg_pig_1_z/4", "other/5"])
    assert c == dict(host=1, rel=2, bg=1, other=1)


def test_tie_to_table_by_reads_then_position(tmp_path):
    tb = pd.DataFrame(dict(contig=["c", "c", "c"], start=["1000", "1000", "5000"], end=["1500", "1500", "5000"], type=["DEL", "REP", "INS"],
                           size=["500", "500", "99"], support=["5", "5", "5"],
                           reads=["host_a,host_b,rel_c,bg_x_1,bg_x_2,bg_x_3", "rel_a,rel_b", ""]))
    recs = [rec("v1", pos=999, end=1500, reads5=["host_a", "host_b", "rel_c", "bg_x_1", "bg_x_2"]),   # DEL prints start - 1
            rec("v2", pos=999, end=1500, reads5=["rel_a", "rel_b"]),
            rec("v3", type="INS", pos=5000, size=99, reads5=[])]                                       # no READS: position only
    assert cm.tie_to_table(recs, tb) == {0: 0, 1: 1, 2: 2}
    src = cm.record_sources(recs, tb)
    assert src[0][1] == "table" and src[0][0]["bg"] == 3      # the sixth name (beyond INFO's five) is counted from the table
    assert src[1][0] == dict(host=0, rel=2, bg=0, other=0)


def test_record_sources_fall_back_to_vcf_reads():
    src = cm.record_sources([rec("v", reads5=["bg_a_1", "rel_x"])], pd.DataFrame())
    assert src[0] == (dict(host=0, rel=1, bg=1, other=0), "vcf5")


def test_gate_main_side():
    g = pd.DataFrame(dict(sample=["s"] * 4, isolate=["A", "A", "B", "C"], chrom=["1", "2", "1", "1"], species_absent=["1", "1", "1", "0"]))
    assert cm.gate_tables(g) == {"A": "main", "B": "main", "C": "side"}
    g2 = pd.DataFrame(dict(sample=["s"] * 2, isolate=["A", "A"], chrom=["1", "2"], species_absent=["1", "0"]))
    assert cm.gate_tables(g2) == {"A": "side"}


def test_case_metrics_ins_del_and_rep_apart():
    ev = pd.DataFrame(dict(status=["TP", "FN", "TP"], type=["INS", "DEL", "REP"]))
    rec_ = pd.DataFrame(dict(**{"class": ["TP", "FALSE", "TP", "FALSE", "zone", "bg", "below_bar"]}, type=["INS", "DEL", "REP", "REP", "INS", "INS", "DEL"]))
    m = cm.case_metrics(ev, rec_)
    assert m["n_core"] == 3 and m["recall"] == 2 / 3 and m["n_core_insdel"] == 2 and m["recall_insdel"] == 0.5
    assert m["TP_insdel"] == 1 and m["FALSE_insdel"] == 1 and m["precision_ins_del"] == 0.5
    assert m["TP_rep"] == 1 and m["FALSE_rep"] == 1 and m["TP"] == 2 and m["FALSE"] == 2 and m["precision_all"] == 0.5
    assert m["bg"] == 1 and m["zone"] == 1 and m["n_complete"] == 5            # TP + FALSE + zone, as the scorer; bg and below_bar out


def test_wilcoxon_needs_six_pairs_and_handles_zeros():
    assert pd.isna(cm.wilcoxon_p([1, 2, 3]))
    assert cm.wilcoxon_p([0] * 7) == 1.0


def test_norm_case_name_and_summary_paired():
    assert cm.norm_case_name("af0.5_d30_bg1_s1") == cm.norm_case_name("af0.5_d30_bg0_s1") == "af0.5_d30_bg*_s1"
    rows = []
    for k in range(3):
        r = dict(pair=f"p{k}", key="k", species="x", host=f"h{k}", rel="r", tree="pig", table="main", arm="Finddel_anyfilter")
        for m, (c, b) in dict(n_core=(10, 10), TP_events=(5, 6), recall=(0.5, 0.6), n_core_insdel=(10, 10), TP_events_insdel=(5, 6), recall_insdel=(.5, .6),
                              n_complete=(5, 6), TP=(5, 6), FALSE=(1, 2), bg=(0, 0), zone=(0, 0), precision_all=(5 / 6, 6 / 8), TP_insdel=(5, 6), FALSE_insdel=(1, 2),
                              precision_ins_del=(5 / 6, 6 / 8), TP_rep=(0, 0), FALSE_rep=(0, 0), precision_rep=(float("nan"),) * 2).items():
            r[f"{m}_ctrl"], r[f"{m}_bg"], r[f"{m}_diff"] = c, b, b - c
        rows.append(r)
    s = cm.summary_paired(pd.DataFrame(rows))
    assert len(s) == 1 and s.n_pairs[0] == 3 and abs(s.recall_ctrl[0] - 0.5) < 1e-9 and abs(s.recall_bg[0] - 0.6) < 1e-9
    assert s.FALSE_insdel_ctrl[0] == 3 and s.FALSE_insdel_bg[0] == 6 and pd.isna(s.recall_wilcoxon_p[0])
