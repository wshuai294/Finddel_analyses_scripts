import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "bench"))
import self_screen as ss  # noqa: E402

HDR = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def rec(chrom, pos, rid, info, filt="PASS"):
    return f"{chrom}\t{pos}\t{rid}\tA\t<X>\t.\t{filt}\t{info}\n"


def mk_case(root, code, iso, vcf_body, status="DONE 10 s 3 records"):
    case = Path(root) / f"self_{code}_{iso}" / "all_s1"
    case.mkdir(parents=True)
    (case / "contigs.txt").write_text(f"{iso}_1_C\n")
    (case / "ref.fa.fai").write_text(f"{iso}_1_C\t100000\t1\t60\t61\n{iso}_2_L\t5000\t1\t60\t61\n")
    (case / "README.tsv").write_text("depth\t80.00\n")
    if status:
        (case / "STATUS").write_text(status + "\n")
    if vcf_body is not None:
        (case / "sim.finddel.vcf").write_text(HDR + vcf_body)
        (case / "FINAL_VCF").write_text("sim.finddel.vcf\n")
    return case


def test_records_and_clean(tmp_path):
    c = f"A_1_C"
    body = (rec(c, 20000, "INS_1", "SVTYPE=INS;SVLEN=700;SUPPORT=5;AF=0.9;LOWER_BOUND", "LOW_SUPPORT")
            + rec(c, 1000, "BND_2", "SVTYPE=BND;SUPPORT=8")             # near the contig end: not internal
            + rec(c, 50000, "BND_3", "SVTYPE=BND;SUPPORT=3")            # internal, 3 reads
            + rec(c, 60000, "BND_4", "SVTYPE=BND;SUPPORT=2")            # internal but 2 reads: counted, not internal
            + rec("A_2_L", 2500, "DEL_5", "SVTYPE=DEL;SVLEN=-900;SUPPORT=9"))   # not a selected contig
    row, recs = ss.screen_case(mk_case(tmp_path, "sau", "A", body))
    assert row["n_complete"] == 1 and row["n_bnd"] == 3 and row["n_bnd_internal"] == 1 and row["clean"] is False
    assert [r["id"] for r in recs] == ["INS_1", "BND_3"] and recs[0]["lower_bound"] == 1


def test_empty_vcf_is_clean_and_not_run(tmp_path):
    row, recs = ss.screen_case(mk_case(tmp_path, "sau", "B", ""))
    assert row["clean"] is True and row["n_complete"] == 0 and recs == [] and row["depth_used"] == "80.00"
    row, _ = ss.screen_case(mk_case(tmp_path, "sau", "C", None, status=None))
    assert row["status"] == "not_run" and row["clean"] is False
    row, _ = ss.screen_case(mk_case(tmp_path, "sau", "D", None, status="FAILED:map 3 s"))
    assert row["status"] == "FAILED" and row["clean"] is False


def test_select_pairs_excludes_unclean_relative(tmp_path):
    cand = pd.DataFrame([
        dict(species="S a", host="H1", rel="R1", ani=99.9, bin="B1", n500=5, n10k=1, n50k=0, rank=1),
        dict(species="S a", host="H1", rel="R2", ani=99.8, bin="B1", n500=6, n10k=2, n50k=0, rank=2),
        dict(species="S a", host="H1", rel="R3", ani=99.0, bin="B2", n500=9, n10k=3, n50k=1, rank=1),
    ])
    tp = pd.DataFrame([("sau", "H1", "R1"), ("sau", "H1", "R2")], columns=["code", "host", "rel"])
    tr = tmp_path / "truth" / "H1__R2"; tr.mkdir(parents=True)
    (tr / "summary.tsv").write_text("host\trel\tn_core\tn_tolerated\tn_rep\tn_ge10k_core\tn_ge50k_core\tn_zones\tzone_bp\twall_s\n"
                                    "H1\tR2\t12\t1\t0\t4\t1\t3\t100\t1.0\n")
    sel, elig = ss.select_pairs(cand, tp, {"H1", "R2", "R3"}, str(tmp_path))   # R1 not clean; R3 pair has no truth
    b1 = sel[sel["bin"] == "B1"].iloc[0]
    assert (b1.host, b1.rel, b1.n_core, b1.n_core_10k) == ("H1", "R2", 12, 4)
    b2 = sel[sel["bin"] == "B2"].iloc[0]
    assert b2.host == "missing"
    assert elig.set_index("bin").n_pure_clean_both.to_dict() == {"B1": 1, "B2": 0}
