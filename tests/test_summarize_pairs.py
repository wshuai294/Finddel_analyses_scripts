import random
import shutil
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "bench"))
import summarize_pairs as sp  # noqa: E402

HDR = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsim\n"


def rnd(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def build(root: Path, placeholder=False, with_vcf=True):
    cd = root / "cases" / "pair_x_h_r" / "af0.3_d30_bg0_s1"
    cd.mkdir(parents=True)
    ins_seq = rnd(600, 1)
    ref = rnd(30000, 2)
    (cd / "ref.fa").write_text(">h_1_C\n" + ref + "\n")
    # truth: core DEL 5000-6999 (2000 bp), core INS at 12000 (600 bp), tolerated DEL 20000-21999, core DEL 25000-27999 (never called)
    (cd / "truth.tsv").write_text(
        "contig\tstart\tend\ttype\tsize\tins_size\tseq\taf\tevent_id\tmethod\tcore\tkind\n"
        "h_1_C\t5000\t6999\tDEL\t2000\t0\t\t\tE1\tasm;svim\tTrue\tx\n"
        "h_1_C\t12000\t12000\tINS\t600\t600\t\t\tE2\tasm;svim\tTrue\tx\n"
        "h_1_C\t20000\t21999\tDEL\t2000\t0\t\t\tE3\tasm\tFalse\tx\n"
        "h_1_C\t25000\t27999\tDEL\t3000\t0\t\t\tE4\tasm;svim\tTrue\tx\n")
    (cd / "zones.tsv").write_text("contig\tstart\tend\tkind\nh_1_C\t15000\t15000\taln_end\n")
    (cd / "truth_events.fa").write_text(f">E2\n{ins_seq}\n")
    (cd / "README.tsv").write_text("code\tsau\nhost\th\nrel\tr\naf\t0.3\ndepth\t30.0\nbg\t0\nseed\t1\nbin\tB1\nani\t99.9\n")
    (cd / "sources.tsv").write_text("read\trole\tisolate\nhost_1\thost\th\nrel_1\trel\tr\nrel_2\trel\tr\nhost_2\thost\th\n")
    (cd / "stage_times.tsv").write_text("map\t0\t15.2\t304464\nvcf\t0\t27.1\t263628\n")
    (cd / "FINAL_VCF").write_text("sim.finddel.vcf\n")
    (cd / "STATUS").write_text("DONE 100 s 5 records\n")
    if placeholder:
        (cd / "TRUTH_PLACEHOLDER").write_text("x\n")
    mutated = list(ins_seq); mutated[100] = "A" if ins_seq[100] != "A" else "C"
    anchor = ref[11999]
    base = "SVTYPE={t};END={e};SVLEN={l};AF={af};READS={r}"
    recs = [
        # TP DEL (pos = base before = start - 1), rel reads, AF 0.28
        ("h_1_C", 4999, "finddel_DEL_1", ref[4998], ref[4998], "PASS", base.format(t="DEL", e=6999, l=-2000, af=0.28, r="rel_1|rel_2")),
        # TP INS with the sequence (one substitution)
        ("h_1_C", 12000, "finddel_INS_2", anchor, anchor + "".join(mutated), "PASS", base.format(t="INS", e=12000, l=600, af=0.35, r="rel_1|host_1")),
        # tolerated DEL: TP class
        ("h_1_C", 19999, "finddel_DEL_3", ref[19998], ref[19998], "LOW_IDENTITY", base.format(t="DEL", e=21999, l=-2000, af=0.3, r="rel_1")),
        # zone: DEL starting 500 bp from the zone at 15000, no truth
        ("h_1_C", 15499, "finddel_DEL_4", ref[15498], ref[15498], "PASS", base.format(t="DEL", e=16499, l=-1000, af=0.2, r="host_1|host_2")),
        # FALSE: an INS far from truth and zones, rel reads
        ("h_1_C", 9000, "finddel_INS_5", ref[8999], ref[8999] + rnd(700, 9), "PASS", base.format(t="INS", e=9000, l=700, af=0.1, r="rel_2")),
        # a BND: other_type
        ("h_1_C", 2000, "finddel_BND_6", ref[1999], ref[1999] + ".", "PASS", "SVTYPE=BND;PARTIAL_R=800;READS=rel_1"),
    ]
    lines = []
    for c, pos, i, r_, a_, flt, info in recs:
        if i == "finddel_DEL_1" or i == "finddel_DEL_3" or i == "finddel_DEL_4":
            r_full = ref[pos - 1:int(info.split("END=")[1].split(";")[0])]
            r_, a_ = r_full, ref[pos - 1]
        lines.append(f"{c}\t{pos}\t{i}\t{r_}\t{a_}\t.\t{flt}\t{info}\tGT\t0/1\n")
    if with_vcf:
        (cd / "sim.finddel.vcf").write_text(HDR + "".join(lines))
    (root / "cases" / "manifest.tsv").write_text(
        "species\thost\trel\tbin\tani\taf\tdepth\tbg\tseed\tcase_dir\ttruth_dir\tstatus\n"
        f"sau\th\tr\tB1\t99.9\t0.3\t30\t0\t1\t{cd}\t{root}/truth\tbuilt\n")
    return cd


def run(root, monkeypatch):
    out = root / "eval"
    monkeypatch.setattr(sys, "argv", ["x", str(root / "cases"), "--out", str(out)])
    sp.main()
    return out


@pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not available")
def test_scoring(tmp_path, monkeypatch):
    build(tmp_path)
    out = run(tmp_path, monkeypatch)
    rec = pd.read_csv(out / "records.tsv", sep="\t")
    f = rec[rec.arm == "Finddel_anyfilter"].set_index("id")
    assert f.loc["finddel_DEL_1", "class"] == "TP" and f.loc["finddel_DEL_1", "read_class"] == "rel_only"
    assert f.loc["finddel_INS_2", "class"] == "TP" and f.loc["finddel_INS_2", "read_class"] == "mixed"
    assert f.loc["finddel_DEL_3", "class"] == "TP" and not f.loc["finddel_DEL_3", "truth_core"]      # tolerated
    assert f.loc["finddel_DEL_4", "class"] == "zone" and f.loc["finddel_DEL_4", "read_class"] == "host_only"
    assert f.loc["finddel_INS_5", "class"] == "FALSE"
    assert f.loc["finddel_BND_6", "class"] == "other_type"
    strict = rec[rec.arm == "Finddel_strict"]
    assert "finddel_DEL_3" not in set(strict.id)                  # LOW_IDENTITY is not in the strict set
    fr = pd.read_csv(out / "false_records.tsv", sep="\t")
    assert set(fr.id) == {"finddel_INS_5"} and set(fr.read_class) == {"rel_only"}
    # recall on core only: E1, E2 found, E4 missed; the tolerated E3 is never FN
    rc = pd.read_csv(out / "recall.tsv", sep="\t")
    r = rc[(rc.arm == "Finddel_anyfilter") & (rc.stratum_kind == "overall")].iloc[0]
    assert (r.n_core, r.TP, r.FN) == (3, 2, 1)
    # precision: TP 3 (E1, E2, tolerated E3), zone 1, FALSE 1
    pr = pd.read_csv(out / "precision.tsv", sep="\t")
    p = pr[(pr.arm == "Finddel_anyfilter") & (pr.stratum_kind == "overall")].iloc[0]
    assert (p.TP, p.zone, p.FALSE, p.n_other_type) == (3, 1, 1, 1)
    assert p.precision == 0.75 and p.precision_zone_as_false == 0.6
    # AF error: DEL_1 0.28 vs 0.3 (-0.02), INS_2 0.35 (+0.05), tolerated DEL_3 0.30 (0)
    af = pd.read_csv(out / "af_calibration.tsv", sep="\t")
    a = af[(af.arm == "Finddel_anyfilter") & (af.size_bin == "all")].iloc[0]
    assert a.n == 3 and abs(a.median_abs_err - 0.02) < 1e-9 and abs(a.median_bias - 0.0) < 1e-9
    # insert identity: one substitution in 600 bp
    ia = pd.read_csv(out / "insert_accuracy.tsv", sep="\t")
    assert len(ia) >= 1 and ia.identity.iloc[0] > 0.99 and ia.covered_truth.iloc[0] > 0.95
    rt = pd.read_csv(out / "runtime.tsv", sep="\t")
    assert set(rt.stage) == {"map", "vcf"}
    assert "Core recall" in (out / "summary.md").read_text()


def test_placeholder_is_zero_scorable(tmp_path, monkeypatch, capsys):
    build(tmp_path, placeholder=True)
    out = run(tmp_path, monkeypatch)
    assert "0 scorable cases" in capsys.readouterr().out
    for n, col in (("recall", "arm"), ("precision", "arm"), ("af_calibration", "arm"), ("insert_accuracy", "case"),
                   ("false_records", "case"), ("runtime", "case"), ("records", "case")):
        d = pd.read_csv(out / f"{n}.tsv", sep="\t")
        assert len(d) == 0 and col in d.columns
    assert "0 scorable cases" in (out / "summary.md").read_text()


def test_self_case(tmp_path, monkeypatch):
    cd = tmp_path / "cases" / "pair_x_h_h" / "af0_d30_bg0_s1"
    cd.mkdir(parents=True)
    (cd / "README.tsv").write_text("code\tsau\nhost\th\nrel\th\naf\t0.0\ndepth\t30.0\nbg\t0\nseed\t1\nhost_chrom_depth\t51.0\n")
    (cd / "truth.tsv").write_text("")
    (cd / "TRUTH_PLACEHOLDER").write_text("x\n")
    (cd / "FINAL_VCF").write_text("sim.finddel.vcf\n")
    (cd / "STATUS").write_text("DONE 10 s\n")
    ref = rnd(30000, 2)
    (cd / "ref.fa").write_text(">h_1_C\n" + ref + "\n")
    base = "SVTYPE={t};END={e};SVLEN={l};AF=0.2;READS=h1"
    recs = [("h_1_C", 4999, "finddel_DEL_1", ref[4998:14999], ref[4998], "PASS", base.format(t="DEL", e=14999, l=-10001)),
            ("h_1_C", 20000, "finddel_INS_2", ref[19999], ref[19999] + rnd(700, 9), "LOW_IDENTITY", base.format(t="INS", e=20000, l=700)),
            ("h_1_C", 2000, "finddel_BND_3", ref[1999], ref[1999] + ".", "PASS", "SVTYPE=BND;PARTIAL_R=800;READS=h1")]
    (cd / "sim.finddel.vcf").write_text(HDR + "".join(f"{c}\t{p}\t{i}\t{r}\t{a}\t.\t{f}\t{inf}\tGT\t0/1\n" for c, p, i, r, a, f, inf in recs))
    (tmp_path / "cases" / "manifest.tsv").write_text(
        "species\thost\trel\tbin\tani\taf\tdepth\tbg\tseed\tcase_dir\ttruth_dir\tstatus\n"
        f"sau\th\th\t\t\t0\t30\t0\t1\t{cd}\t{tmp_path}/truth\tbuilt_no_truth\n")
    out = run(tmp_path, monkeypatch)
    cs = pd.read_csv(out / "cases.tsv", sep="\t")
    assert cs.reason.iloc[0] == "self_run"
    s = pd.read_csv(out / "self_runs.tsv", sep="\t", keep_default_na=False).set_index("arm")
    assert s.loc["Finddel_strict", "n_complete"] == 1 and s.loc["Finddel_strict", "n_complete_ge10k"] == 1
    assert s.loc["Finddel_strict", "complete_records"].startswith("h_1_C:") and s.loc["Finddel_strict", "complete_records"].endswith(":DEL:10001")
    assert s.loc["Finddel_anyfilter", "n_complete"] == 2 and s.loc["Finddel_anyfilter", "n_other_type"] == 1
    assert s.loc["Finddel_anyfilter", "isolate"] == "h" and s.loc["Finddel_anyfilter", "species"] == "sau"
    assert len(pd.read_csv(out / "records.tsv", sep="\t")) == 0
    assert "Self runs" in (out / "summary.md").read_text()


def test_bg_class_and_pairs(tmp_path, monkeypatch):
    cd = build(tmp_path)
    v = cd / "sim.finddel.vcf"
    ref = (cd / "ref.fa").read_text().split("\n")[1]
    (cd / "sources.tsv").write_text("read\trole\tisolate\nhost_1\thost\th\nrel_1\trel\tr\nbg_1\tbg\tz\nbg_2\tbg\tz\n")
    extra = [("h_1_C", 9999, "finddel_DEL_7", ref[9998:11000], ref[9998], "PASS", "SVTYPE=DEL;END=11000;SVLEN=-1001;AF=0.1;READS=bg_1|bg_2"),
             ("h_1_C", 22999, "finddel_DEL_8", ref[22998:24000], ref[22998], "PASS", "SVTYPE=DEL;END=24000;SVLEN=-1001;AF=0.1;READS=bg_1|rel_1")]
    v.write_text(v.read_text() + "".join(f"{c}\t{p}\t{i}\t{r}\t{a}\t.\t{f}\t{inf}\tGT\t0/1\n" for c, p, i, r, a, f, inf in extra))
    pf = tmp_path / "pairs.tsv"
    pf.write_text("host\trel\tnote\nh\tr\tx\n")
    monkeypatch.setattr(sys, "argv", ["x", str(tmp_path / "cases"), "--out", str(tmp_path / "eval"), "--pairs", str(pf)])
    sp.main()
    rec = pd.read_csv(tmp_path / "eval" / "records.tsv", sep="\t")
    f = rec[rec.arm == "Finddel_anyfilter"].set_index("id")
    assert f.loc["finddel_DEL_7", "class"] == "bg" and f.loc["finddel_DEL_8", "class"] == "FALSE"
    pr = pd.read_csv(tmp_path / "eval" / "precision.tsv", sep="\t")
    p = pr[(pr.arm == "Finddel_anyfilter") & (pr.stratum_kind == "overall")].iloc[0]
    assert p.n_bg == 1 and p.FALSE == 2 and p.zone == 1
    # a pair not listed is skipped
    pf.write_text("host\trel\nq\tr\n")
    monkeypatch.setattr(sys, "argv", ["x", str(tmp_path / "cases"), "--out", str(tmp_path / "eval2"), "--pairs", str(pf)])
    sp.main()
    cs = pd.read_csv(tmp_path / "eval2" / "cases.tsv", sep="\t")
    assert cs.reason.iloc[0] == "not_in_pairs" and cs.scored.iloc[0] == 0
