"""bench/ladder_compare.py on synthetic arm directories (no ladder run): the per-set scores the strain set adds (the
evaluator's Finddel rows read from <set>/strain_metrics.tsv, the summed counts and record classes of
bench/summarize_strain.py's strain_summary.tsv); a DONE case whose scorer output is missing is reported, not blank
(HIGH-1, 2026-10-14); a listed case without a terminal STATUS is INCOMPLETE, not invisible (HIGH-2)."""
import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1] / "bench"
sys.path.insert(0, str(BENCH))
import ladder_compare as lc  # noqa: E402


def _write(p, header, rows):
    p.write_text("\t".join(header) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))


def test_strain_set_scores_read_the_evaluator_and_the_summed_summary(tmp_path):
    sd = tmp_path / "armB" / "strain"
    sd.mkdir(parents=True)
    _write(sd / "strain_metrics.tsv",
           ["run", "caller", "stratum_kind", "stratum", "n_truth", "TP", "partial", "FN", "precision_strict", "recall"],
           [["strict", "Finddel", "overall", "all", 14, 12, 1, 1, 0.5, 0.857],
            ["strict", "Finddel", "type", "DEL", 6, 6, 0, 0, 0.75, 1.0],
            ["strict", "sniffles2", "overall", "all", 14, 3, 0, 11, 0.9, 0.214]])
    _write(sd / "strain_summary.tsv",
           ["case", "n_truth", "TP", "partial", "FN", "n_records", "precision_host", "rc_strain_explained", "rc_TP"],
           [["kpn_B3_r1_F3_bg1_s1", 7, 5, 1, 1, 7, 0.83, "", 5], ["sau_B2_r1_F1_bg0_s1", 7, 7, 0, 0, 39, 0.88, 31, 7]])
    out = lc.set_scores(str(tmp_path), "armB", "strain")
    assert "strain" in lc.ALL_SETS and lc.EVAL_RUN["strain"] == "strain"
    assert out["eval.overall.TP"] == "12" and out["eval.type_DEL.recall"] == "1.0"
    assert "eval.overall.FN" in out and out["eval.overall.FN"] == "1"          # the competitor's row is not read
    assert out["strain.TP"] == 12 and out["strain.n_truth"] == 14 and out["strain.n_records"] == 46
    assert out["strain.rc_strain_explained"] == 31 and out["strain.rc_TP"] == 12  # an empty cell adds nothing
    assert "strain.precision_host" not in out                                     # a rate is not summed


def _case(root, arm, s, case, status, vcf_lines=()):
    cd = root / arm / s / case
    cd.mkdir(parents=True, exist_ok=True)
    if status is not None:
        (cd / "STATUS").write_text(status + "\n")
    if vcf_lines:
        (cd / "FINAL_VCF").write_text("sim.finddel.vcf\n")
        (cd / "sim.finddel.vcf").write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                                            + "".join(l + "\n" for l in vcf_lines))
    with open(root / arm / "cases.tsv", "a") as fh:
        fh.write(f"{s}\t{case}\tisfam\t-\tref.fa\t-\t-\t-\t-\n")
    return cd


REC = "c1\t1000\tfinddel_DEL_1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;SVLEN=-1000;SUPPORT=5;AF=0.5"


def test_a_listed_case_without_a_terminal_status_is_incomplete(tmp_path):
    _case(tmp_path, "arm", "mins", "a_done", "DONE 10 s 1 records", [REC])
    _case(tmp_path, "arm", "mins", "b_killed", "RUNNING 2026-10-14 12:00:00 host n1 pid 7")     # left behind by a kill
    _case(tmp_path, "arm", "mins", "c_never_ran", None)                                       # listed, no dir content
    (tmp_path / "arm" / "mins" / "c_never_ran").rmdir()
    _case(tmp_path, "arm", "mins", "d_failed", "FAILED:refine 20 s")
    cases = lc.expected_cases(str(tmp_path), "arm", "mins")
    assert sorted(cases) == ["a_done", "b_killed", "c_never_ran", "d_failed"]
    assert [lc.case_status(cases[c]) for c in sorted(cases)] == ["DONE", "RUNNING", "absent", "FAILED:refine"]
    assert [lc.status_class(w) for w in ("DONE", "RUNNING", "absent", "FAILED:refine")] == ["DONE", "INCOMPLETE", "INCOMPLETE", "FAILED"]
    out = lc.set_scores(str(tmp_path), "arm", "mins")
    assert out["cases.DONE"] == 1 and out["cases.FAILED"] == 1 and out["cases.INCOMPLETE"] == 2


def test_every_set_names_the_file_that_proves_it_was_scored():
    assert set(lc.SCORER_OUTPUT) == set(lc.ALL_SETS) | set(lc.NAMED_SETS)
    assert not set(lc.ALL_SETS) & set(lc.NAMED_SETS)       # a named set (ont_quick) never joins the default comparison
    assert lc.scorer_output("strain") == "eval/strict_metrics.tsv" and lc.scorer_output("no_such_set") == ""


def test_a_done_case_without_the_scorers_output_is_reported_missing_not_blank(tmp_path):
    _case(tmp_path, "arm", "strain", "kpn_B3_r1_F3_bg1_s1", "DONE 100 s 7 records", [REC])
    out = lc.set_scores(str(tmp_path), "arm", "strain")
    assert out["cases.DONE"] == 1 and out["scoring"] == "MISSING eval/strict_metrics.tsv"
    (tmp_path / "arm" / "strain" / "eval").mkdir()
    (tmp_path / "arm" / "strain" / "eval" / "strict_metrics.tsv").write_text("run\tcaller\n")
    assert lc.set_scores(str(tmp_path), "arm", "strain")["scoring"] == "ok"
    # the delta of a value one arm lacks is named, whatever the metric's kind
    assert lc.score_delta("0.8", "") == "MISSING_B" and lc.score_delta("", "3") == "MISSING_A"
    assert lc.score_delta("MISSING x", "ok") == "MISSING_A" and lc.score_delta("0.8", "0.9") == "+0.1"
    assert lc.score_delta("13/19", "14/19") == "changed" and lc.score_delta("13/19", "13/19") == "0"


def test_the_verdict_line_names_incomplete_cases_and_missing_scores(tmp_path, monkeypatch, capsys):
    for arm in ("A", "B"):
        _case(tmp_path, arm, "mins", "x", "DONE 10 s 1 records", [REC])
        _case(tmp_path, arm, "mins", "y", "DONE 10 s 1 records", [REC])
    (tmp_path / "A" / "mins" / "mins_metrics.tsv").write_text("run\tcaller\tstratum_kind\tstratum\tTP\nmins\tFinddel\toverall\tall\t2\n")
    (tmp_path / "B" / "mins" / "mins_metrics.tsv").write_text("run\tcaller\tstratum_kind\tstratum\tTP\nmins\tFinddel\toverall\tall\t2\n")
    monkeypatch.setattr(sys, "argv", ["ladder_compare.py", "A", "B", "--root", str(tmp_path), "--sets", "mins", "--out", str(tmp_path / "cmp1")])
    lc.main()
    assert capsys.readouterr().out.strip().splitlines()[-1] == "NO record differences"
    # B's case y is killed (STATUS RUNNING, no VCF) and B's scorer output is gone: the same records, but no clean line
    (tmp_path / "B" / "mins" / "y" / "STATUS").write_text("RUNNING 2026-10-14 12:00:00 host n1 pid 7\n")
    (tmp_path / "B" / "mins" / "y" / "FINAL_VCF").unlink()
    (tmp_path / "B" / "mins" / "mins_metrics.tsv").unlink()
    monkeypatch.setattr(sys, "argv", ["ladder_compare.py", "A", "B", "--root", str(tmp_path), "--sets", "mins", "--out", str(tmp_path / "cmp2")])
    lc.main()
    last = capsys.readouterr().out.strip().splitlines()[-1]
    assert last.startswith("NO record differences;") and "1 of B INCOMPLETE" in last and "MISSING in one arm" in last
    rows = [l.split("\t") for l in (tmp_path / "cmp2" / "scores.tsv").read_text().splitlines()[1:]]
    assert ("mins", "scoring", "ok", "MISSING mins_metrics.tsv", "MISSING_B") in {tuple(r) for r in rows}
    assert ("mins", "eval.overall.TP", "2", "", "MISSING_B") in {tuple(r) for r in rows}
    counts = [l.split("\t") for l in (tmp_path / "cmp2" / "record_diff_counts.tsv").read_text().splitlines()[1:]]
    assert [(r[1], r[2], r[3]) for r in counts] == [("x", "DONE", "DONE"), ("y", "DONE", "RUNNING")]


def test_an_arm_written_before_the_rename_compares_equal_to_the_same_calls_under_the_new_name(tmp_path, monkeypatch, capsys):
    """Baseline arm A: record ids, FINAL_VCF / VCF suffix, score tables and caller labels of the old name. Arm B: the same
    calls under the new name. Nothing differs: ids (also inside INFO) are normalized, the caller label is normalized, the
    VCF is found through FINAL_VCF whatever its suffix."""
    from finddel import naming
    old_rec = f"c1\t1000\t{naming.LEGACY_ID_PREFIX}DEL_1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;SVLEN=-1000;SUPPORT=5;AF=0.5;LINKED={naming.LEGACY_ID_PREFIX}INS_2_a1"
    new_rec = f"c1\t1000\t{naming.ID_PREFIX}DEL_1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000;SVLEN=-1000;SUPPORT=5;AF=0.5;LINKED={naming.ID_PREFIX}INS_2_a1"
    for arm, rec, suffix, tool in (("A", old_rec, naming.LEGACY_VCF_SUFFIX, naming.LEGACY_TOOL), ("B", new_rec, naming.VCF_SUFFIX, naming.TOOL)):
        cd = _case(tmp_path, arm, "mins", "x", "DONE 10 s 1 records")
        (cd / "FINAL_VCF").write_text(f"sim{suffix}\n")
        (cd / f"sim{suffix}").write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + rec + "\n")
        (tmp_path / arm / "mins" / "mins_metrics.tsv").write_text(
            f"run\tcaller\tstratum_kind\tstratum\tTP\nmins\t{tool}\toverall\tall\t2\nmins\tSVIM\toverall\tall\t1\n")
        fp = _case(tmp_path, arm, "fp", "d100", "DONE 10 s 1 records")
        (tmp_path / arm / "fp" / "fp_summary.tsv").write_text(
            "case\tcaller\tcalls\tfalse_positives\tfp_ge1kb\tmatching_truth\n"
            f"d100\t{tool.lower()}\t5\t1\t0\t4\nd100\t{tool.lower()}_refined\t4\t0\t0\t4\n")
    sa = lc.set_scores(str(tmp_path), "A", "mins")
    sb = lc.set_scores(str(tmp_path), "B", "mins")
    assert sa == sb and sa["eval.overall.TP"] == "2" and sa["vcf.records"] == 1
    fa, fb = lc.set_scores(str(tmp_path), "A", "fp"), lc.set_scores(str(tmp_path), "B", "fp")
    assert fa == fb and fa["fp.finddel.calls"] == 5 and fa["fp.finddel_refined.false_positives"] == 0
    monkeypatch.setattr(sys, "argv", ["ladder_compare.py", "A", "B", "--root", str(tmp_path), "--sets", "mins", "--out", str(tmp_path / "cmp")])
    lc.main()
    assert capsys.readouterr().out.strip().splitlines()[-1] == "NO record differences"
    rows = [l.split("\t") for l in (tmp_path / "cmp" / "scores.tsv").read_text().splitlines()[1:]]
    assert all(r[4] in ("", "0") for r in rows), rows                       # no score moved
    assert not [l for l in (tmp_path / "cmp" / "record_diff.tsv").read_text().splitlines()[1:] if l.strip()]
