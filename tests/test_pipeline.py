"""`finddel run` (finddel/pipeline.py): the stage commands it builds, and the whole pipeline on the bundled example."""
import os
import pathlib
import shutil

import pytest

from finddel import pipeline
from finddel.cli import build_parser, main

EXAMPLE = pathlib.Path(__file__).resolve().parent.parent / "example"


def _args(*extra):
    return build_parser().parse_args(["run", "-r", "g.fa", "-q", "reads.fq.gz", "-o", "out/s1", *extra])


def test_every_stage_command_parses_and_passes_the_runs_options():
    a = _args("-t", "6", "--min-support", "3", "--min-size", "100", "--analysis-identity", "0.99")
    f = pipeline.files(a)
    assert f["sample"] == "s1" and f["bam"] == "out/s1/s1.bam" and f["vcf"] == "out/s1/s1.finddel.vcf"
    assert f["pool"] == "out/s1/pool"
    parsed = {}
    for stage in pipeline.STAGES:                         # each argv is a valid command line of its stage
        parsed[stage] = build_parser().parse_args(pipeline.stage_argv(stage, a, f, False, [f["ins"], f["extended_fa"]]))
    assert parsed["map"].min_identity == 0.98 and parsed["map"].out == f["bam"] and parsed["map"].threads == 6
    assert parsed["signals"].min_identity == 0.99 and parsed["signals"].seq and parsed["signals"].ref == "g.fa"
    b = parsed["big-events"]
    assert (b.min_size, b.min_support, b.min_clip, b.threads) == (100, 3, pipeline.MIN_CLIP, 6)
    assert b.pool_fastq == "reads.fq.gz" and b.workdir == f["pool"] and b.reuse_pool is None      # the pool is built here
    e = parsed["extend"]
    assert e.reuse_pool == f["pool"] and e.pool_fastq is None and e.min_support == 3 and e.seeds_fasta == f["ins"]
    assert e.fasta == f["extended_fa"] and e.partner_fasta == f["partner"]
    assert parsed["refine"].min_identity == 0.99 and parsed["refine"].ins_fasta == [f["ins"], f["extended_fa"]]
    v = parsed["vcf"]
    assert v.sample == "s1" and v.ins_fasta == [f["ins"], f["extended_fa"]] and v.reuse_pool == f["pool"] and v.out == f["vcf"]
    assert not any(p_.low_mem for s, p_ in parsed.items() if s not in ("map", "signals"))


def test_an_existing_pool_and_bam_are_reused_and_low_mem_reaches_every_pool_stage():
    a = _args("-b", "old.bam", "-p", "shared/pool", "-s", "name", "--low-mem")
    f = pipeline.files(a)
    assert f["bam"] == "old.bam" and f["pool"] == "shared/pool" and f["vcf"] == "out/s1/name.finddel.vcf"
    b = build_parser().parse_args(pipeline.stage_argv("big-events", a, f, True, []))
    assert b.reuse_pool == "shared/pool" and b.pool_fastq is None and b.bam == "old.bam" and b.low_mem
    for stage in ("extend", "refine", "vcf"):
        p_ = build_parser().parse_args(pipeline.stage_argv(stage, a, f, True, []))
        assert p_.low_mem and p_.reuse_pool == "shared/pool" and p_.bam == "old.bam"
    assert build_parser().parse_args(pipeline.stage_argv("refine", a, f, True, [])).ins_fasta is None   # none written: none passed


def test_refine_reads_the_inserts_of_big_events_and_extend_and_vcf_also_the_partner_inserts():
    """bench/run_contig.sh, the route every regression tier runs, gives the alternative-contig inserts
    (.ins.fa.partner.fa) to vcf and not to refine: the two routes pass the same files."""
    a = _args()
    f = pipeline.files(a)
    held = [f["ins"], f["extended_fa"], f["partner"]]
    assert build_parser().parse_args(pipeline.stage_argv("refine", a, f, True, held)).ins_fasta == [f["ins"], f["extended_fa"]]
    assert build_parser().parse_args(pipeline.stage_argv("vcf", a, f, True, held)).ins_fasta == held


def test_the_reads_are_needed_only_for_the_map_stage_and_the_pools_build(tmp_path, capsys):
    """A run on an existing BAM and an existing pool reads no raw reads (the batch wrapper's case); without the BAM
    or without the pool the run stops before any stage and says what the reads are needed for."""
    ref, bam, pool = tmp_path / "g.fa", tmp_path / "g.bam", tmp_path / "pool"
    ref.write_text(">c\nACGT\n"); bam.write_text("x"); pool.mkdir()
    out = str(tmp_path / "out")
    assert build_parser().parse_args(["run", "-r", str(ref), "-o", out]).reads is None
    assert main(["run", "-r", str(ref), "-o", out, "-b", str(bam), "-p", str(pool)]) == 2
    assert "--reads is needed for the read pool" in capsys.readouterr().err
    (pool / "pool.fa").write_text(">r\nACGT\n")
    assert main(["run", "-r", str(ref), "-o", out, "-p", str(pool)]) == 2
    assert "--reads is needed for the map stage" in capsys.readouterr().err and not (tmp_path / "out").exists()
    a = build_parser().parse_args(["run", "-r", str(ref), "-o", out, "-b", str(bam), "-p", str(pool)])
    f = pipeline.files(a)
    argv = [x for st in pipeline.STAGES[1:] for x in pipeline.stage_argv(st, a, f, True, [])]
    assert "--pool-fastq" not in argv and "--reads" not in argv and None not in argv


def test_a_missing_input_stops_the_run_before_any_stage(tmp_path, capsys):
    assert main(["run", "-r", str(tmp_path / "no.fa"), "-q", str(tmp_path / "no.fq"), "-o", str(tmp_path / "out")]) == 2
    assert "not found" in capsys.readouterr().err and not (tmp_path / "out").exists()


@pytest.mark.skipif(not (EXAMPLE / "reads.fq.gz").exists(), reason="the bundled example is not in this tree (a code snapshot)")
@pytest.mark.skipif(any(shutil.which(t) is None for t in ("minimap2", "samtools", "abpoa", os.environ.get("FINDDEL_TRF", "trf"))),
                    reason="pipeline tools not on PATH")
def test_the_example_runs_end_to_end_and_gives_the_expected_vcf(tmp_path, capsys):
    # the README's test run. Its 25 kb insertion is longer than every read and is assembled by `finddel extend`; it is
    # also M214's case (25,001 bp before the fix: the tail of the R side began with a host base)
    out = tmp_path / "out"
    assert main(["run", "-r", str(EXAMPLE / "genome.fa"), "-q", str(EXAMPLE / "reads.fq.gz"), "-o", str(out),
                 "-s", "example", "-t", "4"]) == 0
    assert "4 records" in capsys.readouterr().out
    body = lambda p: [l for l in open(p) if not l.startswith("##reference")]
    assert body(out / "example.finddel.vcf") == body(EXAMPLE / "expected.finddel.vcf")
    assert (out / "logs" / "extend.log").read_text().startswith("$ finddel extend ")
    assert not list(EXAMPLE.glob("*.mmi"))                # nothing written beside the inputs
