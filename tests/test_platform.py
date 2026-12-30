"""The platform profile (finddel/platform.py): the registry, the switch, the CLI defaults it supplies, the stage
command lines of `finddel run`, and the mappy preset of the ONT profile."""
import os
import random

import pytest

from finddel import pipeline, platform
from finddel.cli import build_parser


@pytest.fixture(autouse=True)
def _restore_platform():
    """set_active writes process state (and FINDDEL_PLATFORM): put both back so other tests (and xdist workers that
    reuse this process) see what they saw before."""
    before, env = platform.active().name, os.environ.get("FINDDEL_PLATFORM")
    try:
        yield
    finally:
        platform.set_active(before)
        if env is None:
            os.environ.pop("FINDDEL_PLATFORM", None)
        else:
            os.environ["FINDDEL_PLATFORM"] = env


def _parse(*argv):
    return build_parser().parse_args(list(argv))


def test_registry_and_switch():
    assert set(platform.PROFILES) == {"hifi", "ont"}
    h = platform.PROFILES["hifi"]
    assert (h.map_preset, h.map_identity, h.analysis_identity, h.recruit_identity, h.allele_identity,
            h.repeat_margin) == ("map-hifi", 0.98, 0.995, 0.99, 0.98, 0.005)
    assert platform.PROFILES["ont"].map_preset == "lr:hq"
    prev = platform.active().name
    assert platform.set_active("ont").name == "ont" and platform.active().name == "ont"
    assert os.environ["FINDDEL_PLATFORM"] == "ont"
    platform.set_active(prev)
    with pytest.raises(ValueError, match="hifi, ont"):
        platform.set_active("pacbio")
    assert platform.active().name == prev


def test_no_platform_gives_the_old_defaults():
    platform.set_active("hifi")
    m = _parse("map", "--ref", "g.fa", "--reads", "r.fq", "-o", "o.bam")
    assert (m.preset, m.min_identity) == ("map-hifi", 0.98)
    assert _parse("map-filter").min_identity == 0.98
    r = _parse("run", "-r", "g.fa", "-q", "r.fq", "-o", "out")
    assert (r.min_identity, r.analysis_identity) == (0.98, 0.995)
    assert _parse("signals", "x.bam").min_identity == 0.995
    assert _parse("extend", "c", "s", "--bam", "b", "-o", "o").min_identity == 0.99
    assert _parse("big-events", "s", "--bam", "b", "--ref", "g.fa", "-o", "o").allele_identity == 0.98
    rf = _parse("refine", "x.tsv", "--bam", "b", "--ref", "g.fa", "-o", "o")
    assert (rf.min_identity, rf.repeat_margin) == (0.995, 0.005)


def test_platform_ont_switches_the_preset_and_an_explicit_option_wins():
    m = _parse("map", "--ref", "g.fa", "--reads", "r.fq", "-o", "o.bam", "--platform", "ont")
    assert m.preset == "lr:hq" and platform.active().map_preset == "lr:hq"
    m = _parse("map", "--ref", "g.fa", "--reads", "r.fq", "-o", "o.bam", "--platform", "ont", "--preset", "map-ont",
               "--min-identity", "0.9")
    assert (m.preset, m.min_identity) == ("map-ont", 0.9)


def test_hifi_stage_argv_has_no_platform_and_ont_has_it_on_every_stage():
    a = _parse("run", "-r", "g.fa", "-q", "r.fq", "-o", "out/s1")
    f = pipeline.files(a)
    for stage in pipeline.STAGES:
        assert "--platform" not in pipeline.stage_argv(stage, a, f, False, [f["ins"]])
    a = _parse("run", "-r", "g.fa", "-q", "r.fq", "-o", "out/s1", "--platform", "ont")
    for stage in pipeline.STAGES:
        argv = pipeline.stage_argv(stage, a, f, False, [f["ins"]])
        assert argv[-2:] == ["--platform", "ont"]
        assert build_parser().parse_args(argv).platform == "ont"
    a = _parse("run", "-r", "g.fa", "-q", "r.fq", "-o", "out/s1", "--platform", "hifi")
    assert "--platform" not in pipeline.stage_argv("map", a, f, False, [])


def test_mappy_accepts_the_ont_preset():
    mappy = pytest.importorskip("mappy")
    rng = random.Random(7)
    seq = "".join(rng.choice("ACGT") for _ in range(5000))
    al = mappy.Aligner(seq=seq, preset=platform.PROFILES["ont"].map_preset)
    assert al
    hits = list(al.map(seq[1500:3500]))
    assert hits and hits[0].r_st == 1500 and hits[0].r_en == 3500
