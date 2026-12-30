"""finddel repeats: Red on one contig, classified by self-alignment. Red itself is skipped when not installed."""
import os
import random
import shutil
import subprocess
import sys

import pandas as pd
import pytest

from finddel.repeats import COLUMNS, RepeatTable, classify, parse_red, write_table, annotate_contig

BENCH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "bench")
sys.path.insert(0, BENCH)
from simulate import rand_seq  # noqa: E402

HAVE_RED = shutil.which("Red") is not None


def _write_fa(path, name, seq):
    with open(path, "w") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i:i + 80] + "\n")


@pytest.fixture(scope="module")
def repeat_contig(tmp_path_factory):
    """200 kb random contig + bench/add_repeats.py features (the simulation truth table is the expected answer)."""
    d = tmp_path_factory.mktemp("rep")
    base = d / "base.fa"
    _write_fa(base, "c1", rand_seq(200000, rng=random.Random(7)))
    out, tsv = d / "rep.fa", d / "truth.tsv"
    subprocess.run([sys.executable, os.path.join(BENCH, "add_repeats.py"), "--ref", str(base), "--out", str(out),
                    "--tsv", str(tsv), "--seed", "3", "--interspersed", "1500x3:0.0,2000x4:0.02",
                    "--tandem", "150x20:0.0,1000x4:0.0", "--inverted", "1200:3000:0.0"], check=True,
                   stdout=subprocess.DEVNULL)
    seq = "".join(l.strip() for l in open(out) if not l.startswith(">"))
    return str(out), seq, pd.read_csv(tsv, sep="\t")


def test_parse_red_is_one_based_closed(tmp_path):
    p = tmp_path / "c1.bed"
    p.write_text("c1\t0\t100\nc1\t2999\t4000\nc1\t10\t10\n")
    df = parse_red(str(p))
    assert list(df.columns) == COLUMNS
    assert df[["start", "end", "length"]].values.tolist() == [[1, 100, 100], [3000, 4000, 1001]]
    assert (df.kind == "repeat").all()


def test_classify_from_the_truth_intervals(repeat_contig):
    """Given the truth intervals as if Red had found them, the self-alignment names each class."""
    _, seq, truth = repeat_contig
    rows = [dict(contig="c1", start=int(r.start), end=int(r.end), length=int(r.end - r.start + 1), kind="repeat",
                 family="", unit="", copies="", divergence="", strand="", note="") for r in truth.itertuples()]
    got = classify(pd.DataFrame(rows, columns=COLUMNS), seq)
    by = {(int(r.start), int(r.end)): r for r in got.itertuples()}
    for t in truth.itertuples():
        g = by[(int(t.start), int(t.end))]
        if t.kind == "tandem":
            assert g.kind == "tandem" and int(g.unit) == int(t.unit) and int(g.copies) == int(t.copies)
        elif t.kind == "interspersed":
            # copies on the contig = the injected copies + the source segment the unit was taken from
            assert g.kind == "interspersed" and int(g.copies) >= int(t.copies)
        else:
            # the truth row is the whole inverted-repeat block (segment + gap + reverse complement): the block as one
            # interval has no copy; classify the two arms separately below
            assert g.kind == "repeat"
    # the two arms of the inverted pair see each other on the minus strand
    inv = truth[truth.kind == "inverted"].iloc[0]
    arm = int(inv.unit); s = int(inv.start); e = int(inv.end)
    arms = [dict(contig="c1", start=s, end=s + arm - 1, length=arm, kind="repeat", family="", unit="", copies="",
                 divergence="", strand="", note=""),
            dict(contig="c1", start=e - arm + 1, end=e, length=arm, kind="repeat", family="", unit="", copies="",
                 divergence="", strand="", note="")]
    got = classify(pd.DataFrame(arms, columns=COLUMNS), seq)
    assert list(got.kind) == ["inverted", "inverted"] and list(got.strand) == ["-", "-"]
    assert got.family.iloc[0] == got.family.iloc[1]
    # family: every member of one interspersed family carries the same id
    fam = classify(pd.DataFrame(rows, columns=COLUMNS), seq)
    for name, g in fam[fam.kind == "interspersed"].groupby("family"):
        assert len(g) >= 3


def test_classify_random_sequence_has_no_copies():
    seq = rand_seq(50000, rng=random.Random(11))
    rows = [dict(contig="c1", start=1000, end=2000, length=1001, kind="repeat", family="", unit="", copies="",
                 divergence="", strand="", note=""),
            dict(contig="c1", start=3000, end=3040, length=41, kind="repeat", family="", unit="", copies="",
                 divergence="", strand="", note="")]
    got = classify(pd.DataFrame(rows, columns=COLUMNS), seq)
    assert list(got.kind) == ["repeat", "repeat"]
    assert list(got.note) == ["no_copy_on_contig", "below_classify_length"]
    assert int(got.copies.iloc[0]) == 1


def test_repeat_table_lookups(tmp_path):
    df = pd.DataFrame([("c1", 100, 200, 101, "interspersed", "F1", "", 3, "", "+", ""),
                       ("c1", 150, 400, 251, "tandem", "F2", 50, 5, "", "", ""),
                       ("c2", 10, 20, 11, "repeat", "", "", "", "", "", "")], columns=COLUMNS)
    p = tmp_path / "r.tsv"
    write_table(df, str(p))
    t = RepeatTable.load(str(p))
    assert [r["family"] for r in t.at("c1", 180)] == ["F1", "F2"]
    assert [r["family"] for r in t.at("c1", 300)] == ["F2"]
    assert t.at("c1", 500) == [] and t.at("c3", 1) == []
    assert [r["family"] for r in t.overlap("c1", 1, 120)] == ["F1"]


@pytest.mark.skipif(not HAVE_RED, reason="Red not installed")
def test_red_finds_the_injected_repeats(repeat_contig, tmp_path):
    fa, seq, truth = repeat_contig
    out = tmp_path / "c1.repeats.tsv"
    df = annotate_contig(fa, "c1", str(out), workdir=str(tmp_path / "w"), threads=2)
    assert out.exists() and len(df)
    t = RepeatTable.load(str(out))
    # every multi-copy feature of >= 100 bp (Red's -min 3: a 2-copy inverted pair is below its k-mer count)
    for r in truth[truth.kind != "inverted"].itertuples():
        hits = t.overlap("c1", int(r.start), int(r.end))
        cov = sum(min(h["end"], int(r.end)) - max(h["start"], int(r.start)) + 1 for h in hits)
        assert cov >= 0.9 * (int(r.end) - int(r.start) + 1), (r.kind, r.start, r.end, hits)
        kinds = {h["kind"] for h in hits if h["end"] - h["start"] + 1 >= 100}
        assert r.kind in kinds, (r.kind, r.start, kinds)
    # and nothing of size on the two long random stretches
    assert not [h for h in t.overlap("c1", 1, 30000) if h["end"] - h["start"] + 1 >= 100]


@pytest.mark.skipif(not HAVE_RED, reason="Red not installed")
def test_cli_writes_the_table(repeat_contig, tmp_path):
    fa, _, _ = repeat_contig
    out = tmp_path / "x.tsv"
    r = subprocess.run([sys.executable, "-m", "finddel.cli", "repeats", fa, "--contig", "c1", "-o", str(out),
                        "--threads", "2"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "repeat features" in r.stderr
    df = pd.read_csv(out, sep="\t")
    assert list(df.columns) == COLUMNS and (df.kind == "tandem").sum() == 2


def test_tandem_unit_survives_divergence(tmp_path):
    """A diverged array aligns to itself in fragmented chains whose smallest shift is often a harmonic (a 150 bp
    array at 1 %: 298 bp) and a 1 kb x 4 array at 3 % has no chain over half the feature; the k-mer
    autocorrelation and the per-shift coverage sum give the unit within the indel drift (code review 2026-09-23)."""
    base = tmp_path / "base.fa"
    _write_fa(base, "c1", rand_seq(120000, rng=random.Random(5)))
    out, tsv = tmp_path / "d.fa", tmp_path / "d.tsv"
    subprocess.run([sys.executable, os.path.join(BENCH, "add_repeats.py"), "--ref", str(base), "--out", str(out),
                    "--tsv", str(tsv), "--seed", "5", "--tandem", "150x20:0.03,1000x4:0.03,40x60:0.01"],
                   check=True, stdout=subprocess.DEVNULL)
    seq = "".join(l.strip() for l in open(out) if not l.startswith(">"))
    truth = pd.read_csv(tsv, sep="\t")
    rows = [dict(contig="c1", start=int(r.start), end=int(r.end), length=int(r.end - r.start + 1), kind="repeat",
                 family="", unit="", copies="", divergence="", strand="", note="") for r in truth.itertuples()]
    got = classify(pd.DataFrame(rows, columns=COLUMNS), seq)
    for t, g in zip(truth.itertuples(), got.itertuples()):
        assert g.kind == "tandem", (t.unit, g.kind, g.note)
        assert abs(int(g.unit) - int(t.unit)) <= 2 and int(g.copies) == int(t.copies), (t.unit, g.unit, g.copies)
        assert 0 < float(g.divergence) < 0.12
