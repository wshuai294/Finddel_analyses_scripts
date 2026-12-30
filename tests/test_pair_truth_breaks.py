"""Method 3 of bench/pair_truth.py: replacements read from a break between two collinear assembly alignments."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "bench"))
import build_strain_case as bsc  # noqa: E402
import pair_truth as pt  # noqa: E402


def rec(q, qs, qe, strand, t, ts, te, mapq=60, tp="P", qlen=100000, tlen=100000):
    n = te - ts
    return f"{q}\t{qlen}\t{qs}\t{qe}\t{strand}\t{t}\t{tlen}\t{ts}\t{te}\t{n}\t{n}\t{mapq}\ttp:A:{tp}"


def recs(*lines):
    return [bsc.PafRec(l.split("\t")) for l in lines]


def test_plus_replacement():
    r = recs(rec("q1", 0, 10000, "+", "T", 5000, 15000), rec("q1", 10600, 20000, "+", "T", 16000, 25400))
    seq = {"q1": "A" * 10000 + "C" * 600 + "G" * 9400}
    reps, pure = pt.break_reps(r, seq, "break_asm5")
    assert len(reps) == 1 and not pure
    e = reps[0]
    assert (e["contig"], e["start"], e["end"], e["type"], e["size"], e["ins_size"]) == ("T", 15001, 16000, "REP", 1000, 600)
    assert e["seq"] == "C" * 600 and e["core"] is False and e["method"] == "break" and e["kind"] == "break_asm5"


def test_minus_replacement_revcomp():
    # query order a then b; on the target b lies before a (strand '-')
    r = recs(rec("q1", 0, 10000, "-", "T", 30000, 40000), rec("q1", 10600, 20000, "-", "T", 20600, 29000))
    q = "A" * 10000 + "AACCCC" + "G" * 594 + "T" * 9400
    reps, _ = pt.break_reps(r, {"q1": q}, "break_asm5")
    e = reps[0]
    assert (e["start"], e["end"], e["size"], e["ins_size"]) == (29001, 30000, 1000, 600)
    assert e["seq"] == pt._revcomp(q[10000:10600]) and e["seq"].endswith("GGTT")


def test_pure_insertion_is_no_event():
    r = recs(rec("q1", 0, 10000, "+", "T", 5000, 15000), rec("q1", 10800, 20000, "+", "T", 15010, 24210))
    reps, pure = pt.break_reps(r, None)
    assert reps == [] and len(pure) == 1 and pure[0]["contig"] == "T" and pure[0]["start"] == pure[0]["end"] == 15000
    assert pt.uncovered_pure(pure, [], []) == 1
    assert pt.uncovered_pure(pure, [], [dict(contig="T", start=15030, end=15030, type="INS")]) == 0


def test_weak_anchors_do_not_count():
    good = rec("q1", 0, 10000, "+", "T", 5000, 15000)
    for bad in (rec("q1", 10600, 20000, "+", "T", 16000, 25400, mapq=1),
                rec("q1", 10600, 11500, "+", "T", 16000, 16900),            # < 2 kb
                rec("q1", 10600, 20000, "+", "T", 16000, 25400, tp="S")):
        assert pt.break_reps(recs(good, bad), None) == ([], [])
    # a different target contig or strand is no break either
    assert pt.break_reps(recs(good, rec("q1", 10600, 20000, "-", "T", 16000, 25400)), None) == ([], [])
    assert pt.break_reps(recs(good, rec("q1", 10600, 20000, "+", "U", 16000, 25400)), None) == ([], [])


def test_small_overlap_trimmed():
    # (a trimmed overlap zeroes that axis, so a trimmed pair is never a REP)
    # target overlap 20 bp, query gap 600: after trimming tg = 20 -> pure insertion of 620 bp, no REP
    r = recs(rec("q1", 0, 10000, "+", "T", 5000, 15000), rec("q1", 10600, 20000, "+", "T", 14980, 24380))
    reps, pure = pt.break_reps(r, None)
    assert reps == [] and len(pure) == 1
    # query overlap 30 bp, target gap 1000: qg = 0 + 30 shift; tg = 1030 -> deletion, no REP
    r = recs(rec("q1", 0, 10000, "+", "T", 5000, 15000), rec("q1", 9970, 20000, "+", "T", 16000, 26030))
    reps, pure = pt.break_reps(r, None)
    assert reps == [] and pure[0]["start"] == 14971 and pure[0]["end"] == 16000
    # too large an overlap: skipped
    r = recs(rec("q1", 0, 10000, "+", "T", 5000, 15000), rec("q1", 9700, 20000, "+", "T", 16000, 26300))
    assert pt.break_reps(r, None) == ([], [])


def test_collapse_asm5_asm10():
    a = dict(contig="T", start=15001, end=16000, type="REP", size=1000, ins_size=600, seq="x", kind="break_asm5", core=False, method="break")
    b = dict(a, start=15020, size=1050, kind="break_asm10")
    c = dict(a, start=90000, end=91000, kind="break_asm10")
    out = pt.collapse_breaks([a], [b, c])
    assert len(out) == 2 and out[0]["start"] == 15001 and out[0]["kind"] == "break_asm5;break_asm10" and out[1]["kind"] == "break_asm10"
    far = dict(a, size=2000, kind="break_asm10")
    assert len(pt.collapse_breaks([a], [far])) == 2


def test_drop_when_event_at_site():
    b = dict(contig="T", start=15001, end=16000)
    assert pt.event_at_site(b, [dict(contig="T", type="INS", start=15040, end=15040)])
    assert pt.event_at_site(b, [dict(contig="T", type="DEL", start=15500, end=16500)])
    assert pt.event_at_site(b, [dict(contig="T", type="REP", start=14000, end=14960)])
    assert not pt.event_at_site(b, [dict(contig="T", type="INS", start=16100, end=16100), dict(contig="U", type="DEL", start=15001, end=16000),
                                    dict(contig="T", type="DEL", start=17000, end=18000)])
