"""Pure functions of bench/select_isolate_pairs.py: bins, collinearity from a toy PAF, the candidate filter, pair bounding."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "bench"))
import select_isolate_pairs as sip  # noqa: E402
import build_strain_case as bsc  # noqa: E402


def paf(strand, ts, te, tname="chr", tlen=100_000, qname="q"):
    n = te - ts
    return bsc.PafRec([qname, str(tlen), "0", str(n), strand, tname, str(tlen), str(ts), str(te), str(n), str(n), "60", "tp:A:P"])


def test_bins():
    assert [sip.bin_of(x) for x in (99.95, 99.9, 99.7, 99.5, 99.2, 99.0, 98.5, 98.0, 97.9)] == \
        ["B1", "B1", "B2", "B2", "B3", "B3", "B4", "B4", "B5"]
    assert sip.bin_of(float("nan")) == ""


def test_collinearity_full_and_overlap():
    # two overlapping + alignments cover 0-60000 once (union), a short 5 kb alignment is ignored
    recs = [paf("+", 0, 40_000), paf("+", 30_000, 60_000), paf("-", 70_000, 75_000)]
    assert sip.collinearity(recs, "chr", 100_000) == (0.6, 0)       # the 5 kb alignment is < 10 kb: ignored, no switch
    recs = [paf("+", 0, 50_000), paf("+", 40_000, 100_000)]
    assert sip.collinearity(recs, "chr", 100_000) == (1.0, 0)


def test_collinearity_inversion_and_other_target():
    recs = [paf("+", 0, 30_000), paf("-", 30_000, 50_000), paf("+", 50_000, 100_000), paf("+", 0, 90_000, tname="plasmid")]
    col, nsw = sip.collinearity(recs, "chr", 100_000)
    assert col == 0.8 and nsw == 2                                   # the inverted 20 kb is not collinear
    assert sip.collinearity([], "chr", 100_000) == (0.0, 0)


def test_event_counts():
    ev = [dict(type="DEL", size=600), dict(type="INS", size=12_000), dict(type="DEL", size=55_000)]
    assert sip.event_counts(ev) == dict(n500=3, n10k=2, n50k=1, largest=55_000)
    assert sip.event_counts([]) == dict(n500=0, n10k=0, n50k=0, largest=0)


GOOD = dict(isolate="a", species="s", chrom="a_1_C", chrom_len=4_000_000, chrom_depth=60.0, chrom_circular=True, contamination=0.2,
            completeness=99.0, n_contigs=3, asm_size=4_100_000, actg_bp=1000, map_ratio=0.995)


def test_candidate_filter():
    rows = [GOOD,
            dict(GOOD, isolate="b", contamination=1.0),                # == 1 fails (< 1)
            dict(GOOD, isolate="c", completeness=94.9),
            dict(GOOD, isolate="d", chrom="d_1_L", chrom_circular=False),
            dict(GOOD, isolate="e", n_contigs=11),
            dict(GOOD, isolate="f", actg_bp=50_000),
            dict(GOOD, isolate="g", map_ratio=0.98),
            dict(GOOD, isolate="h", actg_bp=None),                    # missing file: NA, never a pass
            dict(GOOD, isolate="i", chrom_depth=30.0),
            dict(GOOD, isolate="j", chrom_depth=20.0)]
    df = sip.add_flags(pd.DataFrame(rows)).set_index("isolate")
    assert list(df.index[df.candidate]) == ["a", "i", "j"]
    assert "a_ctg NA" in df.loc["h", "reason"]
    assert df.loc["a", "host_ok"] and df.loc["a", "rel_ok"]
    assert not df.loc["i", "host_ok"] and df.loc["i", "rel_ok"]
    assert not df.loc["j", "rel_ok"]


def test_pair_table_and_selection():
    cand = pd.DataFrame([dict(isolate=i, host_ok=True, rel_ok=True, chrom_depth=d) for i, d in
                         (("h1", 90.0), ("h2", 80.0), ("r1", 70.0), ("r2", 60.0), ("r3", 50.0))])
    ani = pd.DataFrame(dict(iso_ref=["h1", "h1", "h1", "h2", "r1"], iso_query=["r1", "r2", "r3", "r1", "r2"],
                            ANI=[99.95, 99.6, 99.99, 98.5, 96.0], Align_fraction_ref=[90.0] * 5, Align_fraction_query=[80.0] * 5))
    p = sip.pair_table(cand, ani)
    # 99.99 and 96.0 are outside the window; both orientations are listed
    assert sorted(zip(p.host, p.rel)) == sorted([("h1", "r1"), ("r1", "h1"), ("h1", "r2"), ("r2", "h1"), ("h2", "r1"), ("r1", "h2")])
    assert dict(zip(zip(p.host, p.rel), p["bin"]))[("h1", "r2")] == "B2"
    s = sip.select_pairs(p, max_hosts=1, max_rel=1)
    assert set(s.host) == {"h1"} and len(s) == 2                    # h1 fills B1 and B2 (two bins); r1 (70x, deeper than r2) one per bin
