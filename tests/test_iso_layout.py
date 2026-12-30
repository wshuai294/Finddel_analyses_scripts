"""Layouts of the isolate-pair scripts: hifi = today's paths, ont gates, caps of 0 = none, group-restricted pairs, the split."""
import os
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "bench"))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "bench" / "ont_isolates"))
import iso_layout  # noqa: E402
import select_isolate_pairs as sip  # noqa: E402
import split_isolates as spl  # noqa: E402


def test_hifi_default_paths():
    L = iso_layout.LAYOUTS["hifi"]
    assert L.asm("X") == "/home/shuaiw/borg/paper/isolation/batch2_results/X/X.hifiasm.p_ctg.rename.fa"
    assert L.reads("X").endswith("/X/X.hifi.qc.fq.gz")
    assert L.out_root.endswith("sim/iso_pair_v1")


def test_ont_gates_not_applied(monkeypatch):
    monkeypatch.setattr(iso_layout, "_name", "ont")
    r = dict(contamination=0.5, completeness=99.0, chrom="A_1_C", chrom_circular=True, n_contigs=2, actg_bp=None, map_ratio=None)
    assert sip.candidate_reasons(r) == []
    monkeypatch.setattr(iso_layout, "_name", "hifi")
    assert len(sip.candidate_reasons(r)) == 2


def _pairs():
    rows = [("h1", f"r{i}", 99.0 - 0.1 * i, "B3" if i < 4 else "B4", 100.0, 50.0 + i) for i in range(30)]
    rows += [("h2", f"s{i}", 98.5, "B4", 90.0, 60.0) for i in range(3)]
    return pd.DataFrame(rows, columns=["host", "rel", "ani", "bin", "host_depth", "rel_depth"])


def test_caps():
    p = _pairs()
    assert len(sip.select_pairs(p, 8, 25)) == 4 + 25 + 3     # h1: 4 in B3 + 25 of 26 in B4, h2: 3
    assert len(sip.select_pairs(p, 0, 0)) == len(p)
    assert sip.select_pairs(p, 1, 0)["host"].nunique() == 1


def test_group_pairs():
    cand = pd.DataFrame(dict(isolate=["a", "b", "c"], host_ok=True, rel_ok=True, chrom_depth=[60.0, 60.0, 60.0]))
    ani = pd.DataFrame(dict(iso_ref=["a", "a", "b"], iso_query=["b", "c", "c"], ANI=[99.0, 99.0, 99.0],
                            Align_fraction_ref=1.0, Align_fraction_query=1.0))
    p = sip.pair_table(cand, ani, {"a": "dev", "b": "dev", "c": "heldout"})
    assert set(zip(p["host"], p["rel"])) == {("a", "b"), ("b", "a")} and set(p["group"]) == {"dev"}


def test_split_deterministic():
    names = [f"i{k}" for k in range(10)]
    g = spl.split(names)
    assert sum(v == "dev" for v in g.values()) == 3 and g == spl.split(list(reversed(names)))
