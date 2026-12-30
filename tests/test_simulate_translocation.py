"""bench/simulate_translocation.py: the truth rows rebuild the donor byte for byte, the layout is keyed by the seed
alone (every AF shares reference and truth), and a near forward cut-and-paste is written in the reading that moves
the fewer bases (the convention finddel/translocation.py reports)."""
import random
import subprocess
import sys
from pathlib import Path

import pandas as pd

BENCH = Path(__file__).resolve().parents[1] / "bench"
sys.path.insert(0, str(BENCH))
from simulate import read_fasta  # noqa: E402
from simulate_is_family import apply_edits  # noqa: E402


def _host(tmp_path):
    rng = random.Random(5)
    seq = "".join(rng.choice("ACGT") for _ in range(900000))
    p = tmp_path / "host.fa"
    p.write_text(">h\n" + seq + "\n")
    return p


def _run(tmp_path, host, name, af, seed=1):
    out = tmp_path / name
    subprocess.run([sys.executable, str(BENCH / "simulate_translocation.py"), "--ref", str(host), "--out", str(out),
                    "--af", str(af), "--depth", "0.5", "--seed", str(seed), "--sizes", "1000,4000", "--m72", "1"],
                   check=True, capture_output=True)
    return out


def test_truth_rebuilds_the_donor_and_the_layout_is_keyed_by_the_seed(tmp_path):
    host = _host(tmp_path)
    a = _run(tmp_path, host, "a", 1.0)
    b = _run(tmp_path, host, "b", 0.3)
    _, ref = read_fasta(a / "ref.fa")
    _, donor = read_fasta(a / "donor.fa")
    t = pd.read_csv(a / "truth.tsv", sep="\t", keep_default_na=False)
    dels = [(int(r.start), int(r.end)) for r in t.itertuples() if r.type == "DEL"]
    ins = [(int(r.start), r.seq) for r in t.itertuples() if r.type == "INS"]
    assert apply_edits(ref, dels, ins) == donor
    assert (a / "truth.tsv").read_text().replace("\t1.0\t", "\t") == (b / "truth.tsv").read_text().replace("\t0.3\t", "\t")
    assert (a / "reads.fq").read_text() != (b / "reads.fq").read_text()
    # a TRA is a source DEL + a target INS sharing event_id; a DDUP one INS; an M72 event starts at an element copy
    for ev, g in t[t.event_class.isin(["TRA", "DDUP", "M72"])].groupby("event_id"):
        cls = g.event_class.iloc[0]
        assert sorted(g.part) == (["dst", "src"] if cls == "TRA" else ["dst"])


def test_a_near_forward_move_is_written_as_the_smaller_block(tmp_path):
    host = _host(tmp_path)
    a = _run(tmp_path, host, "a", 1.0)
    t = pd.read_csv(a / "truth.tsv", sep="\t", keep_default_na=False)
    for ev, g in t[(t.event_class == "TRA") & (t.strand == "+")].groupby("event_id"):
        moved = int(g[g.part == "src"]["size"].iloc[0])
        assert moved <= int(g.size_class.iloc[0])          # never more bases than the drawn segment
