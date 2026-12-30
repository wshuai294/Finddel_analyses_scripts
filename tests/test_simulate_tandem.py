"""bench/simulate_tandem.py: array construction, truth conventions, and the evaluator contract.

The tandem unit-size sweep rests on three conventions these tests pin: (1) repeats.tsv describes the arrays
byte for byte, (2) truth rows reconstruct the donor exactly (so the truth IS the haplotype), and (3) in the
exact regime an expansion placed at any unit boundary is the same donor string, which is what entitles the
truth to sit at the array start.
"""
import os
import random
import subprocess
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "bench"))

SIM = os.path.join(os.path.dirname(__file__), "..", "bench", "simulate_tandem.py")
ARGS = ["--units", "10,50,200", "--span", "600", "--target", "100", "--novel-ins", "120",
        "--min-gap", "2000", "--edge", "3000", "--depth", "1"]


def _host(tmp_path, n=80000, seed=11):
    rng = random.Random(seed)
    seq = "".join(rng.choice("ACGT") for _ in range(n))
    p = tmp_path / "host.fa"
    p.write_text(">host\n" + "\n".join(seq[i:i + 80] for i in range(0, n, 80)) + "\n")
    return p


def _run(tmp_path, name, *extra):
    out = tmp_path / name
    cmd = [sys.executable, SIM, "--ref", str(_host(tmp_path)), "--out", str(out), *ARGS, *extra]
    subprocess.run(cmd, check=True, capture_output=True, text=True)
    return out


def _fa(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">"))


def _apply_truth(ref, truth):
    """Rebuild the donor from the truth rows alone (DEL removes [start, end]; INS puts seq after `start`;
    DUP puts seq before `start`, the segment duplicated in front of itself)."""
    ops = []
    for _, r in truth.iterrows():
        if r["type"] == "DEL":
            ops.append((int(r.start) - 1, int(r.end) - int(r.start) + 1, ""))
        elif r["type"] == "INS":
            ops.append((int(r.start), 0, r.seq))
        elif r["type"] == "DUP":
            ops.append((int(r.start) - 1, 0, r.seq))
    parts, cur = [], 0
    for p, dl, ins in sorted(ops):
        parts.append(ref[cur:p]); parts.append(ins); cur = p + dl
    parts.append(ref[cur:])
    return "".join(parts)


def test_repeats_tsv_describes_the_arrays_byte_for_byte(tmp_path):
    out = _run(tmp_path, "exact", "--div", "0", "--seed", "3")
    ref = _fa(out / "ref.fa")
    rep = pd.read_csv(out / "repeats.tsv", sep="\t")
    assert len(rep) == 9 and set(rep.kind) == {"tandem"}
    for _, r in rep.iterrows():
        seg = ref[int(r.start) - 1: int(r.end)]
        unit = seg[: int(r.unit)]
        assert seg == unit * int(r.copies), f"array {r.family} is not its unit repeated"
        assert len(seg) == int(r.length)


def test_truth_rebuilds_the_donor_in_both_regimes(tmp_path):
    for div, name in (("0", "exact"), ("0.02", "diverged")):
        out = _run(tmp_path, f"donor_{name}", "--div", div, "--seed", "5")
        truth = pd.read_csv(out / "truth.tsv", sep="\t", keep_default_na=False)
        assert _apply_truth(_fa(out / "ref.fa"), truth) == _fa(out / "donor.fa")


def test_exact_regime_expansion_is_placement_invariant(tmp_path):
    """The array-start truth convention: inserting the duplicated segment at any unit boundary of an exact
    array yields the identical donor, so the leftmost placement is a convention, not a claim."""
    out = _run(tmp_path, "equiv", "--div", "0", "--seed", "7")
    ref = _fa(out / "ref.fa")
    truth = pd.read_csv(out / "truth.tsv", sep="\t", keep_default_na=False)
    for _, r in truth[truth.event_class == "expansion"].iterrows():
        a0 = int(r.start) - 1
        left = ref[:a0] + r.seq + ref[a0:]
        for shift in (int(r.unit), 2 * int(r.unit)):
            assert left == ref[:a0 + shift] + r.seq + ref[a0 + shift:]


def test_truth_invariants(tmp_path):
    out = _run(tmp_path, "inv", "--div", "0.02", "--seed", "2")
    truth = pd.read_csv(out / "truth.tsv", sep="\t", keep_default_na=False)
    assert list(truth.columns) == ["contig", "start", "end", "type", "size", "ins_size", "af", "seq",
                                   "allele", "unit", "span", "div", "event_class", "array_start", "array_end"]
    assert (truth["size"] >= 50).all()
    assert not truth.duplicated(["type", "start", "end"]).any()
    assert len(truth) == 13     # 9 array events + 2 controls per distinct nominal size ({100, 200})
    arr = truth[truth.event_class.isin(["contraction", "expansion", "novel_ins"])]
    assert ((arr.start >= arr.array_start.astype(int)) & (arr.end <= arr.array_end.astype(int))).all()
    dup = truth[truth["type"] == "DUP"]
    assert (dup.seq.str.len() == dup["size"]).all()
    ref = _fa(out / "ref.fa")
    for _, r in dup.iterrows():                     # the DUP seq IS the reference segment [start, end]
        assert r.seq == ref[int(r.start) - 1: int(r.end)]
    for _, r in truth[truth.event_class.isin(["novel_ins", "control_ins"])].iterrows():
        assert r.seq[:300] not in ref               # novel payloads are absent from the reference


def test_same_seed_reproducible_and_af_cases_share_the_layout(tmp_path):
    a = _run(tmp_path, "a", "--div", "0", "--seed", "4", "--af", "0.5")
    b = _run(tmp_path, "b", "--div", "0", "--seed", "4", "--af", "0.5")
    for f in ("ref.fa", "truth.tsv", "reads.fq", "repeats.tsv"):
        assert (a / f).read_bytes() == (b / f).read_bytes(), f
    c = _run(tmp_path, "c", "--div", "0", "--seed", "4", "--af", "1.0")
    assert (a / "ref.fa").read_bytes() == (c / "ref.fa").read_bytes()
    ta = pd.read_csv(a / "truth.tsv", sep="\t", keep_default_na=False).drop(columns=["af"])
    tc = pd.read_csv(c / "truth.tsv", sep="\t", keep_default_na=False).drop(columns=["af"])
    assert ta.equals(tc)
    assert (a / "reads.fq").read_bytes() != (c / "reads.fq").read_bytes()


def test_evaluator_contract(tmp_path):
    """read_truth keeps the extra columns, an exact-regime mid-array DEL call slides to the truth by
    left_align, and an INS at the array start matches the DUP truth as TP."""
    import evaluate
    out = _run(tmp_path, "ev", "--div", "0", "--seed", "9")
    truth = evaluate.read_truth(str(out / "truth.tsv"))
    for col in ("unit", "event_class", "array_start", "array_end"):
        assert col in truth.columns
    ref = _fa(out / "ref.fa")
    raw = pd.read_csv(out / "truth.tsv", sep="\t", keep_default_na=False)
    con = raw[(raw.event_class == "contraction") & (raw.unit == 50)].iloc[0]
    dup = raw[(raw.event_class == "expansion") & (raw.unit == 50)].iloc[0]
    vcf = out / "calls.vcf"
    lines = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    # the contraction called two units to the RIGHT of the truth (the aligner's placement inside an exact array)
    p = int(con.start) - 1 + 100
    lines.append(f"{con.contig}\t{p}\tc1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-{con['size']};END={p + int(con['size'])}")
    # the expansion called as an INS of the segment at the array start (what Finddel's M68 output looks like)
    lines.append(f"{dup.contig}\t{int(dup.start) - 1}\tc2\tN\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN={dup['size']}")
    vcf.write_text("\n".join(lines) + "\n")
    calls = evaluate.read_vcf(str(vcf), "Finddel")
    truth = evaluate._normalize(truth, ref, ("bp_pos", "bp_end"))
    calls = evaluate._normalize(calls, ref, ("pos", "end"))
    rows, status = evaluate.match_case(truth, calls, "Finddel")
    got = {(r["type"], int(r["start"])): r["status"] for r in rows}
    assert got[("DEL", int(con.start))] == "TP"
    assert got[("DUP", int(dup.start))] == "TP"
