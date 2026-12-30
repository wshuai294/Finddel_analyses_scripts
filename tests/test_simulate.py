"""bench/simulate.py: the properties the grid's statistics rest on."""
import importlib.util, os, random, subprocess, sys
from pathlib import Path

SIM = os.path.join(os.path.dirname(__file__), "..", "bench", "simulate.py")


def _ref(tmp_path, n=40000, seed=1):
    rng = random.Random(seed)
    seq = "".join(rng.choice("ACGT") for _ in range(n))
    p = tmp_path / "ref.fa"
    p.write_text(">c1\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")
    return p


def _run(ref, out, af, depth, seed=1):
    out.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, SIM, "--ref", str(ref), "--out", str(out), "--events", "INS:1000,DEL:1000",
           "--depth", str(depth), "--af", str(af), "--seed", str(seed), "--min-gap", "3000", "--edge", "2000"]
    subprocess.run(cmd, check=True, capture_output=True)
    return (out / "donor.fa").read_bytes(), (out / "reads.fq").read_bytes()


def test_one_seed_is_one_genome_and_every_case_its_own_reads(tmp_path):
    """The AF x depth cases of a seed used to be NESTED samples, not independent ones: the per-read draws ran in
    the same order whatever the AF and the depth, so the reads of a shallow case were a byte-exact PREFIX of the
    deeper one and the carriers of a low AF were a subset of those of a higher one. One unlucky draw then failed in
    a whole block of the grid at once (grid v3 seed 2 drew one read of the replacement at 336263 where nine were
    expected, in twelve cases). The genome must still be the seed's alone, so a seed means one layout."""
    ref = _ref(tmp_path)
    d_a, r_a = _run(ref, tmp_path / "a", 0.3, 6)
    d_b, r_b = _run(ref, tmp_path / "b", 0.6, 6)
    d_c, r_c = _run(ref, tmp_path / "c", 0.3, 12)
    assert d_a == d_b == d_c                      # one seed, one donor genome
    assert r_a != r_b and r_a != r_c
    assert not r_c.startswith(r_a[:len(r_a) // 2])   # the deeper case is not the shallow one plus more reads


def test_read_model_default_is_unchanged_and_empirical_follows_its_profile(tmp_path):
    """--read-model: the default path is byte for byte the uniform mutate_hifi; the empirical model draws homopolymer
    indels at the profile's per-run rates and per-read rates from the profile's sample (bench/read_profile.py)."""
    import json
    import random
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "bench"))
    import simulate

    rng = random.Random(1)
    seq = "".join(rng.choice("ACGT") for _ in range(50000)) + "A" * 8 + "".join(rng.choice("ACGT") for _ in range(20000))
    simulate.set_read_model("mutate")
    a = simulate.mutate_hifi(seq, random.Random(7))
    simulate.set_read_model(None)
    b = simulate.mutate_hifi(seq, random.Random(7))
    assert a == b
    prof = dict(sub_rate=0.0, nonhp_ins=0.0, nonhp_del=0.0, max_k=4,
                hp={"1": dict(del_rate=0.0, ins_rate=0.0), "2": dict(del_rate=0.0, ins_rate=0.0), "3": dict(del_rate=0.0, ins_rate=0.0),
                    "4": dict(del_rate=0.0, ins_rate=1.0)},
                per_read_err_per_kb=dict(mean=1.0, sample=[1.0]))
    p = tmp_path / "p.json"
    p.write_text(json.dumps(prof))
    try:
        simulate.set_read_model(f"empirical:{p}")
        c = simulate.mutate_hifi(seq, random.Random(7))
        # only runs of >= 4 identical bases change, each gains exactly one base
        runs4 = sum(1 for m in __import__("re").finditer(r"(A{4,}|C{4,}|G{4,}|T{4,})", seq))
        assert len(c) == len(seq) + runs4 and runs4 > 0
        assert c.replace("A" * 9, "A" * 8).count("A" * 8) >= 1          # the A8 run gained one base
        # a read whose drawn rate is 0 is untouched; the explicit-rate call (payload divergence) stays uniform
        prof["per_read_err_per_kb"] = dict(mean=1.0, sample=[0.0])
        p.write_text(json.dumps(prof)); simulate.set_read_model(f"empirical:{p}")
        assert simulate.mutate_hifi(seq, random.Random(7)) == seq
        assert simulate.mutate_hifi(seq[:5000], random.Random(7), sub=0.1, ins=0.0, dele=0.0) != seq[:5000]
    finally:
        simulate.set_read_model(None)


def test_paired_read_models_share_every_read_and_differ_only_in_errors(tmp_path):
    """--read-model paired:<model> (plan item C): each model consumes the read stream in its own way (mutate one draw
    per base, empirical per base AND per run), so unpaired arms of one seed place every read after the first
    elsewhere and an A/B mixes the error model with sampling noise. Paired, one draw per read seeds that read's
    error stream: positions, lengths and strands are shared, the errors are the model's."""
    ref = _ref(tmp_path, n=60000)
    prof = Path(__file__).resolve().parent.parent / "results" / "mac_readmodel" / "profile_543C.json"
    if not prof.exists():
        import json
        prof = tmp_path / "p.json"
        prof.write_text(json.dumps(dict(sub_rate=0.0005, nonhp_ins=0.0002, nonhp_del=0.0001, max_k=4,
                                        hp={str(k): dict(del_rate=0.001 * k, ins_rate=0.003 * k) for k in range(1, 5)},
                                        per_read_err_per_kb=dict(mean=1.0, sample=[0.0, 0.5, 1.0, 3.0]))))

    def run(model, name):
        out = tmp_path / name
        out.mkdir()
        subprocess.run([sys.executable, SIM, "--ref", str(ref), "--out", str(out), "--events", "INS:1000,DEL:1000",
                        "--depth", "10", "--af", "0.5", "--seed", "3", "--min-gap", "3000", "--edge", "2000",
                        "--read-model", model], check=True, capture_output=True)
        lines = (out / "reads.fq").read_text().split("\n")
        return (out / "donor.fa").read_bytes(), lines[0::4], [s for s in lines[1::4]]

    d_m, n_m, s_m = run("paired:mutate", "pm")
    d_e, n_e, s_e = run(f"paired:empirical:{prof}", "pe")
    d_u, n_u, s_u = run("mutate", "um")
    assert d_m == d_e == d_u                                   # one genome
    assert n_m == n_e and len(s_m) == len(s_e)                 # the same reads, one for one (names carry the source)
    lens = [(len(a), len(b)) for a, b in zip(s_m, s_e) if a]
    assert all(abs(a - b) <= max(20, 0.01 * a) for a, b in lens)   # same length up to the reads' own indels
    # Same position and strand (names do not carry them): two reads of one template differ only by their own errors
    # (a few per kb; <= 2 % for a read at the profile's highest multiplier), two reads of different templates are
    # unrelated sequence (50-75 % apart). The whole read is compared, not its first bases: a byte test of a[:40]
    # also fails whenever either read carries an error there, which with the synthetic fallback profile (~5 errors
    # per kb, the measured one is 0.45) happens to ~25 % of correctly paired reads.
    import edlib

    def same_template(a, b):
        return edlib.align(a, b, task="distance", k=int(0.1 * len(a)))["editDistance"] >= 0

    assert all(same_template(a, b) for a, b in zip(s_m, s_e) if a)
    assert sum(same_template(a, b) for a, b in zip(s_m, s_u) if a and b) < 0.2 * len(lens)   # unpaired: elsewhere
    assert sum(a != b for a, b in zip(s_m, s_e)) > len(s_m) // 4    # but different errors
    assert s_u != s_m                                          # paired is a new arm; the default stays the default
