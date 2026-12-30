"""bench/simulate_spikein.py: InDels spiked into real reads at the read level.

Fixture: a 160 kb random host and a 60 kb random donor, reads drawn from both with simulate.mutate_hifi and mapped
with minimap2 (so the "real" BAM has real-looking alignments: soft clips, indel errors, both strands). The
contract tested: every edited carrier read is a window of the carrier haplotype (host + spiked event) with no
structural difference; donor-derived reads are the donor's own reads, cut and continued with host bases at the
right junction; the truth is exact (INS seq = the donor segment, DEL = the host interval); af 0 writes the input
read set unchanged; dropped reads are exactly the carriers that start inside a deletion.
"""
import random
import subprocess
import sys
from pathlib import Path

import edlib
import pandas as pd
import pysam
import pytest

BENCH = Path(__file__).resolve().parents[1] / "bench"
sys.path.insert(0, str(BENCH))
from simulate import mutate_hifi  # noqa: E402

RC = str.maketrans("ACGT", "TGCA")


def _reads(seq, name, depth, rng, mean=3000):
    out, made, n = [], 0, 0
    while made < depth * len(seq):
        rl = max(500, int(rng.gauss(mean, 800)))
        s = rng.randrange(0, max(1, len(seq) - rl))
        r = mutate_hifi(seq[s:s + rl], rng)
        if rng.random() < 0.5:
            r = r.translate(RC)[::-1]
        n += 1
        out.append((f"{name}_{n}", r))
        made += len(r)
    return out


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    d = tmp_path_factory.mktemp("spikein")
    rng = random.Random(11)
    host = "".join(rng.choice("ACGT") for _ in range(160000))
    donor = "".join(rng.choice("ACGT") for _ in range(60000))
    (d / "ref.fa").write_text(f">host\n{host}\n>donor\n{donor}\n")
    pysam.faidx(str(d / "ref.fa"))
    reads = _reads(host, "h", 25, rng) + _reads(donor, "d", 40, rng)
    with open(d / "reads.fa", "w") as fh:
        for nm, s in reads:
            fh.write(f">{nm}\n{s}\n")
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", "-t", "2", str(d / "ref.fa"), str(d / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "real.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    subprocess.run(["samtools", "index", str(d / "real.bam")], check=True)
    return dict(dir=d, host=host, donor=donor, n_reads=len(reads))


def _run(world, name, af, seed=1, events="INS:2500,INS:9000,DEL:1500,DEL:7000"):
    out = world["dir"] / name
    subprocess.run([sys.executable, str(BENCH / "simulate_spikein.py"), "--bam", str(world["dir"] / "real.bam"), "--contig", "host",
                    "--ref", str(world["dir"] / "ref.fa"), "--donors", "donor", "--out", str(out), "--af", str(af), "--seed", str(seed),
                    "--events", events, "--min-gap", "12000", "--edge", "8000", "--donor-edge", "1000"], check=True, capture_output=True, text=True)
    return out


def _fastq(path):
    seqs = {}
    with open(path) as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline().strip(); fh.readline(); fh.readline()
            seqs[h[1:].strip()] = s
    return seqs


def _fits(read, hap, max_rate=0.02):
    """The read (either strand) lies inside `hap` with at most max_rate edits and no indel >= 50 bp."""
    best = None
    for q in (read, read.translate(RC)[::-1]):
        r = edlib.align(q, hap, mode="HW", task="path")
        if best is None or r["editDistance"] < best["editDistance"]:
            best = r
    if best["editDistance"] > max_rate * len(read):
        return False
    import re
    return all(int(n) < 50 for n, op in re.findall(r"(\d+)([ID])", best["cigar"] or ""))


def test_truth_is_exact_and_the_reference_lacks_the_donor(world):
    out = _run(world, "a", 0.5)
    t = pd.read_csv(out / "truth.tsv", sep="\t", keep_default_na=False)
    assert list(t.type) == ["INS", "INS", "DEL", "DEL"]
    for r in t.itertuples():
        if r.type == "INS":
            assert r.start == r.end and r.seq == world["donor"][int(r.donor_start) - 1:int(r.donor_end)] and len(r.seq) == r.size
        else:
            assert r.end - r.start + 1 == r.size and r.ins_size == 0
    names = [l[1:].split()[0] for l in open(out / "ref.fa") if l.startswith(">")]
    assert names == ["host"]
    hap_seq = "".join(l.strip() for l in open(out / "ref.fa") if not l.startswith(">"))
    assert hap_seq == world["host"]


def test_af0_writes_the_input_read_set_unchanged(world):
    out = _run(world, "bg", 0.0)
    t = pd.read_csv(out / "truth.tsv", sep="\t")
    assert len(t) == 0
    got = _fastq(out / "reads.fq")
    bam = pysam.AlignmentFile(str(world["dir"] / "real.bam"))
    exp = {}
    for a in bam.fetch("host"):
        if a.is_secondary or a.is_supplementary:
            continue
        s = a.query_sequence
        exp[a.query_name] = s.translate(RC)[::-1] if a.is_reverse else s
    assert got == exp
    assert len(pd.read_csv(out / "carriers.tsv", sep="\t")) == 0


def test_every_edited_read_is_a_window_of_the_carrier_haplotype(world):
    out = _run(world, "c", 0.5)
    t = pd.read_csv(out / "truth.tsv", sep="\t", keep_default_na=False)
    car = pd.read_csv(out / "carriers.tsv", sep="\t", keep_default_na=False)
    reads = _fastq(out / "reads.fq")
    host, donor = world["host"], world["donor"]
    haps, sizes = {}, {r.event_id: r.size for r in t.itertuples()}
    for r in t.itertuples():
        if r.type == "INS":
            p = int(r.start)
            haps[r.event_id] = host[:p] + r.seq + host[p:]
        else:
            haps[r.event_id] = host[:int(r.start) - 1] + host[int(r.end):]
    checked = 0
    for c in car.itertuples():
        if c.role.startswith("dropped") or "uneditable" in c.role:
            continue
        assert c.read in reads, c
        s = reads[c.read]
        assert len(s) == c.new_len
        assert _fits(s, haps[c.event_id]), (c.role, c.read)
        checked += 1
        if c.role == "carrier_cut":                       # a read crossing the whole deletion loses its bases there (+- its own indel errors)
            assert abs((c.orig_len - c.new_len) - int(sizes[c.event_id])) <= 0.01 * int(sizes[c.event_id]) + 2, c
        elif c.role.startswith("carrier"):
            assert c.new_len == c.orig_len or c.role.endswith("short") or c.role == "carrier_truncated", c
    assert checked >= 20
    roles = set(car.role)
    assert {"carrier_cut", "carrier_spliced", "carrier_into_insert", "donor_interior", "donor_right_junction", "dropped_inside"} <= roles
    # a donor interior read is the donor's own read, byte for byte (original strand)
    bam = pysam.AlignmentFile(str(world["dir"] / "real.bam"))
    orig = {}
    for a in bam.fetch("donor"):
        if not (a.is_secondary or a.is_supplementary):
            orig[a.query_name] = a.query_sequence.translate(RC)[::-1] if a.is_reverse else a.query_sequence
    for c in car[car.role == "donor_interior"].itertuples():
        assert reads[c.read] == orig[c.read]


def test_dropped_reads_start_inside_a_deletion_and_nothing_else_is_lost(world):
    out = _run(world, "d", 1.0, events="DEL:7000")
    t = pd.read_csv(out / "truth.tsv", sep="\t", keep_default_na=False)
    s, e = int(t.start[0]), int(t.end[0])
    car = pd.read_csv(out / "carriers.tsv", sep="\t", keep_default_na=False)
    reads = _fastq(out / "reads.fq")
    bam = pysam.AlignmentFile(str(world["dir"] / "real.bam"))
    for a in bam.fetch("host"):
        if a.is_secondary or a.is_supplementary:
            continue
        inside = a.reference_start + 1 > s - 1 and a.reference_start + 1 <= e
        if a.query_name in set(car[car.role == "dropped_inside"].read):
            assert inside
        else:
            assert a.query_name in reads
    # at AF 1 every read crossing the left breakpoint is a carrier and the interval is empty of starts
    assert t.carriers_l[0] == t.crossing_l[0]
    assert len(reads) == len({a.query_name for a in bam.fetch("host") if not (a.is_secondary or a.is_supplementary)}) - int((car.role == "dropped_inside").sum())


def test_same_seed_same_output_and_af_changes_only_the_coin(world):
    a = _run(world, "r1", 0.3, seed=4)
    b = _run(world, "r2", 0.3, seed=4)
    assert (a / "truth.tsv").read_text() == (b / "truth.tsv").read_text()
    assert _fastq(a / "reads.fq") == _fastq(b / "reads.fq")
    c = _run(world, "r3", 0.1, seed=4)
    ta = pd.read_csv(a / "truth.tsv", sep="\t", keep_default_na=False)
    tc = pd.read_csv(c / "truth.tsv", sep="\t", keep_default_na=False)
    assert list(ta.start) == list(tc.start) and list(ta.donor_start) == list(tc.donor_start)   # layout keyed by the seed
    assert ta.carriers_l.sum() > tc.carriers_l.sum()
