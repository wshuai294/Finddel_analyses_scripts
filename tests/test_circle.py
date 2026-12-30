"""finddel/circle.py: is an InDel's element also a circle? Read geometries of a circle, of the integrated form, of a
relocated piece and of a tandem copy; junctions the reference or the allele already carries."""
import random

import pysam
import pytest

from finddel.circle import CircleTester, annotate_vcf, element
from finddel.pool import ReadPool

RC = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(RC)[::-1]


def rseq(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def noisy(s, rng, rate=0.001):
    return "".join(rng.choice("ACGT".replace(b, "")) if rng.random() < rate else b for b in s)


def circle_reads(circ, n, rng, rl=(2500, 6000), prefix="circ"):
    """Reads of the circle that cross its END -> START junction with >= 600 bp on each side (a read of a circle
    longer than itself lies inside the element most of the time and says nothing)."""
    out = {}
    for i in range(n):
        L = rng.randint(*rl)
        st = rng.randint(max(0, len(circ) - L + 600), len(circ) - 600) if L < len(circ) else rng.randrange(len(circ))
        r = noisy((circ * (L // len(circ) + 2))[st:st + L], rng)
        out[f"{prefix}{i}"] = rc(r) if i % 2 else r            # both strands
    return out


def slices(seq, n, rng, rl=(2500, 6000), prefix="host"):
    out = {}
    for i in range(n):
        L = rng.randint(*rl)
        st = rng.randrange(0, len(seq) - L)
        r = noisy(seq[st:st + L], rng)
        out[f"{prefix}{i}"] = rc(r) if i % 2 else r
    return out


def fasta(tmp_path, name, seq):
    p = tmp_path / f"{name}.fa"
    p.write_text(f">{name}\n{seq}\n")
    pysam.faidx(str(p))
    return pysam.FastaFile(str(p))


@pytest.fixture
def prophage(tmp_path):
    """A host whose reference carries an element integrated at an att core (hl O body O hr, the element O + body at
    [s, e] 1-based), and the circle of that element."""
    rng = random.Random(7)
    hl, hr, core, body = rseq(20000, rng), rseq(20000, rng), rseq(30, rng), rseq(8000, rng)
    ref = hl + core + body + core + hr
    s, e = len(hl) + 1, len(hl) + len(core) + len(body)
    return dict(rng=rng, ref=ref, fa=fasta(tmp_path, "host", ref), s=s, e=e, el=core + body, hl=hl, hr=hr, core=core, body=body)


def _tester(tmp_path, reads, fa, name="pool"):
    return CircleTester(ReadPool.from_dict(reads, str(tmp_path / name)), fa, min_support=2)


def test_a_deleted_element_that_circulates(tmp_path, prophage):
    """The reads of the excised circle cross END -> START and align end to end along it, on both strands; the reads
    of the integrated form and of the excised chromosome never cross (they run from the element into the core and on
    into the flank, 30 bp, far below 500)."""
    p, rng = prophage, prophage["rng"]
    excised = p["hl"] + p["core"] + p["hr"]
    reads = circle_reads(p["el"], 8, rng)
    reads.update(slices(p["ref"], 40, rng, prefix="int"))
    reads.update(slices(excised, 20, rng, prefix="exc"))
    t = _tester(tmp_path, reads, p["fa"])
    el = element("DEL", "host", p["s"], p["e"], None, p["fa"], t.reach)
    assert el[0] == p["el"] and el[3] == "DEL" and el[1] + el[0] + el[2] in p["ref"]
    res = t.test(el[0], "host", el[1], el[2], el[3])
    assert res.status == "circular" and res.reads == 8 and res.other == 0
    assert all(x.startswith("circ") for x in res.examples)
    # the same host without any circle read: nothing crosses
    t0 = _tester(tmp_path, {k: v for k, v in reads.items() if not k.startswith("circ")}, p["fa"], "pool0")
    assert t0.test(el[0], "host").status == "none"


def test_an_inserted_element_that_circulates(tmp_path, prophage):
    """An insertion's circle reads never map to the host: only the pool has them. The carrier haplotype (host flank +
    insert + host flank) does not carry END -> START, so the test runs; one circle read is below min support."""
    p, rng = prophage, prophage["rng"]
    ins = rseq(6000, rng)
    pos = 10000                                        # the base before the insertion
    carrier = p["ref"][:pos] + ins + p["ref"][pos:]
    reads = slices(carrier, 30, rng, prefix="car")
    reads.update(circle_reads(ins, 5, rng))
    t = _tester(tmp_path, reads, p["fa"])
    el = element("INS", "host", pos, pos, ins, p["fa"], t.reach)
    assert el[1] == p["ref"][max(0, pos - t.reach):pos] and el[2] == p["ref"][pos:pos + t.reach]
    res = t.test(*el[:1], "host", *el[1:])
    assert res.status == "circular" and res.reads == 5
    one = {k: v for k, v in reads.items() if k != "circ1" and not (k.startswith("circ") and k != "circ0")}
    assert _tester(tmp_path, one, p["fa"], "pool1").test(el[0], "host", el[1], el[2]).status == "below_support"


def test_a_relocated_piece_and_a_tandem_copy_with_flank_are_not_circle_reads(tmp_path, prophage):
    """Reads that carry END -> START but leave the circle inside the probe: a piece of the element's end placed before
    its start (94_C 894280, the reason for the conservative DUP rule), and a tandem copy in a chromosome whose flank a
    read longer than the element reaches. They are CIRC_OTHER, never circle evidence."""
    p, rng = prophage, prophage["rng"]
    el = p["el"]
    reads = {}
    for i in range(4):                                  # [host flank][last 900 bp of the element][its start]
        reads[f"reloc{i}"] = noisy(p["hl"][-1500:] + el[-900:] + el[:2000], rng)
    small = rseq(1500, rng)                             # a 1.5 kb element in tandem: hl X X hr
    for i in range(4):
        reads[f"tand{i}"] = noisy(p["hl"][-800:] + small + small + p["hr"][:800], rng)
    t = _tester(tmp_path, reads, p["fa"])
    res = t.test(el, "host")
    assert res.status == "none" and res.other == 4
    res2 = t.test(small, "host")
    assert res2.status == "none" and res2.other == 4


def test_a_small_circle_is_read_around_several_times(tmp_path, prophage):
    """A circle shorter than the reads (an IS circle, 800 bp): reads wrap around it several times and still align
    end to end to the probe, which repeats the element."""
    p, rng = prophage, prophage["rng"]
    small = rseq(800, rng)
    reads = circle_reads(small, 6, rng, rl=(3000, 7000))
    reads.update(slices(p["ref"], 10, rng))
    t = _tester(tmp_path, reads, p["fa"])
    res = t.test(small, "host")
    assert res.status == "circular" and res.reads == 6


def test_junctions_the_reference_or_the_allele_already_carries(tmp_path):
    """A unit of a tandem array in the host (its deletion's END -> START is the array itself) and a dimer insert
    (X X: its circular junction is the middle of the insert) carry END -> START in the record's OWN molecule. With
    reads long enough to OUTRUN the shared window the junction is testable (a wrapping or departing read would
    decide) and the host's reads are linear-explained: status none, no false CIRCULAR. When no pool read can outrun
    the window (min arm + anchor + overhang > the longest read), reads cannot tell a circle: reference_junction
    (M70 narrowed the gate to exactly that case). Without the record's coordinates a host junction gates as
    before."""
    rng = random.Random(11)
    unit = rseq(1200, rng)
    host = rseq(15000, rng) + unit * 4 + rseq(15000, rng)
    fa = fasta(tmp_path, "arr", host)
    reads = slices(host, 30, rng)                       # reads to 6 kb: they outrun the 4.8 kb array
    t = _tester(tmp_path, reads, fa)
    s = 15000 + 1200 + 1                                # the second unit
    el = element("DEL", "arr", s, s + 1199, None, fa, t.reach)
    res = t.test(el[0], "arr", el[1], el[2], el[3], region=(s, s + 1199))
    assert res.status == "none" and res.reads == 0, res
    x = rseq(2000, rng)
    el2 = element("INS", "arr", 5000, 5000, x + x, fa, t.reach)
    assert t.test(el2[0], "arr", el2[1], el2[2], el2[3], region=(5000, 5000)).status == "none"
    # reads of 2.2 kb cannot escape the array's shared window: untestable, no count printed
    short = _tester(tmp_path, {k: v[:2200] for k, v in reads.items()}, fa, "poolshort")
    res3 = short.test(el[0], "arr", el[1], el[2], el[3], region=(s, s + 1199))
    assert res3.status == "reference_junction" and "CIRC_READS" not in ";".join(res3.info())
    # no region: a junction the host carries gates the test as before
    assert t.test(el[0], "arr").status == "reference_junction"


def test_reads_below_the_identity_bar_do_not_count(tmp_path, prophage):
    """A relative's circle at 3 % divergence is another sequence."""
    p, rng = prophage, prophage["rng"]
    reads = {k: noisy(v, rng, rate=0.03) for k, v in circle_reads(p["el"], 6, rng).items()}
    t = _tester(tmp_path, reads, p["fa"])
    assert t.test(p["el"], "host").status == "none"


def test_annotate_vcf_adds_the_fields_once(tmp_path, prophage):
    """finddel circle on a finished VCF: the DEL's element from the reference, the INS's from its ALT, LOWER_BOUND and
    BND untouched; run twice, the fields are not repeated."""
    p, rng = prophage, prophage["rng"]
    ins = rseq(5000, rng)
    reads = circle_reads(p["el"], 4, rng)
    reads.update(circle_reads(ins, 3, rng, prefix="icirc"))
    reads.update(slices(p["ref"], 20, rng))
    t = _tester(tmp_path, reads, p["fa"])
    anchor = p["ref"][9999]
    v = tmp_path / "in.vcf"
    v.write_text("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                 f"host\t{p['s'] - 1}\tdel1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END={p['e']};SVLEN=-{p['e'] - p['s'] + 1}\tGT\t./.\n"
                 f"host\t10000\tins1\t{anchor}\t{anchor + ins}\t.\tPASS\tSVTYPE=INS;END=10000;SVLEN=5000\tGT\t./.\n"
                 f"host\t12000\tlb1\tN\t<INS>\t.\tLOWER_BOUND\tSVTYPE=INS;END=12000;SVLEN=3000;LOWER_BOUND\tGT\t./.\n"
                 f"host\t13000\tbnd1\tN\tN.\t.\tPASS\tSVTYPE=BND;ONE_SIDED=R\tGT\t./.\n")
    out = str(tmp_path / "out.vcf")
    assert annotate_vcf(str(v), out, t) == {"circular": 2}
    annotate_vcf(out, out, t)
    txt = open(out).read()
    assert txt.count("##INFO=<ID=CIRCULAR,") == 1
    recs = {l.split("\t")[2]: l.split("\t")[7] for l in txt.splitlines() if not l.startswith("#")}
    assert "CIRCULAR;CIRC_STATUS=circular;CIRC_READS=4;CIRC_OTHER=0" in recs["del1"]
    assert "CIRC_READS=3" in recs["ins1"] and recs["ins1"].count("CIRC_STATUS") == 1
    assert "CIRC" not in recs["lb1"] and "CIRC" not in recs["bnd1"]


def test_finddel_vcf_tests_only_with_a_pool(tmp_path, prophage):
    """`finddel vcf` runs the circle test on every complete record when a pool is given, and without one writes
    exactly what it wrote before: no CIRC header line, no field."""
    import pandas as pd
    from finddel.vcf_out import write_vcf
    p, rng = prophage, prophage["rng"]
    ref = tmp_path / "host.fa"
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max", "status"]
    tab = tmp_path / "t.tsv"
    pd.DataFrame([["host", p["s"], p["e"], "BIG_CIGAR_DEL", p["e"] - p["s"] + 1, 0, 3, 3, 3, 0, 0.999, 0.999, 1.0, ""]],
                 columns=cols).to_csv(tab, sep="\t", index=False)
    plain, circ = tmp_path / "plain.vcf", tmp_path / "circ.vcf"
    assert write_vcf(str(tab), str(ref), str(plain)) == 1
    assert "CIRC" not in plain.read_text()
    reads = circle_reads(p["el"], 3, rng)
    reads.update(slices(p["ref"], 10, rng))
    assert write_vcf(str(tab), str(ref), str(circ), circle=_tester(tmp_path, reads, p["fa"])) == 1
    txt = circ.read_text()
    assert txt.count("##INFO=<ID=CIRC") == 8
    rec = [l for l in txt.splitlines() if not l.startswith("#")][0].split("\t")
    assert "CIRCULAR;CIRC_STATUS=circular;CIRC_READS=3;CIRC_OTHER=0" in rec[7]
    assert [l for l in plain.read_text().splitlines() if not l.startswith("#")][0].split("\t")[7] == rec[7].split(";CIRCULAR")[0]


def test_candidate_pool_gives_the_full_pools_answer(tmp_path, prophage):
    """finddel circle --reads (run2, whose pools were deleted): the records' junction cores are the index and the
    sample's reads the queries; the pool of candidates answers exactly as the pool of every read."""
    from finddel.circle import candidate_pool
    p, rng = prophage, prophage["rng"]
    reads = circle_reads(p["el"], 4, rng)
    reads.update(slices(p["ref"], 40, rng))
    reads.update({f"far{i}": rseq(3000, rng) for i in range(20)})      # reads of other genomes
    fq = tmp_path / "reads.fq"
    fq.write_text("".join(f"@{k}\n{v}\n+\n{'~' * len(v)}\n" for k, v in reads.items()))
    v = tmp_path / "in.vcf"
    v.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                 f"host\t{p['s'] - 1}\tdel1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END={p['e']};SVLEN=-{p['e'] - p['s'] + 1}\tGT\t./.\n")
    pool, n_cores, n_cand = candidate_pool([str(v)], p["fa"], str(fq), str(tmp_path / "cand"), threads=2)
    assert n_cores == 1 and 4 <= n_cand < len(reads)
    full = str(tmp_path / "full.vcf"); cand = str(tmp_path / "cand.vcf")
    annotate_vcf(str(v), full, _tester(tmp_path, reads, p["fa"]))
    annotate_vcf(str(v), cand, CircleTester(pool, p["fa"], min_support=2))
    rec = lambda f: [l for l in open(f) if not l.startswith("#")][0].split("\t")[7]
    assert rec(full) == rec(cand) and "CIRC_READS=4" in rec(cand)


def test_a_read_counts_for_the_copy_it_fits_best(tmp_path, prophage):
    """Two copies of an IS family 0.5 % apart, only X circulating: X's circle reads pass the 0.99 bar on Y's circle
    too, and flagged Y before (stress_circle: 28 IS records of non-circulating copies, 2026-09-25). Tested together,
    each read counts for the copy it fits with the fewest errors; two IDENTICAL copies tie and share the reads."""
    p, rng = prophage, prophage["rng"]
    x = rseq(1400, rng)
    y = "".join(rng.choice("ACGT".replace(b, "")) if i % 200 == 50 else b for i, b in enumerate(x))     # 0.5 % apart
    reads = circle_reads(x, 6, rng, rl=(3000, 6000))
    reads.update(slices(p["ref"], 10, rng))
    t = _tester(tmp_path, reads, p["fa"])
    assert t.test(y, "host").status == "circular"                      # alone, Y takes X's reads
    res = t.test_many([("x", x, "host", "", ""), ("y", y, "host", "", "")])
    assert res["x"].status == "circular" and res["x"].reads == 6
    assert res["y"].status == "none" and res["y"].reads == 0
    res2 = t.test_many([("x", x, "host", "", ""), ("x2", x, "host", "", "")])
    assert res2["x"].reads == res2["x2"].reads == 6                     # identical copies: no read can tell them apart


def test_worker_processes_give_the_same_answer(tmp_path, prophage):
    """--threads: the probes are aligned in forked workers that receive their reads' sequences from the parent (a
    worker never opens the pool FASTA: 5.2 GB and 76 s per worker on a 14.6 M-read pool, the OOM kills of the batch
    smoke test 2026-11-05); the best-fit merge does not depend on the order, so the answer is the sequential one."""
    p, rng = prophage, prophage["rng"]
    small = rseq(1400, rng)
    near = "".join(rng.choice("ACGT".replace(b, "")) if i % 200 == 50 else b for i, b in enumerate(small))
    reads = circle_reads(p["el"], 5, rng)
    reads.update(circle_reads(small, 4, rng, rl=(3000, 6000), prefix="is"))
    reads.update(slices(p["ref"], 20, rng))
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    items = [("del", p["el"], "host", "", ""), ("x", small, "host", "", ""), ("y", near, "host", "", "")]
    seq_ = CircleTester(pool, p["fa"], threads=1).test_many(items)
    par = CircleTester(pool, p["fa"], threads=3).test_many(items)
    assert {k: (r.status, r.reads, r.other, r.examples) for k, r in seq_.items()} == \
           {k: (r.status, r.reads, r.other, r.examples) for k, r in par.items()}
    assert par["del"].reads == 5 and par["x"].reads == 4 and par["y"].reads == 0


_REAL_WORKER_FITS = None


def _dies_on_the_first_probe(i):
    if i == 0:
        import os
        os._exit(137)                 # what the OOM killer's SIGKILL looks like from the parent
    return _REAL_WORKER_FITS(i)


def test_a_dead_worker_fails_the_circle_test_instead_of_hanging(tmp_path, prophage, monkeypatch):
    """A worker killed under the job's memory limit (the batch smoke test: five OOM kills, then multiprocessing.Pool
    waited 8 h for results that never came) must end the stage with the cause named, not hang."""
    import finddel.circle as circle
    p, rng = prophage, prophage["rng"]
    small = rseq(1400, rng)
    reads = circle_reads(p["el"], 5, rng)
    reads.update(circle_reads(small, 4, rng, rl=(3000, 6000), prefix="is"))
    reads.update(slices(p["ref"], 20, rng))
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    items = [("del", p["el"], "host", "", ""), ("x", small, "host", "", "")]
    global _REAL_WORKER_FITS
    _REAL_WORKER_FITS = circle._worker_fits
    monkeypatch.setattr(circle, "_worker_fits", _dies_on_the_first_probe)   # module level: the executor pickles it
    with pytest.raises(RuntimeError, match="worker process died"):
        CircleTester(pool, p["fa"], threads=2).test_many(items)
    assert not circle._JOB                # the shared job state is cleared on failure as on success


def test_host_reads_through_a_partial_copy_of_the_start_are_not_circle_reads(tmp_path):
    """M58 (run2 cow_bioreactor_2 90_C: the flank after END repeats the element's first 1.8 kb at 0.994): the host
    flank after END begins with a copy of the element's first 800 bp (0.2 % diverged) that goes on resembling it at
    12 % for another 300 bp, so the host's alignment of the junction core is one chain at 0.986 and the junction is
    not `reference_junction`; a host read that
    crosses END and ends inside the good copy aligns end to end on the circle's probe. The integrated form contains it
    end to end as well: it proves no circle (CIRC_LINEAR). A read of a real circle runs on into the element's start far
    beyond the copy and still counts."""
    rng = random.Random(21)
    hl, hr, core, body = rseq(20000, rng), rseq(20000, rng), rseq(25, rng), rseq(8000, rng)
    el = core + body
    pc = noisy(el[:800], rng, rate=0.002) + noisy(el[800:1100], rng, rate=0.12)
    ref = hl + el + pc + core + hr
    s_, e_ = len(hl) + 1, len(hl) + len(el)
    fa = fasta(tmp_path, "host", ref)
    reads = {}
    for i in range(6):                                   # host reads ending 550-800 bp past END, inside the copy
        L, end = rng.randint(2500, 5000), e_ + rng.randint(550, 800)
        r = noisy(ref[end - L:end], rng)
        reads[f"host{i}"] = rc(r) if i % 2 else r
    t = _tester(tmp_path, reads, fa)
    el4 = element("DEL", "host", s_, e_, None, fa, t.reach)
    res = t.test(el4[0], "host", el4[1], el4[2], el4[3])
    assert res.status == "none" and res.reads == 0 and res.linear == 6
    assert t.test(el4[0], "host").status == "circular"         # without the integrated form: the old false circle
    for i in range(4):                                   # reads of a real circle, >= 2.5 kb into the start
        L = rng.randint(5000, 6500)
        st = len(el) - (L - rng.randint(2500, 3500))
        r = noisy((el * 2)[st:st + L], rng)
        reads[f"circ{i}"] = rc(r) if i % 2 else r
    t2 = _tester(tmp_path, reads, fa, "pool2")
    res2 = t2.test(el4[0], "host", el4[1], el4[2], el4[3])
    assert res2.status == "circular" and res2.reads == 4 and res2.linear == 6
    assert "CIRC_LINEAR=6" in ";".join(res2.info())


def test_a_dup_record_carries_its_own_junction(tmp_path, prophage):
    """A tandem duplication hl S S hr is END -> START by definition: its reads inside the two copies are circle-shaped
    and prove nothing (run2: six DUP records flagged CIRCULAR). reference_junction, like a dimer insert."""
    p, rng = prophage, prophage["rng"]
    dup = p["hl"] + p["el"] + p["el"] + p["hr"]
    reads = slices(dup, 30, rng)
    t = _tester(tmp_path, reads, p["fa"])
    el = element("DUP", "host", p["s"], p["e"], None, p["fa"], t.reach)
    assert t.test(el[0], "host", el[1], el[2], el[3]).status == "reference_junction"


def test_reads_inside_a_dimer_of_another_genome_are_not_circle_reads(tmp_path, prophage):
    """run2 cow_bioreactor_1 270_C / 22_C: an IS that sits as a head-to-tail dimer [X][15 bp][X] in another genome.
    Reads inside the dimer cross X's END -> START and align end to end on the circle; reads that run from the dimer
    into that genome's flank leave the circle (CIRC_OTHER) and are linear molecules that contain the inside reads end
    to end: nothing is left as circle evidence. Reads of a real circle of X, longer than the dimer, still count."""
    p, rng = prophage, prophage["rng"]
    x = rseq(2000, rng)
    g = rseq(8000, rng) + noisy(x, rng) + rseq(15, rng) + noisy(x, rng) + rseq(8000, rng)
    d0, d1 = 8000, 8000 + 4015                            # the dimer in g
    reads = {}
    for i in range(8):                                    # inside the dimer, across X's end -> start
        L = rng.randint(1800, 3200)
        st = rng.randint(max(d0, 10000 - L + 600), min(d1 - L, 10015 - 600))
        r = noisy(g[st:st + L], rng); reads[f"in{i}"] = rc(r) if i % 2 else r
    for i in range(6):                                    # the whole dimer and 1 kb of flank on both sides
        r = noisy(g[d0 - 1000 - i * 10:d1 + 1000 + i * 10], rng); reads[f"out{i}"] = rc(r) if i % 2 else r
    reads.update(slices(p["ref"], 10, rng))
    t = _tester(tmp_path, reads, p["fa"])
    res = t.test(x, "host")
    assert res.status == "none" and res.other == 6 and res.linear == 8
    reads.update(circle_reads(x, 4, rng, rl=(6500, 8000)))   # a real circle: reads wrap more than a dimer holds
    res2 = _tester(tmp_path, reads, p["fa"], "pool2").test(x, "host")
    assert res2.status == "circular" and res2.reads == 4


def test_one_read_that_leaves_explains_no_circle_read(tmp_path, prophage):
    """run2 cow_bioreactor_1 636_C (a 55 kb phage circle, 1,856 circle reads): 5 reads cross the junction and leave
    the circle at 5 different places, one read each (chimeras, stray reads). A linear molecule is claimed on >= min
    support reads that leave at one base of the element; one read that leaves claims none, and before this rule the
    5 reads had taken 1,857 of the 1,858 circle reads as CIRC_LINEAR."""
    p, rng = prophage, prophage["rng"]
    el = p["el"]
    reads = circle_reads(el, 10, rng, rl=(2000, 4000))
    reads["chim"] = noisy(el[-6000:] + el[:1500], rng) + rseq(2000, rng)        # 7.5 kb of circle, then foreign
    reads.update(slices(p["ref"], 10, rng))
    res = _tester(tmp_path, reads, p["fa"]).test(el, "host")
    assert res.status == "circular" and res.other == 1 and res.linear == 0 and res.reads == 10, res


def test_a_molecule_seen_through_reads_ends_where_its_reads_end(tmp_path, prophage):
    """Two reads leave at one base: a linear molecule, but it is known only as far as those reads go. A circle read
    that runs on past the molecule reads' end is not contained in them (an overhang at a molecule's end is no
    containment: a read ends where the read ends, not where the molecule does), one that lies inside them is."""
    p, rng = prophage, prophage["rng"]
    el, foreign = p["el"], rseq(2000, rng)
    reads = {f"mol{i}": noisy(foreign + el[-4000:] + el[:800 + 20 * i], rng) for i in range(2)}   # leave at one base, stop 800 bp past END
    inside = {f"in{i}": noisy(el[-3000 + 200 * i:] + el[:700], rng) for i in range(3)}      # within the molecule reads
    past = {f"past{i}": noisy(el[-2000:] + el[:3000 + 300 * i], rng) for i in range(4)}    # 3 kb past END: beyond them
    reads.update(inside); reads.update(past); reads.update(slices(p["ref"], 10, rng))
    res = _tester(tmp_path, reads, p["fa"]).test(el, "host")
    assert res.other == 2 and res.linear == 3 and res.reads == 4 and res.status == "circular", res


def test_a_dimer_is_seen_by_reads_that_leave_it_at_either_end(tmp_path, prophage):
    """stress_circle s2 970550: an IS that sits as a dimer in a foreign genome and does not circulate, 6 reads inside
    the dimer, one read leaving it at each end (both at base 0 of the element, one to the left, one to the right). The
    two reads show one molecule: its whole copies break off the circle at the element's boundary at both ends."""
    p, rng = prophage, prophage["rng"]
    x = rseq(2000, rng)
    g = rseq(8000, rng) + noisy(x, rng) + noisy(x, rng) + rseq(8000, rng)
    d0, d1 = 8000, 12000
    reads = {}
    for i in range(6):                                    # inside the dimer, across X's end -> start
        L = rng.randint(1800, 3200)
        st = rng.randint(max(d0, 10000 - L + 600), min(d1 - L, 10000 - 600))
        r = noisy(g[st:st + L], rng); reads[f"in{i}"] = rc(r) if i % 2 else r
    reads["left"] = noisy(g[d0 - 1000:d0 + 3500], rng)     # leaves at the dimer's start, to the left
    reads["right"] = rc(noisy(g[d0 + 500:d1 + 1000], rng)) # leaves at its end, to the right
    reads.update(slices(p["ref"], 10, rng))
    res = _tester(tmp_path, reads, p["fa"]).test(x, "host")
    assert res.status == "none" and res.other == 2 and res.linear == 6, res


def test_a_read_stays_with_the_element_that_explains_more_of_it(tmp_path, prophage):
    """M69: the best-fit merge compared ABSOLUTE errors, so an internally deleted sister copy - whose 3 kb probe
    window around the SHARED junction holds fewer of a read's errors than the full element's 6 kb end-to-end
    alignment - stole the full element's circle reads and booked them as its own leaving reads. The molecule that
    explains MORE of the read is the read's molecule; errors break ties between equal explanations, so identical
    copies still share their reads (test_a_read_counts_for_the_copy_it_fits_best)."""
    p, rng = prophage, prophage["rng"]
    s = rseq(8000, rng)
    t_ = s[:1500] + s[-1500:]                 # sister with the interior deleted: the same END -> START context
    reads = {}
    for i in range(6):                        # circle reads of s, 3 kb on each side of the junction, 0.4 % errors
        r = noisy(s[-3000:] + s[:3000], rng, rate=0.004)
        reads[f"circ{i}"] = rc(r) if i % 2 else r
    reads.update(slices(p["ref"], 10, rng))
    t = _tester(tmp_path, reads, p["fa"])
    res = t.test_many([("s", s, "host", "", ""), ("t", t_, "host", "", "")])
    assert res["s"].status == "circular" and res["s"].reads == 6, (res["s"], res["t"])
    assert res["t"].reads == 0 and res["t"].other == 0, res["t"]


def test_a_deletion_flanked_by_direct_repeats_is_testable(tmp_path):
    """M70 (infant_3 12_C, the resistance island between two identical 1,150 bp direct repeats): the deleted
    interval S = DR + body, so the host carries S's END -> START (body_end -> DR) at the record's OWN locus and the
    old gate declared the junction untestable (reference_junction). The sharing lies inside the record's integrated
    form, which M58's containment already judges read by read: the junction is testable whenever a pool read can
    OUTRUN the shared window. Host reads through the DR are linear-explained; reads of the excised circle run past
    the DR into the body's start and count."""
    rng = random.Random(31)
    dr, body = rseq(800, rng), rseq(9000, rng)
    hl, hr = rseq(15000, rng), rseq(15000, rng)
    host = hl + dr + body + dr + hr
    fa = fasta(tmp_path, "isl", host)
    s_, e_ = len(hl) + 1, len(hl) + len(dr) + len(body)   # the interval [DR1, body_end]: one DR copy stays
    el_seq = dr + body
    reads = {}
    for i in range(5):                        # circle reads: 2.5 kb on each side of END -> START (past the DR)
        r = noisy(el_seq[-2500:] + el_seq[:2500], rng)
        reads[f"circ{i}"] = rc(r) if i % 2 else r
    reads.update(slices(host, 30, rng))
    t = _tester(tmp_path, reads, fa)
    el = element("DEL", "isl", s_, e_, None, fa, t.reach)
    res = t.test(el[0], "isl", el[1], el[2], el[3], region=(s_, e_))
    assert res.status == "circular" and res.reads == 5, res


def test_wrapping_reads_are_counted_apart(tmp_path, prophage):
    """A fragment of a MONOMER circle is never longer than the element, so a circle read whose alignment spans more
    than one element length must come from a multimer (a dimer plasmid, a rolling-circle product, a tandem array no
    read escapes): CIRC_WRAPPED says how many of the CIRC_READS are of that kind."""
    p, rng = prophage, prophage["rng"]
    small = rseq(800, rng)
    reads = circle_reads(small, 6, rng, rl=(3000, 7000))  # every read wraps the 800 bp circle several times
    reads.update(slices(p["ref"], 10, rng))
    t = _tester(tmp_path, reads, p["fa"])
    res = t.test(small, "host")
    assert res.status == "circular" and res.reads == 6 and res.wrapped == 6
    assert "CIRC_WRAPPED=6" in ";".join(res.info())
    big = circle_reads(p["el"], 4, rng)                   # reads shorter than the 8 kb element: monomer-consistent
    big.update(slices(p["ref"], 10, rng))
    res2 = _tester(tmp_path, big, p["fa"], "pool2").test(p["el"], "host")
    assert res2.reads == 4 and res2.wrapped == 0


def test_a_junction_carried_by_another_contig_is_annotated(tmp_path, prophage):
    """M71 (run2 2026-09-25: 5 of 40 CIRCULAR junctions sat in another chromosome, found only by the manual
    assembly check): the probed elements' cores are indexed and the reference's OTHER contigs stream through them;
    a contig that carries an element's END -> START contiguously is named in CIRC_ASM (contig:pos). Information
    only - an assembled circular contig of the free circle carries the junction too (636_C), so the status does
    not move."""
    p, rng = prophage, prophage["rng"]
    other = rseq(5000, rng) + p["el"] + p["el"] + rseq(5000, rng)      # a dimer of the element in another genome
    two = tmp_path / "two.fa"
    two.write_text(f">host\n{p['ref']}\n>g2\n{other}\n")
    pysam.faidx(str(two))
    fa2 = pysam.FastaFile(str(two))
    reads = circle_reads(p["el"], 4, rng)
    reads.update(slices(p["ref"], 10, rng))
    t = _tester(tmp_path, reads, fa2)
    el = element("DEL", "host", p["s"], p["e"], None, fa2, t.reach)
    res = t.test(el[0], "host", el[1], el[2], el[3], region=(p["s"], p["e"]))
    assert res.status == "circular" and res.reads == 4, res
    assert res.asm and res.asm[0].startswith("g2:"), res.asm
    assert any(x.startswith("CIRC_ASM=g2:") for x in res.info())
