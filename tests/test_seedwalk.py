"""Seed-extension assembly (finddel/seedwalk.py, 2026-11-15): a seed (a spacer, a gene, a read) -> its reads -> the
element they belong to, walked by `extend_insertion` from a seed read cut in two."""
import random

import pysam

from finddel.extend import revcomp
from finddel.pool import ReadPool
from finddel.seedwalk import Seed, low_complexity, run, write_outputs


def _seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _circle_reads(circle, n, rng, tag, lo=6000, hi=10000):
    """n reads of a circular molecule (they cross its origin), both strands."""
    L, out = len(circle), {}
    for i in range(n):
        ln, st = rng.randint(lo, hi), rng.randrange(L)
        r = (circle * 3)[st:st + ln]
        out[f"{tag}{i}"] = r if i % 2 else revcomp(r)
    return out


def _tile(seq, tag, step=700, length=8000, rng=None):
    out = {}
    for k, st in enumerate(range(0, max(1, len(seq) - 2000), step)):
        r = seq[st:st + length]
        out[f"{tag}{k}"] = r if k % 2 else revcomp(r)
    return out


def _decoys(rng, n=40):
    return {f"decoy{i}": _seq(rng, rng.randint(6000, 10000)) for i in range(n)}


def _same_circle(a, b):
    return len(a) == len(b) and (a in b + b or revcomp(a) in b + b)


def _ref(tmp_path, contigs):
    fa = tmp_path / "ref.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in contigs.items()))
    pysam.faidx(str(fa))
    return str(fa)


def test_a_low_complexity_seed_names_no_place():
    assert low_complexity("CA" * 16) == 2 and low_complexity("GAG" * 11) == 3 and low_complexity("A" * 30) == 1
    assert low_complexity("CACACACACATACACACACACACACACACA") == 2          # one read error does not hide the repeat
    rng = random.Random(1)
    assert not any(low_complexity(_seq(rng, 32)) for _ in range(2000))


def test_three_spacers_of_one_genome_on_one_circle_are_one_walk(tmp_path):
    """A 30 kb circular element, three spacers of one host on it, one unrelated low-complexity "spacer" and one
    spacer nothing carries: ONE walk closes the circle to exactly one turn, the other spacers' reads are absorbed by
    it, and the microsatellite seed is neither searched nor walked."""
    rng = random.Random(101)
    circle = _seq(rng, 30000)
    reads = {**_circle_reads(circle, 70, rng, "c"), **_decoys(rng)}
    reads["micro"] = _seq(rng, 3000) + "CA" * 40 + _seq(rng, 3000)
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    seeds = [Seed("sp1", circle[5000:5032], "hostA"), Seed("sp2", revcomp(circle[15000:15034]), "hostA"),
             Seed("sp3", circle[26000:26030], "hostA"), Seed("ca", "CA" * 16, "hostB"), Seed("none", _seq(rng, 32), "hostB")]
    res = run(seeds, pool, str(tmp_path / "work"))
    assert res.stats["walks"] == 1 and len(res.elements) == 1, res.stats
    el = res.elements[0]
    assert el.topology == "circular" and _same_circle(el.seq, circle), (el.topology, len(el.seq), el.stop_l, el.stop_r)
    assert el.seeds == {"sp1", "sp2", "sp3"} and el.min_depth >= 2 and el.circ_status == "circular", (el.seeds, el.circ_status)
    assert res.seed_status["ca"][0] == "low_complexity" and res.seed_status["none"][0] == "no_reads"
    assert all(res.seed_status[s][0] == "element" for s in ("sp1", "sp2", "sp3"))
    assert "micro" not in res.read_hits
    write_outputs(res, str(tmp_path / "out"), pool)
    tab = (tmp_path / "out.elements.tsv").read_text().splitlines()
    assert len(tab) == 2 and "hostA:3" in tab[1] and "circular" in tab[1]
    assert (tmp_path / "out.elements.fa").read_text().startswith(">el0001 length=30000 topology=circular")


def test_a_seed_crossed_by_one_read_is_not_walked(tmp_path):
    """Most protospacer reads of a metagenome are single reads of rare elements (hotspring_1: 155 of 557 walks grew):
    the depth at the seed is asked before any walk; below min support the read is reported, not extended."""
    rng = random.Random(102)
    lone = _seq(rng, 9000)
    pool = ReadPool.from_dict({"lone": lone, **_decoys(rng)}, str(tmp_path / "pool"))
    res = run([Seed("sp", lone[4000:4032])], pool, str(tmp_path / "work"))
    assert res.stats["walks"] == 0 and not res.elements
    assert res.read_status["lone"][0] == "low_depth" and res.seed_status["sp"][0] == "low_depth" and "lone" in res.fragments


def test_an_element_present_as_circle_and_integrated_gives_both_forms(tmp_path):
    """host = hl O body O hr and free circles O body: whichever way the walk takes the fork at the att core, the
    element is the circle (one turn, O + body) and its integrated form carries both host flanks."""
    rng = random.Random(103)
    hl, hr, body, core = _seq(rng, 30000), _seq(rng, 30000), _seq(rng, 18000), _seq(rng, 14)
    host = hl + core + body + core + hr
    reads = {**_circle_reads(core + body, 50, rng, "c"), **_tile(host, "h"), **_decoys(rng)}
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    res = run([Seed("sp", body[9000:9032])], pool, str(tmp_path / "work"))
    assert len(res.elements) == 1
    el = res.elements[0]
    assert el.topology == "circular" and _same_circle(el.seq, core + body), (el.topology, len(el.seq), el.note)
    integ = [f for f in el.forms if f[1] == "integrated"]
    assert integ, ([(j.pos, j.side, j.kind, len(j.reads)) for j in el.junctions], el.note)
    seq = integ[0][2]
    seq = seq if hl[-3000:] in seq else revcomp(seq)
    assert hl[-3000:] in seq and hr[:3000] in seq and body in seq, integ[0][3]
    assert seq.index(hl[-3000:]) < seq.index(body) < seq.index(hr[:3000])


def test_a_walk_on_an_integrated_element_stops_where_it_arrives_in_the_assembly(tmp_path):
    """An element every cell carries integrated, the assembly holds the site without it: the walks do not run to
    the budget, they stop where their tips arrive in the chromosome, and the element is the walk between."""
    rng = random.Random(104)
    hl, hr, body = _seq(rng, 40000), _seq(rng, 40000), _seq(rng, 15000)
    host = hl + body + hr
    pool = ReadPool.from_dict({**_tile(host, "h"), **_decoys(rng)}, str(tmp_path / "pool"))
    ref = _ref(tmp_path, {"chrom": hl + hr})
    res = run([Seed("sp", body[7000:7032])], pool, str(tmp_path / "work"), ref_fasta=ref, max_len=60000)
    assert len(res.elements) == 1
    el = res.elements[0]
    assert el.topology == "linear" and el.stop_r.startswith("enters_reference@chrom:") and el.stop_l.startswith("enters_reference@chrom:"), (el.stop_l, el.stop_r)
    assert abs(len(el.seq) - len(body)) <= 20 and (body[100:-100] in el.seq or revcomp(body[100:-100]) in el.seq), len(el.seq)
    assert el.boundary == "ends"
    pos = sorted(int(s.split(":")[1].split("(")[0].rstrip("~")) for s in (el.stop_l, el.stop_r))
    assert abs(pos[0] - 40000) <= 20 and abs(pos[1] - 40001) <= 20, pos


def test_seeds_the_assembly_holds_are_not_walked(tmp_path):
    """Extend only the seeds no contig holds (shuai 2026-11-15). A spacer on a circular contig within the budget: the
    contig is the element. On a chromosome: the InDel record that covers it, else unresolved. No read is scanned for
    them. A spacer on reads only is walked."""
    rng = random.Random(105)
    phage, chrom, circle = _seq(rng, 20000), _seq(rng, 90000), _seq(rng, 25000)
    ref = _ref(tmp_path, {"s1_7_C": phage, "s1_1_L": chrom})
    vcf = tmp_path / "g.vcf"
    prophage = _seq(rng, 9000)                     # an element some cells carry and the reference lacks: an INS record
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   "s1_1_L\t20000\tDEL_1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=45000;SVLEN=-25000\n"
                   f"s1_1_L\t80000\tINS_2\t{chrom[79999]}\t{chrom[79999]}{prophage}\t.\tPASS\tSVTYPE=INS;END=80000;SVLEN=9000\n")
    reads = {**_circle_reads(circle, 60, rng, "c"), **_tile(phage, "p"), **_tile(chrom, "g"), **_decoys(rng)}
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    seeds = [Seed("on_phage", phage[3000:3032], "A"), Seed("in_record", chrom[30000:30030], "A"),
             Seed("in_chrom", revcomp(chrom[70000:70033]), "A"), Seed("new", circle[12000:12032], "A"),
             Seed("in_insert", revcomp(prophage[4000:4031]), "A")]
    other = tmp_path / "other_genome.vcf"          # another genome of the sample: its own record with the same id
    other.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                     f"s1_7_C\t500\tINS_2\tA\tA{_seq(rng, 3000)}\t.\tPASS\tSVTYPE=INS;END=500;SVLEN=3000\n")
    res = run(seeds, pool, str(tmp_path / "work"), ref_fasta=ref, vcfs=[str(vcf), str(other)], max_len=60000)
    by_seed = {next(iter(s.seeds)): s for s in res.sites}
    ins = by_seed["in_insert"]                     # the record's inserted sequence holds the seed: the record is the element
    assert ins.boundary == "record" and ins.records == ["INS_2"] and ins.insert == prophage and ins.hits == [("in_insert", 4001, 4031, "-")]
    assert res.seed_status["in_insert"] == ("in_record", "INS_2")
    assert by_seed["on_phage"].boundary == "contig" and by_seed["on_phage"].contig == "s1_7_C"
    assert by_seed["in_record"].boundary == "record" and by_seed["in_record"].records == ["DEL_1"]
    assert (by_seed["in_record"].element_start, by_seed["in_record"].element_end) == (20000, 45000)
    assert by_seed["in_chrom"].boundary == "unresolved" and by_seed["in_chrom"].start == 70001
    assert all(res.seed_status[s][0] == "in_reference" for s in ("on_phage", "in_record", "in_chrom"))
    assert not any(r.startswith(("p", "g")) for r in res.read_hits)        # their reads were never searched
    assert res.stats["walks"] == 1 and len(res.elements) == 1 and _same_circle(res.elements[0].seq, circle)


def test_a_walk_that_runs_into_a_finished_element_end_to_start_is_joined(tmp_path):
    """A 50 kb linear element walked from two seeds under a 30 kb budget: the first walk stops at the budget, the
    second runs into it; end to start they are one molecule and one element (no second row for the same element)."""
    rng = random.Random(106)
    lin = _seq(rng, 50000)
    pool = ReadPool.from_dict({**_tile(lin, "l", step=500), **_decoys(rng)}, str(tmp_path / "pool"))
    res = run([Seed("a", lin[8000:8032], "A"), Seed("b", lin[42000:42032], "A")], pool, str(tmp_path / "work"), max_len=30000)
    assert len(res.elements) == 1, [(e.id, len(e.seq), e.stop_l, e.stop_r, e.note) for e in res.elements]
    el = res.elements[0]
    assert el.topology == "linear" and len(el.seq) >= 49000 and (el.seq in lin or revcomp(el.seq) in lin), len(el.seq)
    assert el.seeds == {"a", "b"} and "joined" in el.note


def test_the_command_line_builds_the_pool_and_writes_the_tables(tmp_path):
    """`finddel seed-extend` end to end on an amplified library: the primer is found, cut when the pool is built
    (without the cut no read end overlaps another), and the circle closes."""
    import gzip
    from finddel.cli import main
    rng = random.Random(107)
    circle, primer = _seq(rng, 22000), "AAGCAGTGGTATCAACGCAGAGTACT"
    reads = {**_circle_reads(circle, 60, rng, "c"), **_decoys(rng, 20)}
    with gzip.open(tmp_path / "reads.fq.gz", "wt") as fh:
        for k, v in reads.items():
            v = primer + v + revcomp(primer)
            fh.write(f"@{k}\n{v}\n+\n{'I' * len(v)}\n")
    (tmp_path / "seeds.fa").write_text(f">sp1\n{circle[4000:4032]}\n>sp2\n{circle[14000:14031]}\n")
    (tmp_path / "groups.tsv").write_text("sp1\thostA\nsp2\thostA\n")
    out = str(tmp_path / "run" / "x")
    assert main(["seed-extend", "--seeds", str(tmp_path / "seeds.fa"), "--seed-groups", str(tmp_path / "groups.tsv"),
                 "--pool-fastq", str(tmp_path / "reads.fq.gz"), "-o", out, "--threads", "2"]) == 0
    rows = [l.split("\t") for l in open(out + ".elements.tsv").read().splitlines()]
    el = dict(zip(rows[0], rows[1]))
    assert len(rows) == 2 and el["topology"] == "circular" and abs(int(el["length"]) - 22000) <= 2 and el["seeds_per_group"] == "hostA:2", el
    run = dict(l.split("\t") for l in open(out + ".run.tsv").read().splitlines()[1:])
    assert run["end_trim"] == "30" and run["end_primer"] == primer and run["walks"] == "1"
    untrimmed = str(tmp_path / "run" / "y")
    assert main(["seed-extend", "--seeds", str(tmp_path / "seeds.fa"), "--pool-fastq", str(tmp_path / "reads.fq.gz"),
                 "--end-trim", "0", "-o", untrimmed, "--threads", "2"]) == 0
    assert len(open(untrimmed + ".elements.tsv").read().splitlines()) == 1 or "circular" not in open(untrimmed + ".elements.tsv").read()


def test_a_spacer_inside_an_array_is_not_its_target(tmp_path):
    """The reads of the host's array carry every spacer; with the CRISPR veto (`crispr.keep_protospacer`: the bases
    beside the copy recur within 150 nt) they are no seed reads, and the walk starts on the target only."""
    from finddel.crispr import hit_kind, keep_protospacer
    rng = random.Random(108)
    circle, repeat = _seq(rng, 20000), "GTTTCAATCCACGCGCCCACGCGGGGCGCGAC"
    spacers = [circle[3000:3034], circle[9000:9033], _seq(rng, 35), _seq(rng, 34)]
    array = repeat + "".join(sp + repeat for sp in spacers)
    host = _seq(rng, 15000) + array + _seq(rng, 15000)
    at = host.index(spacers[1])
    assert hit_kind(host, host.index(spacers[0]), host.index(spacers[0]) + 34) == "array"
    assert hit_kind(host, at, at + 33) == "array" and hit_kind(circle, 9000, 9033) == "protospacer"
    reads = {**_circle_reads(circle, 50, rng, "c"), **_tile(host, "h"), **_decoys(rng, 20)}
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    seeds = [Seed(f"sp{i}", s, "host") for i, s in enumerate(spacers)]
    res = run(seeds, pool, str(tmp_path / "work"), keep=keep_protospacer)
    assert not any(r.startswith("h") for r in res.read_hits)
    assert len(res.elements) == 1 and _same_circle(res.elements[0].seq, circle) and res.elements[0].seeds == {"sp0", "sp1"}
    assert res.seed_status["sp2"][0] == "no_reads"


def test_a_linear_contig_fragment_is_closed_from_its_ends_only_on_request(tmp_path):
    """The assembly holds 22 kb of a 30 kb circle as a linear contig. By default the spacer on it is reported as the
    contig (extend only what no contig holds); with close_contigs the contig's two ends are the seeds, the walks
    meet across the 8 kb the assembler lacks, and the element is the whole circle."""
    rng = random.Random(109)
    circle = _seq(rng, 30000)
    ref = _ref(tmp_path, {"s1_9_L": circle[:22000]})
    pool = ReadPool.from_dict({**_circle_reads(circle, 70, rng, "c"), **_decoys(rng)}, str(tmp_path / "pool"))
    seeds = [Seed("sp", circle[10000:10032])]
    res = run(seeds, pool, str(tmp_path / "w1"), ref_fasta=ref, max_len=60000)
    assert not res.elements and res.sites[0].boundary == "contig_fragment" and res.stats["walks"] == 0
    res = run(seeds, pool, str(tmp_path / "w2"), ref_fasta=ref, max_len=60000, close_contigs=True)
    assert len(res.elements) == 1 and res.elements[0].topology == "circular" and _same_circle(res.elements[0].seq, circle), \
        [(e.topology, len(e.seq), e.stop_l, e.stop_r) for e in res.elements]
    assert res.sites[0].boundary == "contig_closed:el0001" and res.elements[0].seeds == {"sp"}


def test_a_block_shared_with_another_genome_closes_only_when_reads_span_it(tmp_path):
    """The element carries a block that ONE other, much deeper genome carries too. A 3 kb block the reads span is
    walked through and the circle closes (a read with the element on both sides of the block proves it). Through a
    12 kb block no read spans the walks meet as well, and the sequence is right, but the reads cannot tell this circle
    from one linear molecule with two copies of the block (next test): the closure is reported as not proven."""
    for block_len, seed in ((3000, 110), (12000, 111)):
        rng = random.Random(seed)
        block = _seq(rng, block_len)
        el = _seq(rng, 9000) + block + _seq(rng, 9000)
        deep = _seq(rng, 15000) + block + _seq(rng, 15000)
        reads = {**_circle_reads(el, 40 if block_len == 3000 else 55, rng, "e"), **_decoys(rng, 20)}
        for i in range(420):
            ln, st = rng.randint(6000, 10000), rng.randrange(0, len(deep) - 6000)
            reads[f"d{i}"] = deep[st:st + ln]
        pool = ReadPool.from_dict(reads, str(tmp_path / f"pool{block_len}"))
        res = run([Seed("sp", el[1000:1032])], pool, str(tmp_path / f"work{block_len}"))
        assert len(res.elements) == 1
        e = res.elements[0]
        assert e.topology == "circular" and _same_circle(e.seq, el), (e.topology, len(e.seq), e.note)
        # unproven is a caveat on the row, never a gate: the circle stands as the reads closed it
        assert (e.caveat == "") == (block_len == 3000) and (block_len == 3000 or e.caveat.startswith("unspanned_stretch:12")), e.caveat


def test_two_copies_of_a_long_repeat_on_one_linear_molecule_carry_a_caveat(tmp_path):
    """a1 X mid X a2 with X longer than every read: the walks from a seed in `mid` meet inside X and the joined
    sequence is a circle of mid + X that no molecule is. The reads say so (they enter X from a1 and leave it into a2,
    and none holds X with mid on both sides): the row carries the caveat `unspanned_stretch` and the two junctions.
    The same reads come from a real circle that shares X with another molecule, so the caveat is no gate."""
    rng = random.Random(112)
    X, mid, a1, a2 = _seq(rng, 12000), _seq(rng, 16000), _seq(rng, 20000), _seq(rng, 20000)
    chrom = a1 + X + mid + X + a2
    pool = ReadPool.from_dict({**_tile(chrom, "h", step=500), **_decoys(rng)}, str(tmp_path / "pool"))
    res = run([Seed("sp", mid[8000:8032])], pool, str(tmp_path / "work"))
    assert len(res.elements) == 1
    e = res.elements[0]
    assert _same_circle(e.seq, X + mid) and e.caveat.startswith("unspanned_stretch:12"), (e.topology, len(e.seq), e.caveat, e.note)
    assert {(j.side, j.kind) for j in e.junctions} >= {("L", "external"), ("R", "external")}


def test_a_walk_between_two_finished_elements_joins_all_three(tmp_path):
    """A 70 kb linear molecule under a 30 kb budget: the walks from its two ends stop at the budget, the walk from the
    middle runs into both. The three are one molecule and one element; no element is listed twice."""
    rng = random.Random(113)
    lin = _seq(rng, 70000)
    pool = ReadPool.from_dict({**_tile(lin, "l", step=500), **_decoys(rng)}, str(tmp_path / "pool"))
    seeds = [Seed("a1", lin[6000:6032], "A"), Seed("a2", lin[9000:9031], "A"), Seed("c1", lin[61000:61032], "A"),
             Seed("c2", lin[64000:64033], "A"), Seed("b", lin[35000:35032], "B")]
    res = run(seeds, pool, str(tmp_path / "work"), max_len=30000)
    assert len(res.elements) == 1, [(e.id, len(e.seq), e.stop_l, e.stop_r, e.note) for e in res.elements]
    e = res.elements[0]
    assert len(e.seq) >= 69000 and (e.seq in lin or revcomp(e.seq) in lin) and e.seeds == {"a1", "a2", "b", "c1", "c2"}
    assert all(v[1] == e.id for v in res.read_status.values() if v[0] in ("walked", "absorbed"))


def test_a_small_plasmid_with_an_integrated_copy_and_a_plain_dict_as_the_pool(tmp_path):
    """A 2.4 kb circle (shorter than the 3 kb anchor of a junction walk) that also sits integrated in a host, read
    from a plain {read: sequence} pool: the circle closes and the integrated form carries both host flanks."""
    rng = random.Random(114)
    hl, hr, body, core = _seq(rng, 20000), _seq(rng, 20000), _seq(rng, 2390), _seq(rng, 10)
    host = hl + core + body + core + hr
    reads = {**_circle_reads(core + body, 40, rng, "c", lo=5000, hi=8000), **_tile(host, "h", step=400), **_decoys(rng, 10)}
    res = run([Seed("sp", body[1000:1032])], reads, str(tmp_path / "work"))
    assert len(res.elements) == 1
    e = res.elements[0]
    assert e.topology == "circular" and _same_circle(e.seq, core + body), (e.topology, len(e.seq), e.note)
    integ = [f for f in e.forms if f[1] == "integrated"]
    assert integ, ([(j.pos, j.side, j.kind, len(j.reads)) for j in e.junctions], e.note)
    seq = integ[0][2] if hl[-2000:] in integ[0][2] else revcomp(integ[0][2])
    assert hl[-2000:] in seq and hr[:2000] in seq and seq.index(hl[-2000:]) < seq.index(body) < seq.index(hr[:2000])


def test_components_walked_in_parallel_give_the_same_elements(tmp_path):
    """Three elements (two circles, a linear one) and a lone read: with 3 workers every component is walked in one
    wave by forked workers that share the pool index; the elements are the ones the serial run gives."""
    rng = random.Random(115)
    c1, c2, lin, lone = _seq(rng, 26000), _seq(rng, 18000), _seq(rng, 30000), _seq(rng, 9000)
    reads = {**_circle_reads(c1, 60, rng, "a"), **_circle_reads(c2, 45, rng, "b"), **_tile(lin, "l", step=500),
             "lone": lone, **_decoys(rng, 20)}
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    seeds = [Seed("s1", c1[4000:4032], "A"), Seed("s1b", c1[20000:20031], "A"), Seed("s2", c2[9000:9033], "A"),
             Seed("s3", lin[15000:15032], "B"), Seed("s4", lone[4000:4032], "B")]
    serial = run(seeds, pool, str(tmp_path / "w1"))
    par = run(seeds, pool, str(tmp_path / "w2"), threads=3)
    key = lambda res: sorted((e.topology, len(e.seq), tuple(sorted(e.seeds))) for e in res.elements)
    assert key(serial) == key(par) and len(par.elements) == 3, (key(serial), key(par))
    assert sorted(e.topology for e in par.elements) == ["circular", "circular", "linear"]
    assert any(_same_circle(e.seq, c1) for e in par.elements) and any(_same_circle(e.seq, c2) for e in par.elements)
    assert par.read_status["lone"][0] == "low_depth" and par.seed_status["s1b"][0] == "element"


def test_a_read_that_is_two_turns_of_a_small_circle_is_the_circle(tmp_path):
    """hotspring_1 (amplified): a 9,448 bp read of a 4,745 bp circle holds almost two turns and its ends miss each
    other by 12 bases; no suffix of it meets a prefix, and the walk made a linear element of it. The read aligned to
    itself one unit on holds the read end to end: the unit is the circle."""
    from finddel.seedwalk import self_period
    rng = random.Random(116)
    unit = _seq(rng, 4745)
    two = (unit * 3)[3206:3206 + 9448]
    assert self_period(two, 0.99) == 4745 and self_period(_seq(rng, 9000), 0.99) == 0
    genome = _seq(rng, 4000) + unit[:1500] * 3 + _seq(rng, 4000)          # a tandem repeat inside a genome: not periodic end to end
    assert self_period(genome, 0.99) == 0
    reads = {"two": two, "one": revcomp(unit[10:] + unit[:5]), **_decoys(rng, 20)}
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    res = run([Seed("sp", unit[3000:3032])], pool, str(tmp_path / "work"))
    assert len(res.elements) == 1
    e = res.elements[0]
    assert e.topology == "circular" and _same_circle(e.seq, unit) and e.boundary == "circle_concatemer", (e.topology, len(e.seq), e.boundary)


def test_another_strain_with_a_replaced_cassette_does_not_unprove_the_circle(tmp_path):
    """A 40 kb circular phage and a second strain of it whose 3 kb cassette is another sequence. The second strain's
    reads leave the first strain's circle before the cassette and come back in after it; no read spans the long way
    round between the two junctions. Their contexts, walked on, come back to the element: a variant, not another
    place, and the circle stands."""
    rng = random.Random(117)
    a, b, cass1, cass2 = _seq(rng, 20000), _seq(rng, 17000), _seq(rng, 3000), _seq(rng, 3200)
    s1, s2 = a + cass1 + b, a + cass2 + b
    reads = {**_circle_reads(s1, 90, rng, "x"), **_circle_reads(s2, 30, rng, "y"), **_decoys(rng, 20)}
    pool = ReadPool.from_dict(reads, str(tmp_path / "pool"))
    res = run([Seed("sp", a[5000:5032])], pool, str(tmp_path / "work"))
    main = [e for e in res.elements if _same_circle(e.seq, s1)]
    assert main and main[0].topology == "circular" and main[0].caveat == "", \
        [(e.topology, len(e.seq), e.boundary, e.note) for e in res.elements]


def test_an_element_says_which_contig_of_the_assembly_holds_it_already(tmp_path):
    """A seed no contig holds does not make the element new. The assembly holds a 30 kb circle as a circular contig
    in another strain's version (a 600 bp cassette replaced: the spacer's target is not in the contig, the reads
    with it are not placed, the walk goes through the contig and re-assembles the circle). The element names that
    contig with the share of it the contig holds; a circle the assembly lacks names none. A report: both stand."""
    rng = random.Random(118)
    c1, c2 = _seq(rng, 30000), _seq(rng, 24000)
    contig = c1[:12000] + _seq(rng, 600) + c1[12600:]
    ref = _ref(tmp_path, {"s1_7_C": contig, "s1_8_L": _seq(rng, 20000)})
    pool = ReadPool.from_dict({**_circle_reads(c1, 70, rng, "a"), **_circle_reads(c2, 60, rng, "b"), **_decoys(rng)},
                              str(tmp_path / "pool"))
    res = run([Seed("sp1", c1[12300:12332]), Seed("sp2", c2[5000:5032])], pool, str(tmp_path / "work"), ref_fasta=ref,
              max_len=60000)
    assert sorted(e.topology for e in res.elements) == ["circular", "circular"], [(e.topology, len(e.seq)) for e in res.elements]
    e1 = next(e for e in res.elements if _same_circle(e.seq, c1))
    e2 = next(e for e in res.elements if _same_circle(e.seq, c2))
    a = e1.assembly
    assert a["contig"] == "s1_7_C" and a["contig_len"] == 30000 and a["contigs"] == 1, a
    assert 0.95 <= a["contig_cover"] <= 0.99 and a["contig_identity"] >= 0.99 and a["cover_strain"] >= 0.95, a
    assert e2.assembly["cover"] == 0 and e2.assembly["contig"] == "" and e2.assembly["contigs"] == 0, e2.assembly
    write_outputs(res, str(tmp_path / "out"), pool)
    rows = [l.split("\t") for l in (tmp_path / "out.elements.tsv").read_text().splitlines()]
    tab = {r[0]: dict(zip(rows[0], r)) for r in rows[1:]}
    assert tab[e1.id]["asm_contig"] == "s1_7_C" and tab[e1.id]["asm_contig_len"] == "30000" and tab[e2.id]["asm_contig"] == ""
    assert tab[e2.id]["asm_cover"] in ("0", "0.0") and tab[e2.id]["asm_contigs"] == "0"
