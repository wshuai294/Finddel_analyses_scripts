"""Inversions: the split-read signals of an inversion junction (signals.py), and the inversion as a walk
(big-events: the consensus haplotype of a junction's reads, described by haplotype.events_from_path)."""
import random
import subprocess

import pysam
from finddel.signals import signals_from_read, SPLIT_INV_A, SPLIT_INV_B


def _aln(cigar, pos, reverse=False, sa=None, name="r1"):
    h = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "c1", "LN": 1000000}]})
    a = pysam.AlignedSegment(h)
    a.query_name = name; a.reference_id = 0; a.reference_start = pos; a.mapping_quality = 60
    a.cigarstring = cigar; a.is_reverse = reverse
    import re
    qlen = sum(int(n) for n, op in re.findall(r"(\d+)([MIS=X])", cigar))
    a.query_sequence = "A" * qlen; a.set_tag("NM", 0)
    if sa:
        a.set_tag("SA", sa)
    return a


def test_inversion_junction_a():
    # read crosses junction A of inv [50000, 70000): primary '+' ends at A=50000 (query 0-6000),
    # the rest (query 6000-10000) aligns '-' to the segment's B end: ref 66000-70000 -> both ref ENDs.
    # The SA CIGAR is in the SA's own (reverse) orientation, so the read's tail is at its START: 4000M6000S.
    a = _aln("6000M4000S", pos=44000, sa="c1,66001,-,4000M6000S,60,0;")
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200)}
    assert SPLIT_INV_A in sig and sig[SPLIT_INV_A].pos == 50001 and sig[SPLIT_INV_A].end == 70000 and sig[SPLIT_INV_A].size == 20000  # inverted bases 50001..70000


def test_inversion_junction_b():
    # read crosses junction B: primary '+' starts at B=70000 (query 4000-10000, left clip 4000);
    # query 0-4000 aligns '-' starting at A=50000: ref 50000-54000 -> both ref STARTs
    a = _aln("4000S6000M", pos=70000, sa="c1,50001,-,6000S4000M,60,0;")
    sig = {s.kind: s for s in signals_from_read(a, min_clip=200)}
    assert SPLIT_INV_B in sig and sig[SPLIT_INV_B].pos == 50001 and sig[SPLIT_INV_B].end == 70000


def test_novel_sequence_at_junction_is_not_pure():
    # 3 kb of unaligned query between the two segments -> not a pure inversion junction
    a = _aln("6000M7000S", pos=44000, sa="c1,66001,-,9000S4000M,60,0;")
    assert not any(s.kind.startswith("SPLIT_INV") for s in signals_from_read(a, min_clip=200))


RC = str.maketrans("ACGT", "TGCA")


def _rc(s):
    return s.translate(RC)[::-1]


def _big_events(d, ref, reads, min_support=2):
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    (d / "reads.fa").write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(d / "ref.fa"), str(d / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(d / "reads.bam"))
    py = ["python", "-m", "finddel.cli"]
    subprocess.run(py + ["signals", str(d / "reads.bam"), "--seq", "--ref", str(d / "ref.fa"), "-o", str(d / "sig.tsv")],
                   capture_output=True, check=True)
    subprocess.run(py + ["big-events", str(d / "sig.tsv"), "--bam", str(d / "reads.bam"), "--ref", str(d / "ref.fa"),
                         "--min-size", "50", "--min-clip", "300", "--min-support", str(min_support),
                         "--bridge-fasta", str(d / "ins.fa"), "-o", str(d / "big.tsv")], capture_output=True, check=True)
    from finddel.candidates import load_candidates
    return load_candidates(str(d / "big.tsv"))


def _tiled(hap, around, n, length, rng, prefix):
    out = {}
    for k in range(n):
        st = max(around - length + 500 + rng.randrange(length - 1000), 0)
        r = hap[st:st + length]
        out[f"{prefix}{k}"] = r if k % 2 else _rc(r)
    return out


def test_an_inversion_spanned_by_reads_is_one_inversion_row(tmp_path):
    """A 3 kb segment inverted in place, read end to end by 8 kb reads: the consensus haplotype of either junction's
    reads holds the whole reverse-complemented segment between host on both sides, which events_from_path writes
    as ONE inversion (no DEL / DUP / INV_JUNCTION rows from the split reads' representation)."""
    rng = random.Random(51)
    ref = "".join(rng.choice("ACGT") for _ in range(80000))
    s, e = 40001, 43000
    hap = ref[:s - 1] + _rc(ref[s - 1:e]) + ref[e:]
    reads = _tiled(hap, s + 1500, 8, 8000, rng, "c")
    t = _big_events(tmp_path, ref, reads)
    inv = t[t["type"] == "INV"]
    assert len(inv) == 1 and abs(int(inv.iloc[0].start) - s) <= 5 and abs(int(inv.iloc[0].end) - e) <= 5, t[["start", "end", "type", "status"]]
    assert not t["type"].isin(["DEL", "DUP", "REP"]).any(), t[["start", "end", "type", "status"]]


def test_an_inversion_seen_at_one_junction_is_a_one_sided_walk_into_the_inverted_segment(tmp_path):
    """A 20 kb inversion whose reads cross junction A only (shuai, 2026-10-05: a lone inversion junction is a
    BND): the consensus leaves the host at s - 1 into the reverse strand of the segment's far end, a one-sided
    walk whose far anchor names that placed block; no inversion is claimed without reads at junction B."""
    rng = random.Random(52)
    ref = "".join(rng.choice("ACGT") for _ in range(120000))
    s, e = 40001, 60000
    hap = ref[:s - 1] + _rc(ref[s - 1:e]) + ref[e:]
    reads = _tiled(hap, s, 8, 7000, rng, "a")
    t = _big_events(tmp_path, ref, reads)
    assert not t["type"].isin(["INV", "DEL", "DUP", "REP"]).any(), t[["start", "end", "type", "status"]]
    r = t[(t["type"] == "CLIP_R_ONLY") & ((t.start - (s - 1)).abs() <= 5)]
    assert len(r) == 1, t[["start", "end", "type", "status"]]
    far = str(r.iloc[0].far_anchor)
    assert far.endswith(":-") and abs(int(far.split(":")[1].split("-")[1]) - e) <= 5, far


def test_a_slightly_diverged_inversion_is_still_an_inversion(tmp_path):
    """M33's other half: a real inversion carried by a strain ~1 % diverged from the assembled contig is the
    inversion, not a replacement."""
    from finddel.haplotype import describe, events_from_path
    from finddel.pair import RefIndex
    rng = random.Random(33)
    ref = "".join(rng.choice("ACGT") for _ in range(60000))
    (tmp_path / "ref.fa").write_text(">c1\n" + ref + "\n"); pysam.faidx(str(tmp_path / "ref.fa"))
    s, e = 20001, 21139
    seg = list(_rc(ref[s - 1:e]))
    for k in rng.sample(range(len(seg)), 11):
        seg[k] = "ACGT".replace(seg[k], "")[rng.randrange(3)]
    hap = ref[s - 2001:s - 1] + "".join(seg) + ref[e:e + 2000]
    p = describe(hap, "c1", RefIndex(str(tmp_path / "ref.fa")), s, e + 1, expect_r=s - 1, expect_l=e + 1)
    ev = events_from_path(p, lambda c, a, b: ref[a:b])
    assert [x.type for x in ev] == ["INV"] and abs(ev[0].start - s) <= 2 and abs(ev[0].end - e) <= 2, p.to_string()
