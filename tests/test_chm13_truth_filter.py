"""bench/chm13_truth_filter.py: a Tier1 event the diluent's reads write is `carried` (and leaves the truth and the
bed), one its reads span without the event is `absent` (kept), a site with too few diluent reads is `untestable`
(kept, listed)."""
import random
import subprocess
import sys
from pathlib import Path

import pysam

BENCH = Path(__file__).resolve().parents[1] / "bench"


def _bam(path, ref_len, reads):
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "20", "LN": ref_len}]}
    reads = sorted(reads, key=lambda r: r[1])
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as f:
        for name, pos0, cigar, seqlen in reads:
            a = pysam.AlignedSegment()
            a.query_name, a.reference_id, a.reference_start, a.mapping_quality = name, 0, pos0, 60
            a.cigarstring = cigar
            a.query_sequence = "A" * seqlen
            a.flag = 0
            f.write(a)
    pysam.index(str(path))


def _vcf(path, events):
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=20,length=200000>",
             '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="x">', '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="x">',
             '##INFO=<ID=END,Number=1,Type=Integer,Description="x">', "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    for i, (pos, t, size) in sorted(enumerate(events, 1), key=lambda x: x[1][0]):
        end = pos + size if t == "DEL" else pos
        lines.append(f"20\t{pos}\tev{i}\tN\t<{t}>\t.\tPASS\tSVTYPE={t};SVLEN={-size if t == 'DEL' else size};END={end}")
    plain = str(path).replace(".gz", "")
    Path(plain).write_text("\n".join(lines) + "\n")
    pysam.tabix_compress(plain, str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)


def test_carried_absent_untestable(tmp_path):
    L = 200000
    # ev1: DEL 1000 at 50000 carried by 3 reads (CIGAR 1000D), ev2: INS 300 at 100000 absent (10 spanning reads),
    # ev3: DEL 500 at 150000 with no read at all (untestable), ev4: INS 5000 at 120000 carried by 2 clipped reads (signals)
    reads = []
    for i in range(3):
        reads.append((f"c{i}", 48000, "2001M1000D3000M", 5001))
    for i in range(10):
        reads.append((f"s{i}", 98000, "6000M", 6000))
    reads.append(("k0", 115000, "5000M2000S", 7000))
    reads.append(("k1", 115200, "4800M2500S", 7300))
    reads.append(("k2", 119990, "6000M", 6000))     # one read through the site: spanning but outnumbered by the clips
    _bam(tmp_path / "dil.bam", L, reads)
    _vcf(tmp_path / "t.vcf.gz", [(50000, "DEL", 1000), (100000, "INS", 300), (150000, "DEL", 500), (120000, "INS", 5000)])
    (tmp_path / "t.bed").write_text("20\t40000\t160000\n19\t1\t100\n")
    out = tmp_path / "res"
    r = subprocess.run([sys.executable, str(BENCH / "chm13_truth_filter.py"), "--truth", str(tmp_path / "t.vcf.gz"), "--bed", str(tmp_path / "t.bed"),
                        "--chrom", "20", "--bam", str(tmp_path / "dil.bam"), "--out-prefix", str(out)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    rows = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(str(out) + ".table.tsv") if not l.startswith("id")}
    assert rows["ev1"][9] == "carried" and int(rows["ev1"][5]) == 3
    assert rows["ev2"][9] == "absent" and int(rows["ev2"][7]) == 10 and int(rows["ev2"][5]) == 0
    assert rows["ev3"][9] == "untestable"
    assert rows["ev4"][9] == "carried" and int(rows["ev4"][6]) == 2
    kept = [l.split("\t")[2] for l in pysam.BGZFile(str(out) + ".truth.vcf.gz").read().decode().splitlines() if not l.startswith("#")]
    assert kept == ["ev2", "ev3"]
    bed = [l.split() for l in open(str(out) + ".bed")]
    assert all(b[0] == "20" for b in bed)
    # the carried sites +- 1 kb are cut out of the bed, the rest stays
    covered = lambda x: any(int(b[1]) <= x < int(b[2]) for b in bed)
    assert not covered(50000) and not covered(120000) and covered(100000) and covered(150000) and covered(45000)
