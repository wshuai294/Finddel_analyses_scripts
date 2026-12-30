"""`finddel map` (2026-11-04, the one mapping Finddel supports): all reads against ONE genome (--ref = its contigs),
minimap2 --secondary=no, `map-filter` keeps mapped records at identity >= the mapping cutoff and drops unmapped
ones. A secondary that reaches the filter anyway (an `--extra --secondary=yes`, a foreign SAM) is written as is:
the evidence rule is `signals.alignment_ok`'s, not the filter's."""
import os
import random
import shutil
import subprocess
import sys

import pysam
import pytest

from finddel import cli
from finddel.mapper import run_map

pytestmark = pytest.mark.skipif(shutil.which("minimap2") is None or shutil.which("samtools") is None,
                                reason="minimap2 / samtools not on PATH")


def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _two_contig_genome(tmp_path, seed=7, n_reads=40):
    """One genome of two contigs A and B and 40 reads of it (half from each, every third one reverse)."""
    rng = random.Random(seed)
    seqs = {"A": _rand(30000, rng), "B": _rand(30000, rng)}
    ref = tmp_path / "genome.fa"
    with open(ref, "w") as fh:
        for n, s in seqs.items():
            fh.write(f">{n}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
    pysam.faidx(str(ref))
    reads = tmp_path / "reads.fq"
    with open(reads, "w") as fh:
        for i in range(n_reads):
            ctg = "A" if i % 2 == 0 else "B"
            L = rng.randint(3000, 5000); st = rng.randrange(0, 30000 - L)
            r = seqs[ctg][st:st + L]
            if i % 3 == 0:
                r = _rc(r)
            fh.write(f"@{ctg}_read{i}\n{r}\n+\n{'~' * len(r)}\n")
    return str(ref), str(reads)


def test_map_writes_an_identity_filtered_bam_of_one_genome_without_secondaries(tmp_path):
    ref, reads = _two_contig_genome(tmp_path)
    out = str(tmp_path / "genome.bam")
    run_map(ref, reads, out, threads=2)
    assert os.path.exists(out + ".bai")
    with pysam.AlignmentFile(out) as fh:
        assert list(fh.references) == ["A", "B"] and list(fh.lengths) == [30000, 30000]
        co = fh.header.to_dict().get("CO", [])
        assert any(c.startswith("finddel_min_identity=") for c in co)
        recs = list(fh.fetch(until_eof=True))
        assert len(recs) == 40 and not any(a.is_secondary or a.is_unmapped for a in recs)
        b = list(fh.fetch("B"))
        assert len(b) == 20 and all(a.query_name.startswith("B_") for a in b)
    # the BAM is what signals reads, with the same --ref
    tsv = str(tmp_path / "sig.tsv")
    assert cli.main(["signals", out, "--contig", "A", "--ref", ref, "--min-identity", "0.98", "-o", tsv]) == 0
    assert os.path.exists(tsv)


def _sam(tmp_path):
    seq = "ACGTACGTAC" * 10
    lines = ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:A\tLN:30000", "@PG\tID:minimap2\tPN:minimap2",
             f"r1\t0\tA\t100\t60\t100M\t*\t0\t0\t{seq}\t{'~' * 100}\tNM:i:0",
             f"r1\t256\tA\t5000\t0\t100M\t*\t0\t0\t*\t*\tNM:i:1",             # a secondary: written as is
             f"r2\t16\tA\t900\t60\t100M\t*\t0\t0\t{seq}\t{'~' * 100}\tNM:i:2",  # identity 0.98: kept at the cutoff
             f"r3\t4\t*\t0\t0\t*\t*\t0\t0\t{seq}\t{'~' * 100}",               # unmapped: dropped
             f"r4\t0\tA\t2000\t60\t100M\t*\t0\t0\t{seq}\t{'~' * 100}\tNM:i:5"]  # identity 0.95: dropped
    p = tmp_path / "in.sam"; p.write_text("\n".join(lines) + "\n")
    return str(p)


def _run_filter(sam, out_bam):
    with open(sam) as inp, open(out_bam, "wb") as out:
        return subprocess.run([sys.executable, "-m", "finddel.cli", "map-filter", "--min-identity", "0.98"],
                              stdin=inp, stdout=out, stderr=subprocess.PIPE, text=False)


def test_filter_stream_keeps_mapped_records_at_the_cutoff_and_drops_unmapped_and_low_identity(tmp_path):
    out = str(tmp_path / "f.bam")
    r = _run_filter(_sam(tmp_path), out)
    assert r.returncode == 0, r.stderr.decode()
    with pysam.AlignmentFile(out, check_sq=False) as fh:
        assert list(fh.references) == ["A"]
        assert "finddel_min_identity=0.98" in fh.header.to_dict()["CO"]
        recs = list(fh.fetch(until_eof=True))
    assert [(a.query_name, a.flag) for a in recs] == [("r1", 0), ("r1", 256), ("r2", 16)]
    assert b"dropped 2" in r.stderr


def test_filter_stream_passes_a_secondary_through_untouched(tmp_path):
    """The filter keeps no rule about secondaries: `finddel map` does not produce them, and one that arrives (an
    `--extra --secondary=yes`) is written unchanged, no XP tag, nothing dropped by flag; signals.alignment_ok is
    where a 0x100 record is refused as evidence."""
    out = str(tmp_path / "f.bam")
    assert _run_filter(_sam(tmp_path), out).returncode == 0
    with pysam.AlignmentFile(out, check_sq=False) as fh:
        sec = [a for a in fh.fetch(until_eof=True) if a.is_secondary]
    assert len(sec) == 1 and sec[0].query_name == "r1" and sec[0].reference_start == 4999
    assert not sec[0].has_tag("XP")
