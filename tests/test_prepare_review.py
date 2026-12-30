"""bench/prepare_review.py: the review folder for eyeballing calls (REF / ALT windows, reads incl. recruits, BAMs)."""
import os, random, subprocess, sys
import pysam

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "bench"))
from finddel.extend import revcomp  # noqa: E402


def _fasta(path, recs):
    with open(path, "w") as fh:
        for n, s in recs:
            fh.write(f">{n}\n{s}\n")


def test_review_folder_for_an_insertion_and_a_deletion(tmp_path):
    from finddel.pool import ReadPool
    rng = random.Random(3)
    ref = "".join(rng.choice("ACGT") for _ in range(80000))
    ins = "".join(rng.choice("ACGT") for _ in range(6000))
    A = 30000                                   # insertion after base A (1-based POS = A)
    donor = ref[:A] + ins + ref[A:]
    D0, D1 = 60001, 62000                        # deletion of ref bases 60001..62000 (VCF POS 60000, END 62000)
    donor_del = ref[:D0 - 1] + ref[D1:]
    reads = {}
    for i in range(30):                          # carriers of the insertion (also cover the deletion region as reference)
        st = rng.randrange(20000, 32000); reads[f"carrier{i}"] = donor[st:st + 12000]
    for i in range(30):                          # reference reads across both sites
        st = rng.randrange(18000, 66000); reads[f"refread{i}"] = ref[st:st + 12000]
    for i in range(12):                          # deletion carriers
        st = rng.randrange(50000, 59000); reads[f"delread{i}"] = donor_del[st:st + 12000]
    other = "".join(rng.choice("ACGT") for _ in range(30000))
    _fasta(tmp_path / "ref.fa", [("c0", other), ("c1", ref)]); pysam.faidx(str(tmp_path / "ref.fa"))   # c1 is the 2nd @SQ
    _fasta(tmp_path / "reads.fa", list(reads.items()))
    subprocess.run(f"minimap2 -ax map-hifi -Y {tmp_path}/ref.fa {tmp_path}/reads.fa 2>/dev/null | samtools sort -o {tmp_path}/ev.bam - && samtools index {tmp_path}/ev.bam", shell=True, check=True)
    # a pool that also holds reads NOT in the BAM: inside the insertion only (unmapped in a real run) and decoys
    pool_reads = dict(reads)
    for i in range(8):
        st = rng.randrange(0, 1500); pool_reads[f"inner{i}"] = ins[st:st + 4000]
    for i in range(20):
        pool_reads[f"decoy{i}"] = "".join(rng.choice("ACGT") for _ in range(8000))
    ReadPool.from_dict(pool_reads, str(tmp_path / "pool"))
    vcf = tmp_path / "calls.vcf"
    with open(vcf, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        fh.write(f"c1\t{A}\tfinddel_INS_1\t{ref[A-1]}\t{ref[A-1]}{ins}\t.\tPASS\tSVTYPE=INS;END={A};SVLEN=6000;INSLEN=6000;SUPPORT=30;AF=0.5;READS=carrier0|carrier1\n")
        fh.write(f"c1\t{D0-1}\tfinddel_DEL_2\t{ref[D0-2]}\t<DEL>\t.\tPASS\tSVTYPE=DEL;END={D1};SVLEN=-2000;SUPPORT=12;AF=0.3\n")
    out = tmp_path / "review"
    subprocess.run([sys.executable, os.path.join(ROOT, "bench", "prepare_review.py"), str(vcf), "--ref", str(tmp_path / "ref.fa"),
                    "--bam", str(tmp_path / "ev.bam"), "--reuse-pool", str(tmp_path / "pool"), "--window", "5000", "--threads", "2",
                    "-o", str(out)], check=True, stderr=subprocess.DEVNULL)
    # INS: the ALT window is exactly the donor around the site
    site = out / "sites" / f"finddel_INS_1_INS_{A}"
    alt = next(iter(pysam.FastxFile(str(site / "alt.fa"))))
    assert alt.name == "finddel_INS_1_alt" and alt.sequence == donor[A - 5000 - 1:A + 6000 + 5000]   # window = 1-based [POS-W, POS+W]
    srcs = dict(l.rstrip("\n").split("\t") for l in open(site / "reads.tsv") if not l.startswith("read"))
    assert any(k.startswith("recruit|inner") for k in srcs)            # pool-only reads were recruited
    assert not any("decoy" in k for k in srcs)                          # and unrelated reads were not
    assert "carrier0" in srcs and "vcf" in srcs["carrier0"]
    assert os.path.exists(site / "alt.bam.bai") and os.path.exists(site / "ref.bam.bai")
    # DEL: the ALT window lacks the deleted bases
    dsite = out / "sites" / f"finddel_DEL_2_DEL_{D0-1}"
    dalt = next(iter(pysam.FastxFile(str(dsite / "alt.fa"))))
    assert dalt.sequence == donor_del[D0 - 1 - 5000 - 1:D0 - 1 + 5000]
    # summary: clean junctions on both sides of the insertion, no clipped reads, coverage inside
    import pandas as pd
    s = pd.read_csv(out / "summary.tsv", sep="\t").set_index("id")
    r = s.loc["finddel_INS_1"]
    assert r.alt_clean_left >= 5 and r.alt_clean_right >= 5 and r.alt_clipped == 0 and r.alt_depth_inside > 5 and r.alt_mismatch_cols == 0
    assert r.n_recruit >= 1 and s.loc["finddel_DEL_2"].alt_clean_left >= 5
    assert (out / "REVIEW_README.md").exists() and (out / "contig" / "c1.bam").exists()
    # Geneious-safe BAMs: one @SQ, no secondary / supplementary records, every read name once
    for b in (out / "contig" / "c1.bam", site / "alt.bam", site / "ref.bam"):
        bam = pysam.AlignmentFile(str(b))
        names = [a.query_name for a in bam.fetch(until_eof=True)]
        assert len(bam.references) == 1 or b.name == "alt.bam"
        if b.name == "c1.bam":
            assert list(bam.references) == ["c1"] and len(names) >= 40 and all(a.reference_name == "c1" for a in pysam.AlignmentFile(str(b)).fetch("c1"))
        assert len(names) == len(set(names)) and all(not a.is_secondary and not a.is_supplementary for a in pysam.AlignmentFile(str(b)).fetch(until_eof=True))


def test_dup_haplotype_repeats_the_unit():
    from prepare_review import build_alt
    window = "".join(random.Random(4).choice("ACGT") for _ in range(3000))
    lo = 1001                                  # window starts at reference base 1001
    rec = dict(id="finddel_DUP_1", pos=1500, alts=["<DUP:TANDEM>"], info={"SVTYPE": "DUP", "END": "1700"})
    recs, partial = build_alt(rec, window, lo, {})
    name, seq, feats = recs[0]
    unit = window[500:700]                     # reference bases 1501..1700
    assert seq == window[:700] + unit + window[700:] and not partial
    assert any("extra copy" in lab and (st, en) == (701, 900) for st, en, lab in feats)
