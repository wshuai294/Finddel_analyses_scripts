import os, re, subprocess, shutil
import pytest
import pandas as pd
import pysam
from finddel.vcf_out import write_vcf


def test_one_sided_breakpoints_become_bnd_with_tails(tmp_path):
    """A one-sided row is a BND whose ALT carries its own known tail (`size`, the PARTIAL record its reads wrote). The
    second tail allele at 5000 is another row's (read r3): it is no allele of this row (own_tails)."""
    ref = tmp_path / "ref.fa"
    seq = "ACGT" * 2500
    ref.write_text(f">c1\n{seq}\n")
    pysam.faidx(str(ref))
    tail_r, tail_l, tail_l2 = "TTTTGGGG" * 40, "CCCCAAAA" * 30, "GATTACA" * 30
    fa = tmp_path / "ins.fa"
    fa.write_text(f">c1:1000-1000 CLIP_R_ONLY PARTIAL side=R allele=1/1 reads=2 len={len(tail_r)} read=r1\n{tail_r}\n"
                  f">c1:5000-5000 CLIP_L_ONLY PARTIAL side=L allele=1/2 reads=1 len={len(tail_l)} read=r2\n{tail_l}\n"
                  f">c1:5000-5000 CLIP_L_ONLY PARTIAL side=L allele=2/2 reads=1 len={len(tail_l2)} read=r3\n{tail_l2}\n")
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max", "status", "reads"]
    rows = [["c1", 1000, 1000, "CLIP_R_ONLY", len(tail_r), len(tail_r), 2, 2, 0, 0, 0.999, 0.999, 1.0, "", "r1,r4"],
            ["c1", 5000, 5000, "CLIP_L_ONLY", len(tail_l), len(tail_l), 2, 0, 2, 0, 1.0, 1.0, 1.0, "", "r2,r5"]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out), ins_fastas=[str(fa)]) == 2
    recs = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
    r1, r2 = recs
    assert r1[1] == "1000" and r1[3] == seq[999] and r1[4] == seq[999] + tail_r + "." and "SVTYPE=BND" in r1[7] and "ONE_SIDED=R" in r1[7]
    assert r2[1] == "5000" and r2[4] == "." + tail_l + seq[4999] and "ALLELES" not in r2[7] and "ONE_SIDED=L" in r2[7]
    assert f"PARTIAL_L={len(tail_l)};" in r2[7]
    if shutil.which("bcftools"):
        assert subprocess.run(["bcftools", "view", str(out)], capture_output=True).returncode == 0


def test_rows_with_unusable_coordinates_are_skipped(tmp_path, capsys):
    """A split alignment inside a tandem repeat can yield end < start (RHZ fp_repeats_v2 d30_none,
    BIG_SPLIT_DEL 1003395-1003228). Such rows must be skipped with a warning, not abort the VCF."""
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "ACGT" * 2500 + "\n")
    pysam.faidx(str(ref))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max", "status"]
    rows = [["c1", 3395, 3228, "BIG_SPLIT_DEL", 1800, 0, 1, 1, 0, 0, 0.999, 0.999, 1.0, ""],   # end before start
            ["c1", 99000, 99500, "BIG_CIGAR_DEL", 500, 0, 2, 2, 0, 0, 0.999, 0.999, 1.0, ""],  # past the contig end
            ["other", 100, 200, "BIG_CIGAR_DEL", 100, 0, 2, 2, 0, 0, 0.999, 0.999, 1.0, ""],   # unknown contig
            ["other", 100, 200, "REP", 100, 100, 2, 2, 0, 0, 0.999, 0.999, 1.0, ""],           # unknown contig, and
            ["c1", 3395, 3228, "REP", 1800, 100, 2, 2, 0, 0, 0.999, 0.999, 1.0, ""],           # end before start:
            ["c1", 5000, 5999, "BIG_CIGAR_DEL", 1000, 0, 2, 2, 0, 0, 0.999, 0.999, 1.0, ""]]   # both reach the
    # inversion test before `_row_problem` skips them, and fetching from them raised KeyError (susan 108_C)
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out), min_support=1) == 1
    err = capsys.readouterr().err
    assert "skipped 5 candidate rows" in err and "end 3228 before start 3395" in err
    recs = [l for l in out.read_text().splitlines() if not l.startswith("#")]
    assert len(recs) == 1 and recs[0].split("\t")[1] == "4999"


def test_multiallelic_site_gives_one_record_per_allele(tmp_path):
    ref = tmp_path / "ref.fa"; ref.write_text(">c1\n" + "ACGT" * 2500 + "\n"); pysam.faidx(str(ref))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max", "status", "site_id", "allele", "spanning_reads"]
    rows = [["c1", 5000, 5000, "INS", 5000, 5000, 6, 3, 3, 0, 0.999, 0.999, 1.0, "", "c1:5000", "1/2", 20],
            ["c1", 5000, 5000, "INS", 8000, 8000, 4, 2, 2, 0, 0.999, 0.999, 1.0, "bridged", "c1:5000", "2/2", 20],
            ["c1", 9000, 9000, "INS", 3000, 3000, 5, 2, 3, 0, 0.999, 0.999, 1.0, "", "c1:9000", "", 10]]
    tab = tmp_path / "t.tsv"; pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out)) == 3
    recs = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
    ids = [r[2] for r in recs]
    assert ids[0].endswith("_a1") and ids[1].endswith("_a2") and not ids[2].endswith("_a")
    assert "SITE_ALLELES=2;ALLELE=1" in recs[0][7] and "SITE_ALLELES=2;ALLELE=2" in recs[1][7]
    # per-allele AF: the allele's reads / (all reads of the site + spanning), each counted at both junctions of the
    # insertion (M120): (3 + 3) / ((3 + 3 + 2 + 2) + 2 x 20) and (2 + 2) / 50
    assert "AF=0.12;" in recs[0][7] and "AF=0.08;" in recs[1][7]
    assert "SITE_ALLELES" not in recs[2][7]


def test_dup_record(tmp_path):
    import random
    from finddel.vcf_out import write_vcf
    rng = random.Random(8)
    ref = "".join(rng.choice("ACGT") for _ in range(20000))
    (tmp_path / "ref.fa").write_text(">c1\n" + ref + "\n"); pysam.faidx(str(tmp_path / "ref.fa"))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max", "status"]
    rows = [["c1", 5001, 6564, "DUP", 1564, 0, 12, 3, 2, 0, 0.999, 0.998, 1.0, "tandem duplication of 1564 bp; copies seen: 3x(2 reads)"]]
    t = tmp_path / "t.tsv"; t.write_text("\t".join(cols) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n")
    assert write_vcf(str(t), str(tmp_path / "ref.fa"), str(tmp_path / "o.vcf"), min_support=1) == 1
    rec = [l for l in open(tmp_path / "o.vcf") if not l.startswith("#")][0].split("\t")
    assert rec[1] == "5000" and rec[4] == "<DUP:TANDEM>"
    assert "SVTYPE=DUP" in rec[7] and "END=6564" in rec[7] and "SVLEN=1564" in rec[7] and "COPIES=3" in rec[7]


def test_closure_tier_and_weak_closure_filter(tmp_path):
    """shuai, 2026-09-17: how an insertion was closed is a free confidence tier. Overlap-only closures crossed by fewer
    than min_support reads at the walks' meeting window get FILTER WEAK_CLOSURE (M147, 2026-10-09; was OVERLAP below
    1,000 bp); re-entry closures and spanning-read alleles do not."""
    import random
    from finddel.vcf_out import write_vcf
    rng = random.Random(9)
    ref = "".join(rng.choice("ACGT") for _ in range(50000))
    (tmp_path / "ref.fa").write_text(">c1\n" + ref + "\n"); pysam.faidx(str(tmp_path / "ref.fa"))
    ins_a = "".join(rng.choice("ACGT") for _ in range(40749)); ins_b = "".join(rng.choice("ACGT") for _ in range(9700))
    ins_c = "".join(rng.choice("ACGT") for _ in range(6200)); ins_d = "".join(rng.choice("ACGT") for _ in range(3000))
    fa = tmp_path / "ins.fa"
    fa.write_text(f">c1:10000-10000 INS size=40749 rounds=3 by=overlap\n{ins_a}\n>c1:20000-20000 INS\n{ins_b}\n>c1:30000-30000 INS\n{ins_c}\n>c1:40000-40000 INS\n{ins_d}\n")
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max", "status", "closure_reads"]
    rows = [["c1", 10000, 10000, "INS", 40749, 40749, 3, 2, 1, 0, 0.999, 0.998, 1.0, "bridged after 3 rounds (overlap 519 dangle=12,8, seeds 20000+21268)", 0],
            ["c1", 20000, 20000, "INS", 9700, 9700, 18, 9, 9, 0, 0.999, 0.998, 1.0, "allele from independent extension (reentry both sides)", ""],
            ["c1", 30000, 30000, "INS", 6200, 6200, 3, 2, 1, 0, 0.999, 0.998, 1.0, "allele from independent extension (reentry from R)", ""],
            ["c1", 40000, 40000, "INS", 3000, 3000, 5, 5, 0, 0, 0.999, 0.998, 1.0, "", ""],
            ["c1", 45000, 45000, "INS", 17746, 17746, 11, 6, 5, 0, 0.999, 0.998, 1.0, "bridged after 1 rounds (overlap 1180, seeds 7999+10931)", 9]]
    fa.write_text(fa.read_text() + f">c1:45000-45000 INS\n{''.join(rng.choice('ACGT') for _ in range(17746))}\n")
    t = tmp_path / "t.tsv"; t.write_text("\t".join(cols) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n")
    assert write_vcf(str(t), str(tmp_path / "ref.fa"), str(tmp_path / "o.vcf"), min_support=1, ins_fastas=[str(fa)]) == 5
    recs = {l.split("\t")[1]: l.split("\t") for l in open(tmp_path / "o.vcf") if not l.startswith("#")}
    assert "CLOSURE=overlap" in recs["10000"][7] and "OVERLAP=519" in recs["10000"][7] and "DANGLE=12,8" in recs["10000"][7] and "WEAK_CLOSURE" in recs["10000"][6]
    assert "CLOSURE=reentry_both" in recs["20000"][7] and recs["20000"][6] == "PASS"
    assert "CLOSURE=reentry_one" in recs["30000"][7] and recs["30000"][6] == "PASS"
    assert "CLOSURE=spanning_read" in recs["40000"][7] and recs["40000"][6] == "PASS"
    assert "CLOSURE_READS=0" in recs["10000"][7]
    assert "OVERLAP=1180" in recs["45000"][7] and "CLOSURE_READS=9" in recs["45000"][7] and recs["45000"][6] == "PASS"


def test_partner_class_in_vcf(tmp_path):
    """A read-based site whose partner is another organism's homolog is flagged PARTNER_HOMOLOG and carries
    PARTNER_CLASS; an allele partner is evidence only (PASS)."""
    import random
    from finddel.vcf_out import write_vcf
    rng = random.Random(10)
    ref = "".join(rng.choice("ACGT") for _ in range(30000))
    (tmp_path / "ref.fa").write_text(">c1\n" + ref + "\n"); pysam.faidx(str(tmp_path / "ref.fa"))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max",
            "status", "partners", "partner_identity", "partner_flank_identity", "partner_coverage", "partner_event", "partner_class", "partner_match"]
    rows = [["c1", 5000, 5000, "INS_PAIR", 2400, 2400, 5, 3, 2, 0, 0.999, 0.998, 1.0, "extension skipped: partner p1 is another organism's homolog", "p1", 0.98, 0.99, 0.12, "INS:9000", "homolog", ""],
            ["c1", 15000, 15000, "INS_PAIR", 3100, 3100, 6, 3, 3, 0, 0.999, 0.998, 1.0, "bridged after 1 rounds (overlap 1500 dangle=3,4, seeds 2000+2600); partner=allele (p2, id=0.9998, cov=1.0)",
             "p2", 0.9998, 0.9998, 1.0, "INS:3100", "allele", "0.9991,1.0"]]
    t = tmp_path / "t.tsv"; t.write_text("\t".join(cols) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n")
    assert write_vcf(str(t), str(tmp_path / "ref.fa"), str(tmp_path / "o.vcf"), min_support=1) == 2
    recs = {l.split("\t")[1]: l.split("\t") for l in open(tmp_path / "o.vcf") if not l.startswith("#")}
    assert "PARTNER_HOMOLOG" in recs["5000"][6] and "PARTNER_CLASS=homolog" in recs["5000"][7] and "LOWER_BOUND" in recs["5000"][6]
    assert recs["15000"][6] == "LOWER_BOUND" or "PARTNER_HOMOLOG" not in recs["15000"][6]
    assert "PARTNER_CLASS=allele" in recs["15000"][7] and "PARTNER_MATCH=0.9991,1.0" in recs["15000"][7] and "PARTNER_EVENT=INS:3100" in recs["15000"][7]


def test_large_deletion_reports_its_interval_depth(tmp_path):
    """shuai, 2026-09-17: a large DEL carries DEPTH_RATIO (interval / flank depth) and EXPECTED_DEPTH_RATIO (1 - AF) as
    information for the reader; the record type is never changed by it (no threshold: low-frequency deletions are
    what we look for). susan 108_C: a 2.33 Mb 'deletion' at AF 0.39 whose interior sat at 0.89 of the flank depth."""
    import random, subprocess
    from finddel.vcf_out import write_vcf
    rng = random.Random(11)
    ref = "".join(rng.choice("ACGT") for _ in range(120000))
    A, B = 40000, 70000
    (tmp_path / "ref.fa").write_text(">c1\n" + ref + "\n"); pysam.faidx(str(tmp_path / "ref.fa"))
    reads = {}
    for i in range(300):
        st = rng.randrange(0, 108000); reads[f"ref{i}"] = ref[st:st + 12000]
    junction = ref[A - 8000:A] + ref[B:B + 8000]
    for i in range(30):
        reads[f"jun{i}"] = junction[rng.randrange(0, 4000):][:12000]
    with open(tmp_path / "reads.fa", "w") as fh:
        for n, s_ in reads.items():
            fh.write(f">{n}\n{s_}\n")
    subprocess.run(f"minimap2 -ax map-hifi -Y {tmp_path}/ref.fa {tmp_path}/reads.fa 2>/dev/null | samtools sort -o {tmp_path}/a.bam - && samtools index {tmp_path}/a.bam", shell=True, check=True)
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max", "status"]
    rows = [["c1", A + 1, B, "BIG_SPLIT_DEL", B - A, 0, 30, 30, 0, 0, 0.999, 0.998, 1.0, ""]]
    t = tmp_path / "t.tsv"; t.write_text("\t".join(cols) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n")
    write_vcf(str(t), str(tmp_path / "ref.fa"), str(tmp_path / "o.vcf"), min_support=1, bam_path=str(tmp_path / "a.bam"))
    recs = [l.split("\t") for l in open(tmp_path / "o.vcf") if not l.startswith("#")]
    assert len(recs) == 1 and "SVTYPE=DEL" in recs[0][7]
    info = dict(kv.split("=", 1) for kv in recs[0][7].split(";") if "=" in kv)
    assert float(info["DEPTH_RATIO"]) > 0.7 and 0.3 < float(info["EXPECTED_DEPTH_RATIO"]) < 0.7   # interior kept (junction reads raise the flanks a little), AF ~0.5
    # SPANNING counts the reference reads at the breakpoint, not 'spanning minus support' (which made AF 1.0)
    assert int(info["SPANNING"]) >= 20 and 0.3 < float(info["AF"]) < 0.7


def test_self_reentry_closure_is_a_complete_insertion(tmp_path):
    """A one-sided row closed by a read whose own soft clip re-enters the reference at that breakpoint is a complete
    INS with a real ALT, and the record says how it was closed and how many reads crossed the event."""
    ref = tmp_path / "ref.fa"
    seq = "ACGT" * 2500
    ref.write_text(f">c1\n{seq}\n")
    pysam.faidx(str(ref))
    ins = "TTGCA" * 240
    fa = tmp_path / "ins.fa"
    fa.write_text(f">c1:1000-1000 INS ins_size={len(ins)} del_size=0 reads=9 crossed=2 by=self_reentry\n{ins}\n")
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max", "status"]
    rows = [["c1", 1000, 1000, "INS", len(ins), len(ins), 9, 9, 0, 0, 0.999, 0.998, 1.0,
             "closed by re-entry at its own breakpoint (crossed by 2 reads, 9/9 tails on the allele, read x1)"]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out), ins_fastas=[str(fa)]) == 1
    rec = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")][0]
    assert rec[1] == "1000" and rec[4] == seq[999] + ins            # real ALT, not <INS>
    assert "SVTYPE=INS" in rec[7] and f"SVLEN={len(ins)}" in rec[7]
    assert "CLOSURE=reentry_self" in rec[7] and "CROSSED=2" in rec[7]
    assert "##INFO=<ID=CROSSED," in out.read_text()


def _rand(n, seed):
    import random
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


_COLS = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge",
         "id_median", "id_min", "id_max", "status"]


def test_a_partner_contig_sequence_is_never_the_alt_of_a_record(tmp_path):
    """shuai, 2026-09-17: a partner contig's insert is evidence to compare the read-assembled insert against, never
    the ALT of a record. Until 2026-09-21 `_lookup_seq` only ranked it below a read-based sequence, so a row whose
    own sequence was missing still published the partner's bases as if reads had assembled them."""
    import random
    from finddel.vcf_out import write_vcf
    rng = random.Random(31)
    ref = "".join(rng.choice("ACGT") for _ in range(30000))
    (tmp_path / "ref.fa").write_text(">c1\n" + ref + "\n"); pysam.faidx(str(tmp_path / "ref.fa"))
    ins = "".join(rng.choice("ACGT") for _ in range(8000))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max", "status"]
    rows = [["c1", 5000, 5000, "INS", 8000, 8000, 4, 2, 2, 0, 0.999, 0.998, 1.0, ""]]
    t = tmp_path / "t.tsv"; t.write_text("\t".join(cols) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n")
    fa = tmp_path / "partner.fa"
    fa.write_text(f">c1:5000-5000 INS ins_size=8000 reads=4 by=alt_contig partner=p1 partner_identity=1.0 partner_coverage=1.0\n{ins}\n")
    assert write_vcf(str(t), str(tmp_path / "ref.fa"), str(tmp_path / "o.vcf"), ins_fastas=[str(fa)], min_support=1) == 1
    rec = next(l.split("\t") for l in open(tmp_path / "o.vcf") if not l.startswith("#"))
    assert rec[4] == "<INS>"                       # symbolic, not the partner's 8 kb
    # the same row WITH a read-based sequence of its own does publish it
    fa2 = tmp_path / "reads.fa"
    fa2.write_text(f">c1:5000-5000 INS ins_size=8000 reads=4 by=spanning_read\n{ins}\n")
    assert write_vcf(str(t), str(tmp_path / "ref.fa"), str(tmp_path / "o2.vcf"), ins_fastas=[str(fa2), str(fa)], min_support=1) == 1
    rec2 = next(l.split("\t") for l in open(tmp_path / "o2.vcf") if not l.startswith("#"))
    assert len(rec2[4]) == 8001 and rec2[4][1:] == ins


def test_svlen_is_the_length_of_the_alt_sequence(tmp_path):
    """susan 2678_C finddel_INS_163 carried `SVLEN=1000;INSLEN=1000` beside an ALT of 996 characters: the row's size
    was the reads' median (995, 995, 1006, 1006 -> 1000.5 -> 1000) while the ALT was one read's real sequence. A
    record that carries a sequence states THAT sequence's length (shuai, 2026-09-21)."""
    import random
    from finddel.vcf_out import write_vcf
    rng = random.Random(41)
    ref = "".join(rng.choice("ACGT") for _ in range(30000))
    (tmp_path / "ref.fa").write_text(">c1\n" + ref + "\n"); pysam.faidx(str(tmp_path / "ref.fa"))
    ins = "".join(rng.choice("ACGT") for _ in range(995))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max", "status"]
    t = tmp_path / "t.tsv"
    t.write_text("\t".join(cols) + "\n" + "\t".join(map(str, ["c1", 5000, 5000, "INS", 1000, 1000, 4, 2, 2, 0, 0.999, 0.998, 1.0, ""])) + "\n")
    fa = tmp_path / "ins.fa"; fa.write_text(f">c1:5000-5000 INS ins_size=995 reads=4 by=spanning_read\n{ins}\n")
    assert write_vcf(str(t), str(tmp_path / "ref.fa"), str(tmp_path / "o.vcf"), ins_fastas=[str(fa)], min_support=1) == 1
    rec = next(l.rstrip("\n").split("\t") for l in open(tmp_path / "o.vcf") if not l.startswith("#"))
    assert len(rec[4]) - len(rec[3]) == 995
    assert "SVLEN=995" in rec[7] and "INSLEN=995" in rec[7]


def test_two_alleles_at_one_position_each_get_their_own_sequence(tmp_path):
    """Two alleles of one site share POS, so ranking the FASTA by position alone left the order of the file to
    decide and gave BOTH records the same ALT. Length breaks the tie."""
    import random
    from finddel.vcf_out import write_vcf
    rng = random.Random(42)
    ref = "".join(rng.choice("ACGT") for _ in range(30000))
    (tmp_path / "ref.fa").write_text(">c1\n" + ref + "\n"); pysam.faidx(str(tmp_path / "ref.fa"))
    a = "".join(rng.choice("ACGT") for _ in range(1006))
    b = "".join(rng.choice("ACGT") for _ in range(995))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge",
            "id_median", "id_min", "id_max", "status", "site_id", "allele"]
    rows = [["c1", 5000, 5000, "INS", 1006, 1006, 5, 3, 2, 0, 0.999, 0.998, 1.0, "", "c1:5000", "1/2"],
            ["c1", 5000, 5000, "INS", 995, 995, 3, 2, 1, 0, 0.999, 0.998, 1.0, "", "c1:5000", "2/2"]]
    t = tmp_path / "t.tsv"; t.write_text("\t".join(cols) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n")
    fa = tmp_path / "ins.fa"
    fa.write_text(f">c1:5000-5000 INS ins_size=995 reads=3 by=spanning_read allele=2/2\n{b}\n"
                  f">c1:5000-5000 INS ins_size=1006 reads=5 by=spanning_read allele=1/2\n{a}\n")
    assert write_vcf(str(t), str(tmp_path / "ref.fa"), str(tmp_path / "o.vcf"), ins_fastas=[str(fa)], min_support=1) == 2
    recs = [l.rstrip("\n").split("\t") for l in open(tmp_path / "o.vcf") if not l.startswith("#")]
    alts = {len(r[4]) - len(r[3]) for r in recs}
    assert alts == {995, 1006}
    for r in recs:
        assert f"SVLEN={len(r[4]) - len(r[3])}" in r[7]


def test_a_refused_reentry_sequence_is_never_an_alt(tmp_path):
    """Round 14: a re-entry closure the other side contradicted is written to the FASTA as REFUSED for review; the
    lower-bound row beside it must not pick it up as its ALT."""
    ref = tmp_path / "ref.fa"; ref.write_text(">c1\n" + _rand(20000, 4) + "\n"); pysam.faidx(str(ref))
    refused = _rand(8000, 7); tail_r, tail_l = refused[:2500], _rand(3000, 8)
    fa = tmp_path / "ins.fa"
    fa.write_text(f">c1:5000-5000 INS REFUSED side=R len={len(refused)} reason=L_walk_differs\n{refused}\n"
                  f">c1:5000-5000 INS_PAIR PARTIAL side=R len={len(tail_r)} rounds=3\n{tail_r}\n"
                  f">c1:5000-5000 INS_PAIR PARTIAL side=L len={len(tail_l)} rounds=3\n{tail_l}\n")
    rows = [["c1", 5000, 5000, "INS_PAIR", 8000, 8000, 4, 2, 2, 0, 0.998, 0.998, 0.999,
             "unbridged: reentry_refused(R)+no_growth(L) after 3 rounds (seeds 8000+3000); reentry closure refused: R walk re-enters at the partner breakpoint after 8,000 bp but L walk differs"]]
    tab = tmp_path / "t.tsv"; pd.DataFrame(rows, columns=_COLS).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out), ins_fastas=[str(fa)]) == 1
    rec = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")][0]
    assert rec[4] == "<INS>" and "LOWER_BOUND" in rec[6] and "PARTIAL_R=2500" in rec[7], rec


def test_an_inconsistent_refine_verdict_is_a_filter_not_pass(tmp_path):
    """Round 18 (2026-09-24): refine's `inconsistent` (the deciding read places the junction more than max_shift from
    the row) was written PASS with an INFO note only; 2678_C printed seven such records. FILTER REFINE_INCONSISTENT
    now, with the reads' placement in REFINE_POS, and the row is not dropped (a dropped row hid these for a round)."""
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "ACGT" * 2500 + "\n")
    pysam.faidx(str(ref))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max",
            "status", "refine_read", "refine_status", "refine_start", "refine_end", "orig_start", "orig_end"]
    rows = [["c1", 3000, 3999, "BIG_CIGAR_DEL", 1000, 0, 3, 3, 0, 0, 0.999, 0.999, 1.0, "", "r1", "inconsistent", 3200, 4199, 3000, 3999],
            ["c1", 6000, 6999, "BIG_CIGAR_DEL", 1000, 0, 3, 3, 0, 0, 0.999, 0.999, 1.0, "", "r2", "unique", "", "", 6000, 6999]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out)) == 2
    recs = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
    bad = next(r for r in recs if r[1] == "2999")
    assert "REFINE_INCONSISTENT" in bad[6].split(";") and "REFINE_STATUS=inconsistent" in bad[7] and "REFINE_POS=3200,4199" in bad[7]
    good = next(r for r in recs if r[1] == "5999")
    assert good[6] == "PASS" and "PRECISE" in good[7]
    assert any(l.startswith("##FILTER=<ID=REFINE_INCONSISTENT") for l in out.read_text().splitlines())


def test_two_equal_length_alleles_take_their_own_alts(tmp_path):
    """M07 (2678_C INS_105_a4 / INS_107_a3; mins d_15k_shared2k): `_lookup_seq` ranks by (|pos diff|, |len diff|),
    which TIES for two alleles of one site with equal-length sequences, so FASTA order decided and both records
    got one ALT. A row now carries `alt_seq`, the identity of ITS OWN exported sequence, and the lookup resolves
    it before any distance key; rows without the column keep the old key."""
    import hashlib
    import random
    from finddel.vcf_out import write_vcf
    rng = random.Random(7)
    ref = "".join(rng.choice("ACGT") for _ in range(40000))
    (tmp_path / "ref.fa").write_text(">c1\n" + ref + "\n"); pysam.faidx(str(tmp_path / "ref.fa"))
    A = "".join(rng.choice("ACGT") for _ in range(14991)); B = "".join(rng.choice("ACGT") for _ in range(14991))
    fa = tmp_path / "ins.fa"
    fa.write_text(f">c1:20000-20000 INS ins_size=14991 by=spanning_read allele=1/2\n{A}\n"
                  f">c1:20000-20000 INS ins_size=14991 by=spanning_read allele=2/2\n{B}\n")
    ida, idb = (hashlib.sha1(s.encode()).hexdigest()[:16] for s in (A, B))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge",
            "id_median", "id_min", "id_max", "status", "site_id", "allele", "alt_seq"]
    rows = [["c1", 20000, 20000, "INS", 14991, 14991, 6, 6, 0, 0, 0.999, 0.998, 1.0, "", "c1:20000", "1/2", ida],
            ["c1", 20000, 20000, "INS", 14991, 14991, 5, 5, 0, 0, 0.999, 0.998, 1.0, "", "c1:20000", "2/2", idb]]
    t = tmp_path / "t.tsv"; t.write_text("\t".join(cols) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n")
    assert write_vcf(str(t), str(tmp_path / "ref.fa"), str(tmp_path / "o.vcf"), min_support=1, ins_fastas=[str(fa)]) == 2
    alts = [l.split("\t")[4] for l in open(tmp_path / "o.vcf") if not l.startswith("#")]
    assert sorted(a[1:] for a in alts) == sorted([A, B]), [len(a) for a in alts]


def test_an_unknown_refine_verdict_is_a_filter_never_a_silent_pass(tmp_path):
    """M13 (round 22): vcf_out decided by BLACKLIST - repeat / mixed / explained / shared_segment dropped,
    inconsistent filtered, and anything else, including a verdict this version has never heard of, printed PASS
    (2678_C BND_49, a row whose own status said its tail dissolved, printed PASS with ALT "C."). The decision is
    a whitelist now: every known verdict is explicitly printed, filtered or dropped, and an UNKNOWN verdict is
    FILTER REFINE_UNKNOWN with a stderr warning - never silent, in neither direction."""
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "ACGT" * 2500 + "\n")
    pysam.faidx(str(ref))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge",
            "id_median", "id_min", "id_max", "status", "refine_read", "refine_status", "orig_start", "orig_end"]
    rows = [["c1", 3000, 3999, "BIG_CIGAR_DEL", 1000, 0, 3, 3, 0, 0, 0.999, 0.999, 1.0, "", "r1", "some_future_verdict", 3000, 3999],
            ["c1", 6000, 6999, "BIG_CIGAR_DEL", 1000, 0, 3, 3, 0, 0, 0.999, 0.999, 1.0, "", "r2", "unique", 6000, 6999]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out)) == 2      # not dropped either
    recs = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
    bad = next(r for r in recs if r[1] == "2999")
    assert "REFINE_UNKNOWN" in bad[6].split(";") and "REFINE_STATUS=some_future_verdict" in bad[7]
    good = next(r for r in recs if r[1] == "5999")
    assert good[6] == "PASS"
    assert any(l.startswith("##FILTER=<ID=REFINE_UNKNOWN") for l in out.read_text().splitlines())


def test_a_one_sided_row_whose_tail_dissolved_never_prints_pass(tmp_path):
    """M13's audited case (2678_C BND_49, round-11 audit): a CLIP_R_ONLY row whose STATUS says
    "tails are reference flank after trimming" has no junction evidence left - its clipped tail IS the reference -
    yet it printed PASS with SUPPORT 14 and ALT "C.". Such a row is dropped with a counter unless refine found a
    read that supports a junction after all (refine_status unique keeps it)."""
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "ACGT" * 2500 + "\n")
    pysam.faidx(str(ref))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge",
            "id_median", "id_min", "id_max", "status", "refine_read", "refine_status", "orig_start", "orig_end"]
    st = "tails are reference flank after trimming"
    rows = [["c1", 3000, 3000, "CLIP_R_ONLY", 0, 0, 14, 0, 14, 0, 0.999, 0.999, 1.0, st, "", "no_read", 3000, 3000],
            ["c1", 6000, 6000, "CLIP_R_ONLY", 0, 0, 5, 0, 5, 0, 0.999, 0.999, 1.0, st, "r1", "unique", 6000, 6000]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    write_vcf(str(tab), str(ref), str(out))
    recs = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
    assert not any(r[1] == "3000" for r in recs), recs
    assert any(r[1] == "6000" for r in recs)


def test_a_one_sided_row_is_judged_by_its_own_tail_not_by_its_pairs_status(tmp_path):
    """M13 on the row's own evidence (shuai, 2026-10-06). A pair no walk joined is split into its two one-sided rows
    (cmd_extend), and both rows inherit the PAIR's status. The drop read that string: "tails are reference flank
    after trimming" (either side's seed trimmed below 200 bp) and "seeds R/L a/b bp ...: shorter than the 200 bp a
    walk starts from" (a seed short before any trimming). So a row whose own seed is real novel sequence was dropped
    because it is short (circle_s3 148035: the 151 bp start of the bridged 2,993 bp insertion), or because the OTHER
    side dissolved (circle_s3 260589: a 7,161 bp L seed beside an R side trimmed to nothing; M40's shape). Every
    one-sided producer writes the row's known novel tail as `size`: a row with a tail prints as a BND carrying it, a
    row whose own tail is empty (its clipped bases are the reference flank, or it had none) is dropped."""
    import random
    rng = random.Random(11)
    seq = "".join(rng.choice("ACGT") for _ in range(10000))
    ref = tmp_path / "ref.fa"
    ref.write_text(f">c1\n{seq}\n")
    pysam.faidx(str(ref))
    short = "".join(rng.choice("ACGT") for _ in range(151))
    own = "".join(rng.choice("ACGT") for _ in range(400))
    fa = tmp_path / "ext.fa"
    fa.write_text(f">c1:3000-3000 CLIP_R_ONLY PARTIAL side=R allele=1/1 reads=3 len=151 read=a1 by=walk\n{short}\n"
                  f">c1:6000-6000 CLIP_L_ONLY PARTIAL side=L allele=1/1 reads=4 len=400 read=b1 by=walk\n{own}\n")
    split = "; paired by distance and no walk joins the two junctions: reported as one-sided breakpoints"
    short_st = "seeds R/L 151/0 bp after trimming: shorter than the 200 bp a walk starts from" + split
    flank_st = "tails are reference flank after trimming" + split
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge",
            "id_median", "id_min", "id_max", "status", "reads", "refine_status", "graph_status"]
    rows = [["c1", 3000, 3000, "CLIP_R_ONLY", 151, 151, 3, 3, 0, 0, 0.999, 0.999, 1.0, short_st, "a1,a2,a3", "no_read", "untested"],
            ["c1", 3001, 3001, "CLIP_L_ONLY", 0, 0, 2, 0, 2, 0, 0.999, 0.999, 1.0, short_st, "a4,a5", "no_read", "untested"],
            ["c1", 6000, 6000, "CLIP_L_ONLY", 400, 400, 4, 0, 4, 0, 0.999, 0.999, 1.0, flank_st, "b1,b2,b3,b4", "no_read", "untested"],
            ["c1", 5999, 5999, "CLIP_R_ONLY", 0, 0, 5, 5, 0, 0, 0.999, 0.999, 1.0, flank_st, "b5,b6,b7,b8,b9", "no_read", "untested"]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out), ins_fastas=[str(fa)]) == 2
    recs = {r[1]: r for r in (l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#"))}
    assert set(recs) == {"3000", "6000"}, sorted(recs)
    r = recs["3000"]
    assert r[4] == seq[2999] + short + "." and "ONE_SIDED=R" in r[7] and "PARTIAL_R=151" in r[7]
    r = recs["6000"]
    assert r[4] == "." + own + seq[5999] and "ONE_SIDED=L" in r[7] and "PARTIAL_L=400" in r[7]


def test_numeric_contig_name_is_not_dropped(tmp_path, capsys):
    """A refined table whose contig is the bare "20" (human b37) was read back as int64 and every
    row died as "contig not in the reference"; partners / refine_alt_contigs holding bare numeric
    names were silently dropped by their isinstance(str) checks. The candidates loader keeps them
    all str."""
    ref = tmp_path / "ref.fa"
    ref.write_text(">20\n" + "ACGT" * 2500 + "\n")
    pysam.faidx(str(ref))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r",
            "edge", "id_median", "id_min", "id_max", "status", "partners", "refine_status", "refine_alt_contigs"]
    rows = [["20", 3000, 4999, "BIG_CIGAR_DEL", 2000, 0, 5, 3, 2, 0, 0.999, 0.999, 1.0, "", "21", "unique", "7"]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out)) == 1
    assert "contig not in the reference" not in capsys.readouterr().err
    rec = [l for l in out.read_text().splitlines() if not l.startswith("#")][0].split("\t")
    assert rec[0] == "20" and rec[1] == "2999" and "SVTYPE=DEL" in rec[7]
    assert "PARTNER=21" in rec[7] and "ALT_CONTIGS=7" in rec[7]


def test_translocation_records_share_an_event(tmp_path):
    """finddel/translocation.py: the source DEL and the target INS of a cut-and-paste carry one INFO EVENT, SVCLASS,
    SOURCE and SOURCE_STRAND; a segment longer than the reads is flagged ALT_FROM_REFERENCE; the target's refine
    verdict `host_segment` is a printed one (M13 whitelist)."""
    import random
    from finddel.vcf_out import _seq_id
    rng = random.Random(3)
    seq = "".join(rng.choice("ACGT") for _ in range(20000))
    ref = tmp_path / "ref.fa"
    ref.write_text(f">c1\n{seq}\n")
    pysam.faidx(str(ref))
    seg = seq[2000:5000]                                   # source 2001-5000, pasted after 15000
    fa = tmp_path / "ins.fa"
    fa.write_text(f">c1:15000-15000 INS ins_size={len(seg)} del_size=0 reads=6 by=host_segment source=c1:2001-5000 strand=+\n{seg}\n")
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median",
            "id_min", "id_max", "status", "alt_seq", "event_id", "svclass", "source", "source_strand", "alt_from_reference",
            "tra_phased", "source_ref_reads", "refine_status"]
    rows = [["c1", 2001, 5000, "BIG_CIGAR_DEL", 3000, 0, 5, 5, 0, 0, 0.999, 0.999, 1.0, "", "", "TRA1", "TRANSLOCATION",
             "c1:2001-5000", "+", "", 0, "", "unique"],
            ["c1", 15000, 15000, "INS", 3000, 3000, 6, 3, 3, 0, None, None, None, "host-derived insertion", _seq_id(seg),
             "TRA1", "TRANSLOCATION", "c1:2001-5000", "+", 1, 0, "", "host_segment"]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out), ins_fastas=[str(fa)]) == 2
    text = out.read_text()
    for key in ("EVENT", "SVCLASS", "SOURCE", "SOURCE_STRAND", "ALT_FROM_REFERENCE", "TRA_PHASED", "SOURCE_REF_READS"):
        assert f"##INFO=<ID={key}," in text
    d, i = [l.split("\t") for l in text.splitlines() if not l.startswith("#")]
    for r in (d, i):
        assert "EVENT=TRA1" in r[7] and "SVCLASS=TRANSLOCATION" in r[7] and "SOURCE=c1:2001-5000" in r[7]
    assert "SVTYPE=DEL" in d[7] and "ALT_FROM_REFERENCE" not in d[7]
    assert "SVTYPE=INS" in i[7] and "ALT_FROM_REFERENCE" in i[7] and i[4] == seq[14999] + seg


def test_compound_haplotype_records_share_hap(tmp_path):
    """M78: refine's `hap_group` / `hap_members` become INFO HAP / HAP_MEMBERS on every member; a row without a
    group gets neither. Information only: FILTER and the records themselves are unchanged."""
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + _rand(30000, 5) + "\n")
    pysam.faidx(str(ref))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max",
            "status", "refine_status", "hap_group", "hap_members"]
    members = "0;1"
    rows = [["c1", 10001, 10170, "BIG_CIGAR_DEL", 170, 0, 2, 2, 0, 0, 0.999, 0.999, 1.0, "", "unique", "H1", members],
            ["c1", 12501, 12668, "BIG_CIGAR_DEL", 168, 0, 2, 2, 0, 0, 0.999, 0.999, 1.0, "", "unique", "H1", members],
            ["c1", 15001, 15169, "BIG_CIGAR_DEL", 169, 0, 8, 8, 0, 0, 0.999, 0.999, 1.0, "", "unique", "", ""]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out)) == 3
    text = out.read_text()
    assert "##INFO=<ID=HAP," in text and "##INFO=<ID=HAP_MEMBERS," in text
    recs = [l.split("\t") for l in text.splitlines() if not l.startswith("#")]
    assert "HAP=H1" in recs[0][7] and "HAP=H1" in recs[1][7] and "HAP=" not in recs[2][7]
    assert "HAP_MEMBERS=finddel_DEL_2;" in recs[0][7] + ";" and "HAP_MEMBERS=finddel_DEL_1;" in recs[1][7] + ";"
    assert all(r[6] == "PASS" for r in recs)


def test_junction_identities_strands_and_graph_counts_are_information(tmp_path):
    """2026-10-03: the audit's UNPROVEN evidence written as INFO, never as a filter. refine's `junction_ids` gives
    JUNCTION_N995 / JUNCTION_ID per junction and STRAIN_MISMATCH when >= 3 reads at >= 0.995 carry one junction and
    none the other; the junction graph's columns give GRAPH_*; the supporting reads' strands at POS give STRANDS from
    the BAM. Every record stays PASS."""
    import random, subprocess
    rng = random.Random(3)
    ref = "".join(rng.choice("ACGT") for _ in range(60000))
    (tmp_path / "ref.fa").write_text(">c1\n" + ref + "\n"); pysam.faidx(str(tmp_path / "ref.fa"))
    A, B = 20000, 20500
    junction = ref[A - 6000:A] + ref[B:B + 6000]
    reads = {}
    for i in range(4):   # four carriers, three forward and one reverse (minimap2 reports the strand it maps)
        s_ = junction[1000 * i:1000 * i + 8000]
        reads[f"j{i}"] = s_ if i < 3 else s_.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    with open(tmp_path / "reads.fa", "w") as fh:
        for n, s_ in reads.items():
            fh.write(f">{n}\n{s_}\n")
    subprocess.run(f"minimap2 -ax map-hifi -Y {tmp_path}/ref.fa {tmp_path}/reads.fa 2>/dev/null | samtools sort -o {tmp_path}/a.bam - && samtools index {tmp_path}/a.bam", shell=True, check=True)
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max",
            "status", "reads", "refine_status", "junction_ids", "graph_status", "graph_support", "graph_ref", "graph_other", "graph_af"]
    rows = [["c1", A + 1, B, "BIG_CIGAR_DEL", B - A, 0, 4, 4, 0, 0, 0.999, 0.998, 1.0, "", "j0,j1,j2,j3", "unique",
             "R:0.9990,0.9995,0.9985;L:0.9840,0.9810", "selected", 4, 12, "", 0.25],
            ["c1", 30001, 30400, "BIG_CIGAR_DEL", 400, 0, 2, 2, 0, 0, 0.999, 0.998, 1.0, "", "zz1,zz2", "unique",
             "R:0.9990,0.9995;L:0.9990", "selected", 2, 5, "row7:1", 0.286],
            ["c1", 40001, 40400, "BIG_CIGAR_DEL", 400, 0, 2, 2, 0, 0, 0.999, 0.998, 1.0, "", "", "unique", "", "", "", "", "", ""]]
    t = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(t, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(t), str(tmp_path / "ref.fa"), str(out), min_support=1, bam_path=str(tmp_path / "a.bam")) == 3
    text = out.read_text()
    for tag in ("STRANDS", "JUNCTION_N995", "JUNCTION_ID", "STRAIN_MISMATCH", "GRAPH_SUPPORT", "GRAPH_STATUS"):
        assert f"##INFO=<ID={tag}," in text
    recs = [l.split("\t") for l in text.splitlines() if not l.startswith("#")]
    i0 = recs[0][7]
    assert "STRANDS=3,1" in i0 and "JUNCTION_N995=R:3/3,L:0/2" in i0 and "JUNCTION_ID=R:0.9990,L:0.9825" in i0
    assert ";STRAIN_MISMATCH" in i0 and "GRAPH_SUPPORT=4" in i0 and "GRAPH_REF=12" in i0 and "GRAPH_STATUS=selected" in i0 and "GRAPH_AF=0.25" in i0 and "GRAPH_OTHER" not in i0
    i1 = recs[1][7]
    assert "JUNCTION_N995=R:2/2,L:1/1" in i1 and "STRAIN_MISMATCH" not in i1 and "GRAPH_OTHER=row7:1" in i1 and "STRANDS" not in i1
    i2 = recs[2][7]
    assert "JUNCTION" not in i2 and "GRAPH_" not in i2 and "STRANDS" not in i2
    assert all(r[6] == "PASS" for r in recs)


def test_an_insertion_moved_over_an_exact_core_is_rotated_m55():
    """M68 writes an insertion left of the reads' placement over reference the insert covers and keeps the ALT the
    reads' bases. With an att core O the shifted reference IS the insert's suffix: "body O" after O equals "O body"
    before it, and only the rotated ALT keeps the haplotype hl O body O hr. An approximate shift (no exact suffix)
    is left as it is."""
    import types
    from finddel.vcf_out import _rotate_for_shift
    hl, core, hr, body = "ACGTTGCA" * 10, "GATTACAGATTACC", "TTGGCCAA" * 10, "CCCCGGGGAAAATTTT" * 20

    class Fa:
        def fetch(self, c, a, b):
            return (hl + core + hr)[a:b]
    o = len(hl) + len(core)                     # reads' placement: after the last base of O
    p = len(hl)                                 # M68's placement: before O
    r = types.SimpleNamespace(orig_start=o)
    alt = _rotate_for_shift(Fa(), "c", r, p, body + core)
    assert alt == core + body
    ref = hl + core + hr
    assert ref[:p] + alt + ref[p:] == ref[:o] + body + core + ref[o:]       # one haplotype
    assert _rotate_for_shift(Fa(), "c", r, p, body + "A" * len(core)) == body + "A" * len(core)
    assert _rotate_for_shift(Fa(), "c", types.SimpleNamespace(orig_start=""), p, body) == body


def test_only_the_exact_part_of_a_shift_rotates_the_alt_m55():
    """refine left-aligns exactly over a core (exact_shift k) and M68's approximate probes may slide further: only
    the exact part is a rotation of the reads' haplotype, so the ALT is rotated by k and not by the whole move."""
    import types
    from finddel.vcf_out import _rotate_for_shift
    hl, core, hr, body = "ACGTTGCA" * 10, "GATTACAGATTACC", "TTGGCCAA" * 10, "CCCCGGGGAAAATTTT" * 20

    class Fa:
        def fetch(self, c, a, b):
            return (hl + core + hr)[a:b]
    o = len(hl) + len(core)
    r = types.SimpleNamespace(orig_start=o, exact_shift=str(len(core)))
    assert _rotate_for_shift(Fa(), "c", r, len(hl) - 60, body + core) == core + body     # exact part only


def test_a_row_takes_only_its_own_partial_tails():
    # 543_C 1773313: a 2-read pair row whose own tails dissolved shares its site with the 23-read allele's seeds; by
    # position it took them and the junction graph fitted that allele's reads to it
    from finddel.vcf_out import owned_partials
    partial = {"c": [(100, "R", 1, "A" * 6000, "big1"), (100, "L", 1, "C" * 6000, "big1"), (100, "R", 1, "G" * 80, "small1"),
                     (100, "L", 1, "T" * 90, "")]}
    got = owned_partials(partial, "c", (100,), ["small1", "small2"])
    assert sorted(x[3][:1] for x in got) == ["G", "T"]          # its own tail and the unnamed (old) one, never big1's
    assert len(owned_partials(partial, "c", (100,), ["big1", "big2"])) == 3
    assert len(owned_partials(partial, "c", (100,), [])) == 4    # no names: position only


def test_a_one_sided_row_prints_only_the_tail_its_own_reads_wrote(tmp_path, capsys):
    """A BND's ALT tail is the row's own known tail, never a PARTIAL record picked by position (251238a's rule for the
    graph and the linker, now in vcf_out). Every one-sided producer writes the row's known tail as `size` and as ONE
    PARTIAL record at its junction named by its first read (F8, 8780709); refine keeps that junction in orig_start.
    Picked by position (the closest PARTIAL within 1 kb, the last record written at that distance), a row took
    another row's tail: prophage_s3 539566 (a split-back side whose seed is reference flank, size 0, refine unique)
    printed the pair's untrimmed 3,369 bp seed, which is reference sequence; circle_s3 725618 (2,352 bp known tail)
    printed the 4,230 bp tail of a 1-read row at the same base; a row sharing reads with another row at its junction
    (circle_s3 725619: both rows hold the same three reads) must still print its own."""
    import random
    rng = random.Random(5)
    seq = "".join(rng.choice("ACGT") for _ in range(10000))
    ref = tmp_path / "ref.fa"
    ref.write_text(f">c1\n{seq}\n")
    pysam.faidx(str(ref))
    flank_seed = seq[3000:6369]                       # the pair's untrimmed seed: reference sequence after POS
    own = "".join(rng.choice("ACGT") for _ in range(400))
    other = "".join(rng.choice("ACGT") for _ in range(600))
    shared = "".join(rng.choice("ACGT") for _ in range(700))
    demoted = "".join(rng.choice("ACGT") for _ in range(300))
    same_len = "".join(rng.choice("ACGT") for _ in range(400))     # another row's tail of this row's length
    fa = tmp_path / "ins.fa"
    fa.write_text(f">c1:3000-3000 INS_PAIR PARTIAL side=R allele=1/1 reads=2 len={len(flank_seed)} read=a1 by=consensus\n{flank_seed}\n"
                  f">c1:6000-6000 CLIP_L_ONLY PARTIAL side=L allele=1/1 reads=4 len=400 read=b1 by=consensus\n{own}\n"
                  f">c1:6000-6000 CLIP_L_ONLY PARTIAL side=L allele=1/1 reads=1 len=600 read=x9 by=consensus\n{other}\n"
                  f">c1:6000-6000 CLIP_L_ONLY PARTIAL side=L allele=1/1 reads=1 len=400 read=x8 by=consensus\n{same_len}\n"
                  f">c1:6000-6000 CLIP_L_ONLY PARTIAL side=L allele=1/1 reads=2 len=700 read=b2 by=consensus\n{shared}\n"
                  f">c1:8000-8000 CLIP_R_ONLY PARTIAL side=R allele=1/1 reads=3 len=600 read=y1 by=consensus\n{other}\n")
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge",
            "id_median", "id_min", "id_max", "status", "reads", "refine_status", "orig_start", "refine_tail"]
    rows = [["c1", 3000, 3000, "CLIP_R_ONLY", 0, 0, 2, 2, 0, 0, 0.999, 0.999, 1.0, "split back", "a1,a2", "unique", 3000, ""],
            # refine moved the row 1 bp; its producer wrote the tail at orig_start 6000
            ["c1", 5999, 5999, "CLIP_L_ONLY", 400, 400, 4, 0, 4, 0, 0.999, 0.999, 1.0, "one-sided", "b1,b2,b3,b4", "unique", 6000, ""],
            ["c1", 6000, 6000, "CLIP_L_ONLY", 700, 700, 2, 0, 2, 0, 0.999, 0.999, 1.0, "one-sided", "b2,b1", "graph_unsupported", 6000, ""],
            # a two-sided row refine reduced to this breakpoint: its tail is refine_tail, whatever lies at its base
            ["c1", 8000, 8000, "CLIP_R_ONLY", 300, 300, 3, 3, 0, 0, 0.999, 0.999, 1.0, "one-sided", "y1,y2,y3", "one_sided", 8000, demoted],
            # a known tail no record of its own reads holds (a table older than the producer contract): no sequence, counted
            ["c1", 9000, 9000, "CLIP_R_ONLY", 500, 500, 2, 2, 0, 0, 0.999, 0.999, 1.0, "one-sided", "z1,z2", "unique", 9000, ""]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out), ins_fastas=[str(fa)]) == 4
    recs = {r[1]: r for r in (l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#"))}
    assert set(recs) == {"3000", "5999", "8000", "9000"}, sorted(recs)
    r = recs["3000"]                                  # no tail of its own: a breakend without sequence
    assert r[4] == seq[2999] + "." and "PARTIAL_R" not in r[7], r[4][:40]
    r = recs["5999"]
    assert r[4] == "." + own + seq[5998] and "PARTIAL_L=400;" in r[7] and "ALLELES" not in r[7], r[7][:80]
    r = recs["8000"]
    assert r[4] == seq[7999] + demoted + "." and "PARTIAL_R=300;" in r[7], r[7][:80]
    assert recs["9000"][4] == seq[8999] + "." and "1 one-sided record(s) claim a known tail" in capsys.readouterr().err


def test_af_counts_the_allele_and_the_reference_at_the_same_points(tmp_path):
    """M120: SPANNING counts the reference reads through ONE point (POS +- 300); an insertion's SUPPORT is the union of
    the reads at its two junctions (L: host | insert, R: insert | host), two points on the carrier haplotype. AF =
    SUPPORT / (SUPPORT + SPANNING) read an insertion at two points against the reference at one and was too high by
    +0.09 on the stress sets (stress_circle s1 1062815: 32 + 25 junction reads, 44 in their union, 53 reference
    reads, AF 0.454 for a truth of 0.3). Every point where the record is read is a point where the reference is
    read: AF = sum of the allele's reads per junction / (the same + the reference reads at each junction's point)."""
    ref = tmp_path / "ref.fa"; ref.write_text(">c1\n" + "ACGT" * 2500 + "\n"); pysam.faidx(str(ref))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge",
            "id_median", "id_min", "id_max", "status", "spanning_reads"]
    rows = [["c1", 5000, 5000, "INS", 3000, 3000, 44, 32, 25, 0, 0.999, 0.999, 1.0, "", 53],         # two junctions
            ["c1", 7000, 7000, "CLIP_R_ONLY", 3000, 0, 10, 10, 0, 0, 0.999, 0.999, 1.0, "", 40],     # one junction
            ["c1", 8001, 8500, "BIG_CIGAR_DEL", 500, 0, 16, 16, 16, 0, 0.999, 0.999, 1.0, "", 50]]   # one adjacency
    tab = tmp_path / "t.tsv"; pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out), min_support=1) == 3
    af = {l.split("\t")[1]: dict(kv.split("=", 1) for kv in l.split("\t")[7].split(";") if "=" in kv)["AF"]
          for l in out.read_text().splitlines() if not l.startswith("#")}
    assert float(af["5000"]) == round(57 / (57 + 2 * 53), 3)      # was 44 / (44 + 53) = 0.454
    assert float(af["7000"]) == 0.2                                # one point: 10 / (10 + 40), as before
    assert float(af["8000"]) == round(16 / (16 + 50), 3)           # one adjacency read against POS (and END)


def test_a_row_the_graph_selected_prints_whatever_refines_verdict_was(tmp_path):
    """Round 28, 6a / 6b: refine annotates, the junction graph decides. A row whose refine verdict is in the dropped
    set (`repeat`, `mixed`) prints when a chosen walk of the graph holds it (graph_status selected: a repeat row whose
    operation a chosen compound carries, 6b); without that it is dropped as before."""
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "ACGT" * 2500 + "\n")
    pysam.faidx(str(ref))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge",
            "id_median", "id_min", "id_max", "status", "refine_read", "refine_status", "graph_status", "orig_start", "orig_end"]
    rows = [["c1", 3000, 3999, "BIG_CIGAR_DEL", 1000, 0, 3, 3, 0, 0, 0.999, 0.999, 1.0, "", "r1", "repeat", "selected", 3000, 3999],
            ["c1", 6000, 6999, "BIG_CIGAR_DEL", 1000, 0, 3, 3, 0, 0, 0.999, 0.999, 1.0, "", "r2", "repeat", "", 6000, 6999],
            ["c1", 8000, 8499, "BIG_CIGAR_DEL", 500, 0, 3, 3, 0, 0, 0.999, 0.999, 1.0, "", "r3", "mixed", "unsupported", 8000, 8499]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out)) == 1
    recs = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
    assert [r[1] for r in recs] == ["2999"] and "REFINE_STATUS=repeat" in recs[0][7] and "GRAPH_STATUS=selected" in recs[0][7]
    assert "REFINE_UNKNOWN" not in recs[0][6]
def _sorted_case(tmp_path):
    """Two contigs in the reference order c2, c10 (a string sort puts c10 first); on each a BND at start S and a
    DEL at start S. The BND is written at POS S, the DEL at POS S - 1 (its anchor base), so a table sorted by
    `start` with the BND first writes them out of order (M167: stress_circle s1 BND 422122 before DEL 422121)."""
    ref = tmp_path / "ref.fa"
    seq = "ACGT" * 2500
    ref.write_text(f">c2\n{seq}\n>c10\n{seq}\n")
    pysam.faidx(str(ref))
    tail = "TTTTGGGG" * 40
    fa = tmp_path / "ins.fa"
    fa.write_text(f">c2:5000-5000 CLIP_R_ONLY PARTIAL side=R allele=1/1 reads=2 len={len(tail)} read=r1\n{tail}\n"
                  f">c10:5000-5000 CLIP_R_ONLY PARTIAL side=R allele=1/1 reads=2 len={len(tail)} read=r3\n{tail}\n")
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max", "status", "reads"]
    rows = [["c10", 5000, 5000, "CLIP_R_ONLY", len(tail), len(tail), 2, 2, 0, 0, 0.999, 0.999, 1.0, "", "r3,r4"],
            ["c10", 5000, 5299, "BIG_CIGAR_DEL", 300, 0, 3, 3, 0, 0, 0.999, 0.999, 1.0, "", "d3,d4,d5"],
            ["c2", 5000, 5000, "CLIP_R_ONLY", len(tail), len(tail), 2, 2, 0, 0, 0.999, 0.999, 1.0, "", "r1,r2"],
            ["c2", 5000, 5299, "BIG_CIGAR_DEL", 300, 0, 3, 3, 0, 0, 0.999, 0.999, 1.0, "", "d0,d1,d2"],
            ["c2", 2000, 2000, "CLIP_R_ONLY", 0, 0, 2, 2, 0, 0, 0.999, 0.999, 1.0, "", "z1,z2"]]   # dissolved, not written
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out), ins_fastas=[str(fa)]) == 4
    return out


def test_records_are_sorted_by_written_pos_in_reference_contig_order(tmp_path):
    """M167: the VCF is sorted by the POS it WRITES (DEL / REP / DUP / INV at start - 1, INS / BND at start), contigs in
    the reference's order; a sort by the table's `start` left a BND at S before a DEL at S - 1 and tabix refused the
    file. Deterministic: ties broken by SVTYPE, then the record id."""
    out = _sorted_case(tmp_path)
    recs = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
    assert [r[0] for r in recs] == ["c2", "c2", "c10", "c10"]
    for ctg in ("c2", "c10"):
        pos = [int(r[1]) for r in recs if r[0] == ctg]
        assert pos == sorted(pos), (ctg, pos)
    assert [(r[0], r[1], r[7].split(";")[0]) for r in recs][:2] == [("c2", "4999", "SVTYPE=DEL"), ("c2", "5000", "SVTYPE=BND")]


_TABIX = "/home/shuaiw/miniconda3/envs/sv_bench/bin/tabix"
_BGZIP = "/home/shuaiw/miniconda3/envs/sv_bench/bin/bgzip"


@pytest.mark.skipif(not (shutil.which("tabix") or (os.path.exists(_TABIX) and os.path.exists(_BGZIP))), reason="tabix / bgzip not installed")
def test_the_written_vcf_indexes_with_tabix(tmp_path):
    """The written file is what `bgzip | tabix -p vcf` accepts (truvari, IGV and bcftools index it)."""
    out = _sorted_case(tmp_path)
    tabix, bgzip = (shutil.which("tabix") or _TABIX), (shutil.which("bgzip") or _BGZIP)
    gz = str(out) + ".gz"
    with open(gz, "wb") as fh:
        subprocess.run([bgzip, "-c", str(out)], stdout=fh, check=True)
    r = subprocess.run([tabix, "-p", "vcf", gz], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


def _info_grammar_ok(vcf_path):
    """VCF 4.2 INFO: `key=value;key=value`, a key matches [A-Za-z_][0-9A-Za-z_.]*, a value holds no ';', '=' or
    whitespace (a list-valued field separates its values by ','). Returns the offending pairs."""
    bad = []
    for l in open(vcf_path):
        if l.startswith("#"):
            continue
        for kv in l.rstrip("\n").split("\t")[7].split(";"):
            k, _, v = kv.partition("=")
            if not re.fullmatch(r"[A-Za-z_][0-9A-Za-z_.]*", k) or re.search(r"[;=\s]", v):
                bad.append(kv)
    return bad


def test_info_values_obey_the_vcf_grammar_and_a_multi_block_source_round_trips(tmp_path):
    """M168: `source` of a host-derived insertion is a ';'-joined block list (haplotype.py); written raw, the ';'
    split the INFO field and every block after the first became a bogus key (strain sau_B2 F1 DDUP5, real 108_C /
    1230_C / 2678_C / 3589_C: bcftools "Invalid tag name"). SOURCE is a list (Number=., ','-separated) and every
    free-text value goes through `_info_safe`; pysam reads the file back and each SOURCE block parses."""
    import random
    from finddel.vcf_out import _seq_id
    from finddel.translocation import parse_anchor
    rng = random.Random(3)
    seq = "".join(rng.choice("ACGT") for _ in range(20000))
    ref = tmp_path / "ref.fa"
    ref.write_text(f">c1\n{seq}\n")
    pysam.faidx(str(ref))
    ins = seq[2000:3000] + seq[4000:5000]
    fa = tmp_path / "ins.fa"
    fa.write_text(f">c1:15000-15000 INS ins_size={len(ins)} del_size=0 reads=6 by=host_segment\n{ins}\n")
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median",
            "id_min", "id_max", "status", "alt_seq", "event_id", "svclass", "source", "source_strand", "alt_from_reference",
            "tra_phased", "source_ref_reads", "refine_status", "refine_read", "refine_alt_contigs", "partners",
            "partner_event", "partner_match", "partner_identity", "reads", "tandem_repeat"]
    rows = [["c1", 15000, 15000, "INS", 2000, 2000, 6, 3, 3, 0, 0.999, 0.998, 1.0, "host-derived insertion of a;b, two blocks; x=y",
             _seq_id(ins), "DDUP1", "DISPERSED_DUP", "c1:2001-3000:+;c1:4001-5000:-", "-", 1, "", "4,5", "unique",
             "read one;two", "ctg;9", "21:1", "INS:2000", "0.99,1.0", 0.995, "r1,r2", ""]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out), ins_fastas=[str(fa)]) == 1
    assert _info_grammar_ok(str(out)) == []
    text = out.read_text()
    assert "##INFO=<ID=SOURCE,Number=.," in text
    with pysam.VariantFile(str(out)) as vf:
        rec = next(iter(vf))
        src = rec.info["SOURCE"]
        assert tuple(src) == ("c1:2001-3000:+", "c1:4001-5000:-")
        assert [parse_anchor(x)[:3] for x in src] == [("c1", 2001, 3000), ("c1", 4001, 5000)]
        assert rec.info["SVCLASS"] == "DISPERSED_DUP" and rec.info["EVENT"] == "DDUP1"


def _spanning_bam(tmp_path, pos=10000):
    """A BAM built read by read at one locus (0-based `pos`): 10 reference reads, 2 reference reads whose alignment
    carries a 60 bp deletion 1 kb BEFORE the locus (outside the junction window: reference reads here), 5 carriers
    of a 300 bp CIGAR insertion at the locus, 3 carriers of a 300 bp CIGAR deletion starting there, 2 carriers of a
    1,500 bp deletion, and a secondary alignment. Every read spans pos +- 300 at MAPQ 60 and identity 1.0 (NM holds
    only the event bases, which read_identity excludes)."""
    import itertools
    hdr = {"HD": {"VN": "1.0", "SO": "coordinate"}, "SQ": [{"LN": 20000, "SN": "c1"}]}
    bam = tmp_path / "s.bam"
    rng = __import__("random").Random(2)
    def seq(n):
        return "".join(rng.choice("ACGT") for _ in range(n))
    reads = []
    k = itertools.count()
    def add(start, cigar, qlen, nm, flag=0, name=None):
        a = pysam.AlignedSegment()
        a.query_name = name or f"r{next(k)}"
        a.query_sequence = seq(qlen)
        a.flag = flag
        a.reference_id = 0
        a.reference_start = start
        a.mapping_quality = 60
        a.cigarstring = cigar
        a.set_tag("NM", nm)
        reads.append(a)
    for _ in range(2):
        add(pos - 3000, "2000M60D1940M", 3940, 60)                  # far small deletion: reference at pos
    for _ in range(10):
        add(pos - 2000, "4000M", 4000, 0)                            # reference reads
    for _ in range(5):
        add(pos - 2000, "2000M300I2000M", 4300, 300)                 # insertion carriers at pos
    for _ in range(3):
        add(pos - 2000, "2000M300D1700M", 3700, 300)                 # 300 bp deletion carriers (pos .. pos+300)
    for _ in range(2):
        add(pos - 2000, "2000M1500D500M", 2500, 1500)                # 1,500 bp deletion carriers
    add(pos - 2000, "4000M", 4000, 0, flag=256, name="sec")          # a secondary: not a read at this locus
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as fh:
        for a in sorted(reads, key=lambda a: a.reference_start):
            fh.write(a)
    pysam.index(str(bam))
    return str(bam)


def test_spanning_counts_only_reads_without_an_event_in_the_junction_window(tmp_path):
    """M170: SPANNING (the AF denominator's reference reads) counted the carriers of a CIGAR insertion and of CIGAR
    deletions shorter than 1,000 bp as reference reads (stress_near s1 DEL 854470: SPANNING 63 for 37 reference
    reads, AF 0.29 for 0.42). A reference read at a point is one whose alignment covers the window with fewer than
    LARGE (50) inserted + deleted bases inside it (`haplotype.crosses` with its MARGIN = 200, the one definition of
    crossing a junction); an indel outside the window does not make it a carrier here."""
    from finddel.vcf_out import _spanning
    bam_path = _spanning_bam(tmp_path)
    with pysam.AlignmentFile(bam_path) as bam:
        assert _spanning(bam, "c1", 10001) == 12                      # 1-based position of 0-based 10000
        assert _spanning(bam, "c1", 10301) == 12 + 5                  # END + 1 of the 300 bp deletion: its carriers are out, the
                                                                        # insertion 300 bp upstream is outside the 200 bp window
        assert _spanning(bam, "c1", 9001) == 10 + 5 + 3 + 2           # at the far deletion only its 2 carriers drop out; the
                                                                        # 20 reads whose events lie 1 kb away are reference reads there
    ref = tmp_path / "ref.fa"
    ref.write_text(">c1\n" + "ACGT" * 5000 + "\n")
    pysam.faidx(str(ref))
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max", "status", "reads"]
    rows = [["c1", 10001, 10300, "BIG_CIGAR_DEL", 300, 0, 3, 3, 0, 0, 0.999, 0.999, 1.0, "", "r17,r18,r19"]]
    tab = tmp_path / "t.tsv"
    pd.DataFrame(rows, columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    assert write_vcf(str(tab), str(ref), str(out), bam_path=bam_path) == 1
    info = dict(kv.split("=", 1) for kv in [l for l in out.read_text().splitlines() if not l.startswith("#")][0].split("\t")[7].split(";") if "=" in kv)
    assert (info["SPANNING"], info["SPANNING_END"]) == ("12", "17")
    assert abs(float(info["AF"]) - 6 / (6 + 12 + 17)) < 1e-3           # the allele and the reference at the same two points (M120)
