"""bench/build_strain_case.py (strain_v1): the pieces that decide what a case contains, on synthetic data (seconds,
no isolate file).

Contract tested: the subsampling is seeded and nested across r (a draw at r = 0.3 is a subset of the draw at r = 1,
which is a subset of r = 3), excluded donor reads leave the pool without changing the draw; read prefixes and
sources.tsv round trip; the truth lift onto a toy co-assembly (an event beside a 100 bp relative-specific insert is
unliftable, an event in a region the co-assembly lacks is absent, events elsewhere lift exactly, a minus-strand
contig reverses coordinates and reverse-complements the INS sequence); paftools.js call parsing; host_win blocks no
relative alignment covers; evaluate.py scores a TP on the lifted contig.
"""
import random
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

BENCH = Path(__file__).resolve().parents[1] / "bench"
sys.path.insert(0, str(BENCH))
import build_strain_case as bsc  # noqa: E402


def _seq(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_subsampling_is_seeded_and_nested_across_r():
    names = [f"m64/{i}/ccs" for i in range(20000)]
    key = bsc.stream_key("rel", "ISO1", 1)
    draws = {f: {n for n in names if bsc.keep_read(key, n, f)} for f in (0.05, 0.15, 0.45)}
    assert draws[0.05] < draws[0.15] < draws[0.45]                      # nested: paired across r
    for f, d in draws.items():
        assert abs(len(d) / len(names) - f) < 0.02                         # the fraction is honoured
    again = {n for n in names if bsc.keep_read(bsc.stream_key("rel", "ISO1", 1), n, 0.15)}
    assert again == draws[0.15]                                            # seeded: reproducible
    other = {n for n in names if bsc.keep_read(bsc.stream_key("rel", "ISO1", 2), n, 0.15)}
    assert len(other & draws[0.15]) < 0.3 * len(other)                     # another seed is another draw
    other_iso = {n for n in names if bsc.keep_read(bsc.stream_key("rel", "ISO2", 1), n, 0.15)}
    assert other_iso != draws[0.15]                                        # own stream per isolate


def test_prefixes_exclusion_and_sources_round_trip(tmp_path):
    rng = random.Random(3)
    fq = tmp_path / "iso.fq"
    with open(fq, "w") as fh:
        for i in range(500):
            s = _seq(50, rng)
            fh.write(f"@read{i} extra words\n{s}\n+\n{'J' * 50}\n")
    key = bsc.stream_key("rel", "ISO1", 1)
    full = list(bsc.subsample_fastq(str(fq), 0.5, key, "rel1_"))
    kept_names = [o for _, o, _, _ in full]
    excl = set(kept_names[:10])
    part = list(bsc.subsample_fastq(str(fq), 0.5, key, "rel1_", exclude=excl))
    assert [o for _, o, _, _ in part] == kept_names[10:]                  # exclusion after the draw: the rest unchanged
    assert all(p.startswith("rel1_") and p == "rel1_" + o for p, o, _, _ in part)
    rows = [(p, "rel", "ISO1", "B2", "99.77") for p, _, _, _ in part] + [("host_r1", "host", "H", "host", "100"),
                                                                         ("bg3_x", "bg", "B", "bg3", "")]
    pd.DataFrame(rows, columns=["read", "role", "isolate", "bin", "ani"]).to_csv(tmp_path / "sources.tsv", sep="\t", index=False)
    back = bsc.read_sources(str(tmp_path / "sources.tsv"))
    assert len(back) == len(rows) and back.loc[back.read == "host_r1", "ani"].item() == "100"
    assert back.loc[back.read == "bg3_x", "ani"].item() == ""
    assert {bsc.role_of(n) for n in back.read} == {"rel1", "host", "bg3"}


def _toy_coassembly(tmp_path):
    """host_win 40 kb; contig A = host[0:20000] with a 100 bp insert after host base 12000; contig B = rc(host
    20000-30000); host 30001-40000 absent from the co-assembly."""
    rng = random.Random(7)
    h = _seq(40000, rng)
    ins = _seq(100, rng)
    a = h[:12000] + ins + h[12000:20000]
    b = bsc.rc(h[20000:30000])
    (tmp_path / "host_win.fa").write_text(">host_win\n" + h + "\n")
    (tmp_path / "coasm.fa").write_text(">A\n" + a + "\n>B\n" + b + "\n")
    subprocess.run(f"minimap2 -cx asm5 {tmp_path}/coasm.fa {tmp_path}/host_win.fa > {tmp_path}/lift.paf 2>/dev/null",
                   shell=True, check=True)
    return h, bsc.read_paf(str(tmp_path / "lift.paf"))


def test_lift_classes_and_coordinates(tmp_path):
    h, recs = _toy_coassembly(tmp_path)
    s = "ACGT" * 50
    truth = pd.DataFrame([
        dict(contig="host_win", start=5000, end=5000, type="INS", size=200, ins_size=200, seq=s),     # lifts on A
        dict(contig="host_win", start=8001, end=8500, type="DEL", size=500, ins_size=0, seq=""),      # lifts on A
        dict(contig="host_win", start=12300, end=12300, type="INS", size=200, ins_size=200, seq=s),   # 100 bp insert in its flank
        dict(contig="host_win", start=25000, end=25000, type="INS", size=200, ins_size=200, seq=s),   # minus strand on B
        dict(contig="host_win", start=24000, end=24999, type="DEL", size=1000, ins_size=0, seq=""),   # minus strand on B
        dict(contig="host_win", start=35000, end=35000, type="INS", size=200, ins_size=200, seq=s),   # absent
    ])
    tl = bsc.lift_truth(truth, recs)
    assert list(tl.lift_class) == ["liftable", "liftable", "unliftable", "liftable", "liftable", "absent"]
    r = tl.iloc[0]; assert (r.lift_contig, r.lift_start, r.lift_end, r.lift_strand, r.lift_seq) == ("A", 5000, 5000, "+", s)
    r = tl.iloc[1]; assert (r.lift_contig, r.lift_start, r.lift_end) == ("A", 8001, 8500)
    # B = rc(host 20001-30000): host base x sits at B position 30001 - x
    r = tl.iloc[3]; assert (r.lift_contig, r.lift_start, r.lift_end, r.lift_strand) == ("B", 30001 - 25001, 30001 - 25001, "-")
    assert r.lift_seq == bsc.rc(s)
    r = tl.iloc[4]; assert (r.lift_contig, r.lift_start, r.lift_end) == ("B", 30001 - 24999, 30001 - 24000)
    # the lifted haplotype is the host haplotype: the deleted bases are the same sequence on the contig
    b = bsc.rc(h[20000:30000])
    assert b[r.lift_start - 1:r.lift_end] == bsc.rc(h[24000 - 1:24999])
    f3 = bsc.truth_in_lift_coords(tl)
    assert list(f3.contig) == ["A", "A", "B", "B"] and list(f3.host_start) == [5000, 8001, 25000, 24000]
    assert f3.iloc[3]["size"] == 1000
    wb = bsc.window_bases_by_contig(recs).set_index("contig")
    assert wb.loc["A", "win_bases_primary"] >= 19000 and wb.loc["B", "win_bases_primary"] >= 9900


def test_paftools_call_parsing_and_unaligned_blocks(tmp_path):
    lines = ["R\thost_win\t0\t30000",
             "V\thost_win\t12000\t12000\t1\t60\t-\tacgtacgtac" + "a" * 90 + "\trelctg\t12000\t12100\t+",
             "V\thost_win\t14999\t15199\t1\t60\t" + "c" * 200 + "\t-\trelctg\t15099\t15099\t+",
             "V\thost_win\t100\t101\t1\t60\ta\tg\trelctg\t100\t101\t+",
             "0 substitutions; ts/tv = NaN"]
    rows = bsc.parse_paftools_call(lines)
    assert rows == [("host_win", 12000, 12000, "INS", 100), ("host_win", 15000, 15199, "DEL", 200)]
    rng = random.Random(9)
    h = _seq(40000, rng)
    q = h[:12000] + _seq(100, rng) + h[12000:15000] + h[15200:30000]
    (tmp_path / "h.fa").write_text(">host_win\n" + h + "\n"); (tmp_path / "q.fa").write_text(">relctg\n" + q + "\n")
    subprocess.run(f"minimap2 -cx asm5 --cs {tmp_path}/h.fa {tmp_path}/q.fa 2>/dev/null | sort -k6,6 -k8,8n > {tmp_path}/d.paf",
                   shell=True, check=True)
    call = subprocess.run(f"paftools.js call -l 50 -L 50 {tmp_path}/d.paf", shell=True, check=True, capture_output=True, text=True).stdout
    got = bsc.parse_paftools_call(call.splitlines())
    # the aligner places each gap anywhere inside its chance homology with the flank (a few bases)
    assert any(t == "INS" and sz == 100 and st == en and abs(st - 12000) <= 5 for _, st, en, t, sz in got)
    assert any(t == "DEL" and sz == 200 and abs(st - 15001) <= 5 for _, st, _, t, sz in got)
    assert bsc.unaligned_blocks(bsc.read_paf(str(tmp_path / "d.paf")), "host_win", 40000) == \
        [("host_win", 30001, 40000, "unaligned_boundary", 10000)]


def test_names_and_bins():
    assert bsc.parse_bins("mix") == (["B2", "B3", "B4"], "mix")
    assert bsc.parse_bins("B2,B3,B4") == (["B2", "B3", "B4"], "mix")
    assert bsc.parse_bins("none") == ([], "none")
    assert bsc.parse_bins("B2+B4") == (["B2", "B4"], "B2B4")
    assert bsc.case_name("kpn", "B3", 1.0, "F3", 1, 1) == "kpn_B3_r1_F3_bg1_s1"
    assert bsc.mixture_name("sau", "B2", 0.3, 0, 2) == "mix_sau_B2_r0.3_bg0_s2"


def test_evaluate_scores_a_tp_on_the_lifted_contig(tmp_path):
    h, recs = _toy_coassembly(tmp_path)
    s = _seq(3000, random.Random(11))
    truth = pd.DataFrame([dict(contig="host_win", start=25000, end=25000, type="INS", size=3000, ins_size=3000, af=0.3,
                               seq=s, allele="")])
    f3 = bsc.truth_in_lift_coords(bsc.lift_truth(truth, recs))
    cd = tmp_path / "case"; cd.mkdir()
    f3.to_csv(cd / "truth.tsv", sep="\t", index=False)
    pos = int(f3.iloc[0].start)
    b = bsc.rc(h[20000:30000])
    ref_base = b[pos - 1]
    vcf = ("##fileformat=VCFv4.2\n##contig=<ID=B,length=10000>\n"
           '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">\n##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="l">\n'
           '##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n'
           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
           f"B\t{pos}\tfinddel_INS_1\t{ref_base}\t{ref_base}{f3.iloc[0].seq}\t.\tPASS\tSVTYPE=INS;SVLEN=3000;END={pos}\n")
    (cd / "sim.finddel.vcf").write_text(vcf)
    (tmp_path / "manifest.tsv").write_text(f"case_dir\tset\taf\tdepth\tseed\n{cd}\tstrain\t0.3\t20\t1\n")
    subprocess.run([sys.executable, str(BENCH / "evaluate.py"), "--manifest", str(tmp_path / "manifest.tsv"), "--run", "t",
                    "--out-dir", str(tmp_path), "--caller", "Finddel=sim.finddel.vcf"], check=True, capture_output=True)
    m = pd.read_csv(tmp_path / "t_matches.tsv", sep="\t")
    assert m.loc[m.caller == "Finddel", "status"].tolist() == ["TP"]


# ------------------------------------------------------------------ bench/summarize_strain.py
import summarize_strain as ss  # noqa: E402


def test_record_classing_by_read_prefix():
    assert ss.classify_reads(["host_a", "host_m64/1/ccs/spk"]) == "host_only"
    assert ss.classify_reads(["rel1_a", "rel2_b"]) == "rel_only"
    assert ss.classify_reads(["rel1_a", "host_b"]) == "rel_mixed"
    assert ss.classify_reads(["rel1_a", "bg3_b"]) == "rel_mixed"
    assert ss.classify_reads(["bg1_a", "bg4_b"]) == "bg_only"
    assert ss.classify_reads(["bg1_a", "host_b"]) == "bg_mixed"
    assert ss.classify_reads([]) == "unknown" and ss.classify_reads(["m64/1/ccs"]) == "unknown"
    table = pd.DataFrame({"reads": ["host_x,host_y", "rel1_a,rel1_b,rel1_c,rel1_d,rel1_e,host_z"]})
    rec = {"reads5": ["rel1_a", "rel1_b", "rel1_c", "rel1_d", "rel1_e"]}
    names = ss.record_reads(rec, table)
    assert names[-1] == "host_z" and ss.classify_reads(names) == "rel_mixed"   # the full list, not the 5 names


def test_background_matching_through_the_lift(tmp_path):
    h, recs = _toy_coassembly(tmp_path)
    af0 = [("DEL", 8000), ("INS", 25000)]
    assert ss.to_host("host_win", 8000, []) == 8000
    assert ss.is_background("DEL", ss.to_host("host_win", 8030, []), af0)          # same type within 50 bp
    assert not ss.is_background("INS", 8030, af0)                                   # another type
    assert not ss.is_background("DEL", 8100, af0)                                   # too far
    # an F3 record on the minus-strand contig B: B position 5001 is host 25000
    hp = ss.to_host("B", 30001 - 25000, recs)
    assert hp == 25000 and ss.is_background("INS", hp, af0)
    assert ss.to_host("A", 5000, recs) == 5000
    assert ss.to_host("C", 10, recs) is None and not ss.is_background("INS", None, af0)


def test_asm_diff_matching():
    d = pd.DataFrame([("host_win", 21224, 21224, "INS", 1663), ("host_win", 162253, 175421, "DEL", 13169),
                      ("host_win", 348428, 363551, "unaligned_boundary", 15124)], columns=["contig", "start", "end", "type", "size"])
    assert ss.strain_explained(21224 + 400, 21224 + 400, d)
    assert ss.strain_explained(175000, 175420, d)                                   # END near the DEL's end
    assert ss.strain_explained(363500, 363500, d)                                    # a presence / absence boundary
    assert not ss.strain_explained(250000, 251000, d)
    assert not ss.strain_explained(None, None, d)


def test_lifted_truth_scoring_helpers():
    assert [ss.dim_label(v) for v in ("True", "False", "", "1.0", "0", "nan")] == ["True", "False", "none", "True", "False", "none"]
    assert ss.precision(["TP", "TP", "FP", "partial", "duplicate"]) == 0.5           # partial is no precision term
    assert ss.recall(["TP", "FN", "partial", "TP"]) == 0.5
    assert ss.filter_class("PASS") == "PASS" and ss.filter_class("REFINE_INCONSISTENT;LOW_IDENTITY") == "LOW_IDENTITY"
    assert ss.filter_class("LOWER_BOUND") == "other"


def test_giant_counts_partial_tails_and_alt_length(tmp_path):
    """SD_strain_v1_reading_giant.md: 6 LOWER_BOUND insertions with 185-198 kb PARTIAL_R tails (SVLEN 3,888 / 15,537)
    and 57-200 kb one-sided BND tails were not counted as giant: only |SVLEN| / END - POS was."""
    hdr = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    body = ("host_win\t808646\tfinddel_INS_23\tA\t<INS>\t.\tLOWER_BOUND\tSVTYPE=INS;END=808646;SVLEN=3888;LOWER_BOUND;PARTIAL_R=197650;PARTIAL_L=3888\n"
            f"host_win\t900\tfinddel_BND_1\tA\tA{'C' * 60000}.\t.\tPASS\tSVTYPE=BND;ONE_SIDED=R\n"
            "host_win\t1000\tfinddel_DEL_2\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=61000;SVLEN=-60000\n"
            "host_win\t2000\tfinddel_INS_3\tA\tACCCC\t.\tPASS\tSVTYPE=INS;END=2000;SVLEN=4;PARTIAL_L=1200,800\n")
    (tmp_path / "v.vcf").write_text(hdr + body)
    recs = ss.parse_vcf(str(tmp_path / "v.vcf"))
    got = [(r["id"],) + ss.giant_extent(r) for r in recs]
    assert got == [("finddel_INS_23", True, 197.65), ("finddel_BND_1", True, 60.0), ("finddel_DEL_2", True, 0.0),
                   ("finddel_INS_3", False, 1.2)]


def test_background_state_warns_when_a_species_has_no_af0_arm():
    """SD_precision_decomp.md section 4: kpn had no finished --af 0 arm and the background flag was silently empty;
    sau's arms had 0 records, so `background` False everywhere was vacuous. Both are said, per (species, seed)."""
    af0 = {("sau", 1): [], ("sau", 2): [("DEL", 100)]}
    state, warn = ss.background_state([("sau", 1), ("sau", 2), ("kpn", 1), ("kpn", 2)], af0)
    assert state == {("sau", 1): "empty", ("sau", 2): "1", ("kpn", 1): "missing", ("kpn", 2): "missing"}
    assert any("kpn" in w and "untested" in w for w in warn)
    assert any("sau" in w and "seed 1" in w and "0 records" in w for w in warn)
    assert not any("sau" in w and "seed 2" in w for w in warn)


def test_relative_diffs_add_alignment_ends_strand_switches_and_asm10(tmp_path):
    """SD_strain_v1_reading_unexplained.md, mechanism CM: rel_diff_<k>.tsv (paftools call inside one asm5 alignment +
    host blocks no alignment covers) misses a difference asm5 turns into an alignment boundary: an inversion (sau
    172124-1362980), a relative's rearrangement (kpn 1219282). relative_diffs() adds the ends of every >= 10 kb primary
    alignment (strand_switch at an inversion) and an asm10 pass; a short alignment of a repeat copy elsewhere (sau
    120024's 5.8 kb copy) and the relative's own contig ends are no breakpoint."""
    rng = random.Random(21)
    h = _seq(120000, rng)
    # the relative: host with 40001-70000 inverted, a 3 kb insertion at 90000 that copies host 100001-103000, and its
    # contig ends at host 1 and 120000
    rel = h[:40000] + bsc.rc(h[40000:70000]) + h[70000:90000] + h[100000:103000] + h[90000:]
    mixd = tmp_path / "mix"; mixd.mkdir()
    (mixd / "host_win.fa").write_text(">host_win\n" + h + "\n")
    (tmp_path / "rel.fa").write_text(">REL_1_C\n" + rel + "\n")
    pd.DataFrame(columns=["contig", "start", "end", "type", "size"]).to_csv(mixd / "rel_diff_1.tsv", sep="\t", index=False)
    d = ss.relative_diffs(str(mixd), 1, str(tmp_path / "rel.fa"), threads=2)
    assert (mixd / "rel_diff2_1.tsv").exists() and list(d.columns) == ss.DIFF_COLS
    sw = d[d.kind.str.startswith("strand_switch")]
    for p in (40000, 40001, 70000, 70001):                                    # both edges of the inversion
        assert ss.nearest_diff(p, p, sw)[0] <= 250, p                          # (chaining trims a junction by < 250 bp)
    dist, kind = ss.nearest_diff(90000, 90000, d)                                # the insertion of a host copy
    assert dist <= 5 and kind.startswith("indel"), (dist, kind)
    for p in (1, 100001, 103000, 120000):                                        # copy source, contig / window ends
        assert ss.nearest_diff(p, p, d)[0] > 500, p
    assert ss.strain_explained(40020, 69990, d) and not ss.strain_explained(100001, 103000, d)
    again = ss.relative_diffs(str(mixd), 1, "/nonexistent.fa")                  # cached: no second alignment
    assert len(again) == len(d)


def test_f3_reference_difference_where_the_coassembly_follows_a_relative(tmp_path):
    """SD_strain_v1_reading_hostonly.md R1: the co-assembly took the relative's haplotype over the window, so the host's
    fixed differences to that relative are host_only records against the reference (64 records, scored FP). A record is
    reference_difference when a relative's alignment at its locus beats the host's (or the host has none) AND a
    host-vs-co-assembly difference lies within 500 bp; where the co-assembly follows the host it is not."""
    rng = random.Random(33)
    h = _seq(100000, rng)
    x = _seq(2000, rng)
    rel = h[:30000] + x + h[30000:70000] + h[71000:]            # the relative carries X and lacks host 70001-71000
    co = h[:30000] + x + h[30000:]                               # the co-assembly: relative's X, host's 70001-71000
    root = tmp_path / "root"; mixd = root / "mix"; (mixd / "coasm").mkdir(parents=True)
    (mixd / "host_win.fa").write_text(">host_win\n" + h + "\n")
    (mixd / "coasm" / "coasm.fa").write_text(">s0\n" + co + "\n")
    subprocess.run(f"samtools faidx {mixd}/coasm/coasm.fa", shell=True, check=True)
    (mixd / "contigs_f3.txt").write_text("s0\n")
    (tmp_path / "HOST.fa").write_text(">HOST_1_C\n" + h + "\n"); (tmp_path / "REL.fa").write_text(">REL_1_C\n" + rel + "\n")
    pd.DataFrame([("species", "toy"), ("host_isolate", "HOST"), ("rel1_isolate", "REL")], columns=["key", "value"]) \
        .to_csv(mixd / "README.tsv", sep="\t", index=False)
    pd.DataFrame([("HOST", str(tmp_path / "HOST.fa")), ("REL", str(tmp_path / "REL.fa"))], columns=["isolate", "assembly"]) \
        .to_csv(root / "manifest_toy.tsv", sep="\t", index=False)
    pafs = ss.origin_pafs(str(mixd), str(root), threads=2)
    diffs = ss.coasm_diffs(str(mixd), threads=2)
    assert (mixd / "coasm" / "host_coasm_diff.tsv").exists()
    a = ss.reference_difference("s0", 30001, 32000, pafs, diffs)            # host lacks the relative's X
    assert a["ref_follows_relative"] and a["refdiff_dist"] <= 5 and a["reference_difference"], a
    assert a["ref_id_rel"] > 0.99 and a["ref_id_host"] < 0.8
    b = ss.reference_difference("s0", 72001, 73000, pafs, diffs)            # the co-assembly follows the host here
    assert not b["ref_follows_relative"] and not b["reference_difference"], b
    c = ss.reference_difference("s0", 90000, 90000, pafs, diffs)            # both genomes agree: no origin, no difference
    assert not c["reference_difference"], c


def test_precision_readings_strict_and_lowid_side_by_side():
    """SD_precision_decomp.md: precision_strict keeps a LOW_IDENTITY record in the denominator and never in the
    numerator (a found truth event flagged LOW_IDENTITY counts against Finddel). Every reading is now computed on both
    runs, and a truth event found only under lowid is counted as truth_filtered; records are classed."""
    rdf = pd.DataFrame(dict(
        status_strict=["TP", "not_scored", "FP", "FP", "FP", "partial", "not_scored"],
        status_lowid=["TP", "TP", "FP", "FP", "FP", "partial", "FP"],
        cls=["host_only", "host_only", "rel_only", "host_only", "host_only", "host_only", "rel_only"],
        strain_explained=[np.nan, np.nan, True, np.nan, np.nan, np.nan, False],
        background=[False] * 7,
        reference_difference=[np.nan, np.nan, np.nan, True, np.nan, np.nan, np.nan],
        filter_class=["PASS", "LOW_IDENTITY", "PASS", "PASS", "PASS", "other", "PASS"]))
    p = ss.precision_readings(rdf)
    assert (p["precision_strict"], p["precision_lowid"]) == (round(1 / 6, 4), round(2 / 6, 4))
    assert (p["precision_host"], p["precision_host_lowid"]) == (0.2, 0.4)
    assert (p["precision_hostref"], p["precision_hostref_lowid"]) == (0.25, 0.5)
    assert p["precision_nobg"] == p["precision_strict"] and p["precision_noref_lowid"] == 0.4
    assert p["n_pass_unscored"] == 1                                      # a PASS record evaluate did not keep
    assert [ss.record_class(r) for _, r in rdf.iterrows()] == ["TP", "TP_filtered", "strain_explained",
                                                                  "reference_difference", "nonTP_host_only", "partial",
                                                                  "strain_unexplained"]
    fs = pd.DataFrame(dict(contig=["c"] * 3, start=[1, 2, 3], type=["INS"] * 3, status=["TP", "FN", "FN"]))
    fl = pd.DataFrame(dict(contig=["c"] * 3, start=[1, 2, 3], type=["INS"] * 3, status=["TP", "TP", "FN"]))
    assert ss.truth_filtered(fs, fl) == 1


def test_precision_strain995_counts_same_strain_relatives_as_correct(tmp_path):
    """shuai 2026-10-11: a relative at >= 99.5 % ANI is the same strain, its real differences are correct calls
    (precision_strain995 = TP' / D). A B2 strain_explained record counts TP, a B4 one does not, a record mixing B2 and B4
    reads does not (rel_ani_min decides); background and reference_difference leave the denominator, partial is out."""
    pd.DataFrame([("rel1_a", "rel", "I1", "B2", "99.77"), ("rel1_b", "rel", "I1", "B2", "99.77"),
                  ("rel2_c", "rel", "I2", "B4", "98.15"), ("host_d", "host", "H", "host", "100"),
                  ("bg1_e", "bg", "G", "bg1", "")],
                 columns=["read", "role", "isolate", "bin", "ani"]).to_csv(tmp_path / "sources.tsv", sep="\t", index=False)
    src = ss.relative_sources(str(tmp_path))
    assert src == {"rel1": ("B2", 99.77), "rel2": ("B4", 98.15)}
    assert ss.relative_origin(["rel1_a", "rel1_b"], src) == ("B2", 99.77)
    assert ss.relative_origin(["rel2_c", "rel1_a"], src) == ("B2;B4", 98.15)
    b, a = ss.relative_origin(["host_d"], src)
    assert b == "" and a != a
    with pytest.raises(ValueError):
        ss.relative_origin(["rel3_x"], src)                                # a relative sources.tsv does not name
    origins = [("B2", 99.77), ("B4", 98.15), ("B2;B4", 98.15), ("", float("nan")), ("", float("nan")),
               ("", float("nan")), ("B2", 99.77), ("B2", 99.77)]
    rdf = pd.DataFrame(dict(
        status_strict=["FP", "FP", "FP", "TP", "FP", "FP", "partial", "FP"],
        status_lowid=["FP", "FP", "FP", "TP", "FP", "FP", "partial", "FP"],
        cls=["rel_only", "rel_only", "rel_only", "host_only", "host_only", "host_only", "rel_only", "rel_only"],
        strain_explained=[True, True, True, np.nan, np.nan, np.nan, True, False],
        background=[False, False, False, False, True, False, False, False],
        reference_difference=[np.nan, np.nan, np.nan, np.nan, np.nan, True, np.nan, np.nan],
        rel_bins=[o[0] for o in origins], rel_ani_min=[o[1] for o in origins],
        filter_class=["PASS"] * 8))
    rdf["same_strain"] = [ss.same_strain(c, e, a) for c, e, a in zip(rdf.cls, rdf.strain_explained, rdf.rel_ani_min)]
    assert rdf.same_strain.tolist() == [True, False, False, False, False, False, True, False]
    p = ss.precision_readings(rdf)
    # D = records 0, 1, 2, 3, 7 (4 background, 5 reference_difference, 6 partial out); TP' = 0 (same strain) + 3 (TP)
    assert p["precision_strain995"] == 0.4 and p["precision_strain995_lowid"] == 0.4
    assert p["precision_host"] == round(1 / 3, 4)                         # the host reading is unchanged (0, 1, 2 out)
    assert [ss.record_class(r) for _, r in rdf.iterrows()] == ["same_strain", "strain_explained", "strain_explained",
                                                                  "TP", "background", "reference_difference", "partial",
                                                                  "strain_unexplained"]
    assert ss.precision_strain995(rdf.drop(columns="same_strain")) == 0.2  # no same_strain column: no same strain record
    assert ss.SAME_STRAIN_ANI == 99.5 and ss.same_strain("rel_only", True, 99.5)  # the boundary itself is the same strain

# ------------------------------------------------------------------ bench/evaluate.py: REP with a short replaced interval
def _vcf(tmp_path, body, name="sim.finddel.vcf"):
    hdr = ("##fileformat=VCFv4.2\n##contig=<ID=host_win,length=2000000>\n"
           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    p = tmp_path / name
    p.write_text(hdr + body)
    return p


def test_evaluate_keeps_a_rep_whose_insert_is_long_and_matches_it_to_an_insertion(tmp_path):
    """kpn 1225161 (SD_strain_v1_reading_hostonly.md): the truth INS 8 kb is written PASS REP 1225161-1225162 with an
    8,003 bp insert; read_vcf sized the REP by END - POS = 1 and dropped it below min_size, so the truth was FN."""
    sys.path.insert(0, str(BENCH))
    import evaluate as ev
    ins = _seq(8003, random.Random(5))
    p = _vcf(tmp_path, f"host_win\t1225161\tfinddel_REP_29\tAC\tA{ins}\t.\tPASS\tSVTYPE=REP;END=1225162;SVLEN=8002;INSLEN=8003\n"
                       f"host_win\t500000\tfinddel_REP_2\tAC\tA{'G' * 20}\t.\tPASS\tSVTYPE=REP;END=500001;SVLEN=19;INSLEN=20\n")
    calls = ev.read_vcf(str(p), "Finddel")
    assert list(calls.id) == ["finddel_REP_29"]                          # a 20 bp insert stays below the size floor
    c = calls.iloc[0]
    assert c["size"] == 1 and c["ins_size"] == 8003                     # the DEL side keeps END - POS
    cd = tmp_path / "case"; cd.mkdir()
    (cd / "sim.finddel.vcf").write_text(p.read_text())
    pd.DataFrame([dict(contig="host_win", start=1225161, end=1225161, type="INS", size=8000, ins_size=8000, af=0.3, seq="")]) \
        .to_csv(cd / "truth.tsv", sep="\t", index=False)
    (tmp_path / "manifest.tsv").write_text(f"case_dir\tset\taf\tdepth\tseed\n{cd}\tstrain\t0.3\t20\t1\n")
    subprocess.run([sys.executable, str(BENCH / "evaluate.py"), "--manifest", str(tmp_path / "manifest.tsv"), "--run", "t",
                    "--out-dir", str(tmp_path), "--caller", "Finddel=sim.finddel.vcf"], check=True, capture_output=True)
    m = pd.read_csv(tmp_path / "t_matches.tsv", sep="\t")
    assert m.status.tolist() == ["TP"] and m.call_id.tolist() == ["finddel_REP_29"]


def test_af_names_and_the_af_independent_links(tmp_path):
    """The AF dimension (2026-10-12): names unchanged at af 0.3, `_af0.1` otherwise; an AF 0.1 mixture links the AF 0.3
    mixture's AF-independent artifacts and refuses a base that is not built."""
    assert bsc.case_name("kpn", "B3", 1.0, "F3", 1, 1, 0.3) == "kpn_B3_r1_F3_bg1_s1"
    assert bsc.case_name("kpn", "B3", 1.0, "F3", 1, 1, 0.1) == "kpn_B3_r1_F3_bg1_s1_af0.1"
    assert bsc.mixture_name("sau", "B2", 1.0, 0, 2, 0.1) == "mix_sau_B2_r1_bg0_s2_af0.1"
    assert bsc.af_suffix(None) == "" and bsc.af_suffix(0.30000001) == ""
    base, mix = tmp_path / "mix_sau_B2_r1_bg0_s1", tmp_path / "mix_sau_B2_r1_bg0_s1_af0.1"
    base.mkdir(); mix.mkdir()
    with pytest.raises(SystemExit):
        bsc.link_af_independent(mix, base)
    (base / "spike").mkdir(); (base / "spike" / "truth.tsv").write_text("x")
    for n in ("host_win.fa", "host_win.fa.fai", "donors.bam", "reads_unedited.fq", "lift.paf", "rel_diff_1.tsv", "rel_diff2_1.asm10.paf"):
        (base / n).write_text(n)
    (base / "coasm").mkdir(); (base / "spike_af0").mkdir()
    (mix / "host_win.fa").write_text("own")          # an artifact already present is left alone
    linked = bsc.link_af_independent(mix, base)
    assert "host_win.fa" not in linked and set(linked) >= {"donors.bam", "coasm", "spike_af0", "lift.paf", "rel_diff_1.tsv", "rel_diff2_1.asm10.paf"}
    assert (mix / "coasm").is_symlink() and (mix / "rel_diff2_1.asm10.paf").read_text() == "rel_diff2_1.asm10.paf"
    assert (mix / "host_win.fa").read_text() == "own"
    assert bsc.link_af_independent(mix, base) == []           # idempotent


def test_grid_plan_g4_af_and_mode(tmp_path):
    """strain_grid G4: the G2 cells at af 0.1 (F1 comp, F2 / F3 nc) plus the `_nc` siblings of the AF 0.3 F2 / F3 cases;
    manifest columns af and mode; every pre-existing name unchanged."""
    import strain_grid as sg
    cols = "species_code role bin rank isolate species ani af chrom chrom_len chrom_depth r_max n_contigs asm_size contamination completeness assembly reads bam".split()
    def row(sp, role, b, rank, iso, ani, rmax):
        return dict(zip(cols, [sp, role, b, rank, iso, "sp", ani, "", f"{iso}_1_C", 2800000, 100.0, rmax, 1, 2800000, 0.1, 100.0, f"/a/{iso}.fa", f"/r/{iso}.fq", f"/b/{iso}.bam"]))
    for sp in ("sau", "kpn"):
        rows = [row(sp, "host", "host", 0, f"{sp}H", "", 7.0)]
        for b in ("B1", "B2", "B3", "B4", "B5"):
            if sp == "sau" and b == "B3":
                continue
            rows += [row(sp, "rel", b, 1, f"{sp}{b}a", 99.0, 5.0), row(sp, "rel", b, 2, f"{sp}{b}b", 99.0, 5.0)]
        rows += [row(sp, "bg", "bg", k, f"{sp}bg{k}", "", 5.0) for k in range(1, 6)]
        pd.DataFrame(rows).to_csv(tmp_path / f"manifest_{sp}.tsv", sep="\t", index=False)
    old = sg.plan(str(tmp_path), ("G1", "G2", "G3"))
    new = sg.plan(str(tmp_path), ("G1", "G2", "G3", "G4"))
    assert set(old.case) <= set(new.case) and (old.af == 0.3).all() and (old["mode"] == "comp").all()
    g4 = new[new.group.str.contains("G4")]
    assert len(g4) == 80 and (g4.case.str.endswith("_af0.1").sum(), g4.case.str.endswith("_nc").sum()) == (48, 32)
    af01 = g4[g4.case.str.endswith("_af0.1")]
    assert (af01.af == 0.1).all() and set(af01[af01.form == "F1"]["mode"]) == {"comp"} and set(af01[af01.form != "F1"]["mode"]) == {"nc"}
    nc = g4[g4.case.str.endswith("_nc")]
    assert (nc.af == 0.3).all() and set(nc["mode"]) == {"nc"} and set(nc.form) == {"F2", "F3"}
    assert (af01.mixture.str.endswith("_af0.1")).all() and not nc.mixture.str.endswith("_af0.1").any()
    mx = sg.mixtures(new)
    assert "af" in mx.columns and len(mx[mx.af == 0.1]) == 16 and list(mx.af).index(0.1) == (mx.af == 0.3).sum()   # AF 0.3 first


# ------------------------------------------------------------------ bench/isolate_truth.py (the combined-isolate truth, 2026-11-03)
import isolate_truth as it  # noqa: E402

DC = ["contig", "start", "end", "type", "size", "kind"]


def test_isolate_truth_collapses_presets_and_relatives_and_keeps_only_long_indels():
    rel1 = pd.DataFrame([("host_win", 21224, 21224, "INS", 1663, "indel_asm5"),
                         ("host_win", 21224, 21224, "INS", 1663, "indel_asm10"),            # the asm10 copy of the same event
                         ("host_win", 162253, 175421, "DEL", 13169, "indel_asm5"),
                         ("host_win", 300000, 300000, "INS", 300, "indel_asm5"),             # below the 500 bp floor
                         ("host_win", 348428, 363551, "unaligned_boundary", 15124, "unaligned_boundary"),   # no event
                         ("host_win", 400000, 400000, "aln_end", 0, "aln_end_asm5")], columns=DC)
    rel2 = pd.DataFrame([("host_win", 21260, 21260, "INS", 1600, "indel_asm5"),             # the shared event, 36 bp / 4 % off
                         ("host_win", 162253, 175421, "DEL", 13169, "indel_asm10"),
                         ("host_win", 500000, 500000, "INS", 2000, "indel_asm10")], columns=DC)
    src = {"rel1": ("B2", 99.7), "rel2": ("B4", 98.5)}
    t = it.truth_from_tables({1: rel1, 2: rel2}, src, {"rel1": 0.4, "rel2": 0.1})
    assert list(t["type"]) == ["INS", "DEL", "INS"] and list(t.start) == [21224, 162253, 500000]
    assert list(t.relatives) == ["rel1;rel2", "rel1;rel2", "rel2"] and list(t.rel_bins) == ["B2;B4", "B2;B4", "B4"]
    assert list(t.rel_ani_min) == [98.5, 98.5, 98.5] and list(t.n_rel) == [2, 2, 1]
    assert list(t.kind) == ["indel_asm5;indel_asm10", "indel_asm5;indel_asm10", "indel_asm10"]
    assert list(t.af) == [0.5, 0.5, 0.1] and list(t.event_id) == ["iso_1", "iso_2", "iso_3"]
    assert list(t.columns) == it.TRUTH_COLS
    # the same INS 60 bp away or 20 % larger is another event
    rel3 = pd.DataFrame([("host_win", 21290, 21290, "INS", 1663, "indel_asm5"), ("host_win", 21224, 21224, "INS", 2100, "indel_asm5")], columns=DC)
    t3 = it.truth_from_tables({1: rel1, 3: rel3}, {"rel1": ("B2", 99.7), "rel3": ("B1", 99.95)}, {})
    assert (t3["type"] == "INS").sum() == 3


def test_isolate_truth_lifts_onto_the_coassembly_and_evaluate_scores_the_named_truth_file(tmp_path):
    h, recs = _toy_coassembly(tmp_path)
    mix = tmp_path / "mix"; mix.mkdir()
    rel1 = pd.DataFrame([("host_win", 8001, 8500, "DEL", 500, "indel_asm5"),       # lifts on A
                         ("host_win", 12300, 12300, "INS", 600, "indel_asm5"),      # the co-assembly's insert in its flank: unliftable
                         ("host_win", 35000, 35000, "INS", 700, "indel_asm5")], columns=DC)     # absent
    t = it.truth_from_tables({1: rel1}, {"rel1": ("B2", 99.6)}, {"rel1": 0.5})
    t.to_csv(mix / "isolate_truth.tsv", sep="\t", index=False)
    (mix / "lift.paf").write_bytes((tmp_path / "lift.paf").read_bytes())
    t2 = it.build_isolate_truth(str(mix), str(tmp_path))                       # cached: no README / manifest needed
    assert list(t2.event_id) == ["iso_1", "iso_2", "iso_3"]
    tl = pd.read_csv(mix / "isolate_truth_lift.tsv", sep="\t", keep_default_na=False)
    assert list(tl.lift_class) == ["liftable", "unliftable", "absent"]
    f3 = pd.read_csv(mix / "isolate_truth_f3.tsv", sep="\t", keep_default_na=False)
    assert len(f3) == 1 and f3.iloc[0].contig == "A" and (f3.iloc[0].start, f3.iloc[0].end) == (8001, 8500) and f3.iloc[0].event_id == "iso_1"
    # evaluate.py --truth-file / the manifest column truth_file: the F3 case's own truth.tsv holds nothing at the site
    cd = mix / "case_F3"; cd.mkdir()
    pd.DataFrame([dict(contig="B", start=5000, end=5000, type="INS", size=3000, af=0.3, seq="")]).to_csv(cd / "truth.tsv", sep="\t", index=False)
    (cd / "contigs.txt").write_text("A\nB\n")
    vcf = ("##fileformat=VCFv4.2\n##contig=<ID=A,length=20100>\n"
           '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">\n##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="l">\n'
           '##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n'
           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
           "A\t8000\tfinddel_DEL_1\tN\t<DEL>\t.\tLOW_IDENTITY\tSVTYPE=DEL;SVLEN=-500;END=8500\n")
    (cd / "sim.finddel.vcf").write_text(vcf)
    man = tmp_path / "manifest.tsv"
    for spec, extra in ((f"{cd}\tstrain\t0.3\t20\t1\t{mix / 'isolate_truth_f3.tsv'}\n", []), (f"{cd}\tstrain\t0.3\t20\t1\t\n", ["--truth-file", str(mix / "isolate_truth_f3.tsv")])):
        man.write_text("case_dir\tset\taf\tdepth\tseed\ttruth_file\n" + spec)
        for run, keep in (("strict", []), ("lowid", ["--keep-filter", "LOW_IDENTITY"])):
            subprocess.run([sys.executable, str(BENCH / "evaluate.py"), "--manifest", str(man), "--run", run, "--out-dir", str(tmp_path),
                            "--caller", "Finddel=sim.finddel.vcf", "--case-contigs"] + extra + keep, check=True, capture_output=True)
        ms = pd.read_csv(tmp_path / "strict_matches.tsv", sep="\t"); ml = pd.read_csv(tmp_path / "lowid_matches.tsv", sep="\t")
        assert list(ms.status) == ["FN"] and list(ml.status) == ["TP"]           # a LOW_IDENTITY record counts in the lowid run only
        assert list(ml.start) == [8001] and list(ml.contig) == ["A"]
    # the default truth.tsv is still what evaluate reads without either
    man.write_text("case_dir\tset\taf\tdepth\tseed\n" + f"{cd}\tstrain\t0.3\t20\t1\n")
    subprocess.run([sys.executable, str(BENCH / "evaluate.py"), "--manifest", str(man), "--run", "d", "--out-dir", str(tmp_path),
                    "--caller", "Finddel=sim.finddel.vcf"], check=True, capture_output=True)
    dm = pd.read_csv(tmp_path / "d_matches.tsv", sep="\t")
    assert list(dm.contig) == ["B"] and list(dm.status) == ["FN"]


def test_isolate_pooled_table_counts_seen_and_unliftable():
    rows = []
    for run in ("strict", "lowid"):
        for caller, sts in (("Finddel", ["TP", "imprecise", "partial", "FN"]), ("SVIM", ["FN", "FN", "TP", "FN"])):
            for i, st in enumerate(sts):
                rows.append(dict(species="sau", rel_bins="B2", form="F1", size_bin="500-2k", caller=caller, run=run,
                                 status=st if not (run == "strict" and st == "TP" and caller == "Finddel") else "FN"))
        rows.append(dict(species="sau", rel_bins="B2", form="F1", size_bin="500-2k", caller="all", run=run, status="unliftable"))
    P = it.pooled_table(pd.DataFrame(rows), "lowid")
    f = P[P.caller == "Finddel"].iloc[0]
    assert (f.n_truth, f.TP, f.imprecise, f.partial, f.FN, f.recall, f.recall_seen, f.n_unliftable) == (4, 1, 1, 1, 1, 0.25, 0.75, 1)
    s = P[P.caller == "SVIM"].iloc[0]
    assert (s.TP, s.recall) == (1, 0.25)
    assert it.pooled_table(pd.DataFrame(rows), "strict").set_index("caller").loc["Finddel", "TP"] == 0
