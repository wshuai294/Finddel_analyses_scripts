"""The relatedness identity of the ont profile. ALIGNMENT RECORDS (map filter, `alignment_ok`, `alignment_defines_junction`,
refine's candidate alignments, EST_ID_MEDIAN) are read through `confident_identity`, the identity over the bases of
Phred >= `confident_q` (DESIGN "Alignment records: the identity over the confident bases"); SA entries of a stage
that loaded no `saidentity` table and refine's reported anchor identities keep the error credit (profile `error_credit`); the
noise values (`read_identity`, signal rows, ID_MEDIAN) stay observed in every profile."""
import array
import math
import os

import pandas as pd
import pysam
import pytest

from finddel import platform
from finddel import signals
from finddel.signals import (_sa_evidence_identities, _sa_identities, alignment_defines_junction, alignment_ok,
                             check_md_evidence, check_quality_evidence, confident_identity, estimated_identity,
                             evidence_identity, identity_ok, junction_sa_segments, read_identity, require_quality_evidence,
                             signals_from_read)


@pytest.fixture(autouse=True)
def _restore_platform():
    before, env = platform.active().name, os.environ.get("FINDDEL_PLATFORM")
    try:
        yield
    finally:
        platform.set_active(before)
        if env is None:
            os.environ.pop("FINDDEL_PLATFORM", None)
        else:
            os.environ["FINDDEL_PLATFORM"] = env


HEADER = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "c1", "LN": 1000000}]})


def _md_of(cigartuples, mism):
    """The MD tag of an alignment of read "A..." onto a reference that is "C" at every mismatch (stored-query offsets
    ``mism``) and "A" elsewhere; deleted bases are "G". Written as samtools does: a number before every mismatch letter
    and every deletion, so "0" tokens occur."""
    out, count, qp = [], 0, 0
    for op, n in cigartuples:
        if op in (0, 7, 8):
            for k in range(n):
                if qp + k in mism:
                    out.append(f"{count}C")
                    count = 0
                else:
                    count += 1
            qp += n
        elif op == 2:
            out.append(f"{count}^{'G' * n}")
            count = 0
        elif op in (1, 4):
            qp += n
    out.append(str(count))
    return "".join(out)


def _aln(cigar, nm, q=None, name="r", mapq=60, pos=1000, supplementary=False, sa=None, mm=0, mism=None, md=True):
    """An alignment whose query length follows the CIGAR; q = Phred value of every base (None: no qualities) or a list
    of one per base; mism = the stored-query offsets of the mismatches, or mm of them spread evenly over the M columns;
    an MD tag is written unless md is False."""
    a = pysam.AlignedSegment(HEADER)
    a.query_name = name
    a.reference_id = 0
    a.reference_start = pos
    a.mapping_quality = mapq
    a.cigarstring = cigar
    n = sum(l for op, l in a.cigartuples if op in (0, 1, 4, 7, 8))
    a.query_sequence = "A" * n
    if q is not None:
        a.query_qualities = array.array("B", list(q) if hasattr(q, "__len__") else [q] * n)
    a.flag = 2048 if supplementary else 0
    a.set_tag("NM", nm)
    if mism is None:
        cols, qp = [], 0
        for op, l in a.cigartuples:
            if op in (0, 7, 8):
                cols += range(qp, qp + l)
            if op in (0, 1, 4, 7, 8):
                qp += l
        mism = {cols[int(i * len(cols) / mm)] for i in range(mm)} if mm else set()
    if md:
        a.set_tag("MD", _md_of(a.cigartuples, set(mism)))
    if sa:
        a.set_tag("SA", sa)
    return a


def test_hifi_ignores_qualities():
    a = _aln("10000M", 300, q=20)              # 97 % identity, Q20 everywhere
    assert platform.active().name == "hifi"
    assert read_identity(a) == 0.97
    assert evidence_identity(a, read_identity(a)) == 0.97
    assert not alignment_ok(a, min_identity=0.98) and alignment_ok(a, min_identity=0.97)
    assert not identity_ok(evidence_identity(a, 0.97), 0.98)


def test_ont_low_quality_read_of_the_reference_strain_passes():
    """(a) all mismatches at unconfident bases, the confident bases all match: confident identity 1.0.
    Read 1 (mean Q 12.5): 5000 bases at Q5 carrying 295 mismatches, 5000 at Q20 matching: 1.0. By hand the old rule:
    observed 0.9705 + 0.5 x (0.5 x 0.3162 + 0.5 x 0.01) = 0.9705 + 0.0816 -> 1.0 (passed too).
    Read 2: 1000 bases at Q10 carrying 300 mismatches, 9000 at Q30 matching: 1.0. Old rule: observed 0.97 + 0.5 x
    (0.1 x 0.1 + 0.9 x 0.001) = 0.97 + 0.00545 = 0.97545: refused at 0.98 and 0.995, passes now."""
    platform.set_active("ont")
    a = _aln("10000M", 295, q=[5] * 5000 + [20] * 5000, mism=range(0, 5000, 17))
    assert read_identity(a) == 0.9705 and confident_identity(a) == 1.0
    assert alignment_ok(a, min_identity=0.995) and evidence_identity(a, read_identity(a)) == 1.0
    b = _aln("10000M", 300, q=[10] * 1000 + [30] * 9000, mism=range(0, 1000, 3)[:300])
    assert read_identity(b) == 0.97 and confident_identity(b) == 1.0 and alignment_ok(b, min_identity=0.995)


def test_ont_read_without_a_confident_base_is_no_evidence():
    """(d) every base below Q20: nothing to count. confident_identity is None; the bar value is 0.0 (below every cut, never
    the 'untested identity passes' of identity_ok(None, x)); alignment_ok is False, estimated_identity None. By hand the
    old rule gave 0.97 + 0.5 x 10^-1.5 = 0.9858 and passed 0.98."""
    platform.set_active("ont")
    a = _aln("10000M", 300, q=15, mm=300)
    assert confident_identity(a) is None and evidence_identity(a, 0.97) == 0.0 and estimated_identity(a, 0.97) is None
    assert not alignment_ok(a, min_identity=0.98) and not alignment_ok(a, min_identity=0.0001)
    assert not alignment_defines_junction(a, 0.98)
    platform.set_active("hifi")
    assert alignment_ok(a, min_identity=0.97)                   # hifi: the observed 0.97, untouched


def test_ont_high_error_read_with_too_many_mismatches_is_refused():
    """(b) a real difference: 1,500 mismatches at Q30 bases (0.85): refused whatever the low-quality bases do. The same read
    with every base at Q8 has no confident base and is refused too (the old bound was 0.85 + 0.0792 = 0.9292)."""
    platform.set_active("ont")
    a = _aln("10000M", 1500, q=30, mm=1500)
    assert confident_identity(a) == pytest.approx(0.85) and not alignment_ok(a, min_identity=0.98)
    assert estimated_identity(a, 0.85) == pytest.approx(0.85)
    assert not alignment_ok(_aln("10000M", 1500, q=8, mm=1500), min_identity=0.98)


def test_ont_a_real_three_percent_difference_stays_refused_with_noise_around_it():
    """(b) 300 mismatches at Q30 bases, and 4,000 further low-quality bases that are all wrong or right alike: 0.97 at 0.98."""
    platform.set_active("ont")
    q = [30] * 6000 + [4] * 4000
    a = _aln("10000M", 300, q=q, mism=range(0, 6000, 20))            # 300 at Q30 bases; the Q4 bases all match
    assert confident_identity(a) == pytest.approx(0.95) and not alignment_ok(a, 0.98)
    b = _aln("10000M", 0, q=[30] * 9700 + [4] * 300, mism=range(0, 9700, 485))   # 20 at Q30 (0.998), the Q4 tail all wrong
    b.set_tag("MD", _md_of(b.cigartuples, set(range(0, 9700, 485)) | set(range(9700, 10000))))
    assert confident_identity(b) == pytest.approx(1 - 20 / 9700) and alignment_ok(b, min_identity=0.995)


def test_ont_estimated_identity_is_the_confident_identity():
    a = _aln("10000M", 300, q=20, mm=300)              # observed 0.97, Q20 everywhere (predicted 0.01): all confident
    assert estimated_identity(a, 0.97) == 0.97 and evidence_identity(a, 0.97) == 0.97   # hifi: both the observed value
    platform.set_active("ont")
    assert estimated_identity(a, 0.97) == pytest.approx(0.97) and evidence_identity(a, 0.97) == pytest.approx(0.97)


def test_ont_diverged_molecule_with_good_qualities_is_refused():
    platform.set_active("ont")
    a = _aln("10000M", 300, q=30, mm=300)              # observed 0.97, predicted 0.001
    assert not alignment_ok(a, min_identity=0.98)


def test_ont_indel_events_count_once_and_only_with_confident_flanks():
    """(c) 30 three-base deletions (30 x 300M3D, NM 90), Q25: columns 9,000 + 30 events, 30 errors: 1 - 30/9030 (the old
    rule: observed 1 - 90/9090 + 0.5 x 0.00316 + 60/9090). An insertion counts when its bases and both flanks are
    confident; a deletion when its two flanks are; an indel >= 50 never."""
    platform.set_active("ont")
    a = _aln("".join("300M3D" for _ in range(30)), 90, q=25)
    assert confident_identity(a) == pytest.approx(1 - 30 / 9030)
    # 1000M 4I 1000M: the insertion is event 1 when bases 999..1004 are all >= Q20
    q = [30] * 2004
    ins = _aln("1000M4I1000M", 4, q=q)
    assert confident_identity(ins) == pytest.approx(1 - 1 / 2001)                 # 2000 + 1 columns, 1 error
    q2 = list(q); q2[1002] = 5                                                    # one inserted base unconfident
    low = _aln("1000M4I1000M", 4, q=q2)
    assert confident_identity(low) == 1.0                                         # the event is not counted, no error
    q3 = list(q); q3[999] = 5                                                     # the left flank base unconfident
    assert confident_identity(_aln("1000M4I1000M", 4, q=q3)) == 1.0
    q4 = list(q); q4[1004] = 5                                                    # the right flank base unconfident
    assert confident_identity(_aln("1000M4I1000M", 4, q=q4)) == 1.0
    dele = _aln("1000M3D1000M", 3, q=[30] * 2000)
    assert confident_identity(dele) == pytest.approx(1 - 1 / 2001)
    q5 = [30] * 2000; q5[1000] = 5                                                # right flank of the deletion
    assert confident_identity(_aln("1000M3D1000M", 3, q=q5)) == 1.0
    big = _aln("1000M60I1000M", 60, q=[30] * 2060)                                # an event gap: not counted
    assert confident_identity(big) == 1.0 and read_identity(big) == 1.0


def test_ont_without_qualities_credit_is_zero_and_the_preflight_raises(tmp_path):
    platform.set_active("ont")
    a = _aln("10000M", 300, q=None, mm=300)
    assert evidence_identity(a, 0.97) == 0.0 and confident_identity(a) is None   # old: 0.97
    bam = str(tmp_path / "nq.bam")
    with pysam.AlignmentFile(bam, "wb", header=HEADER) as fh:
        fh.write(a)
    assert check_quality_evidence(bam) == (1, 1)
    with pytest.raises(SystemExit) as e:
        require_quality_evidence(bam, who="test")
    assert "base qualities" in str(e.value)
    platform.set_active("hifi")
    require_quality_evidence(bam)                 # no-op without the credit
    assert not alignment_ok(a, min_identity=0.98)


def test_ont_preflight_accepts_a_bam_with_qualities(tmp_path):
    platform.set_active("ont")
    bam = str(tmp_path / "q.bam")
    with pysam.AlignmentFile(bam, "wb", header=HEADER) as fh:
        fh.write(_aln("5000M", 10, q=20, mm=10))
    require_quality_evidence(bam)


def test_sa_entry_gets_the_records_quality_term():
    platform.set_active("ont")
    sa = "c1,50001,+,6000S4000M,60,210;"          # a segment at 0.9475 observed (NM 210 / 4000)
    a = _aln("6000M4000S", 10, q=20, sa=sa)       # the record: 0.9983 observed, Q20 everywhere (0.01)
    ids = _sa_identities(sa)
    assert ids == [0.9475]
    ev = _sa_evidence_identities(a, sa, ids)
    # the quality term of all 6000 bases of the record (0.01) at half (0.005), no indels: 0.9475 + 0.005 = 0.9525
    assert abs(ev[0] - (0.9475 + 0.005)) < 1e-12
    # a segment that only the credit lifts over the bar
    assert identity_ok(ev[0], 0.95) and not identity_ok(ev[0], 0.99) and not identity_ok(ids[0], 0.95)
    assert junction_sa_segments(a, 20, 0.95)[0][3] == 0.9475        # the returned segment identity stays observed
    assert junction_sa_segments(a, 20, 0.95)
    platform.set_active("hifi")
    assert not junction_sa_segments(a, 20, 0.95)
    assert _sa_evidence_identities(a, sa, ids) is ids


def test_event_gaps_stay_excluded():
    platform.set_active("ont")
    a = _aln("5000M2000D5000M", 2000, q=20)       # one 2 kb deletion: an event, not an error
    assert read_identity(a) == 1.0
    assert evidence_identity(a, 1.0) == 1.0         # confident identity: 10,000 columns, no event counted (old: min(1, 1.005))


def test_noise_values_are_observed_in_every_profile():
    a = _aln("10000M", 300, q=15)
    rows = {}
    for prof in ("hifi", "ont"):
        platform.set_active(prof)
        # the clip boundary is read (Q30 over the last 100 aligned bases and the clip: "A junction needs read flanks");
        # all-Q15 flanks would give no signal on ont
        sig = list(signals_from_read(_aln("9000M1000S", 270, q=[15] * 8900 + [30] * 1100), min_clip=200, min_size=50))
        rows[prof] = [s.identity for s in sig]
        assert read_identity(a) == 0.97
    assert rows["hifi"] == rows["ont"] and rows["ont"] and all(v == 0.97 for v in rows["ont"])


def test_defines_junction_primary_and_supplementary():
    platform.set_active("ont")
    prim = _aln("9000M1000S", 100, q=30, mm=100)  # confident identity 1 - 100/9000 = 0.98889 (old reads: Q15, 0.97 + 0.0158)
    assert alignment_defines_junction(prim, 0.98) and not alignment_defines_junction(prim, 0.995)
    # a supplementary whose primary is on the same contig is read through its OWN record: NM, CIGAR, MD and qualities
    sup = _aln("1000H9000M", 50, q=30, mm=50, supplementary=True, sa="c1,2001,+,9000S1000M,60,5;")
    assert alignment_defines_junction(sup, 0.98) and confident_identity(sup) == pytest.approx(1 - 50 / 9000)
    hq = _aln("9000M1000S", 270, q=30, mm=270)    # 0.97
    assert not alignment_defines_junction(hq, 0.98)
    platform.set_active("hifi")
    assert not alignment_defines_junction(hq, 0.98) and alignment_defines_junction(prim, 0.98)


def test_mapper_filter_uses_the_evidence_identity(monkeypatch, tmp_path):
    import subprocess
    import sys
    q_low_conf = [5] * 1000 + [30] * 9000
    sam = tmp_path / "in.sam"
    with pysam.AlignmentFile(str(sam), "w", header=HEADER) as fh:
        fh.write(_aln("10000M", 300, q=q_low_conf, name="lowconf", mism=range(0, 1000, 4)))   # 250 mm, at Q5 bases
        fh.write(_aln("10000M", 300, q=30, mm=300, name="diverged"))
        fh.write(_aln("10000M", 300, q=15, mm=300, name="noconf"))
    results = {}
    for prof in ("hifi", "ont"):
        p = subprocess.run([sys.executable, "-m", "finddel.cli", "map-filter", "--min-identity", "0.98", "--platform", prof],
                           stdin=open(sam), capture_output=True)
        o = tmp_path / f"{prof}.bam"
        o.write_bytes(p.stdout)
        with pysam.AlignmentFile(str(o)) as fh:
            results[prof] = sorted(a.query_name for a in fh)
    # hifi: observed 0.975 / 0.97 / 0.97, all below 0.98; ont: lowconf 1.0 kept, diverged 0.97 and noconf (no Q >= 20 base) dropped
    assert results["hifi"] == [] and results["ont"] == ["lowconf"]
    # a record without MD on ont: the filter stops, as it does for missing qualities
    nomd = tmp_path / "nomd.sam"
    with pysam.AlignmentFile(str(nomd), "w", header=HEADER) as fh:
        fh.write(_aln("10000M", 300, q=30, mm=300, md=False))
    p = subprocess.run([sys.executable, "-m", "finddel.cli", "map-filter", "--min-identity", "0.98", "--platform", "ont"],
                       stdin=open(nomd), capture_output=True)
    assert p.returncode != 0 and b"MD" in p.stderr


def _vcf_with_bam(tmp_path, reads_q, id_median, mism=tuple(range(0, 900, 33))[:27]):
    from finddel.vcf_out import write_vcf
    seq = "ACGT" * 2500
    ref = tmp_path / "ref.fa"
    ref.write_text(f">c1\n{seq}\n")
    pysam.faidx(str(ref))
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": len(seq)}]})
    raw = str(tmp_path / "raw.bam")
    with pysam.AlignmentFile(raw, "wb", header=hdr) as fh:
        for i in range(3):
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"r{i}"; a.reference_id = 0; a.reference_start = 100 + i
            a.mapping_quality = 60; a.cigarstring = "900M100S"
            a.query_sequence = "A" * 1000
            a.query_qualities = array.array("B", list(reads_q) if hasattr(reads_q, "__len__") else [reads_q] * 1000)
            a.set_tag("NM", 27)               # 0.97 observed over 900 columns
            a.set_tag("MD", _md_of(a.cigartuples, set(mism)))
            fh.write(a)
    bam = str(tmp_path / "a.bam")
    pysam.sort("-o", bam, raw); pysam.index(bam)
    tail = "TTTTGGGG" * 40
    fa = tmp_path / "ins.fa"
    fa.write_text(f">c1:1000-1000 CLIP_R_ONLY PARTIAL side=R allele=1/1 reads=3 len={len(tail)} read=r0\n{tail}\n")
    cols = ["contig", "start", "end", "type", "size", "ins_size", "support", "support_l", "support_r", "edge", "id_median", "id_min", "id_max", "status", "reads"]
    tab = tmp_path / "t.tsv"
    pd.DataFrame([["c1", 1000, 1000, "CLIP_R_ONLY", len(tail), len(tail), 3, 3, 0, 0, id_median, id_median, id_median, "", "r0,r1,r2"]],
                 columns=cols).to_csv(tab, sep="\t", index=False)
    out = tmp_path / "o.vcf"
    write_vcf(str(tab), str(ref), str(out), ins_fastas=[str(fa)], bam_path=bam, min_support=1)
    text = out.read_text()
    rec = [l.split("\t") for l in text.splitlines() if not l.startswith("#")]
    return text, rec


def test_vcf_est_id_median_only_in_the_ont_profile(tmp_path):
    t1 = tmp_path / "h"; t1.mkdir()
    text, rec = _vcf_with_bam(t1, 15, 0.97)
    assert "EST_ID_MEDIAN" not in text and "LOW_IDENTITY" in rec[0][6]
    assert 'LOW_IDENTITY,Description="Supporting reads below 99.5% identity' in text
    platform.set_active("ont")
    t2 = tmp_path / "o"; t2.mkdir()
    # 27 mismatches (0.97 observed) all at Q5 bases (the first 100), the other 800 aligned bases Q30 and right: 1.0
    q_lowconf = [5] * 100 + [30] * 900
    text, rec = _vcf_with_bam(t2, q_lowconf, 0.97, mism=range(0, 100, 4)[:27])
    assert "##INFO=<ID=EST_ID_MEDIAN" in text and "EST_ID_MEDIAN=1.0" in rec[0][7]
    assert "identity over the reads' bases of Phred >= 20" in text
    assert "LOW_IDENTITY" not in rec[0][6]
    assert "EST_ID_MEDIAN" in text.split("ID=LOW_IDENTITY")[1].split("\n")[0]
    assert "ID_MEDIAN=0.97" in rec[0][7]               # the noise value is still written, observed
    t3 = tmp_path / "q"; t3.mkdir()
    text, rec = _vcf_with_bam(t3, 30, 0.97)            # a diverged molecule: 27 mismatches at Q30 bases = 0.97
    assert "LOW_IDENTITY" in rec[0][6] and "EST_ID_MEDIAN=0.97" in rec[0][7]


def test_hifi_evidence_identity_is_the_same_object_and_reads_no_md(monkeypatch):
    """(e) hifi: evidence_identity returns ``idt`` itself, a record without MD or qualities is fine, confident_identity is
    never called."""
    def boom(*a, **k):
        raise AssertionError("confident_identity read in the hifi profile")
    monkeypatch.setattr(signals, "confident_identity", boom)
    a = _aln("10000M", 300, q=None, md=False)
    idt = read_identity(a)
    assert platform.active().name == "hifi" and evidence_identity(a, idt) is idt and estimated_identity(a, idt) is idt
    assert alignment_ok(a, min_identity=0.95) and not alignment_ok(a, min_identity=0.98)
    assert evidence_identity(a, None) is None and platform.active().confident_q == 0


def test_stage_start_check_refuses_a_bam_without_md(tmp_path):
    """(h) ont: an M-form CIGAR without MD is refused with the remedy named; an =/X CIGAR needs none; hifi is a no-op."""
    platform.set_active("ont")
    bam = str(tmp_path / "nomd.bam")
    with pysam.AlignmentFile(bam, "wb", header=HEADER) as fh:
        fh.write(_aln("5000M", 10, q=30, mm=10, md=False))
    assert check_quality_evidence(bam) == (1, 0) and check_md_evidence(bam) == (1, 1)
    with pytest.raises(SystemExit) as e:
        require_quality_evidence(bam, who="test")
    assert "MD" in str(e.value) and "minimap2 --MD" in str(e.value) and "samtools calmd" in str(e.value)
    eqx = str(tmp_path / "eqx.bam")
    with pysam.AlignmentFile(eqx, "wb", header=HEADER) as fh:
        fh.write(_aln("2000=1X2999=", 1, q=30, md=False))
    assert check_md_evidence(eqx) == (1, 0)
    require_quality_evidence(eqx)
    ok = str(tmp_path / "md.bam")
    with pysam.AlignmentFile(ok, "wb", header=HEADER) as fh:
        fh.write(_aln("5000M", 10, q=30, mm=10))
    require_quality_evidence(ok)
    platform.set_active("hifi")
    require_quality_evidence(bam)


def test_eqx_cigar_uses_the_x_operations_and_needs_no_md():
    platform.set_active("ont")
    a = _aln("2000=5X2995=", 5, q=[30] * 2000 + [5, 5, 30, 30, 30] + [30] * 2995, md=False)   # two of the 5 X at Q5
    assert confident_identity(a) == pytest.approx(1 - 3 / 4998)
    assert confident_identity(_aln("1000M", 0, q=30, md=False)) is None       # M form without MD: cannot tell


def _random_alignment(rng, rev):
    """A random record (CIGAR with M / I / D / S / H, random mismatches and qualities, MD from the truth) and the answer
    by brute force over the columns: (errors, columns) at Q >= 20, small indels < 50, with op-index ranges ``skip``."""
    ops, items = [], []
    if rng.random() < 0.5:
        ops.append((5, int(rng.integers(1, 30))))
    if rng.random() < 0.5:
        ops.append((4, int(rng.integers(1, 30))))
    ops.append((0, int(rng.integers(1, 40))))
    for _ in range(int(rng.integers(3, 25))):
        kind = rng.choice(["I", "D", "M"], p=[0.3, 0.3, 0.4])
        if kind == "M":
            ops.append((0, int(rng.integers(1, 60))))
        elif ops[-1][0] in (1, 2):
            ops.append((0, int(rng.integers(1, 6))))
        else:
            ops.append((1 if kind == "I" else 2, int(rng.choice([1, 2, 3, 7, 49, 50, 60]))))
    if ops[-1][0] in (1, 2):
        ops.append((0, int(rng.integers(1, 20))))
    if rng.random() < 0.5:
        ops.append((4, int(rng.integers(1, 30))))
    if rng.random() < 0.3:
        ops.append((5, int(rng.integers(1, 30))))
    qlen = sum(n for op, n in ops if op in (0, 1, 4))
    Q = rng.choice([3, 8, 12, 20, 25, 30], size=qlen)
    mism = set()
    a = _aln("".join(f"{n}{'MIDNSH'[op]}" for op, n in ops), 0, q=[int(x) for x in Q], md=False)
    qp = 0
    for op, n in ops:
        if op == 0:
            mism |= {qp + k for k in range(n) if rng.random() < 0.08}
        if op in (0, 1, 4):
            qp += n
    a.set_tag("MD", _md_of(a.cigartuples, mism))
    a.is_reverse = rev
    # brute force
    qp, errors, cols = 0, 0, 0
    for op, n in ops:
        if op == 0:
            for k in range(n):
                if Q[qp + k] >= 20:
                    cols += 1
                    errors += (qp + k) in mism
        elif op == 1 and n < 50:
            win = Q[max(0, qp - 1):min(qlen, qp + n + 1)]
            if len(win) and win.min() >= 20:
                cols += 1; errors += 1
        elif op == 2 and n < 50:
            win = Q[max(0, qp - 1):min(qlen, qp + 1)]
            if len(win) and win.min() >= 20:
                cols += 1; errors += 1
        if op in (0, 1, 4):
            qp += n
    return a, errors, cols


def test_confident_identity_matches_a_brute_force_count_on_random_records():
    """(g) the vectorised MD walk against a column-by-column count: deletions followed directly by mismatches, MD "0"
    tokens, reverse-strand records, soft and hard clips, indels at the 49 / 50 edge, indels next to a clip."""
    import numpy as np
    platform.set_active("ont")
    rng = np.random.default_rng(7)
    n_none = 0
    for i in range(1500):
        a, errors, cols = _random_alignment(rng, rev=bool(i % 2))
        got = confident_identity(a)
        if cols == 0:
            assert got is None
            n_none += 1
        else:
            assert got == pytest.approx(1 - errors / cols, abs=1e-12), (a.cigarstring, a.get_tag("MD"))
    assert n_none < 300


def test_without_blocks_are_left_out_of_both_counts():
    """(f) `without` = stripped blocks (op index ranges): the statistic is counted over the kept operations only. 3 blocks of
    1000M separated by 100-bp deletions (event gaps); mismatches 10 in the first, 20 in the second (a stripped repeat
    copy), 0 in the third, all Q30: whole 30 / 3000, without the second 10 / 2000."""
    platform.set_active("ont")
    a = _aln("1000M100D1000M100D1000M", 0, q=30, mism=set(range(0, 1000, 100)) | set(range(1000, 1400, 20)))
    assert confident_identity(a) == pytest.approx(1 - 30 / 3000)
    blocks = [(0, 0, 0, 1000, 0, 1000), (2, 2, 1100, 2100, 1000, 2000), (4, 4, 2200, 3200, 2000, 3000)]
    assert confident_identity(a, without=[blocks[1]]) == pytest.approx(1 - 10 / 2000)
    assert confident_identity(a, without=[blocks[0], blocks[2]]) == pytest.approx(1 - 20 / 1000)
    assert confident_identity(a, without=blocks) is None
    assert evidence_identity(a, None, [blocks[1]]) == pytest.approx(1 - 10 / 2000)
    # a small indel inside a stripped block goes with it
    b = _aln("500M3D500M100D1000M", 0, q=30, mism={5})
    assert confident_identity(b, without=[(0, 2, 0, 1003, 0, 1000)]) == 1.0 and confident_identity(b) < 1.0
    platform.set_active("hifi")
    assert evidence_identity(a, 0.9, [blocks[1]]) == 0.9


def test_anchored_stripped_blocks_reach_the_evidence_identity():
    """The repeat-copy strip of `alignment_defines_junction` hands the stripped blocks to the confident count: a terminal
    block that is a copy of another locus (and differs from it) is left out, as `_identity_without` leaves it out."""
    platform.set_active("ont")
    # 6000M 100D 4000M: the second block diverges (1,000 mismatches at Q30); the first is clean. block 2 is a repeat copy.
    a = _aln("6000M100D4000M", 1000, q=30, mism=range(6000, 10000, 4))
    seq = {}
    is_repeat = lambda c, s, e: s >= 6050                       # the second block (reference 7,100 ...)
    got = alignment_defines_junction(a, 0.995, block_is_repeat=is_repeat, block_seq=lambda c, s, e: "A" * (e - s))
    assert got                                                   # the clean unique block alone: 1.0
    assert not alignment_defines_junction(a, 0.995)              # without the strip: 1 - 1000/10000 = 0.9
    # without block_seq `_identity_without` returns the whole alignment's identity: the blocks are not left out here either
    assert not alignment_defines_junction(a, 0.995, block_is_repeat=is_repeat)
