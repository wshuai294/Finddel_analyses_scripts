"""The junction graph fits a read's CORE on a platform whose reads continue past what their own alignment placed
(`Profile.unplaced_ends`; traces ladder/reports/ont_graph_unsupported_trace_2026-12-12.md and
ont_gfit_losses_trace_2026-12-13.md).

Mechanism: `graph._fit_form` aligns the WHOLE read (terminal soft clips included) inside a two-sided form against a
budget of about 1 to 2 % of the read length. A soft clip is a stretch the read's own alignment did not place (the other
half of a chimeric molecule, a continuation into another locus, a second event on the molecule); the walk does not hold
it, so it costs one edit per base and a carrier whose core is clean fails the walk of its own event
(`graph_unsupported`). `decide_component` therefore solves with whole-read fits first and, on ont, fits the CORE (the
bases the alignment placed, `fit_matrix(core=True)`) of the reads that no chosen walk explains whole, then chooses
again. A read a chosen walk explains whole keeps that explanation: its core never competes with it, so it cannot move
a read onto the reference or onto another walk and starve the walk that explains the whole read (a core fit explains
fewer bases but, on the reference, costs nothing; the first version, a per-form fallback, lost three true events to
that). hifi never enters the branch."""
import os
import random
import subprocess

import numpy as np
import pandas as pd
import pysam
import pytest

from finddel import platform
from finddel.graph import Cand, Form, _fit_form, decide_table, fit_matrix, walk_support

BAR = 0.993


@pytest.fixture(autouse=True)
def _restore():
    before, env = platform.active().name, os.environ.get("FINDDEL_PLATFORM")
    try:
        yield
    finally:
        platform.set_active(before)
        if env is None:
            os.environ.pop("FINDDEL_PLATFORM", None)
        else:
            os.environ["FINDDEL_PLATFORM"] = env


def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _noise(seq, rate, rng):
    s = list(seq)
    k = 0
    for i in rng.sample(range(len(s)), int(len(s) * rate)):
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
        k += 1
    return "".join(s), k


HEADER = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "c1", "LN": 20000}]})


def _aln(name, seq, cigar, pos, nm):
    a = pysam.AlignedSegment(HEADER)
    a.query_name, a.query_sequence = name, seq
    a.reference_id, a.reference_start, a.mapping_quality = 0, pos, 60
    a.cigartuples = cigar
    a.set_tag("NM", nm)
    return a


S, E, FL = 10000, 10777, 3000          # a 777 bp deletion, 3 kb flanks


def _world(seed=1):
    rng = random.Random(seed)
    ref = _rand(20000, rng)
    form = Form(seq=ref[S - FL:S] + ref[E:E + FL], ref_lo=S - FL, ref_hi=E + FL, pieces=[], marks={(0, 0): [FL]},
                segments=[(S - FL, S, 0, FL, False), (E, E + FL, FL, 2 * FL, False)])
    return rng, ref, form


def _carrier(name, ref, rng, clip=1500, rate=0.007, left=2999, right=2500):
    """A read of the deletion haplotype: left bases before the deletion, right after, then `clip` random bases."""
    core, k = _noise(ref[S - left:S] + ref[E:E + right], rate, rng)
    seq = core + _rand(clip, rng)
    cig = [(0, left), (2, E - S), (0, right)] + ([(4, clip)] if clip else [])
    return _aln(name, seq, cig, S - left, k + (E - S))


def _fit(a, form, platform_name, bar=BAR, core=False):
    platform.set_active(platform_name)
    return _fit_form(a, a.query_sequence.upper(), form, bar, core)


def test_a_clipped_carrier_with_a_clean_core_fits_its_deletion_only_as_a_core_fit():
    rng, ref, form = _world()
    a = _carrier("r1", ref, rng)
    assert _fit(a, form, "ont") is None and _fit(a, form, "hifi") is None      # the whole read never fits
    r = _fit(a, form, "ont", core=True)
    assert r is not None
    explained, edits, crossed, supports, marks = r
    assert crossed == {(0, 0)} and supports == {(0, 0)} and marks == {((0, 0), FL)}
    assert explained == len(a.query_sequence) - 1500          # the core's bases, not the whole read's


def test_a_read_whose_whole_sequence_fits_is_fitted_alike_on_both_platforms():
    rng, ref, form = _world()
    a = _carrier("r1", ref, rng, clip=0)                      # no clip at all
    r_h, r_o = _fit(a, form, "hifi"), _fit(a, form, "ont")
    assert r_h is not None and r_h == r_o and r_h[0] == len(a.query_sequence)
    # a clip the form holds: an insertion walk whose insert the clip carries
    ins = _rand(1500, rng)
    a0 = 8000
    fi = Form(seq=ref[a0 - FL:a0] + ins + ref[a0:a0 + FL], ref_lo=a0 - FL, ref_hi=a0 + FL, pieces=[],
              marks={(1, 0): [FL], (1, 1): [FL + 1500]},
              segments=[(a0 - FL, a0, 0, FL, False), (a0, a0 + FL, FL + 1500, 2 * FL + 1500, False)])
    seq = ref[a0 - 2000:a0] + ins
    b = _aln("r2", seq, [(0, 2000), (4, 1500)], a0 - 2000, 0)
    r_h, r_o = _fit(b, fi, "hifi"), _fit(b, fi, "ont")
    assert r_h is not None and r_h == r_o and r_h[0] == len(seq) and r_h[2]


def test_a_core_that_does_not_cross_the_mark_or_is_not_clean_is_no_fit():
    rng, ref, form = _world()
    core, k = _noise(ref[8000:9900], 0.005, rng)              # ends 100 bp before the deletion, clip begins there
    a = _aln("r1", core + _rand(1500, rng), [(0, 1900), (4, 1500)], 8000, k)
    r = _fit(a, form, "ont", core=True)
    assert r is None or not r[2]
    b = _carrier("r2", ref, rng, rate=0.08)                   # far above the core's budget
    assert _fit(b, form, "ont", core=True) is None


def test_a_one_sided_form_has_no_core_fit():
    rng, ref, _ = _world()
    tail = _rand(1500, rng)
    a0 = 8000
    fo = Form(seq=ref[a0 - FL:a0] + tail, ref_lo=a0 - FL, ref_hi=a0, pieces=[], marks={(2, 0): [FL]},
              one_sided="R", one_sided_ref=a0, one_sided_mark=FL,
              segments=[(a0 - FL, a0, 0, FL, False)])
    core, k = _noise(ref[a0 - 2500:a0], 0.005, rng)
    clean = _aln("c", core + tail, [(0, 2500), (4, 1500)], a0 - 2500, k)
    assert _fit(clean, fo, "ont") == _fit(clean, fo, "hifi")
    assert _fit(clean, fo, "ont", core=True) is None


def test_fit_matrix_core_mode_fits_only_clipped_reads_and_default_mode_never_does():
    rng, ref, form = _world()
    reads = {f"r{i}": [_carrier(f"r{i}", ref, rng)] for i in range(2)}
    reads["c"] = [_carrier("c", ref, rng, clip=0)]
    rf = Form(
        seq=ref[S - FL:E + FL], ref_lo=S - FL, ref_hi=E + FL, pieces=[], marks={(0, 0): [FL, FL + E - S]},
        segments=[(S - FL, E + FL, 0, E - S + 2 * FL, False)])
    cands = [Cand(label="ref", rows=(), forms=[rf], ref=True),
             Cand(label="DEL", rows=(0,), forms=[form], junctions=[(0, 0)])]
    platform.set_active("ont")
    names, _, D, XJ, _, _ = fit_matrix(cands, reads)
    assert np.isfinite(D[names.index("c"), 1]) and not np.isfinite(D[names.index("r0"), 1])
    assert XJ[1][names.index("c"), 0] and walk_support(XJ[1]) == 1
    names, _, D, XJ, _, _ = fit_matrix(cands, reads, core=True)
    assert np.isfinite(D[[names.index("r0"), names.index("r1")], 1]).all() and not np.isfinite(D[names.index("c"), 1])
    assert XJ[1][[names.index("r0"), names.index("r1")], 0].all()


# ---- the whole decision (decide_table): a fixture file of reads mapped with minimap2 map-hifi -------------------------
def _mapped(d, ref, reads):
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    (d / "reads.fa").write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(d / "ref.fa"), str(d / "reads.fa")],
                        capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(d / "reads.bam"))
    return str(d / "ref.fa"), str(d / "reads.bam")


def _err(seq, rng, n=4):
    s = list(seq)
    for _ in range(n):
        i = rng.randrange(len(s))
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def _row(t, s, e, size, sup, reads, ins_size=0, alt_seq=""):
    return dict(contig="c1", type=t, start=s, end=e, size=size, ins_size=ins_size, support=sup, support_l=1, support_r=1,
                reads=reads, id_median=0.999, id_min=0.995, refine_status="unique", refine_note="", refine_tail="",
                alt_seq=alt_seq, edge=0)


def _decide(df, ref_fa, bam, platform_name, ins_fasta=None):
    platform.set_active(platform_name)
    return decide_table(df, ref_fa, bam, ins_fastas=[ins_fasta] if ins_fasta else None, min_support=2, threads=1, reach=8000)


def test_clipped_carriers_stand_through_their_core_on_ont_only(tmp_path):
    """Four carriers of a 300 bp deletion each end in 1.5 kb of foreign sequence (a continued molecule): no whole read
    fits the deletion walk, no chosen walk explains them, so on ont their cores are fitted and the deletion stands."""
    rng = random.Random(21)
    ref = _rand(60000, rng)
    donor = ref[:30000] + ref[30300:]
    reads = {f"car{k}": _err(donor[30000 - 3000 - 200 * k:30000 + 2500], rng) + _rand(1500, rng) for k in range(4)}
    reads.update({f"ref{k}": _err(ref[26000 + 700 * k:34000 + 700 * k], rng) for k in range(4)})
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    df = pd.DataFrame([_row("DEL", 30001, 30300, 300, 4, ",".join(f"car{k}" for k in range(4)))])
    assert _decide(df.copy(), ref_fa, bam, "hifi").iloc[0].graph_status == "unsupported"
    out = _decide(df.copy(), ref_fa, bam, "ont")
    assert out.iloc[0].graph_status == "selected" and int(out.iloc[0].graph_support) == 4, out.iloc[0].graph_note


def test_a_core_fit_never_takes_a_read_from_the_walk_that_explains_it_whole(tmp_path):
    """The insertion's four carriers end or begin INSIDE the insert (a soft clip of 500 to 600 inserted bases): the
    insertion walk explains each of them whole, while the CORE of each is a plain reference read that crosses the mark
    of a neighbouring deletion on the reference form. When every read's core was fitted (the first version of the
    gate), the reference explained the carriers at no cost, the insertion walk saved no unexplained read, and the
    solver left it out (`graph_unsupported`, the true INS 2519705 / 4296459 / 23.6 kb DEL of the ont arm). A chosen walk
    that explains a read whole keeps it."""
    rng = random.Random(11)
    ref = _rand(100000, rng)
    p = 40000
    ins = _rand(1200, rng)
    hap = ref[:p] + ins + ref[p:]
    hap_dr = ref[:40250] + ref[40550:]                          # 300 bp deletions on both sides of the insertion
    hap_dl = ref[:39450] + ref[39750:]
    reads = {f"il{k}": _err(hap[p - 7400 + 100 * k:p + 600], rng) for k in range(2)}
    reads.update({f"ir{k}": _err(hap[p + 600 + 100 * k:p + 600 + 100 * k + 8000], rng) for k in range(2)})
    reads.update({f"dr{k}": _err(hap_dr[40250 - 3300 - 300 * k:40250 + 4700 - 300 * k], rng) for k in range(3)})
    reads.update({f"dl{k}": _err(hap_dl[39450 - 4000 + 300 * k:39450 + 4000 + 300 * k], rng) for k in range(3)})
    reads.update({f"rf{k}": _err(ref[st:st + 8000], rng) for k, st in enumerate([34000, 36000, 38000, 41000, 43000])})
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:{p}-{p} INS\n{ins}\n")
    from finddel.vcf_out import _seq_id
    df = pd.DataFrame([_row("DEL", 40251, 40550, 300, 3, "dr0,dr1,dr2"), _row("DEL", 39451, 39750, 300, 3, "dl0,dl1,dl2"),
                       _row("INS", p, p, 1200, 4, "il0,il1,ir0,ir1", ins_size=1200, alt_seq=_seq_id(ins))])
    for plat in ("hifi", "ont"):
        out = _decide(df.copy(), ref_fa, bam, plat, str(tmp_path / "ins.fa"))
        r = out.iloc[2]
        assert r.graph_status == "selected" and int(r.graph_support) == 4, (plat, r.graph_note)
        assert (out.iloc[:2].graph_status == "selected").all()


def test_a_clipped_reference_read_counts_as_a_reference_read_on_ont(tmp_path):
    """The other side of the rule (code review 2026-12-13, S2): the core fit fills the REFERENCE column too. Three
    reference reads cross the deletion's site and end in 1.5 kb of foreign sequence: whole, no form explains them, so
    they were in neither count and the graph's allele fraction read 4 carriers against 3 reference reads; their cores
    cross the site on the reference form, and on ont they are the reference reads they are (4 against 6)."""
    rng = random.Random(33)
    ref = _rand(60000, rng)
    donor = ref[:30000] + ref[30300:]
    reads = {f"car{k}": _err(donor[30000 - 3000 - 200 * k:30000 + 2500 + 200 * k], rng) for k in range(4)}
    reads.update({f"ref{k}": _err(ref[26000 + 700 * k:34000 + 700 * k], rng) for k in range(3)})
    reads.update({f"clp{k}": _err(ref[26300 + 600 * k:33800 + 600 * k], rng) + _rand(1500, rng) for k in range(3)})
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    df = pd.DataFrame([_row("DEL", 30001, 30300, 300, 4, ",".join(f"car{k}" for k in range(4)))])
    got = {}
    for plat in ("hifi", "ont"):
        r = _decide(df.copy(), ref_fa, bam, plat).iloc[0]
        assert r.graph_status == "selected" and int(r.graph_support) == 4, (plat, r.graph_note)
        got[plat] = int(r.graph_ref)
    assert got == {"hifi": 3, "ont": 6}, got


# ---- an unplaced end is ONE end of the read: the core fit tries one clip removed as well as both ----------------------
IL = 6000                                                       # a 6 kb insertion, longer than any read's anchor


def _ins_world(seed=5):
    rng = random.Random(seed)
    ref = _rand(20000, rng)
    a0, ins = 8000, _rand(IL, rng)
    # the right flank runs on past the read's (a read's unplaced end is charged only where the form goes on)
    form = Form(seq=ref[a0 - FL:a0] + ins + ref[a0:a0 + 2 * FL], ref_lo=a0 - FL, ref_hi=a0 + 2 * FL, pieces=[],
                marks={(1, 0): [FL], (1, 1): [FL + IL]},
                segments=[(a0 - FL, a0, 0, FL, False), (a0, a0 + 2 * FL, FL + IL, 3 * FL + IL, False)])
    return rng, ref, a0, ins, form


def _right_junction_read(name, ref, a0, ins, rng, insert_tail=2500, flank=3000, unplaced=2000, clip=None):
    """The end of the insert (a soft clip: the insert is not in the reference), the right flank, then an unplaced end."""
    head = ins[IL - insert_tail:] if clip is None else clip
    core, k = _noise(ref[a0:a0 + flank], 0.004, rng)
    seq = head + core + _rand(unplaced, rng)
    return _aln(name, seq, [(4, len(head)), (0, flank), (4, unplaced)], a0, k)


def test_a_clip_that_is_the_event_is_kept_when_only_the_other_end_is_unplaced():
    """A read crossing the right junction of an insertion longer than its anchor shows the insert AS its left clip; its
    right end is unplaced. Whole: the unplaced end is charged and nothing fits. Both clips removed (the first core): plain
    reference up to the junction, no mark crossed. Only the right clip removed: the insert is the walk's own sequence,
    the read fits and crosses the right junction."""
    rng, ref, a0, ins, form = _ins_world()
    a = _right_junction_read("r1", ref, a0, ins, rng)
    assert _fit(a, form, "ont") is None
    seq = a.query_sequence.upper()
    both = _fit_query_(seq[2500:len(seq) - 2000], form)
    assert both is not None and not both[2]                               # fits, crosses nothing
    one = _fit_query_(seq[:len(seq) - 2000], form)
    assert one is not None and one[2] == {(1, 1)} and one[0] > both[0]
    got = _fit(a, form, "ont", core=True)                                   # the core fit now takes the better candidate
    assert got is not None and got[2] == {(1, 1)} and got[3] == {(1, 1)} and got[0] == one[0]
    assert got[4] == {((1, 1), FL + IL)}


def _fit_query_(q, form, bar=BAR):
    from finddel.graph import _fit_query
    return _fit_query(q, form, bar)


def test_a_read_with_both_clips_foreign_gets_only_the_core_without_both():
    rng, ref, a0, ins, form = _ins_world()
    a = _right_junction_read("r1", ref, a0, ins, rng, clip=_rand(2500, rng))
    seq = a.query_sequence.upper()
    assert _fit_query_(seq[:len(seq) - 2000], form) is None and _fit_query_(seq[2500:], form) is None
    got = _fit(a, form, "ont", core=True)
    assert got == _fit_query_(seq[2500:len(seq) - 2000], form) and not got[2]


def test_a_kept_clip_that_is_not_the_walks_sequence_does_not_fit():
    """The remaining clip has to be explained by the walk: an insert end written with 25 % errors is another sequence."""
    rng, ref, a0, ins, form = _ins_world()
    tail, _ = _noise(ins[IL - 2500:], 0.25, rng)
    a = _right_junction_read("r1", ref, a0, ins, rng, clip=tail)
    seq = a.query_sequence.upper()
    assert _fit_query_(seq[:len(seq) - 2000], form) is None
    got = _fit(a, form, "ont", core=True)
    assert got is not None and not got[2] and got[0] == FL


def test_a_read_with_one_clip_has_one_core_candidate():
    """One clip: the read without it (today's core); the whole read is not offered again."""
    rng, ref, a0, ins, form = _ins_world()
    core, k = _noise(ref[a0:a0 + 3000], 0.004, rng)
    a = _aln("r1", core + _rand(2000, rng), [(0, 3000), (4, 2000)], a0, k)
    assert _fit(a, form, "ont", core=True) == _fit_query_(a.query_sequence.upper()[:3000], form)


def test_right_junction_reads_with_an_unplaced_end_prove_the_insertion_on_ont_only(tmp_path):
    """The insertion's right junction is crossed only by reads shaped [end of the insert][flank][unplaced end]; the left
    junction by clean carriers. On ont the one-clip core crosses the right junction and the insertion stands with both
    junctions crossed; on hifi, and before the change, the right junction has no crossing read."""
    rng = random.Random(41)
    ref = _rand(100000, rng)
    p = 40000
    ins = _rand(IL, rng)
    hap = ref[:p] + ins + ref[p:]
    reads = {f"left{k}": _err(hap[p - 4000 - 150 * k:p + 2500 - 150 * k + 100], rng) for k in range(4)}   # clip = the insert's start
    reads.update({f"right{k}": _err(hap[p + IL - 2500 - 100 * k:p + IL + 3000], rng) + _rand(2000, rng) for k in range(4)})
    reads.update({f"rf{k}": _err(ref[st:st + 8000], rng) for k, st in enumerate([34000, 36000, 38000, 41000, 43000])})
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:{p}-{p} INS\n{ins}\n")
    from finddel.vcf_out import _seq_id
    df = pd.DataFrame([_row("INS", p, p, IL, 8, ",".join(f"left{k}" for k in range(4)) + "," + ",".join(f"right{k}" for k in range(4)),
                            ins_size=IL, alt_seq=_seq_id(ins))])
    h = _decide(df.copy(), ref_fa, bam, "hifi").iloc[0]
    assert h.graph_status != "selected", h.graph_note
    o = _decide(df.copy(), ref_fa, bam, "ont", str(tmp_path / "ins.fa")).iloc[0]
    assert o.graph_status == "selected", o.graph_note
