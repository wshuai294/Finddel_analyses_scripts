"""Host-derived insertions end to end: a contig segment cut (translocation) or copied (dispersed duplication) and
pasted elsewhere, read as walks by big-events (finddel/molecules.py).

One reference carries a forward cut-and-paste, an inverted copy-and-paste, a segment longer than the reads, an
independent DEL + novel INS, an insertion of a two-copy element and a compound insert [novel][element][segment].
Every target is ONE insertion whose path names the host block it carries (haplotype.events_from_path); no far
DEL / DUP / INV joins the target to the segment (the representation reading these rows came from is gone)."""
import random
import subprocess

import pandas as pd
import pysam
import pytest

from finddel.candidates import load_candidates

RC = str.maketrans("ACGT", "TGCA")


def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _rc(s):
    return s.translate(RC)[::-1]


@pytest.fixture(scope="module")
def paste(tmp_path_factory):
    d = tmp_path_factory.mktemp("tra")
    rng = random.Random(30)
    elem = _rand(1500, rng)
    ref = _rand(400000, rng)
    ref = ref[:20000] + elem + ref[20000:380000] + elem + ref[380000:]      # a two-copy element
    L = len(ref)
    # events on the reference (1-based closed segments, Y = base before the pasted sequence)
    ev_tra = (50001, 53000, 150000)            # forward cut-and-paste, 3 kb
    ev_ddup = (200001, 203000, 260000)         # inverted copy-and-paste, 3 kb
    ev_long = (300001, 312000, 350000)         # forward cut-and-paste, 12 kb > the 6 kb reads
    ctl_del = (100001, 102000)
    ctl_ins = (120000, _rand(2000, rng))
    fam_ins = (230000, elem)                   # a copy of the two-copy element
    ev_comp = (270001, 273000, 395000)         # M72S: [800 bp novel][element copy][segment] copied forward after Y
    comp_extra = _rand(800, rng) + elem
    dels = [(ev_tra[0], ev_tra[1]), (ev_long[0], ev_long[1]), ctl_del]
    ins = [(ev_tra[2], ref[ev_tra[0] - 1:ev_tra[1]]), (ev_ddup[2], _rc(ref[ev_ddup[0] - 1:ev_ddup[1]])),
           (ev_long[2], ref[ev_long[0] - 1:ev_long[1]]), ctl_ins, fam_ins, (ev_comp[2], comp_extra + ref[ev_comp[0] - 1:ev_comp[1]])]
    evs = sorted([(s - 1, e, "") for s, e in dels] + [(p, p, x) for p, x in ins])
    out, cur = [], 0
    for a, b, x in evs:
        out += [ref[cur:a], x]; cur = b
    out.append(ref[cur:])
    donor = "".join(out)
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, L, 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    with open(d / "reads.fa", "w") as f:
        n = 0
        for src in (donor, donor, ref):              # AF 2/3
            for st in range(rng.randrange(0, 700), len(src) - 6000, 700):
                r = src[st:st + 6000]
                n += 1
                f.write(f">r{n}\n{r if n % 2 else _rc(r)}\n")
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(d / "ref.fa"), str(d / "reads.fa")],
                        capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(d / "reads.bam"))
    py = ["python", "-m", "finddel.cli"]
    subprocess.run(py + ["signals", str(d / "reads.bam"), "--seq", "--ref", str(d / "ref.fa"), "-o", str(d / "sig.tsv")],
                   capture_output=True, check=True)
    subprocess.run(py + ["big-events", str(d / "sig.tsv"), "--bam", str(d / "reads.bam"), "--ref", str(d / "ref.fa"),
                         "--min-size", "50", "--min-clip", "300", "--bridge-fasta", str(d / "ins.fa"),
                         "-o", str(d / "big.tsv")], capture_output=True, check=True)
    shift = 0                                      # event coordinates are on the final reference
    return d, load_candidates(str(d / "big.tsv")), shift, dict(tra=ev_tra, ddup=ev_ddup, long=ev_long, ctl_del=ctl_del,
                                                              ctl_ins=ctl_ins[0], fam=fam_ins[0], comp=ev_comp, comp_extra=comp_extra)


def _rows_near(t, pos, tol=60):
    return t[(t.start - pos).abs() <= tol]


def _far_rows_at(t, y, tol=60):
    return t[(t["type"].isin(["DEL", "DUP", "INV", "REP"])) & (((t.start - y).abs() <= tol) | ((t.end - y).abs() <= tol))
             & ((t.end - t.start).abs() > 20000)]


def test_a_forward_cut_and_paste_is_the_source_deletion_and_one_host_derived_insertion(paste):
    d, t, sh, ev = paste
    s, e, y = ev["tra"]
    tgt = _rows_near(t, y)
    tgt = tgt[tgt["type"] == "INS"]
    assert len(tgt) == 1, t[["start", "end", "type", "status"]]
    r = tgt.iloc[0]
    assert int(r.host_derived) == 1 and r.source == f"c1:{s}-{e}:+" and abs(int(r.ins_size) - (e - s + 1)) <= 5
    src = _rows_near(t[t["type"] == "DEL"], s)
    assert len(src) == 1 and abs(int(src.iloc[0].end) - e) <= 5
    assert _far_rows_at(t, y).empty, _far_rows_at(t, y)[["start", "end", "type"]]


def test_an_inverted_copy_is_one_insertion_of_the_reverse_strand_block(paste):
    d, t, sh, ev = paste
    s, e, y = ev["ddup"]
    tgt = _rows_near(t[t["type"] == "INS"], y)
    assert len(tgt) == 1 and int(tgt.iloc[0].host_derived) == 1 and tgt.iloc[0].source == f"c1:{s}-{e}:-"
    # the source stays: no deletion, and the reads seen from the segment (target flank | segment | target flank) are a
    # FOREIGN molecule, never a record of their own
    assert _rows_near(t[t["type"] == "DEL"], s).empty
    near_src = t[((t.start - s).abs() <= 60) & ~t["type"].isin(["FOREIGN"])]
    assert near_src.empty, near_src[["start", "end", "type", "status"]]


def test_a_segment_longer_than_the_reads_leaves_one_sided_walks_whose_far_anchors_name_it(paste):
    """No read spans the 12 kb segment: the target's junctions are one-sided walks whose tails reach a placed block
    of the segment (the linker in refine joins them, finddel/translocation.py)."""
    d, t, sh, ev = paste
    s, e, y = ev["long"]
    r = t[(t["type"] == "CLIP_R_ONLY") & ((t.start - y).abs() <= 5)]
    assert len(r) == 1 and r.iloc[0].far_anchor.startswith("c1:") and abs(int(r.iloc[0].far_anchor.split(":")[1].split("-")[0]) - s) <= 5
    src = _rows_near(t[t["type"] == "DEL"], s)
    assert len(src) == 1 and abs(int(src.iloc[0].end) - e) <= 5


def test_an_independent_deletion_and_insertion_are_not_host_derived(paste):
    d, t, sh, ev = paste
    dl = _rows_near(t[t["type"] == "DEL"], ev["ctl_del"][0])
    ins = _rows_near(t[t["type"] == "INS"], ev["ctl_ins"])
    assert len(dl) == 1 and len(ins) == 1
    assert int(ins.iloc[0].host_derived) == 0 and pd.isna(ins.iloc[0].source)


def test_a_copy_of_a_two_copy_element_names_no_source(paste):
    d, t, sh, ev = paste
    rows = _rows_near(t[t["type"] == "INS"], ev["fam"])
    assert len(rows) == 1 and int(rows.iloc[0].host_derived) == 0
    assert "repeat copy" in rows.iloc[0].status


def test_a_compound_insert_is_one_record_with_the_whole_insert(paste):
    """The M72S shape: [novel][element][segment] copied after Y is ONE insertion whose ALT is the whole insert
    (5,300 bp) and whose path names the segment; the segment's source faces carry no one-sided row."""
    d, t, shift, ev = paste
    s, e, y = ev["comp"]
    rows = _rows_near(t[t.type == "INS"], y)
    assert len(rows) == 1, rows[["start", "type", "ins_size", "support", "status"]]
    r = rows.iloc[0]
    assert int(r.host_derived) == 1 and r.source == f"c1:{s}-{e}:+", r.status
    assert abs(int(r.ins_size) - (len(ev["comp_extra"]) + e - s + 1)) <= 20, r.status
    from finddel.vcf_out import _seqs_from_fasta
    alt = _seqs_from_fasta([str(d / "ins.fa")])[2][r.alt_seq]
    assert ev["comp_extra"][-500:] in alt or _rc(ev["comp_extra"][-500:]) in alt
    faces = t[t.type.isin(["CLIP_L_ONLY", "CLIP_R_ONLY"]) & (((t.start - s).abs() <= 60) | ((t.start - e).abs() <= 60))]
    assert faces.empty, faces[["start", "type", "support", "status"]]


@pytest.fixture(scope="module")
def linked(paste):
    """The paste table through refine's linker (translocation.link_walks), the seeds FASTA as its sequences."""
    from finddel.translocation import link_walks
    d, t, sh, ev = paste
    return d, link_walks(t, str(d / "ref.fa"), bam_path=str(d / "reads.bam"), ins_fastas=[str(d / "ins.fa")]), ev


def test_a_cut_and_paste_is_a_translocation_its_source_deletion_shares_the_event(linked):
    d, t, ev = linked
    s, e, y = ev["tra"]
    tgt = _rows_near(t[t["type"] == "INS"], y)
    src = _rows_near(t[t["type"] == "DEL"], s)
    assert len(tgt) == 1 and len(src) == 1
    assert tgt.iloc[0].svclass == src.iloc[0].svclass == "TRANSLOCATION" and tgt.iloc[0].event_id == src.iloc[0].event_id
    ins_ = _rows_near(t[t["type"] == "INS"], ev["ddup"][2])
    assert ins_.iloc[0].svclass == "DISPERSED_DUP" and ins_.iloc[0].source_strand == "-"
    assert "," in str(ins_.iloc[0].source_ref_reads)               # reads across the intact source, information only


def test_a_segment_longer_than_the_reads_is_linked_from_its_two_junctions(linked):
    """No read spans the 12 kb segment: one target junction reads [..Y][s..] (a back-jump, written from both of its
    ends as one-sided walks naming each other) and the other [..e][Y+1..] (a far "deletion"). Linked, they are ONE
    insertion at Y of the reference segment, the source deletion its excision; no far DEL and no one-sided row of
    the event is left."""
    d, t, ev = linked
    s, e, y = ev["long"]
    tgt = _rows_near(t[t["type"] == "INS"], y)
    assert len(tgt) == 1, t[["start", "end", "type", "status"]]
    r = tgt.iloc[0]
    assert r.source == f"c1:{s}-{e}:+" and int(r.alt_from_reference) == 1 and r.refine_status == "host_segment"
    assert int(r.ins_size) == e - s + 1 and r.svclass == "TRANSLOCATION"
    assert _far_rows_at(t, y).empty, _far_rows_at(t, y)[["start", "end", "type"]]
    left = t[t["type"].isin(["CLIP_R_ONLY", "CLIP_L_ONLY"]) & (((t.start - y).abs() <= 60) | ((t.start - s).abs() <= 60) | ((t.start - e).abs() <= 60))]
    assert left.empty, left[["start", "type", "far_anchor", "status"]]


def test_the_vcf_writes_a_linked_insertion_with_the_reference_segment_as_its_alt(linked, tmp_path):
    from finddel.vcf_out import write_vcf
    d, t, ev = linked
    s, e, y = ev["long"]
    tab = tmp_path / "linked.tsv"; t.to_csv(tab, sep="\t", index=False)
    vcf = tmp_path / "o.vcf"
    write_vcf(str(tab), str(d / "ref.fa"), str(vcf), min_support=2, ins_fastas=[str(d / "ins.fa")])
    recs = [l.split("\t") for l in vcf.read_text().splitlines() if not l.startswith("#")]
    rec = [r for r in recs if abs(int(r[1]) - y) <= 60 and "SVTYPE=INS" in r[7]]
    assert len(rec) == 1 and "ALT_FROM_REFERENCE" in rec[0][7] and "SVCLASS=TRANSLOCATION" in rec[0][7], recs
    ref = "".join(l.strip() for l in (d / "ref.fa").read_text().splitlines()[1:])
    assert rec[0][4][1:] == ref[s - 1:e]


def test_an_inversion_longer_than_the_reads_is_linked_and_two_unrelated_junctions_are_not():
    """The linker on its own: two minus-strand junctions bounding the bases between them are an inversion in place;
    a back-jump junction and a deletion that bound no segment together stay as they are."""
    import pandas as pd
    from finddel.translocation import Adjacency, _links
    A = Adjacency("c1", (50000, "L"), (60000, "L"), (50000, "L"), "", 0, {"a"})
    B = Adjacency("c1", (50001, "R"), (60001, "R"), (50001, "R"), "", 1, {"b"})
    assert _links(A, B, 50) == ("INV", 50001, 60000)
    D = Adjacency("c1", (20000, "L"), (30001, "R"), (20000, "L"), "", 2, {"d"})              # a plain DEL 20001-30000
    J = Adjacency("c1", (90000, "L"), (85001, "R"), (90000, "L"), "", 3, {"j"})              # a back-jump far away
    assert _links(D, J, 50) is None and _links(J, D, 50) is None


def _tab(rows):
    import pandas as pd
    base = dict(contig="c1", size=0, ins_size=0, support=10, support_l=10, support_r=0, edge=0, reads="", status="",
                far_anchor="", path="", host_derived=0, source="", alt_seq="", refine_status="unique", graph_status="selected")
    return pd.DataFrame([dict(base, **r) for r in rows])


@pytest.fixture(scope="module")
def tiny_ref(tmp_path_factory):
    d = tmp_path_factory.mktemp("tiny")
    rng = random.Random(9)
    ref = _rand(1200000, rng)
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    return str(d / "ref.fa")


def test_a_junction_is_named_by_the_nearest_placed_block_not_the_outermost(tiny_ref):
    """hostblock_s1 433027: a read crosses a true deletion (488674-498465) before the paste junction 499549 -> 433027;
    its outermost piece is the far side of the deletion, its junction is with the block that ends at 499549."""
    from finddel.translocation import _adjacency
    t = _tab([dict(type="CLIP_L_ONLY", start=433027, end=433027, reads="a,b", far_anchor="c1:486008-488674:+",
                   path="ref:c1:486008-488674:+|ref:c1:498467-499549:+|ref:c1:433027-436970:+")])
    a = _adjacency(t, 0, lambda i, s: "", lambda i: None, need_material=False)
    assert a is not None and set(a.be) == {(499549, "L"), (433027, "R")}, a.be


def test_the_views_of_an_insertions_own_junctions_fold_into_it(tiny_ref):
    """A spanned host-derived insertion of 741981-748430 at 815911: its right junction [..748430][815912..] written as a
    "DEL" 748431-815911 and its left junction's back-jump twin (a CLIP_L at 741981 naming 815911) are views of it;
    an unrelated deletion is not."""
    from finddel.translocation import link_walks
    t = _tab([dict(type="INS", start=815911, end=815911, size=6450, ins_size=6450, reads="i1,i2,i3", host_derived=1,
                   source="c1:741981-748430:+", path="ref:c1:809485-815911:+|ref:c1:741981-748430:+|ref:c1:815912-816919:+"),
              dict(type="DEL", start=748431, end=815911, size=67481, reads="d1,d2", path="ref:c1:746000-748430:+|ref:c1:815912-818000:+"),
              dict(type="CLIP_L_ONLY", start=741981, end=741981, reads="v1", far_anchor="c1:813911-815911:+",
                   path="ref:c1:813911-815911:+|ref:c1:741981-744000:+"),
              dict(type="DEL", start=300001, end=310000, size=10000, reads="x1,x2", path="ref:c1:298000-300000:+|ref:c1:310001-312000:+")])
    out = link_walks(t, tiny_ref)
    assert sorted(zip(out["type"], out["start"])) == [("DEL", 300001), ("INS", 815911)], out[["type", "start", "status"]]
    ins = out[out["type"] == "INS"].iloc[0]
    assert {"d1", "d2", "v1"} <= set(ins.reads.split(","))


def test_a_selected_replacement_sharing_one_breakend_with_an_insertion_is_no_view_of_it(tiny_ref):
    """M180 third form (2026-11-04, the overlap grid's REP 286466-288465 beside INS 288465, the same 9 kb insert): the
    graph selected both walks on their own exclusive reads, and the reads crossing the junction they share count for
    both, so most of the REP's reads are in the INS's list ("mostly") and one of its breakends is the insertion's right
    junction: `_fold_junction_views` folded the REP as a view on that one coincident breakend. A complete row the
    graph selected is a view only when EVERY breakend it has is the insertion's; a breakend of its own (286465) makes
    it a second molecule. A selected deletion with both breakends at the insertion's junctions still folds
    (test_the_views_of_an_insertions_own_junctions_fold_into_it)."""
    from finddel.translocation import link_walks
    t = _tab([dict(type="INS", start=288465, end=288465, size=9000, ins_size=9000, reads="i1,i2,i3,i4,i5,i6,r1,r2,r3",
                   path="ref:c1:286466-288465:+|novel:9000|ref:c1:288466-290465:+"),
              dict(type="REP", start=286466, end=288465, size=2000, ins_size=9000, reads="r1,r2,r3,r4,r5", support=5,
                   support_l=3, support_r=2, path="ref:c1:284466-286465:+|novel:9000|ref:c1:288466-290465:+")])
    out = link_walks(t, tiny_ref)
    assert sorted(zip(out["type"], out["start"])) == [("INS", 288465), ("REP", 286466)], out[["type", "start", "status"]]
    rep = out[out["type"] == "REP"].iloc[0]
    assert set(rep.reads.split(",")) == {"r1", "r2", "r3", "r4", "r5"}


def test_another_allele_of_an_insertion_site_is_no_view_of_it(tiny_ref, tmp_path):
    """mins e_5k_8k_af4_1 (2026-10-07): a 5 kb and an 8 kb element inserted at one site. The 8 kb allele has one read
    across its R junction and three across its L junction, so the graph demotes it to its L breakpoint, a one-sided row
    whose walk is [host ..269131][8,000 novel bases][269132.. host]. Read by position its adjacency names the 5 kb
    insertion's own host ends, and it was folded into the 5 kb record (its reads added there, its breakpoint gone).
    A walk from host Y to host Y + 1 with bases of its own between them is this insertion only when its MATERIAL is
    this insertion's, by the verdict that compares read-separated alleles (bridge.same_material; D7 review
    2026-10-08): the same 5 kb material folds; a 5 kb walk of OTHER sequence does not (the length alone decided it
    before), nor the 8 kb allele, nor a walk whose material no record holds (a walk without material folds nothing)."""
    from finddel.translocation import link_walks
    from finddel.vcf_out import _seq_id
    c = "c1"
    rng = random.Random(126)
    e5 = _rand(5000, rng)
    other5, e8 = _rand(5000, rng), _rand(8000, rng)

    def run(mat, with_partial=True):
        fa = tmp_path / f"ins_{len(mat)}_{_seq_id(mat)}.fa"
        recs = f">{c}:269130-269130 INS by=walk\n{e5}\n"
        if with_partial:
            recs += f">{c}:269132-269132 CLIP_L_ONLY PARTIAL side=L allele=1/1 reads=3 len={len(mat)} read=b1 by=walk\n{mat}\n"
        fa.write_text(recs)
        t = _tab([dict(type="INS", start=269130, end=269130, size=5000, ins_size=5000, reads="i1,i2,i3", alt_seq=_seq_id(e5),
                       path=f"ref:{c}:263940-269130:+|novel:5000|ref:{c}:269131-274165:+"),
                  dict(type="CLIP_L_ONLY", start=269132, end=269132, size=len(mat), ins_size=len(mat), reads="b1,b2,b3",
                       refine_status="one_sided", graph_status="demoted",
                       path=f"ref:{c}:262444-269131:+|novel:{len(mat)}|ref:{c}:269132-269515:+")])
        return link_walks(t, tiny_ref, ins_fastas=[str(fa)])
    out = run(e5)                                   # the insertion's own material, seen from its L junction: folds
    assert list(out["type"]) == ["INS"] and {"b1", "b2", "b3"} <= set(out.iloc[0].reads.split(",")), out[["type", "reads"]]
    for mat, partial in ((other5, True), (e8, True), (e5, False)):
        out = run(mat, partial)
        assert sorted(out["type"]) == ["CLIP_L_ONLY", "INS"], (len(mat), partial, out[["type", "start", "reads"]])
        assert set(out[out["type"] == "INS"].iloc[0].reads.split(",")) == {"i1", "i2", "i3"}


def test_a_folded_view_adds_its_reads_to_the_insertions_support(tiny_ref):
    """M117, hostblock_s1 666135 (a 7,864 bp host-derived insertion at AF 0.4): the insertion's own row held 30 reads,
    all at its left junction (support_l 30, support_r 1); its right junction [..279454][666136..] was printed as a
    "DEL" 279455-666135 with 33 reads, 32 of them not in the insertion's list. `_fold_junction_views` moved the view's
    names into the insertion's list and left SUPPORT at 30, SUPPORT_R at 1 and the AF computed from them: the record
    printed 30 reads out of 62. The folded row's reads are the record's evidence (graph.fold_reads' rule): the support
    grows by the names the merged list proves new, at the junction the view is of (its right junction: support_r); a
    list capped at MAX_READ_NAMES hides support - len(list) reads, which a folded name may be."""
    from finddel.translocation import link_walks
    ins = [f"i{n}" for n in range(30)]
    dl = ["i0"] + [f"d{n}" for n in range(32)]
    t = _tab([dict(type="INS", start=666135, end=666135, size=7864, ins_size=7864, reads=",".join(ins), support=30,
                   support_l=30, support_r=1, host_derived=1, source="c1:271591-279454:+",
                   path="ref:c1:660000-666135:+|ref:c1:271591-279454:+|ref:c1:666136-667000:+"),
              dict(type="DEL", start=279455, end=666135, size=386681, reads=",".join(dl), support=33, support_l=33,
                   support_r=33, path="ref:c1:277000-279454:+|ref:c1:666136-668000:+")])
    out = link_walks(t, tiny_ref)
    assert list(out["type"]) == ["INS"], out[["type", "start"]]
    r = out.iloc[0]
    assert (int(r.support), int(r.support_l), int(r.support_r)) == (62, 30, 33), r[["support", "support_l", "support_r"]]
    # a capped list (support 78 > 50 listed): the 28 hidden reads may be the view's, so only names beyond them count
    capped = [f"i{n}" for n in range(50)]
    t2 = _tab([dict(type="INS", start=666135, end=666135, size=7864, ins_size=7864, reads=",".join(capped), support=78,
                    support_l=40, support_r=40, host_derived=1, source="c1:271591-279454:+",
                    path="ref:c1:660000-666135:+|ref:c1:271591-279454:+|ref:c1:666136-667000:+"),
               dict(type="DEL", start=279455, end=666135, size=386681, reads=",".join(f"d{n}" for n in range(30)), support=30,
                    support_l=30, support_r=30, path="ref:c1:277000-279454:+|ref:c1:666136-668000:+")])
    r2 = link_walks(t2, tiny_ref).iloc[0]
    assert (int(r2.support), int(r2.support_l), int(r2.support_r)) == (80, 40, 42), r2[["support", "support_l", "support_r"]]


def _bounded_path(far_material=True):
    """hostblock_s1 927872, the consensus of the reads at 99038|927873: [novel 10][IS copy (unplaced)][97502-99038]
    [927873-934991], as `describe` writes it (the outer repeat copy promoted, the path two-sided)."""
    from finddel.haplotype import Path, Piece
    pcs = [Piece("novel", 0, 10), Piece("ref", 10, 1459, "c1", 919624, 921072, -1, placed=False),
           Piece("ref", 1459, 2996, "c1", 97502, 99038, 1, placed=True, identity=0.998, mapq=60),
           Piece("ref", 2996, 10115, "c1", 927873, 934991, 1, placed=True, identity=0.998, mapq=60)]
    if not far_material:
        pcs = [Piece("ref", 0, 2996, "c1", 96043, 99038, 1, placed=True, identity=0.998, mapq=60), pcs[-1]]
        pcs[1] = Piece("ref", 2996, 10115, "c1", 927873, 934991, 1, placed=True, identity=0.998, mapq=60)
    return Path("N" * pcs[-1].q_en, "c1", pcs, left="host", right="host", jr=99038, jl=927873, anchoring="two_sided",
                jr_q=2996, jl_q=2996)


def test_a_block_bounded_by_material_with_no_host_junction_there_is_inserted_material():
    """M95, hostblock_s1 927872 ([novel 800][IS copy][97502-99038] inserted at 927872, AF 0.1): the 13 reads at
    99038|927873 begin in the IS copy or inside the block, so their consensus is [IS copy][97502-99038][927873..]
    and was written DEL 99039-927872 (828 kb). Read as a deletion the block is host in place and the IS copy a second
    event inserted at its edge, whose other junction would leave the host at 97501: no read does (0 clips; every true
    deletion of the stress sets with material beyond its block has 2-33). Without that junction the block is the
    insertion's material and the path is the one-sided view of 927873 with [IS copy][block] as its tail. With a host
    junction at the block's edge (an IS inserted there in cis) the deletion stands; a block the consensus ends in (no
    material beyond it) is untouched."""
    from finddel.molecules import Walker
    w = Walker("c1", None, "", lambda *a: 0, None, 2, 500, 20000, 20000)
    w.breakends = {"R": [99038], "L": [927872]}
    p = w._in_place(_bounded_path())
    assert (p.anchoring, p.jl, p.jl_q, p.jr, p.material_block, p.left) == ("one_sided_L", 927873, 2996, None,
                                                                              (97502, 99038), "repeat"), p
    w.breakends = {"R": [97501, 99038], "L": [927872]}            # the IS of the block's edge inserted in cis
    assert w._in_place(_bounded_path()).anchoring == "two_sided"
    w.breakends = {"R": [99038], "L": [927872]}
    assert w._in_place(_bounded_path(far_material=False)).anchoring == "two_sided"


def test_two_one_sided_walks_whose_material_is_one_are_one_junction(tiny_ref, tmp_path):
    """M95, hostblock_s3 710290 ([1029926-1038659 (8,734 bp)][novel 1,503] inserted at 710290, AF 0.1): the block is
    longer than the reads, so its left target junction [..710290][1029926..] was a 320 kb "DEL" 710291-1029925 and the
    insertion's other side two one-sided walks, [..1038659][novel 1,304] and [novel 1,199][710291..], whose walks name
    no placed block behind the material: no adjacency, nothing to link, the DEL printed. Their tails share 1,001 bp
    of the novel part: one molecule's material seen from its two host ends, the junction (1038659, L) ~ (710291, R)
    with the joined material between, which with the DEL-shaped junction bounds the block: ONE insertion at 710290 of
    [block][novel]. Two walks whose tails do not overlap make no junction (the DEL stays)."""
    from finddel.translocation import link_walks
    rng = random.Random(77)
    nov = _rand(1503, rng)
    c = "c1"

    def run(t_r, t_l):
        fa = tmp_path / f"p_{len(t_r)}_{len(t_l)}_{hash(t_r) & 0xffff}.fa"
        fa.write_text(f">{c}:1038659-1038659 CLIP_R_ONLY PARTIAL side=R allele=1/1 reads=3 len={len(t_r)} read=r1 by=consensus\n{t_r}\n"
                      f">{c}:710291-710291 CLIP_L_ONLY PARTIAL side=L allele=1/1 reads=3 len={len(t_l)} read=l1 by=consensus\n{t_l}\n")
        t = _tab([dict(type="DEL", start=710291, end=1029925, size=319635, reads="d1,d2,d3,d4,d5", support=5, support_l=5,
                       support_r=5, path=f"ref:{c}:706679-710290:+|ref:{c}:1029926-1032216:+"),
                  dict(type="CLIP_R_ONLY", start=1038659, end=1038659, size=len(t_r), ins_size=len(t_r), reads="r1,r2,r3",
                       support=3, support_l=3, support_r=0, path=f"ref:{c}:1035663-1038659:+|novel:{len(t_r)}"),
                  dict(type="CLIP_L_ONLY", start=710291, end=710291, size=len(t_l), ins_size=len(t_l), reads="l1,l2,l3",
                       support=3, support_l=0, support_r=3, path=f"novel:{len(t_l)}|ref:{c}:710291-713264:+")])
        return link_walks(t, tiny_ref, ins_fastas=[str(fa)])
    out = run(nov[:1304], nov[1503 - 1199:])
    assert list(out["type"]) == ["INS"], out[["type", "start", "status"]]
    r = out.iloc[0]
    assert (int(r.start), r.source, int(r["size"])) == (710290, "c1:1029926-1038659:+", 8734 + 1503), r[["start", "source", "size"]]
    assert r.alt_extras == "|" + nov
    out = run(nov[:1304], _rand(1199, rng))
    assert sorted(out["type"]) == ["CLIP_L_ONLY", "CLIP_R_ONLY", "DEL"], out[["type", "start"]]


def test_two_walks_meeting_inside_an_element_the_reads_carry_elsewhere_make_no_junction(tiny_ref, tmp_path):
    """Round 28 item 4 (M145 at the linker), in read form since 2026-11-04: the overlap of two one-sided walks is
    evidence of one molecule only when it is sequence the genome carries at most once AND the pool's reads carry in
    no other context. Before, `_material_junctions` tested the analysed contig alone (seq_is_repeat), so an element
    absent from c1 and present elsewhere closed the join. Here the element is absent from --ref (one genome) and the
    pool holds three reads of it between other flanks: no junction; with the pool holding the site's own reads alone
    the same site still links (the M95 shape of the test above, with the element as the shared novel part)."""
    from finddel.translocation import link_walks
    rng = random.Random(1452)
    E = _rand(1600, rng)
    nov_r, nov_l = _rand(900, rng), _rand(900, rng)
    c = "c1"

    def run(n_copies):
        t_r, t_l = nov_r + E[:1100], E[500:] + nov_l           # the tails overlap by 600 bp of E only
        fa = tmp_path / f"tails{n_copies}.fa"
        fa.write_text(f">{c}:1038659-1038659 CLIP_R_ONLY PARTIAL side=R allele=1/1 reads=3 len={len(t_r)} read=r1 by=consensus\n{t_r}\n"
                      f">{c}:710291-710291 CLIP_L_ONLY PARTIAL side=L allele=1/1 reads=3 len={len(t_l)} read=l1 by=consensus\n{t_l}\n")
        t = _tab([dict(type="DEL", start=710291, end=1029925, size=319635, reads="d1,d2,d3,d4,d5", support=5, support_l=5,
                       support_r=5, path=f"ref:{c}:706679-710290:+|ref:{c}:1029926-1032216:+"),
                  dict(type="CLIP_R_ONLY", start=1038659, end=1038659, size=len(t_r), ins_size=len(t_r), reads="r1,r2,r3",
                       support=3, support_l=3, support_r=0, path=f"ref:{c}:1035663-1038659:+|novel:{len(t_r)}"),
                  dict(type="CLIP_L_ONLY", start=710291, end=710291, size=len(t_l), ins_size=len(t_l), reads="l1,l2,l3",
                       support=3, support_l=0, support_r=3, path=f"novel:{len(t_l)}|ref:{c}:710291-713264:+")])
        pool = {"r1": t_r, "l1": t_l}
        for k in range(n_copies):
            C, D = _rand(3000, rng), _rand(3000, rng)
            pool[f"copy{k}"] = C + E + D
        return link_walks(t, tiny_ref, ins_fastas=[str(fa)], pool=pool)
    out = run(3)
    assert sorted(out["type"]) == ["CLIP_L_ONLY", "CLIP_R_ONLY", "DEL"], out[["type", "start"]]
    out = run(0)
    assert list(out["type"]) == ["INS"] and int(out.iloc[0].start) == 710290, out[["type", "start", "status"]]


def test_the_two_copies_of_an_element_inverted_and_excised_are_no_paste_of_the_host_between_them(tiny_ref, tmp_path):
    """M76, susan 759_L at 0122e1b: a 1 kb element with two copies (A 57527-58571, B 262164-263202) printed a 203,592 bp
    DISPERSED_DUP of 58572-262163 inserted at 57510, from copy A's excision junction [..57510][58572..] and a junction
    [..262163][57511..] the old translocation pass built from the clip pile at 262163, whose tails are the element and
    fit copy A as well as copy B. Rerun at 888988d (results/susan_nc/dev_TRA/759_L): the reads at 262163 are described
    whole, [..262163][the element inverted][263203..], copy B inverted in place (REP 262164-263202, 36 reads); copy A is
    excised (DEL 57511-58571, 8 reads) and inverted in place (INV 57531-58569, 22 reads) in other cells; no junction
    joins the two copies, and the linker links nothing: every printed row stays, no host segment is pasted."""
    import pysam
    from finddel.translocation import link_walks
    from finddel.vcf_out import _seq_id
    c = "c1"
    fa = pysam.FastaFile(tiny_ref)
    inv_b = _rc(fa.fetch(c, 262163, 263202).upper())
    fa.close()
    ins = tmp_path / "rep.fa"
    ins.write_text(f">{c}:262164-263202 REP by=walk\n{inv_b}\n")
    t = _tab([dict(type="REP", start=262164, end=263202, size=1039, ins_size=1039, reads=",".join(f"b{n}" for n in range(36)),
                   support=36, alt_seq=_seq_id(inv_b), path=f"ref:{c}:259759-262163:+|div:{c}:262164-263202:-|ref:{c}:263203-265961:+"),
              dict(type="INV", start=57531, end=58569, size=1039, reads=",".join(f"v{n}" for n in range(22)), support=22,
                   path=f"ref:{c}:55084-57530:+|ref:{c}:57531-58569:-|ref:{c}:58570-60492:+"),
              dict(type="DEL", start=57511, end=58571, size=1061, reads=",".join(f"d{n}" for n in range(8)), support=8,
                   path=f"ref:{c}:55414-57510:+|ref:{c}:58572-61140:+")])
    out = link_walks(t, tiny_ref, ins_fastas=[str(ins)])
    assert sorted(zip(out["type"], out["start"], out["end"])) == [("DEL", 57511, 58571), ("INV", 57531, 58569),
                                                                   ("REP", 262164, 263202)], out[["type", "start", "end"]]
    assert not (out["svclass"].astype(str) == "DISPERSED_DUP").any()


def test_a_one_sided_row_at_an_insertions_junction_folds_only_when_its_reads_cross_it(tmp_path):
    """Ladder D3 (stress_near s2 739173): a 779 bp host-derived insertion at Y and, at Y + 1, a demoted one-sided L row
    whose 8 reads are another genome's (their clips are foreign material, a host piece far away on their walk). The row
    shares ONE breakend with the insertion by position, and `_fold_junction_views` folded it: the insertion's list
    took the 8 foreign reads (SUPPORT 20 -> 28 after M117's recount). A fold is decided by the reads: the row's reads
    join only when they cross the insertion's junction on its haplotype (`haplotype.crosses`); here none does and the
    row keeps its reads, the insertion keeps exactly its own. The control: the same row whose reads are the
    insertion's right-junction carriers ([segment end][Y + 1 ..]) folds."""
    from finddel.translocation import link_walks
    rng = random.Random(171)
    ref = _rand(200000, rng)
    Y, s, e = 100000, 140001, 140779
    seg = ref[s - 1:e]
    donor = ref[:Y] + seg + ref[Y:]
    (tmp_path / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(tmp_path / "ref.fa"))
    reads = {}
    for n, st in enumerate(range(Y - 5000, Y + 800, 400)):
        reads[f"i{n}"] = donor[st:st + 6000]
    for n in range(8):                                   # another genome's reads clipped at Y + 1
        reads[f"f{n}"] = _rand(2600, rng) + ref[Y:Y + 3000 + 37 * n]
    for n in range(8):                                   # the insertion's right-junction carriers, named apart
        reads[f"c{n}"] = seg[-(500 + 30 * n):] + ref[Y:Y + 3000]
    for n in range(2):                                   # carriers whose clip is short: 73 bp of the segment's end
        reads[f"s{n}"] = seg[-73:] + ref[Y:Y + 3000 + 50 * n]
    with open(tmp_path / "reads.fa", "w") as f:
        f.write("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(tmp_path / "ref.fa"), str(tmp_path / "reads.fa")],
                        capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(tmp_path / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(tmp_path / "reads.bam"))
    own = [k for k in reads if k.startswith("i")]

    def run(view_reads, path=f"ref:c1:60001-60336:-|novel:2264|ref:c1:{Y + 1}-{Y + 3000}:+", size=2600):
        t = _tab([dict(type="INS", start=Y, end=Y, size=len(seg), ins_size=len(seg), reads=",".join(own), support=len(own),
                       host_derived=1, source=f"c1:{s}-{e}:+", refine_status="host_segment",
                       path=f"ref:c1:{Y - 2000}-{Y}:+|ref:c1:{s}-{e}:+|ref:c1:{Y + 1}-{Y + 2000}:+"),
                  dict(type="CLIP_L_ONLY", start=Y + 1, end=Y + 1, size=size, ins_size=size, reads=",".join(view_reads),
                       support=len(view_reads), refine_status="one_sided", graph_status="demoted", path=path)])
        return link_walks(t, str(tmp_path / "ref.fa"), bam_path=str(tmp_path / "reads.bam"))
    out = run([f"f{n}" for n in range(8)])
    assert sorted(out["type"]) == ["CLIP_L_ONLY", "INS"], out[["type", "start", "reads"]]
    ins = out[out["type"] == "INS"].iloc[0]
    assert set(ins.reads.split(",")) == set(own) and int(ins.support) == len(own), ins[["reads", "support"]]
    out = run([f"c{n}" for n in range(8)])
    assert list(out["type"]) == ["INS"], out[["type", "start", "reads"]]
    assert {f"c{n}" for n in range(8)} <= set(out.iloc[0].reads.split(","))
    # hostblock s2 408469 (OXg_005d1a6, coordinator's item 3): two carriers whose 73 bp tails are the insertion's
    # last 73 bases exactly. A read beginning 73 bp before the junction cannot hold MARGIN bases of the ALT; its
    # whole tail fitting the allele's end, aligned end to end, is the same evidence as a crossing: it folds
    out = run(["s0", "s1"])
    assert list(out["type"]) == ["INS"], out[["type", "start", "reads"]]
    assert {"s0", "s1"} <= set(out.iloc[0].reads.split(","))
    # D3, third part (2026-10-10): the real 408469 row's tail names no placed block (path novel:73|ref ..), so it had no
    # adjacency and never reached the reads' test: it printed in every arm. The same reads decide without one; the
    # foreign pile with such a path still stays
    novel_path = f"novel:73|ref:c1:{Y + 1}-{Y + 3000}:+"
    out = run(["s0", "s1"], path=novel_path, size=73)
    assert list(out["type"]) == ["INS"], out[["type", "start", "reads"]]
    assert {"s0", "s1"} <= set(out.iloc[0].reads.split(","))
    out = run([f"f{n}" for n in range(8)], path=f"novel:2600|ref:c1:{Y + 1}-{Y + 3000}:+")
    assert sorted(out["type"]) == ["CLIP_L_ONLY", "INS"], out[["type", "start", "reads"]]
    assert set(out[out["type"] == "INS"].iloc[0].reads.split(",")) == set(own)


def _bam_of(tmp_path, ref, reads, tag):
    (tmp_path / f"{tag}.ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(tmp_path / f"{tag}.ref.fa"))
    with open(tmp_path / f"{tag}.reads.fa", "w") as f:
        f.write("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(tmp_path / f"{tag}.ref.fa"),
                         str(tmp_path / f"{tag}.reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(tmp_path / f"{tag}.bam"), "-"], input=p1.stdout, capture_output=True,
                   check=True)
    pysam.index(str(tmp_path / f"{tag}.bam"))
    return str(tmp_path / f"{tag}.ref.fa"), str(tmp_path / f"{tag}.bam")


def _tiles(seq, lo, hi, step, length, tag):
    return {f"{tag}{k}": seq[st:st + length] for k, st in enumerate(range(max(0, lo), hi, step))}


def _mut(seq, rate, rng):
    return "".join(rng.choice([b for b in "ACGT" if b != c]) if rng.random() < rate else c for c in seq)


def _block_in_insert(tmp_path, control: bool):
    """M217's architecture (iso_pair sau SRR19519921_1_C 2536887 / kpn ERR10854400_1_C 3305189): an insertion at Y of
    [Ab novel][S' = a 97 % copy of host block S, which ends at L][K novel]. Reads from the insert's end align S' at L,
    K unaligned, the flank from Y + 1: a selected REP L+1..Y of K sharing the insertion's right junction (Y + 1, R).
    `control`: the REP is a second, real allele (host ..L + K + host Y+1..), whose reads cross L from the host left of
    S. Returns the link_walks output."""
    from finddel.translocation import link_walks
    from finddel.vcf_out import _seq_id
    rng = random.Random(2173)
    ref = _rand(260000, rng)
    Sb, L, Y = 99000, 100000, 200000
    Ab, K = _rand(9000, rng), _rand(4000, rng)
    insert = Ab + _mut(ref[Sb:L], 0.03, rng) + K
    carrier = ref[:Y] + insert + ref[Y:]
    starts = range(Y - 6000, Y + len(insert) + 500, 500)
    reads = _tiles(carrier, Y - 6000, Y + len(insert) + 500, 500, 8000, "i")
    jx = Y + len(Ab) + 1000                                 # carrier index of K's first base
    rep = sorted(k for k, st in zip(reads, starts) if st < jx - 300 and st + 8000 > jx + 300)    # reads holding S' | K
    if control:
        repl = ref[:L] + K + ref[Y:]
        cr = _tiles(repl, L - 7000, L - 300, 500, 8000, "r")
        reads.update(cr)
        rep = sorted(cr)
    ref_fa, bam = _bam_of(tmp_path, ref, reads, "ctl" if control else "m217")
    fa = tmp_path / ("ctl.ins.fa" if control else "m217.ins.fa")
    fa.write_text(f">c1:{Y}-{Y} INS by=walk\n{insert}\n>c1:{L + 1}-{Y} REP by=junction_consensus\n{K}\n")
    ins_reads = sorted(k for k in reads if k.startswith("i") and k not in rep)[:30]
    t = _tab([dict(type="INS", start=Y, end=Y, size=len(insert), ins_size=len(insert), reads=",".join(ins_reads),
                   support=len(ins_reads), alt_seq=_seq_id(insert),
                   path=f"ref:c1:{Y - 2000}-{Y}:+|novel:{len(Ab)}|div:c1:{Sb + 1}-{L}:+|novel:{len(K)}|ref:c1:{Y + 1}-{Y + 2000}:+"),
              dict(type="REP", start=L + 1, end=Y, size=Y - L, ins_size=len(K), reads=",".join(rep), support=len(rep),
                   support_l=len(rep), support_r=len(rep), alt_seq=_seq_id(K),
                   path=f"ref:c1:{L - 2000}-{L}:+|novel:{len(K)}|ref:c1:{Y + 1}-{Y + 2000}:+")])
    return link_walks(t, ref_fa, bam_path=bam, ins_fastas=[str(fa)]), rep, ins_reads


def test_a_replacement_whose_reads_all_lie_on_an_insertion_is_its_internal_junction_m217(tmp_path):
    """M217 (sau SRR19519921_1_C: INS 2536887 of 15,551 bp PASS and REP 81676-2536887 INSLEN 4,174 beside it, one
    insertion in the truth). The REP shares ONE breakend with the insertion, its right junction (Y + 1, R); M180 keeps
    a selected row with a breakend of its own as a second molecule. But its other junction is the insert's own
    S' | K junction: every read of the REP lies on the insertion's molecule end to end, the row has no read of its own
    and is a view of the insertion. One record; the REP's reads join the insertion's."""
    out, rep, ins_reads = _block_in_insert(tmp_path, control=False)
    assert len(rep) >= 3
    assert list(out["type"]) == ["INS"], out[["type", "start", "end", "reads"]]
    assert set(rep) <= set(out.iloc[0].reads.split(","))


def test_a_real_replacement_beside_an_insertion_with_a_block_keeps_its_record_m217_control(tmp_path):
    """M217's control: the REP L+1..Y of K is a second allele (host ..L + K + host Y+1..); its reads cross L from the
    host left of the block S, which the insertion's molecule does not hold ([Ab][S'] there). It has reads of its own:
    both records stay, each with its own reads (M180's rule)."""
    out, rep, ins_reads = _block_in_insert(tmp_path, control=True)
    assert sorted(out["type"]) == ["INS", "REP"], out[["type", "start", "end", "reads"]]
    assert set(out[out["type"] == "REP"].iloc[0].reads.split(",")) == set(rep)
    assert set(out[out["type"] == "INS"].iloc[0].reads.split(",")) == set(ins_reads)


def test_the_overlap_grids_replacement_beside_an_insertion_of_the_same_insert_stays_with_reads_m217_m180(tmp_path):
    """M180 third form with the reads (the overlap grid's REP 286466-288465 beside INS 288465, the same 9 kb insert X;
    sim/fig_M180/sj): both alleles in the sample. The REP's left-junction reads hold host ..286465 + X, which the
    insertion's molecule (host ..288465 + X) does not hold, so M217's read test leaves the REP standing: both records
    keep their reads."""
    from finddel.translocation import link_walks
    from finddel.vcf_out import _seq_id
    rng = random.Random(2174)
    ref = _rand(400000, rng)
    X = _rand(9000, rng)
    a_, b_ = 286465, 288465                                   # REP 286466-288465, INS after 288465
    hap_ins = ref[:b_] + X + ref[b_:]
    hap_rep = ref[:a_] + X + ref[b_:]
    reads = _tiles(hap_ins, b_ - 6000, b_ + len(X) + 500, 600, 8000, "i")
    reads.update(_tiles(hap_rep, a_ - 6000, a_ + len(X) + 500, 600, 8000, "r"))
    ref_fa, bam = _bam_of(tmp_path, ref, reads, "grid")
    fa = tmp_path / "grid.ins.fa"
    fa.write_text(f">c1:{b_}-{b_} INS by=walk\n{X}\n>c1:{a_ + 1}-{b_} REP by=walk\n{X}\n")
    rr = sorted(k for k in reads if k.startswith("r"))
    ii = sorted(k for k in reads if k.startswith("i"))
    t = _tab([dict(type="INS", start=b_, end=b_, size=len(X), ins_size=len(X), reads=",".join(ii), support=len(ii),
                   alt_seq=_seq_id(X), path=f"ref:c1:{b_ - 2000}-{b_}:+|novel:{len(X)}|ref:c1:{b_ + 1}-{b_ + 2000}:+"),
              dict(type="REP", start=a_ + 1, end=b_, size=b_ - a_, ins_size=len(X), reads=",".join(rr), support=len(rr),
                   support_l=len(rr), support_r=len(rr), alt_seq=_seq_id(X),
                   path=f"ref:c1:{a_ - 2000}-{a_}:+|novel:{len(X)}|ref:c1:{b_ + 1}-{b_ + 2000}:+")])
    out = link_walks(t, ref_fa, bam_path=bam, ins_fastas=[str(fa)])
    assert sorted(zip(out["type"], out["start"])) == [("INS", b_), ("REP", a_ + 1)], out[["type", "start", "status"]]
    assert set(out[out["type"] == "REP"].iloc[0].reads.split(",")) == set(rr)


def test_hap_members_name_the_records_of_the_same_hap_after_link_walks_drops_rows(tiny_ref, tmp_path):
    """M169: graph.decide_table wrote `hap_members` as table POSITIONS; link_walks then dropped rows and renumbered the
    table (`reset_index` in _fold_junction_views, `ignore_index` after linking), so every position after a dropped
    row named another record (full_245a789: 175 of 535 HAP records named a record outside their group). Membership
    is the shared `hap_group`: the VCF names exactly the printed records carrying the same HAP, whatever rows were
    dropped between them."""
    from finddel.translocation import link_walks
    from finddel.vcf_out import write_vcf
    t = _tab([dict(type="DEL", start=100001, end=100170, size=170, support=3, reads="h1,h2,h3", hap_group="H1", hap_members="0;4",
                   path="ref:c1:98000-100000:+|ref:c1:100171-102000:+"),
              dict(type="INS", start=815911, end=815911, size=6450, ins_size=6450, reads="i1,i2,i3", host_derived=1,
                   source="c1:741981-748430:+", path="ref:c1:809485-815911:+|ref:c1:741981-748430:+|ref:c1:815912-816919:+",
                   hap_group="", hap_members=""),
              dict(type="DEL", start=748431, end=815911, size=67481, reads="d1,d2", path="ref:c1:746000-748430:+|ref:c1:815912-818000:+",
                   hap_group="", hap_members=""),
              dict(type="CLIP_L_ONLY", start=741981, end=741981, reads="v1", far_anchor="c1:813911-815911:+",
                   path="ref:c1:813911-815911:+|ref:c1:741981-744000:+", hap_group="", hap_members=""),
              dict(type="DEL", start=103001, end=103168, size=168, support=3, reads="h1,h2,h3", hap_group="H1", hap_members="0;4",
                   path="ref:c1:101000-103000:+|ref:c1:103169-105000:+"),
              dict(type="DEL", start=300001, end=310000, size=10000, reads="x1,x2", path="ref:c1:298000-300000:+|ref:c1:310001-312000:+",
                   hap_group="", hap_members="")])
    for c in ("id_median", "id_min", "id_max"):
        t[c] = 0.999
    out = link_walks(t, tiny_ref)
    assert len(out) == 4, out[["type", "start"]]                      # the two views folded into the insertion
    tab = tmp_path / "t.tsv"
    out.to_csv(tab, sep="\t", index=False)
    fa = tmp_path / "ins.fa"
    fa.write_text(">c1:815911-815911 INS ins_size=6450 del_size=0 reads=3\n" + "A" * 6450 + "\n")
    vcf = tmp_path / "o.vcf"
    assert write_vcf(str(tab), tiny_ref, str(vcf), ins_fastas=[str(fa)]) == 4
    recs = [l.split("\t") for l in vcf.read_text().splitlines() if not l.startswith("#")]
    info = {r[2]: dict(kv.split("=", 1) for kv in r[7].split(";") if "=" in kv) for r in recs}
    hap = {k: v for k, v in info.items() if v.get("HAP") == "H1"}
    assert sorted(int(v["END"]) for v in hap.values()) == [100170, 103168] and len(hap) == 2
    for k, v in hap.items():
        assert v["HAP_MEMBERS"] == ",".join(sorted(set(hap) - {k})), (k, v["HAP_MEMBERS"])
    assert all("HAP" not in v for k, v in info.items() if k not in hap)
