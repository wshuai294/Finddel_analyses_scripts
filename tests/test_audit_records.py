"""bench/audit_records.py: haplotype construction, the tail placement classes against a small assembly, the interior
tiling and the fixed verdict rubric. All synthetic; no BAM."""
import os
import random
import sys
from collections import namedtuple

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "bench"))
import audit_records as au  # noqa: E402
import select_audit_records as sel  # noqa: E402


def rand_seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def rec(**kw):
    r = dict(id="finddel_X_1", contig="c", pos=10000, end=10000, ref="A", alt="<INS>", filter="PASS", svtype="INS", svlen=0, inslen=0,
             support=0, support_l="", support_r="", spanning=0, af=0.5, id_median="", id_min="", lower_bound=False, status="", closure="",
             alt_contigs="", site_alleles="", depth_ratio="", one_sided="", reads=[], info={})
    r.update(kw)
    return r


# ---------------------------------------------------------------------------------------------- haplotypes
def test_build_haps_ins_del_rep():
    R = rand_seq(30000, 1)
    ins = rand_seq(3000, 2)
    h = au.build_haps(rec(svtype="INS", alt=R[9999] + ins, inslen=3000), R, {})[0]
    F = au.FLANK
    assert h["seq"] == R[10000 - F:10000] + ins + R[10000:10000 + F]
    assert h["junctions"] == [F, F + 3000] and h["ref_junctions"] == [10000, 10000]
    h = au.build_haps(rec(svtype="DEL", end=12000, alt="<DEL>", svlen=-2000), R, {})[0]
    assert h["seq"] == R[10000 - F:10000] + R[12000:12000 + F] and h["junctions"] == [F]
    h = au.build_haps(rec(svtype="REP", end=11000, alt=R[9999] + ins, inslen=3000), R, {})[0]
    assert h["seq"] == R[10000 - F:10000] + ins + R[11000:11000 + F]
    assert h["insert_span"] == (F, F + 3000)


def test_lower_bound_uses_partial_tails():
    R = rand_seq(30000, 1)
    tails = {(10000, 10000, "R"): rand_seq(2000, 3), (10000, 10000, "L"): rand_seq(1500, 4)}
    haps = au.build_haps(rec(svtype="INS", alt="<INS>", lower_bound=True), R, tails)
    kinds = {h["kind"] for h in haps}
    assert kinds == {"one_sided_R", "one_sided_L"}
    hr = next(h for h in haps if h["kind"] == "one_sided_R")
    assert hr["seq"].endswith(tails[(10000, 10000, "R")]) and hr["junctions"] == [au.FLANK]


# ---------------------------------------------------------------------------------------------- crosses / tiling
Hit = namedtuple("Hit", "r_st r_en cigar NM strand q_st q_en")


def test_crosses_refuses_a_big_indel_in_the_window():
    clean = Hit(0, 2000, [(2000, 0)], 3, 1, 0, 2000)
    assert au.crosses(clean, 1000)
    gapped = Hit(0, 2000, [(950, 0), (100, 2), (950, 0)], 3, 1, 0, 1900)
    assert not au.crosses(gapped, 1000)
    assert not au.crosses(clean, 1900)     # fewer than W bases on the right


def test_tiling_counts_reads_and_gaps():
    F, allele = 5000, 3000
    walk = lambda a, b: ((a, b, "M", b - a),)
    hits = {f"r{i}": [(F - 400, F + allele + 400, 0.999, 1, walk(F - 400, F + allele + 400))] for i in range(3)}
    t = au.tiling(hits, F, allele)
    assert t["points"] == 5 and t["min995"] == 3 and t["gaps995"] == 0
    hits = {"a": [(F - 400, F + 1200, 0.999, 1, walk(F - 400, F + 1200))], "b": [(F + 1800, F + allele + 400, 0.999, 1, walk(F + 1800, F + allele + 400))]}
    t = au.tiling(hits, F, allele)
    assert t["gaps995"] >= 1 and t["min995"] == 0
    hits = {"a": [(F - 400, F + allele + 400, 0.99, 1, walk(F - 400, F + allele + 400))]}
    t = au.tiling(hits, F, allele)
    assert t["min995"] == 0 and t["min98"] == 1


# ---------------------------------------------------------------------------------------------- tail placement
@pytest.fixture(scope="module")
def small_assembly(tmp_path_factory):
    """Host contig with a 2 kb element E at 12000-14000 (its only host copy) and E again on contig B."""
    mappy = pytest.importorskip("mappy")
    E = rand_seq(2000, 11)
    host = rand_seq(12000, 12) + E + rand_seq(10000, 13)
    B = rand_seq(3000, 14) + E + rand_seq(3000, 15)
    fa = tmp_path_factory.mktemp("asm") / "asm.fa"
    fa.write_text(f">host\n{host}\n>B\n{B}\n")
    asm = mappy.Aligner(str(fa), preset="asm20", n_threads=1, best_n=20)
    host_al = mappy.Aligner(seq=host, preset="map-hifi", n_threads=1)
    return dict(E=E, host=host, asm=asm, host_al=host_al, fa=str(fa))


def hits(a, seq, side):
    """What the AsmMapper hands place_tail: the hits of the tail query (in-memory mappy here)."""
    return list(a["asm"].map(au.tail_query(seq, side)))


def test_tail_entirely_inside_a_two_copy_element_is_repeat(small_assembly):
    a = small_assembly
    pt = au.place_tail(hits(a, a["E"][:900], "R"), a["E"][:900], "R")
    assert pt["cls"] == "repeat" and pt["covered"] and pt["second"]


def test_tail_reaching_unique_sequence_is_unique(small_assembly):
    a = small_assembly
    tail = a["E"][-500:] + a["host"][14000:15500]     # leaves the element into unique host sequence
    pt = au.place_tail(hits(a, tail, "R"), tail, "R")
    assert pt["cls"] != "repeat" and pt["covered"]
    nv = rand_seq(1500, 99)
    novel = au.place_tail(hits(a, nv, "R"), nv, "R")
    assert novel["cls"] == "novel"


def test_deletion_landing_unique_and_running_to_the_tail_end(small_assembly):
    a = small_assembly
    pos, end = 5000, 8000               # a 3 kb deletion of unique host sequence
    tail = a["host"][end:end + 1500]    # R tail at POS continues at END + 1
    pt = au.place_tail(hits(a, tail, "R"), tail, "R", host_ctg="host", host_al=a["host_al"], pos=pos, end=end)
    assert pt["landing"] == "far_junction" and pt["covered"] and pt["cls"] != "repeat" and not pt["returns_to_pos"]


def test_landing_inside_an_inserted_element_returns_to_pos(small_assembly):
    """The 4_C DEL_188 mechanism: the reads clipped at POS carry E (whose only host copy starts at END + 1) and then
    continue at POS + 1; the landing block ends before the tail does and the rest returns to POS."""
    a = small_assembly
    pos = 5000
    end = 12000 - 1                     # "deletion" up to the host copy of E
    tail = a["E"] + a["host"][pos:pos + 1500]
    pt = au.place_tail(hits(a, tail, "R"), tail, "R", host_ctg="host", host_al=a["host_al"], pos=pos, end=end)
    assert pt["landing"] == "far_junction" and not pt["covered"] and pt["returns_to_pos"]
    assert 1800 <= pt["block_len"] <= 2100


def test_copies_in_assembly_excludes_own_location(small_assembly):
    a = small_assembly
    n, where = au.copies_in_assembly(hits(a, a["E"][:1500], "R"), a["E"][:1500])
    assert n == 2
    n, _ = au.copies_in_assembly(hits(a, a["E"][:1500], "R"), a["E"][:1500], own=("host", 11000, 15000))
    assert n == 1
    n, _ = au.copies_in_assembly(hits(a, a["host"][2000:4000], "R"), a["host"][2000:4000], own=("host", 1000, 5000))
    assert n == 0


# ---------------------------------------------------------------------------------------------- rubric
def base_metrics(**kw):
    m = au.empty_metrics()
    m.update(svtype="INS", pos=10000, end=10000, inslen=3000, kind="two_sided", junction_n=[6, 6], junction_n995=[6, 6], junction_n98=[6, 6],
             alt_any=8, alt_full=3, alt_fwd=4, alt_rev=4, alt_conflict=0, tiling_points=5, tiling_min995=3, tiling_gaps995=0, lower_bound=0,
             illumina_clip_L=3, illumina_match_L=3, illumina_clip_R=2, illumina_match_R=2, tails_L=6, tails_unique_L=6, tails_R=6, tails_unique_R=6,
             genes_tested=1, ess_unrescued=0, ess_lost=0)
    m.update(kw)
    return m


def test_rubric_reliable_and_credible():
    v, f = au.rubric(base_metrics())
    assert v == "RELIABLE", f
    v, f = au.rubric(base_metrics(junction_n995=[2, 6], junction_n98=[2, 6]))
    assert v == "CREDIBLE" and "two_reads_L" in f
    v, f = au.rubric(base_metrics(junction_n995=[0, 2], junction_n98=[5, 6]))
    assert v == "CREDIBLE" and "relative_strain_L" in f
    # a relative-only junction beside a junction with >= 3 of this strain's reads is a chimeric allele, not a relative's event
    v, f = au.rubric(base_metrics(junction_n995=[0, 6], junction_n98=[5, 6]))
    assert v == "UNPROVEN" and "junction_strain_mismatch" in f
    v, f = au.rubric(base_metrics(alt_rev=0))
    assert v == "CREDIBLE" and "one_strand" in f


def test_rubric_unproven():
    v, f = au.rubric(base_metrics(tiling_min995=1, tiling_min98=1, tiling_gaps995=2))
    assert v == "UNPROVEN" and "interior_gap" in f
    v, f = au.rubric(base_metrics(tiling_min995=1, tiling_min98=4, tiling_gaps995=2))
    assert v == "CREDIBLE" and "interior_relative_only" in f      # 108_C: the interior is read by a relative's reads
    v, f = au.rubric(base_metrics(junction_n=[0, 6], junction_n995=[0, 6], junction_n98=[0, 6]))
    assert v == "UNPROVEN" and "no_read_L" in f
    # the 2256_C mechanism: every tail of a side inside a repeat block and that side's seed has copies, and the
    # spanning reads are below the exemption bar (2256_C itself: 39 kb unread, alt_full 0)
    v, f = au.rubric(base_metrics(alt_full=2, tails_unique_R=0, tails_repeat_R=6, seed_copies_R=16))
    assert v == "UNPROVEN" and "tails_all_repeat_R" in f and "seed_repeat_R" in f
    # the M11 exemption (shuai 2026-09-28): >= 3 reads span the whole allele and each junction has >= 3 reads at
    # >= 0.995 - the attachment is proven independently of the repeat (the gold set's 30 IS insertions)
    v, f = au.rubric(base_metrics(tails_unique_R=0, tails_repeat_R=6, seed_copies_R=16))
    assert v == "RELIABLE" and "repeat_attachment_spanned" in f
    # the exemption needs BOTH junctions carried by this strain's reads: a relative-only junction stays unproven
    v, f = au.rubric(base_metrics(tails_unique_L=0, tails_repeat_L=6, seed_copies_L=16,
                                  junction_n995=[0, 6], junction_n98=[4, 6]))
    assert v == "UNPROVEN" and "repeat_attachment_spanned" not in f
    # repeat tails alone (an IS at the allele start) do not make a read-verified interior unproven
    v, f = au.rubric(base_metrics(alt_full=2, tails_unique_R=0, tails_repeat_R=6))
    assert v == "RELIABLE"


def test_rubric_deletions():
    d = dict(svtype="DEL", end=13000, inslen=0, tiling_points=0, tiling_min995=None)
    v, f = au.rubric(base_metrics(cigar_del=0, land_far_unique_L=5, land_far_unique_R=5, **d))
    assert v == "RELIABLE", f
    v, f = au.rubric(base_metrics(cigar_del=0, land_far_repeat_L=6, land_far_repeat_R=6, **d))
    assert v == "UNPROVEN" and "landing_repeat" in f
    v, f = au.rubric(base_metrics(cigar_del=0, land_short_L=5, returns_to_pos_L=5, land_block_len_L=2090, **d))
    assert v == "FALSE" and "landing_is_insertion" in f
    v, f = au.rubric(base_metrics(cigar_del=0, land_far_repeat_L=3, colocated_ins_landing=["finddel_INS_187"], **d))
    assert v == "FALSE" and "landing_is_colocated_ins" in f
    v, f = au.rubric(base_metrics(cigar_del=12, land_far_repeat_L=3, colocated_ins_landing=["finddel_INS_187"], **d))
    assert v == "RELIABLE"
    v, f = au.rubric(base_metrics(cigar_del=12, land_far_unique_L=0, depth_ratio_measured=1.09, depth_expected=0.72, **d))
    assert v == "RELIABLE" and "depth_not_depleted" in f


def test_rubric_deletion_far_breakpoint_by_sa_link():
    """Split reads whose primary and SA are both MAPQ >= 20 and link POS to END+1 prove the far breakpoint even when
    every tail is called repeat (a homolog elsewhere, the host's own placement masked: 109_C DEL_2). The SA link and
    a split read's own tail landing are the same reads: the larger count is taken, not the sum."""
    d = dict(svtype="DEL", end=54000, inslen=0, tiling_points=0, tiling_min995=None)
    v, f = au.rubric(base_metrics(cigar_del=0, sa_link_q20=6, land_far_repeat_L=6, **d))
    assert v == "RELIABLE" and "landing_repeat" not in f, f
    v, f = au.rubric(base_metrics(cigar_del=0, sa_link_q20=0, sa_link=6, land_far_repeat_L=6, **d))
    assert v == "UNPROVEN" and "landing_repeat" in f      # links at MAPQ < 20 place nothing
    v, f = au.rubric(base_metrics(cigar_del=0, sa_link_q20=1, land_far_unique_L=1, **d))
    assert v == "CREDIBLE"                                  # one split read, its SA and its tail: one far read
    v, f = au.rubric(base_metrics(cigar_del=0, sa_link_q20=2, land_far_repeat_L=3, colocated_ins_landing=["finddel_INS_187"], **d))
    assert v == "RELIABLE" and "landing_is_colocated_ins" not in f


def test_rubric_wrong_detail_and_false():
    # reads leaving the allele early are a second allele (1230_C), not a contradiction of the ALT: flagged only
    v, f = au.rubric(base_metrics(alt_full=0, alt_conflict=5))
    assert v == "RELIABLE" and "other_allele_reads" in f
    v, f = au.rubric(base_metrics(carriers=5, extra_indel=5))
    assert v == "WRONG_DETAIL" and "compound_haplotype" in f
    v, f = au.rubric(base_metrics(junction_n=[0, 0], junction_n995=[0, 0], junction_n98=[0, 0], alt_any=0))
    assert v == "FALSE"


# ---------------------------------------------------------------------------------------------- selection
def test_selection_strata(tmp_path):
    R = rand_seq(2000, 5)
    lines = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    for i in range(30):
        lines.append(f"c\t{100 + i * 50}\tfinddel_INS_{i}\tA\tA{'ACGT' * (10 + i)}\t.\tPASS\tSVTYPE=INS;END={100 + i * 50};SVLEN={40 + 4 * i};INSLEN={40 + 4 * i};SUPPORT=3")
    lines.append("c\t1700\tfinddel_INS_lb\tA\t<INS>\t.\tLOWER_BOUND\tSVTYPE=INS;END=1700;SVLEN=500;INSLEN=500;LOWER_BOUND")
    lines.append("c\t1800\tfinddel_DEL_w\tA\t<DEL>\t.\tWEAK_CLOSURE\tSVTYPE=DEL;END=1900;SVLEN=-100;SUPPORT=2")
    lines.append("c\t1850\tfinddel_DEL_big\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200000;SVLEN=-198150;SUPPORT=2")
    d = tmp_path / "run" / "c"
    d.mkdir(parents=True)
    (d / "c.finddel.vcf").write_text("\n".join(lines) + "\n")
    out = tmp_path / "records.tsv"
    sel.main(["--run-root", str(tmp_path / "run"), "--n", "5", "--out", str(out)])
    rows = [l.split("\t") for l in out.read_text().splitlines()[1:]]
    strata = [r[2] for r in rows]
    assert strata.count("longest") == 5 and strata.count("random") == 5
    longest_ids = [r[1] for r in rows if r[2] == "longest"]
    assert longest_ids[0] == "finddel_INS_29" and "finddel_DEL_big" not in longest_ids and "finddel_INS_lb" not in longest_ids
    assert any(r[1] == "finddel_DEL_w" and r[2].startswith("warned(WEAK_CLOSURE") for r in rows)


def test_asm_mapper_cli_and_colocated_ins_landing(small_assembly, tmp_path):
    """The batched minimap2 run reproduces the in-memory placements, and the M09 test finds an INS whose ALT is the
    host copy of E starting at END + 1."""
    a = small_assembly
    mp = au.AsmMapper(a["fa"], str(tmp_path), threads=1)
    t_rep = a["E"][:900]
    t_uni = a["E"][-500:] + a["host"][14000:15500]
    mp.add("rep", au.tail_query(t_rep, "R"))
    mp.add("uni", au.tail_query(t_uni, "R"))
    mp.run(log=lambda s: None)
    assert au.place_tail(mp.get("rep"), t_rep, "R")["cls"] == "repeat"
    assert au.place_tail(mp.get("uni"), t_uni, "R")["cls"] != "repeat"
    assert au.copies_in_assembly(mp.get("rep"), t_rep)[0] == 2
    recs = [rec(id="finddel_DEL_1", svtype="DEL", pos=5000, end=11999, alt="<DEL>"),
            rec(id="finddel_INS_2", svtype="INS", pos=5010, end=5010, alt="A" + a["E"], inslen=2000),
            rec(id="finddel_INS_3", svtype="INS", pos=5010, end=5010, alt="A" + rand_seq(2000, 77), inslen=2000)]
    assert au.colocated_ins_landing(recs, recs[0], a["host_al"]) == ["finddel_INS_2"]


def test_recruited_fasta_sites_separated_by_semicolon(tmp_path):
    """finddel extend writes 'sites=ctg:P-P|L;ctg:P-P|R' for a read that served both sides; the interior reads of
    2678_C INS_41 were all of that form and a comma-only parser dropped them (2026-09-22)."""
    fa = tmp_path / "rec.fa"
    fa.write_text(">r1 sites=c:100-100|L;c:100-100|R chosen=1\nACGT\n>r2 sites=c:100-100|tail chosen=0\nGGCC\n"
                  ">r3 sites=c:9000-9000|L chosen=0\nTTTT\n>r4 sites=d:100-100|L\nAAAA\n")
    got = au.recruited_reads(str(fa), "c", 120)
    assert got == {"r1": "ACGT", "r2": "GGCC"}


def test_rubric_rep_far_junction_is_its_insert():
    """1230_C REP_66: a replacement's far junction is read through the insert, no landing is required."""
    v, f = au.rubric(base_metrics(svtype="REP", end=10500, tiling_min995=2, alt_full=0, alt_conflict=9))
    assert v == "RELIABLE" and "other_allele_reads" in f


def test_rubric_junction_strain_mismatch_and_rescore(tmp_path):
    """3589_C INS_16: 14 this-strain reads through the left junction, none through the right (17 at 0.98-0.995)."""
    m = base_metrics(junction_n=[15, 17], junction_n995=[14, 0], junction_n98=[15, 17], tiling_min995=1, tiling_min98=4, tiling_gaps995=1)
    v, f = au.rubric(m)
    assert v == "UNPROVEN" and "junction_strain_mismatch" in f
    m["contig"], m["id"], m["verdict"], m["flags"] = "c", "x", "CREDIBLE", ""
    au.write_audit_tsv([m], str(tmp_path / "audit.tsv"))
    back = au.load_audit_tsv(str(tmp_path / "audit.tsv"))[0]
    assert back["junction_n995"] == [14, 0] and back["tiling_min98"] == 4 and back["colocated_ins_len"] == []
    au.main(["--rescore", str(tmp_path / "audit.tsv"), "--out", str(tmp_path / "re")])
    rows = au.load_audit_tsv(str(tmp_path / "re" / "audit.rescored.tsv"))
    assert rows[0]["verdict"] == "UNPROVEN"


def test_excised_circle_tails_are_looked_for_at_end_and_pos_plus_one(small_assembly):
    """The circle of a deleted element [POS+1, END] runs from END into POS+1: its reads clip R at END with a tail that
    continues at POS+1, and L at POS+1 with a tail that ends at END. The first version looked at the deletion's own
    junctions (R at POS, L at END+1), where the excised chromosome's reads are; a 1.5 kb element also fell into the
    far-junction class there. A deletion carrier's tail (continuing at END+1) is no circle tail."""
    a = small_assembly
    pos, end = 5000, 6500                                   # a 1.5 kb element of the host, [5001, 6500]
    assert au.circle_junctions("DEL", pos, end) == [("R", end, "R"), ("L", pos + 1, "L")]
    assert au.circle_junctions("INS", pos, pos) == []
    tail_r = a["host"][pos:pos + 1200]                      # clipped at END, continues at the element's start
    assert au.circle_landing(hits(a, tail_r, "R"), tail_r, "R", "host", pos, end)
    tail_l = a["host"][end - 1200:end]                      # clipped at POS + 1, ends at the element's end
    assert au.circle_landing(hits(a, tail_l, "L"), tail_l, "L", "host", pos, end)
    carrier = a["host"][end:end + 1200]                     # the deletion's R tail at POS: continues at END + 1
    assert not au.circle_landing(hits(a, carrier, "R"), carrier, "R", "host", pos, end)


# ---------------------------------------------------------------------------------------------- junction read placement
def mutate(s, every, seed):
    """s with a substitution every `every` bases (a relative at 1 / every divergence)."""
    rng = random.Random(seed)
    b = list(s)
    for i in range(every // 2, len(b), every):
        b[i] = rng.choice([c for c in "ACGT" if c != b[i]])
    return "".join(b)


def test_edits_and_junction_position_on_both_strands():
    """The placement test counts a read's edits at read positions (forward read), whichever strand it aligned on."""
    mappy = pytest.importorskip("mappy")
    T = rand_seq(4000, 41)
    read = list(T[500:2500])
    for p in (300, 1200, 1700):                 # three substitutions at known forward-read positions
        read[p] = "A" if read[p] != "A" else "C"
    read = "".join(read)
    al = mappy.Aligner(seq=T, preset="map-hifi", n_threads=1)
    for q, flip in ((read, False), (au.revcomp(read), True)):
        x = next(h for h in al.map(q, cs=True) if h.is_primary)
        a = dict(strand=x.strand, q_st=x.q_st, q_en=x.q_en, qlen=len(q), r_st=x.r_st, cs=x.cs)
        fwd = (lambda p: len(q) - 1 - p) if flip else (lambda p: p)
        assert au.edits_in(a, 0, len(q)) == 3
        lo, hi = sorted((fwd(1100), fwd(1300)))
        assert au.edits_in(a, lo, hi + 1) == 1                  # only the substitution at 1200
        assert au.query_at(a, 1500) == fwd(1000)                # target 1500 = read base 1000 of the forward read


def test_junction_reads_of_a_contig_carrying_the_junction_are_placed_elsewhere(tmp_path):
    """1230_C DEL_4 (M61): contig O of a relative carries the deletion junction A|B natively. The local remap against
    reference window + haplotype credits O's reads as deletion carriers; the whole-assembly placement gives them to O
    (fewer edits there) and keeps the host carrier, which O explains only with its divergence."""
    pytest.importorskip("mappy")
    A, X, B = rand_seq(6000, 21), rand_seq(3000, 22), rand_seq(6000, 23)
    host = A + X + B
    O = mutate(A[-2500:], 100, 31) + mutate(B[:4000], 100, 32)
    fa = tmp_path / "asm.fa"
    fa.write_text(f">host\n{host}\n>O\n{O}\n")
    r = rec(svtype="DEL", pos=6000, end=9000, alt="<DEL>", contig="host")
    hap = au.build_haps(r, host, {})[0]
    reads = {"host_carrier": A[-2500:] + B[:2500], "relative": O[200:4200], "relative_rc": au.revcomp(O[100:4300])}
    rm = au.remap(hap, host, reads, 1, str(tmp_path))
    assert rm["junctions"][0]["n"] == 3                       # the local remap credits all three
    mp = au.AsmMapper(str(fa), str(tmp_path), threads=1, prefix="junction_reads", cs=True)
    for n in rm["_jaln"]:
        mp.add(n, reads[n])
    mp.run(log=lambda s: None)
    pl = au.junction_placement(rm["_jaln"], {n: mp.get(n) for n in rm["_jaln"]}, "host", (r["pos"] - au.FLANK - 1, r["end"] + au.FLANK))
    assert not pl["host_carrier"]["elsewhere"]
    assert pl["relative"]["elsewhere"] and pl["relative"]["ctg"] == "O"
    assert pl["relative_rc"]["elsewhere"] and pl["relative_rc"]["ctg"] == "O"
    own = au.own_read_counts(rm, {n: p for n, p in pl.items() if p["elsewhere"]})
    assert own["junction_n"] == [1] and own["junction_elsewhere"] == [2] and own["alt_any"] == 1


def test_rubric_decides_on_the_sites_own_junction_reads():
    d = dict(svtype="DEL", end=13000, inslen=0, tiling_points=0, tiling_min995=None, cigar_del=3, junction_reads_tested=13)
    # 1230_C DEL_4: 7 reads explained as well by 39948_L, 6 anchored on one side only by the element copy: none of its own
    v, f = au.rubric(base_metrics(junction_n=[0], junction_n995=[0], junction_n98=[0], junction_elsewhere=[7], junction_unanchored=[6],
                                  alt_any=0, **d))
    assert v == "UNPROVEN" and "no_read_L" in f and "junction_reads_elsewhere_L" in f and "junction_reads_unanchored_L" in f
    # 1791_L INS_4 L junction: 20 reads of a relative carrying the same junction, 18 of this strain's: the 18 decide
    v, f = au.rubric(base_metrics(junction_n=[18, 6], junction_n995=[18, 6], junction_n98=[18, 6], junction_elsewhere=[20, 0],
                                  junction_reads_tested=44))
    assert v == "RELIABLE" and "junction_reads_elsewhere_L" in f
    v, f = au.rubric(base_metrics(junction_n=[8], junction_n995=[8], junction_n98=[8], **dict(d, junction_reads_tested=None)))
    assert v == "RELIABLE" and "junction_placement_untested" in f


def test_a_side_anchored_only_by_a_repeat_copy_does_not_place_the_junction(tmp_path):
    """M61 in the audit. Host U1 Y E X U2, E an element with copies on other contigs. (a) DEL of X (haplotype [U1 Y E]
    [U2]): a read of a third haplotype [V][E][U2] crosses E|U2 but its left block is E alone, clipped where the
    haplotype continues with Y; the relative contig O carrying E|U2 has SNPs in U2, so the placement test keeps the
    read, and the anchor test removes it. (b) DEL of Y (haplotype [U1][E X U2]): a read [U1][first 400 bp of E] ends
    inside E, which is an insertion of E after U1 as much as this deletion: removed; a read reaching X stays. The host
    carriers stay in both."""
    pytest.importorskip("mappy")
    U1, Y, E, X, U2, V = (rand_seq(n, s) for n, s in ((6000, 51), (2000, 59), (1200, 52), (3000, 53), (6000, 54), (3000, 55)))
    host = U1 + Y + E + X + U2
    O = V[:1000] + E + mutate(U2[:3000], 700, 56)                 # a relative: E|U2 natively, U2 with SNPs
    C = rand_seq(2000, 57) + E + rand_seq(2000, 58)               # one more copy of E
    fa = tmp_path / "asm.fa"
    fa.write_text(f">host\n{host}\n>O\n{O}\n>C\n{C}\n")
    mp = au.AsmMapper(str(fa), str(tmp_path), threads=1, prefix="junction_reads", cs=True)

    def audit(pos, end, reads):
        r = rec(svtype="DEL", pos=pos, end=end, alt="<DEL>", contig="host")
        rm = au.remap(au.build_haps(r, host, {})[0], host, reads, 1, str(tmp_path))
        blocks = au.junction_blocks(rm["_jaln"], reads, None)
        for n in rm["_jaln"]:
            mp.add(n, reads[n])
        for b in blocks:
            mp.add(b["query"], b["seq"])
        mp.run(log=lambda s: None)
        own = (pos - au.FLANK - 1, end + au.FLANK)
        pl = au.junction_placement(rm["_jaln"], {n: mp.get(n) for n in rm["_jaln"]}, "host", own)
        return rm, pl, au.unanchored_reads(blocks, {b["query"]: mp.get(b["query"]) for b in blocks}, "host", own)

    e0 = len(U1) + len(Y)                                          # E starts after base e0
    rm, pl, un = audit(e0 + len(E), e0 + len(E) + len(X), {"third": V[-1500:] + E + U2[:2000], "host_carrier": Y[-2000:] + E + U2[:2000]})
    assert set(rm["_jaln"]) == {"third", "host_carrier"}
    assert not pl["third"]["elsewhere"] and not pl["host_carrier"]["elsewhere"]
    assert set(un) == {"third"} and un["third"]["side"] == "L"
    cnt = au.own_read_counts(rm, {}, un)
    assert cnt["junction_n"] == [1] and cnt["junction_unanchored"] == [1] and cnt["junction_elsewhere"] == [0]
    rm, pl, un = audit(len(U1), e0, {"ends_in_E": U1[-2000:] + E[:400], "reaches_X": U1[-2000:] + E + X[:600]})
    assert set(rm["_jaln"]) == {"ends_in_E", "reaches_X"}
    assert set(un) == {"ends_in_E"} and un["ends_in_E"]["side"] == "R"


def test_rescore_of_a_table_written_before_the_placement_test(tmp_path):
    """Tables older than the placement test lack its four columns: rescored as not tested, verdicts unchanged."""
    m = base_metrics()
    m["contig"], m["id"] = "c", "x"
    m["verdict"], _ = au.rubric(m)
    old_cols = [c for c in au.COLUMNS if c not in ("junction_elsewhere", "junction_unanchored", "junction_elsewhere_where", "junction_reads_tested")]
    with open(tmp_path / "audit.tsv", "w") as fh:
        fh.write("\t".join(old_cols) + "\n")
        fh.write("\t".join("" if m.get(c) is None else (",".join(map(str, m[c])) if isinstance(m[c], list) else str(m[c])) for c in old_cols) + "\n")
    back = au.load_audit_tsv(str(tmp_path / "audit.tsv"))[0]
    assert back["junction_elsewhere"] == [] and back["junction_unanchored"] == [] and back["junction_reads_tested"] is None
    v, f = au.rubric(back)
    assert v == m["verdict"] == "RELIABLE" and "junction_placement_untested" in f


def test_block_queries_of_two_records_sharing_a_read_are_apart():
    """1230_C DEL_1 and DEL_4 share their carrier reads, both through junction 0: without the record id in the query
    name one record's block overwrote the other's in the batched mapping and each was judged on the wrong block."""
    a = dict(strand=1, q_st=0, q_en=3000, qlen=3000, r_st=1000, r_en=4000, cs=":3000", j=2500)
    jaln, reads = {"r1": {0: a}}, {"r1": rand_seq(3000, 61)}
    b1 = au.junction_blocks(jaln, reads, None, tag="c|finddel_DEL_1")
    b4 = au.junction_blocks(jaln, reads, None, tag="c|finddel_DEL_4")
    assert [b["side"] for b in b1] == ["L", "R"] and (b1[0]["qa"], b1[0]["qb"], b1[1]["qa"], b1[1]["qb"]) == (0, 1500, 1500, 3000)
    assert not {b["query"] for b in b1} & {b["query"] for b in b4}


def test_own_counts_use_the_unrounded_identities():
    # 43_L DEL_3 / 233_L INS_1: a read at 0.99496 is written 0.995 in the JSON and must not count at >= 0.995
    per_j = [{"a": 0.99496, "b": 0.9991, "c": 0.9990}]
    rm = dict(_per_j=per_j, junctions=[dict(reads={n: round(v, 4) for n, v in per_j[0].items()})],
              _sets=dict(full=[]), _strand={}, ref_span=0)
    cnt = au.own_read_counts(rm, {"c": dict(junctions=[0], strict=False)})
    assert cnt["junction_n"] == [2] and cnt["junction_n995"] == [1] and cnt["junction_elsewhere"] == [1]


def test_a_read_is_removed_at_the_junction_another_locus_explains():
    # 2678_C INS_25_a1: reads through the whole insertion whose right-flank block another locus holds as well (a tie)
    # still place the left junction; a read another locus explains with fewer edits is that locus's molecule
    per_j = [{"tie": 0.999, "better": 0.999, "own": 0.999}, {"tie": 0.999, "better": 0.999, "own": 0.999}]
    rm = dict(_per_j=per_j, _sets=dict(full=["tie", "better", "own"]), _strand={}, ref_span=0)
    un = {"tie": dict(junctions=[1], strict=False), "better": dict(junctions=[1], strict=True)}
    cnt = au.own_read_counts(rm, {}, un)
    assert cnt["junction_n"] == [2, 1] and cnt["junction_unanchored"] == [1, 2] and cnt["alt_full"] == 1
    cnt = au.own_read_counts(rm, {"tie": dict(junctions=[0], strict=False)}, {})
    assert cnt["junction_n"] == [2, 3] and cnt["junction_elsewhere"] == [1, 0]


# ---------------------------------------------------------------------------------------------- essential genes
CODON = dict(A="GCG", R="CGT", N="AAC", D="GAT", C="TGC", Q="CAG", E="GAA", G="GGC", H="CAT", I="ATT", L="CTG", K="AAA", M="ATG",
             F="TTT", P="CCG", S="AGC", T="ACC", W="TGG", Y="TAT", V="GTG")


def marker_hmm(acc):
    pytest.importorskip("pyrodigal")
    plan7 = pytest.importorskip("pyhmmer.plan7")
    if not os.path.exists(au.MARKER_HMMS[0]):
        pytest.skip("GTDB-Tk marker HMMs not on this machine")
    with plan7.HMMFile(au.MARKER_HMMS[0]) as fh:
        return [h for h in fh if h.accession == acc]


def test_scan_markers_finds_an_essential_gene_on_either_strand():
    """uL2 (TIGR01171) as the model's consensus, back-translated into an ORF inside random DNA: one essential marker at
    the ORF's 1-based coordinates, on the forward and on the reverse strand."""
    hmms = marker_hmm("TIGR01171")
    prot = "M" + hmms[0].consensus.upper().lstrip("M")
    orf = "".join(CODON.get(a, "GCG") for a in prot) + "TAA"
    # an in-frame stop and an RBS just upstream on each strand, so the gene caller cannot extend the ORF into the flank
    left, right = rand_seq(2991, 11) + "TAAGGAGGA", "TCCTCCTTA" + rand_seq(2991, 12)
    for seq, strand in ((left + orf + right, 1), (left + au.revcomp(orf) + right, -1)):
        mk = au.scan_markers(seq, hmms)
        assert [(x.acc, x.name, x.tier, x.start, x.end, x.strand) for x in mk] == [("TIGR01171", "uL2", "essential", 3001, 3000 + len(orf), strand)]
    assert au.scan_markers(left + right, hmms) == []


def M(acc, name, start, end, tier="essential"):
    return au.Marker(acc, name, tier, start, end, 1, 100.0)


def test_essential_status_lost_rescued_and_cut():
    """3722_L DEL_9's pattern: EF-1A and uS10 only inside the interval are unrescued; argS with a second copy on the host
    is rescued; a core marker is listed apart; a gene cut by a breakpoint is listed, not judged; a REP insert carrying the
    same marker rescues it."""
    host = [M("TIGR00483", "EF-1A", 1000, 2200), M("TIGR01046", "uS10", 2300, 2600), M("TIGR00456", "argS", 5000, 6800),
            M("TIGR00456", "argS", 20000, 21800), M("TIGR02012", "recA", 3000, 4000, tier="core"), M("TIGR00959", "ffh", 9900, 11000)]
    st = au.essential_status(host, 900, 10000)
    assert [x.name for x in st["essential"]] == ["EF-1A", "uS10", "argS"]
    assert [x.name for x in st["unrescued"]] == ["EF-1A", "uS10"]
    assert [x.name for x in st["rescued"]] == ["argS"] and st["rescued_by"] == ["host 20000-21800"]
    assert [x.name for x in st["core"]] == ["recA"] and [x.name for x in st["cut"]] == ["ffh"]
    st = au.essential_status(host, 900, 10000, insert_markers=[M("TIGR00483", "EF-1A", 10, 1210)])
    assert [x.name for x in st["unrescued"]] == ["uS10"] and "insert" in st["rescued_by"]
    # POS is the base before the deletion: a gene starting at POS is not inside
    assert au.essential_status([M("TIGR01046", "uS10", 900, 1200)], 900, 5000)["cut"] and not au.essential_status([M("TIGR01046", "uS10", 901, 1200)], 900, 5000)["cut"]
    assert au.fmt_markers([]) is None and au.fmt_markers(st["unrescued"]) == "uS10@2300-2600"


def test_rubric_essential_genes():
    d = dict(svtype="DEL", end=13000, inslen=0, tiling_points=0, tiling_min995=None, cigar_del=12)
    v, f = au.rubric(base_metrics(ess_interval="EF-1A@1000-2200;uS10@2300-2600", ess_unrescued=2, ess_lost=2, **d))
    assert v == "FALSE" and "essential_genes_deleted" in f
    v, f = au.rubric(base_metrics(ess_interval="EF-1A@1000-2200", ess_unrescued=1, ess_lost=0, ess_elsewhere="EF-1A@1000-2200(1 copies: x)", **d))
    assert v == "UNPROVEN" and "essential_genes_deleted_copy_elsewhere" in f
    v, f = au.rubric(base_metrics(ess_unrescued=2, ess_lost=1, **d))
    assert v == "FALSE" and "essential_genes_deleted" in f and "essential_genes_deleted_copy_elsewhere" in f
    v, f = au.rubric(base_metrics(ess_unrescued=1, ess_lost=None, **d))                 # --no-assembly: elsewhere not tested
    assert v == "UNPROVEN" and "essential_genes_deleted_elsewhere_untested" in f
    v, f = au.rubric(base_metrics(ess_interval="argS@5000-6800", ess_rescued="argS@5000-6800(host 20000-21800)", **d))
    assert v == "RELIABLE" and not [x for x in f if x.startswith("essential")]
    # an INS: the genes are named, the verdict is the reads'
    v, f = au.rubric(base_metrics(ess_insert="EF-1A@10-1210"))
    assert v == "RELIABLE" and "essential_genes_in_insert" in f
    v, f = au.rubric(base_metrics(genes_tested=None, **d))
    assert v == "RELIABLE" and "essential_genes_untested" in f


def test_rescore_of_a_table_written_before_the_gene_test(tmp_path):
    """Tables older than the gene test lack its columns: rescored as not tested, verdicts unchanged; a table with the
    columns keeps them through the round trip."""
    gene_cols = ("genes_tested", "ess_interval", "ess_cut", "ess_rescued", "ess_unrescued", "ess_lost", "ess_elsewhere", "core_interval",
                 "ess_insert", "core_insert")
    d = dict(svtype="DEL", end=13000, inslen=0, tiling_points=0, tiling_min995=None, cigar_del=12, contig="c", id="x")
    for cols, kw, want, flag in ((tuple(c for c in au.COLUMNS if c not in gene_cols), {}, "RELIABLE", "essential_genes_untested"),
                                 (tuple(au.COLUMNS), dict(ess_interval="EF-1A@1000-2200", ess_unrescued=1, ess_lost=1), "FALSE", "essential_genes_deleted")):
        m = base_metrics(**d, **kw)
        with open(tmp_path / "audit.tsv", "w") as fh:
            fh.write("\t".join(cols) + "\n")
            fh.write("\t".join("" if m.get(c) is None else (",".join(map(str, m[c])) if isinstance(m[c], list) else str(m[c])) for c in cols) + "\n")
        back = au.load_audit_tsv(str(tmp_path / "audit.tsv"))[0]
        v, f = au.rubric(back)
        assert v == want and flag in f, (v, f)



def test_aln_identity_without_nm_is_none_not_one():
    """No NM tag + M-form CIGAR must be None (untested), never a silent 1.0; an =/X CIGAR derives NM."""
    import pysam
    h = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [{"SN": "c1", "LN": 100000}]})

    def aln(cigar, nm=None):
        a = pysam.AlignedSegment(h)
        a.query_name = "r"; a.reference_id = 0; a.reference_start = 1000; a.mapping_quality = 60
        a.cigarstring = cigar
        a.query_sequence = "A" * sum(n for op, n in a.cigartuples if op in (0, 1, 4, 7, 8))
        if nm is not None:
            a.set_tag("NM", nm)
        return a

    assert au.aln_identity(aln("1000M")) is None
    assert au.aln_identity(aln("1000M", nm=10)) == au.aln_identity(aln("990=10X"))
    assert au.aln_identity(aln("500=2X498=")) == 1 - 2 / 1000


def test_pool_reads_filters_names_through_the_index_and_checks_samtools(tmp_path):
    """`samtools faidx -r` aborts at the first name the pool index lacks (~0.5 % of a BAM's read names are not in
    pool.fa, hifiasm's input filter) and the old `pool_reads` checked neither the index nor the return code, so a
    missing name silently truncated the read set (2026-09-28). Now the names are filtered through the .fai, the
    absent ones are returned for the log, and a samtools failure raises."""
    import subprocess
    pool = tmp_path / "pool.fa"
    pool.write_text(">r1\nACGTACGTAC\n>r2\nGGGGCCCCAA\n")
    subprocess.run(["samtools", "faidx", str(pool)], check=True)
    got, absent = au.pool_reads(str(pool), {"r2", "nope"}, str(tmp_path))
    assert got == {"r2": "GGGGCCCCAA"} and absent == ["nope"]
    got, absent = au.pool_reads(str(pool), {"nope"}, str(tmp_path))
    assert got == {} and absent == ["nope"]          # nothing to fetch: samtools is not even called
    assert au.pool_reads(str(pool), set(), str(tmp_path)) == ({}, [])
    with pytest.raises(FileNotFoundError):
        au.pool_reads(str(tmp_path / "unindexed.fa"), {"r1"}, str(tmp_path))


def test_build_haps_of_a_linked_record_is_the_compound_haplotype():
    """M78: a record carrying INFO HAP is tested on the haplotype of EVERY member of its group (258_L DEL_15: the
    single-operation haplotype is carried by no read, the four-deletion one by both carriers). The record's own
    junction indices are the ones reported; the siblings' operations sit in the sequence around them."""
    R = rand_seq(40000, 11)
    own = rec(svtype="DEL", pos=20000, end=20170, alt="<DEL>", svlen=-170, info={"HAP": "H1"})
    sib = rec(svtype="DEL", pos=22500, end=22668, alt="<DEL>", svlen=-168, info={"HAP": "H1"})
    sib2 = rec(svtype="INS", pos=18000, end=18000, alt=R[17999] + "ACGT" * 50, inslen=200, info={"HAP": "H1"})
    F = au.FLANK
    h = au.build_haps(own, R, {}, siblings=[sib, sib2])[0]
    assert h["name"].endswith(".hap") and h["kind"] == "two_sided"
    exp = R[18000 - F:18000] + "ACGT" * 50 + R[18000:20000] + R[20170:22500] + R[22668:22668 + F]
    assert h["seq"] == exp
    assert h["junctions"] == [F + 200 + 2000] and h["ref_junctions"] == [20000, 20170]
    # without siblings the single-operation haplotype as before
    h0 = au.build_haps(own, R, {})[0]
    assert h0["seq"] == R[20000 - F:20000] + R[20170:20170 + F] and h0["junctions"] == [F]
    # a sibling without a complete sequence (LOWER_BOUND) refuses the compound: the single form stays
    lb = rec(svtype="INS", pos=22500, end=22500, alt="<INS>", lower_bound=True, info={"HAP": "H1"})
    assert au.build_haps(own, R, {}, siblings=[lb])[0]["seq"] == h0["seq"]
