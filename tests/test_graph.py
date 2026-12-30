"""The read-threaded junction graph (finddel/graph.py, 2026-10-05): every record of a site is a walk, every read a
path, the records that stand are the smallest set of walks explaining every read. Fixtures follow
a random reference, donor haplotypes by string slicing, reads as substrings with a few
substitutions, minimap2 map-hifi -Y --MD."""
import itertools
import random
import subprocess

import numpy as np
import pandas as pd
import pysam
import pytest

from finddel.graph import COLUMNS, DUPLICATE, UNSUPPORTED, decide_table, evaluate_choice, select
from finddel.vcf_out import _seq_id


def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _err(seq, rng, n=4):
    s = list(seq)
    for _ in range(n):
        i = rng.randrange(len(s))
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def _mapped(d, ref, reads: dict):
    (d / "ref.fa").write_text(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(str(d / "ref.fa"))
    (d / "reads.fa").write_text("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", str(d / "ref.fa"), str(d / "reads.fa")], capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", str(d / "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(str(d / "reads.bam"))
    return str(d / "ref.fa"), str(d / "reads.bam")


def _row(**kw):
    base = dict(contig="c1", type="DEL", start=0, end=0, size=0, ins_size=0, support=2, support_l=1, support_r=1,
                reads="", id_median=0.999, id_min=0.995, refine_status="unique", refine_note="", refine_tail="", alt_seq="",
                edge=0)
    base.update(kw)
    return base


def _reads_of(hap, around, rng, n, prefix, length=8000):
    out = {}
    for k in range(n):
        st = around - 1500 - rng.randrange(length - 3000)
        st = max(st, 0)
        out[f"{prefix}{k}"] = _err(hap[st:st + length], rng)
    return out


def _chosen(out):
    """The walks the solver chose for the component, as labels (graph_note's `chosen=` field, the note's last field)."""
    notes = {n.split(" chosen=")[1] for n in out.graph_note if " chosen=" in n}
    assert len(notes) == 1, notes
    return sorted(notes.pop().split("|"))


def _run(df, ref_fa, bam, ins_fastas=None, min_support=2):
    out = decide_table(df, ref_fa, bam, ins_fastas=ins_fastas, min_support=min_support, threads=1, reach=8000)
    assert all(c in out.columns for c in COLUMNS)
    return out


def test_a_true_deletion_is_the_chosen_walk_and_the_reference_reads_cross_it(tmp_path):
    rng = random.Random(1)
    ref = _rand(60000, rng)
    donor = ref[:30000] + ref[30300:]
    reads = _reads_of(donor, 30000, rng, 6, "car")
    reads.update(_reads_of(ref, 30150, rng, 6, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    df = pd.DataFrame([_row(type="DEL", start=30001, end=30300, size=300, support=6, reads=",".join(k for k in reads if k.startswith("car")))])
    out = _run(df, ref_fa, bam)
    r = out.iloc[0]
    assert r.graph_status == "selected" and r.graph_support == 6 and r.graph_ref == 6
    assert abs(float(r.graph_af) - 0.5) < 1e-6 and "solver=exact" in r.graph_note


def test_a_satellite_clip_of_a_called_deletion_is_not_a_walk_of_its_own(tmp_path):
    """explained_one_sided's case: the one-sided row's reads are the deletion's carriers; they fit the deletion's
    walk with the whole read, the clip walk with a sub-read, and the smallest set of walks is the deletion alone."""
    rng = random.Random(2)
    ref = _rand(60000, rng)
    donor = ref[:30000] + ref[32000:]                               # 2 kb deleted
    reads = _reads_of(donor, 30000, rng, 6, "car")
    reads.update(_reads_of(ref, 30500, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    car = ",".join(k for k in reads if k.startswith("car"))
    df = pd.DataFrame([_row(type="DEL", start=30001, end=32000, size=2000, support=6, reads=car),
                       _row(type="CLIP_R_ONLY", start=30000, end=30000, support=3, reads=car, refine_tail=donor[30000:30900])])
    out = _run(df, ref_fa, bam)
    assert out.iloc[0].graph_status == "selected" and out.iloc[0].graph_support == 6
    assert out.iloc[1].graph_status in ("unsupported", "duplicate") and out.iloc[1].refine_status in (UNSUPPORTED, DUPLICATE)


def test_two_alleles_at_one_site_are_both_chosen(tmp_path):
    rng = random.Random(3)
    ref = _rand(60000, rng)
    ins1, ins2 = _rand(400, rng), _rand(700, rng)
    d1 = ref[:30000] + ins1 + ref[30000:]
    d2 = ref[:30000] + ins2 + ref[30000:]
    reads = _reads_of(d1, 30000, rng, 5, "a1")
    reads.update(_reads_of(d2, 30000, rng, 5, "a2"))
    reads.update(_reads_of(ref, 30000, rng, 3, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:30000-30000 INS allele 1\n{ins1}\n>c1:30000-30000 INS allele 2\n{ins2}\n")
    df = pd.DataFrame([_row(type="INS", start=30000, end=30000, size=400, ins_size=400, support=5, alt_seq=_seq_id(ins1),
                            reads=",".join(k for k in reads if k.startswith("a1"))),
                       _row(type="INS", start=30000, end=30000, size=700, ins_size=700, support=5, alt_seq=_seq_id(ins2),
                            reads=",".join(k for k in reads if k.startswith("a2")))])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert list(out.graph_status) == ["selected", "selected"]
    assert out.iloc[0].graph_support == 5 and out.iloc[1].graph_support == 5
    assert out.iloc[0].graph_ref == 3 and out.iloc[1].graph_ref == 3


def test_two_rows_of_one_event_collapse_into_one_walk(tmp_path):
    """M66's duplicates: identical walks are one candidate; the second row is a duplicate of the first."""
    rng = random.Random(4)
    ref = _rand(60000, rng)
    donor = ref[:30000] + ref[30300:]
    reads = _reads_of(donor, 30000, rng, 6, "car")
    reads.update(_reads_of(ref, 30150, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    car = ",".join(k for k in reads if k.startswith("car"))
    df = pd.DataFrame([_row(type="DEL", start=30001, end=30300, size=300, support=6, reads=car),
                       _row(type="DEL", start=30001, end=30300, size=300, support=6, reads=car)])
    out = _run(df, ref_fa, bam)
    assert sorted(out.graph_status) == ["duplicate", "selected"]
    assert sorted(out.refine_status) == [DUPLICATE, "unique"]


def test_a_compound_haplotype_is_one_walk_and_a_member_with_its_own_clean_carriers_stands_too(tmp_path):
    """M78's geometry (258_L): two deletions A and B carried together by the reads of a relative haplotype, B also
    carried alone by clean reads. The graph chooses the compound walk (holding A and B) AND B's own walk; A stands
    through the compound (HAP group), B through its own reads."""
    rng = random.Random(5)
    ref = _rand(80000, rng)
    hapAB = ref[:30000] + ref[30200:33000] + ref[33300:]             # A = 30001-30200, B = 33001-33300
    hapB = ref[:33000] + ref[33300:]
    reads = _reads_of(hapAB, 31500, rng, 3, "ab", length=9000)
    reads.update(_reads_of(hapB, 33000, rng, 6, "b"))
    reads.update(_reads_of(ref, 31500, rng, 4, "ref", length=9000))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    ab = ",".join(k for k in reads if k.startswith("ab"))
    b = ",".join(k for k in reads if k.startswith("b"))
    df = pd.DataFrame([_row(type="DEL", start=30001, end=30200, size=200, support=3, reads=ab),
                       _row(type="DEL", start=33001, end=33300, size=300, support=9, reads=ab + "," + b)])
    out = _run(df, ref_fa, bam)
    assert list(out.graph_status) == ["selected", "selected"]
    assert out.iloc[0].graph_hap == "row0+row1" and out.iloc[0].graph_group == "G1"
    assert out.iloc[0].graph_support == 3
    assert out.iloc[1].graph_hap == "row1" and out.iloc[1].graph_support >= 6
    assert list(out.hap_group) == ["H1", "H1"] and "hap_members" not in out.columns     # membership = the shared label (M169)


def test_a_deletion_to_a_block_copy_loses_to_the_insertion_of_the_block(tmp_path):
    """M72's geometry (4_C DEL_188): the reads carry [flank][IS][flank after X]; one reading is the insertion of
    the IS at X, the other a deletion from X to the IS copy elsewhere on the contig. The reads that return to X + 1
    fit only the insertion walk; the reads ending inside the IS fit both and decide nothing."""
    rng = random.Random(6)
    ref = _rand(70000, rng)
    is_seq = _rand(1500, rng)
    ref = ref[:50000] + is_seq + ref[50000:]                        # the IS copy at 50001-51500 (1-based)
    X = 20000
    donor = ref[:X] + is_seq + ref[X:]                              # the same IS inserted after base X
    reads = _reads_of(donor, X + 750, rng, 8, "car", length=6000)
    reads.update(_reads_of(ref, X, rng, 4, "ref", length=6000))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:{X}-{X} INS\n{is_seq}\n")
    car = ",".join(k for k in reads if k.startswith("car"))
    df = pd.DataFrame([_row(type="INS", start=X, end=X, size=1500, ins_size=1500, support=8, alt_seq=_seq_id(is_seq), reads=car),
                       _row(type="DEL", start=X + 1, end=50000, size=50000 - X, support=3, reads=car)])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert out.iloc[0].graph_status == "selected" and out.iloc[0].graph_support >= 2
    assert out.iloc[1].graph_status == "unsupported" and out.iloc[1].refine_status == UNSUPPORTED


def test_the_selection_is_the_exact_optimum_of_its_objective():
    """select() against exhaustive enumeration on random small instances; candidates have one or two required
    junctions, and a walk's support is the minimum over them (a read crossing both counts for both)."""
    rng = np.random.default_rng(7)
    for trial in range(60):
        R, C = int(rng.integers(6, 16)), int(rng.integers(2, 6))
        fits = rng.random((R, C)) < 0.6
        fits[:, 0] |= rng.random(R) < 0.5
        E = np.where(fits, rng.integers(3000, 8000, (R, C)).astype(float), 0.0)
        D = np.where(fits, rng.integers(0, 30, (R, C)).astype(float), np.inf)
        XJ = [np.zeros((R, 0), dtype=bool)]
        for c in range(1, C):
            nj = int(rng.integers(1, 3))
            XJ.append((rng.random((R, nj)) < 0.7) & fits[:, c][:, None])
        weights = np.array([0.0] + [1.0 + 0.001 * int(rng.integers(1, 3)) for _ in range(C - 1)])
        ms = int(rng.integers(1, 3))
        chosen, support, proven = select(E, D, XJ, weights, ms)
        assert proven
        best = None
        for k in range(C):
            for comb in itertools.combinations(range(1, C), k):
                S = [0] + list(comb)
                cost, feas, _ = evaluate_choice(S, E, D, XJ, weights, ms)
                if feas and (best is None or cost < best - 1e-12):
                    best = cost
        got = evaluate_choice(chosen, E, D, XJ, weights, ms)
        assert got[1] and abs(got[0] - best) < 1e-9, (trial, chosen, got, best)
        assert all(support[c] >= ms for c in chosen if c != 0)


def test_candidates_sharing_no_read_are_searched_as_independent_groups():
    """Twelve candidates whose fit sets are pairwise disjoint (rows a read's reach chains but no read connects):
    one tree over 2^12 subsets exhausts a budget of 20 nodes, twelve trees of one candidate do not, and the
    answer is the exact optimum (every candidate has its two own reads: all chosen)."""
    from finddel.graph import _interaction_groups
    C = 13
    R = 2 * (C - 1)
    fits = np.zeros((R, C), dtype=bool)
    for c in range(1, C):
        fits[2 * (c - 1):2 * c, c] = True
    E = np.where(fits, 5000.0, 0.0)
    D = np.where(fits, 2.0, np.inf)
    XJ = [np.zeros((R, 0), dtype=bool)] + [fits[:, c][:, None] for c in range(1, C)]
    weights = np.array([0.0] + [1.0] * (C - 1))
    masks = [int.from_bytes(np.packbits(fits[:, c]).tobytes(), "big") for c in range(C)]
    assert sorted(_interaction_groups(masks, list(range(1, C)))) == [[c] for c in range(1, C)]
    chosen, support, proven = select(E, D, XJ, weights, 2, node_budget=20)
    assert proven and chosen == list(range(C)) and all(support[c] == 2 for c in range(1, C))
    import finddel.graph as G
    one_group = G._interaction_groups
    G._interaction_groups = lambda masks, live: [list(live)]          # the joint tree, as before the decomposition
    try:
        chosen_j, _, proven_j = select(E, D, XJ, weights, 2, node_budget=20)
    finally:
        G._interaction_groups = one_group
    assert chosen_j == chosen and not proven_j
    # two candidates fitting one common read are one group
    fits2 = fits.copy(); fits2[0, 2] = True
    masks2 = [int.from_bytes(np.packbits(fits2[:, c]).tobytes(), "big") for c in range(C)]
    assert [1, 2] in _interaction_groups(masks2, list(range(1, C)))


def test_a_second_event_elsewhere_in_the_read_does_not_break_the_fit(tmp_path):
    """A read carrying the deletion AND another 120 bp deletion 3 kb away (no row names it) still fits the
    deletion's walk: an indel run away from every junction of the walk is another event, not an error."""
    rng = random.Random(8)
    ref = _rand(60000, rng)
    donor = ref[:27000] + ref[27120:30000] + ref[30300:]           # 120 bp at 27001-27120 and 300 bp at 30001-30300
    reads = _reads_of(donor, 29000, rng, 5, "car", length=9000)
    reads.update(_reads_of(ref, 30150, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    df = pd.DataFrame([_row(type="DEL", start=30001, end=30300, size=300, support=5,
                            reads=",".join(k for k in reads if k.startswith("car")))])
    out = _run(df, ref_fa, bam)
    r = out.iloc[0]
    assert r.graph_status == "selected" and r.graph_support == 5 and r.graph_ref == 4


def test_the_reads_own_paths_name_the_compound_walks(tmp_path):
    """Four deletions; two reads carry all four, two reads carry the first three and span the fourth's interval
    without it: two walks, both chosen, each with its own two reads (258_L's 8.7 kb / 4.1 kb carriers)."""
    rng = random.Random(9)
    ref = _rand(80000, rng)
    cuts = [(30001, 30200), (31001, 31150), (32001, 32300), (34001, 34400)]

    def apply(seq, which):
        out, cur = [], 0
        for s, e in which:
            out.append(seq[cur:s - 1]); cur = e
        out.append(seq[cur:])
        return "".join(out)
    hap4, hap3 = apply(ref, cuts), apply(ref, cuts[:3])
    reads = {f"four{k}": _err(hap4[27000:37000], rng) for k in range(2)}
    reads.update({f"three{k}": _err(hap3[27000 + 300 * k:36000 + 300 * k], rng) for k in range(2)})
    reads.update(_reads_of(ref, 32000, rng, 4, "ref", length=9000))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    names4 = ",".join(k for k in reads if k.startswith("four")); names3 = ",".join(k for k in reads if k.startswith("three"))
    rows = [_row(type="DEL", start=s, end=e, size=e - s + 1, support=4, reads=names4 + "," + names3) for s, e in cuts[:3]]
    rows.append(_row(type="DEL", start=cuts[3][0], end=cuts[3][1], size=400, support=2, reads=names4))
    out = _run(pd.DataFrame(rows), ref_fa, bam)
    assert list(out.graph_status) == ["selected"] * 4
    chosen = out.iloc[0].graph_note.split("chosen=")[1].split("|")
    assert "row0+row1+row2+row3" in chosen and "row0+row1+row2" in chosen, chosen
    assert int(out.iloc[3].graph_support) == 2 and int(out.iloc[0].graph_support) == 4


def test_the_read_cap_is_per_junction_not_per_component(tmp_path):
    """hostblock s1: a cut component of 32 rows and 43 junctions held 4,000 reads, and a cap on the COMPONENT kept
    one read in eight at every junction, so a 16-read deletion had one carrier left and no walk. Every junction
    keeps its own reads up to the cap."""
    from finddel.graph import fetch_reads
    rng = random.Random(7)
    ref = _rand(80000, rng)
    reads = _reads_of(ref, 20000, rng, 6, "a")
    reads.update(_reads_of(ref, 60000, rng, 6, "b"))
    _, bam = _mapped(tmp_path, ref, reads)
    with pysam.AlignmentFile(bam) as fh:
        got = fetch_reads(fh, "c1", [20000, 60000], len(ref), cap=8)
        assert len(got) == 12                      # 6 + 6, each junction below the cap
        few = fetch_reads(fh, "c1", [20000, 60000], len(ref), cap=4)
        assert sum(n.startswith("a") for n in few) == 4 and sum(n.startswith("b") for n in few) == 4


def test_a_wide_component_is_cut_until_every_piece_holds_at_most_max_rows():
    """hostblock s2 / s3: the first cut made (n - 1) // max_rows cuts at the widest gaps of the whole component and
    left pieces of 49 and 59 rows, whose selection ran for hours; every piece now holds <= max_rows rows."""
    from finddel.graph import components
    rows = [_row(type="DEL", start=1000 + 700 * k, end=1300 + 700 * k, size=300) for k in range(70)]
    df = pd.DataFrame(rows)
    comps = components(df, list(df.index), reach=8000, max_rows=30)
    assert sum(len(c) for c, _ in comps) == 70
    assert all(len(c) <= 30 for c, _ in comps) and all(cut for _, cut in comps)


def test_two_rows_a_read_could_span_are_a_compound_walk_without_a_shared_read(tmp_path):
    """near s3 278280: the carriers of INS 1030 + DEL 1029 (an IS moved by 59 bp) were written D58 + I58 by the
    aligner, in neither row's read list; the compound walk must be proposed from the geometry alone."""
    from finddel.graph import build_candidates, _ins_resolver
    rng = random.Random(11)
    ref = _rand(60000, rng)
    reads = _reads_of(ref, 30000, rng, 4, "ref")
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    df = pd.DataFrame([_row(type="DEL", start=30001, end=30300, size=300, support=3, reads="a1,a2,a3"),
                       _row(type="DEL", start=32001, end=32200, size=200, support=3, reads="b1,b2,b3")])
    with pysam.FastaFile(ref_fa) as fa, pysam.AlignmentFile(bam) as fh:
        cands, untested, _ = build_candidates(df, [0, 1], fa, "c1", len(ref), 8200, _ins_resolver(df, None), lambda i: {}, 2, bam=fh)
    assert not untested
    assert any(c.rows == (0, 1) for c in cands), [c.label for c in cands]


# ------------------------------------------------------------------- the cases refine.explained_one_sided used to decide
# (its tests moved here when the junction graph became the only decision, 2026-10-05): a one-sided row whose reads a
# chosen walk explains end to end is no walk of its own; a row whose reads fit the plain reference better is not
# supported; a clip of a compound haplotype goes to the compound walk; a real second allele stands; the two
# operations of one haplotype stand through their compound walk; an INV_JUNCTION row (not a record) is no walk.


def _inversion_fixture(tmp_path, rng=None):
    """Reference 60 kb; donor A carries an inversion 20001-28000, donor B a 2 kb novel insertion at 45000, donor D a
    300 bp deletion at 52001-52300; reference reads cover 30-38 kb; four reads of each. The insertion's reads end
    inside the insert, so they are CLIPPED at 45000 (a read spanning a 2 kb insert is a CIGAR insertion and makes
    no clip row)."""
    rng = rng or random.Random(77)
    ref = _rand(60000, rng)
    inv = ref[:20000] + ref[20000:28000].translate(str.maketrans("ACGT", "TGCA"))[::-1] + ref[28000:]
    novel = _rand(2000, rng)
    ins = ref[:45000] + novel + ref[45000:]
    dele = ref[:52000] + ref[52300:]
    reads = {}
    for k in range(4):
        reads[f"iv{k}"] = _err(inv[15000 - 200 * k:32000 + 200 * k], rng)
        reads[f"in{k}"] = _err(ins[40000 - 200 * k:46500 + 100 * k], rng)      # ends 1.5 kb inside the novel insert: a clipped read
        reads[f"rf{k}"] = _err(ref[30000 - 200 * k:38000 + 200 * k], rng)
        reads[f"dl{k}"] = _err(dele[48000 - 200 * k:56000 + 200 * k], rng)
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    return ref_fa, bam, inv, novel


def test_a_clip_whose_reads_a_called_inversion_explains_is_no_walk_and_a_novel_clip_stands(tmp_path):
    """Grid v2 seed 3 BND 531588 (explained_one_sided's first case): the inversion's own reads, clipped at its
    right junction, were also a one-sided row. The INV walk explains them whole, the clip walk only up to its
    tail's end, so the clip has no exclusive read. The insertion's clip at 45000 carries novel sequence no other
    walk holds and stands."""
    ref_fa, bam, inv, novel = _inversion_fixture(tmp_path)
    iv = ",".join(f"iv{k}" for k in range(4))
    df = pd.DataFrame([_row(type="INV", start=20001, end=28000, size=8000, support=8, reads=iv),
                       _row(type="CLIP_L_ONLY", start=28001, end=28001, size=1500, support=4, reads=iv, refine_tail=inv[27100:28000]),
                       _row(type="CLIP_R_ONLY", start=45000, end=45000, size=2000, support=4,
                            reads=",".join(f"in{k}" for k in range(4)), refine_tail=novel[:900])])
    out = _run(df, ref_fa, bam)
    assert out.iloc[0].graph_status == "selected" and out.iloc[0].refine_status == "unique", out.iloc[0].graph_note
    assert out.iloc[1].graph_status in ("unsupported", "duplicate") and out.iloc[1].refine_status in (UNSUPPORTED, DUPLICATE), out.iloc[1].graph_note
    assert out.iloc[2].graph_status == "selected", out.iloc[2].graph_note


def test_a_clip_is_not_taken_by_an_inversion_junction_the_vcf_does_not_report(tmp_path):
    """Round 18 (u), M49: an INV_JUNCTION row (not promoted to INV) is no record, so it is no candidate walk and
    cannot take the reads of the clip at the inversion's other junction, that inversion's only VCF trace."""
    ref_fa, bam, inv, novel = _inversion_fixture(tmp_path)
    iv = ",".join(f"iv{k}" for k in range(4))
    df = pd.DataFrame([_row(type="INV_JUNCTION", start=20001, end=28000, size=8000, support=4, reads=iv),
                       _row(type="CLIP_L_ONLY", start=28001, end=28001, size=1500, support=4, reads=iv, refine_tail=inv[27100:28000])])
    out = _run(df, ref_fa, bam)
    assert out.iloc[0].graph_status in ("", "untested"), out.iloc[0].graph_note      # not a candidate
    assert out.iloc[1].graph_status == "selected" and out.iloc[1].refine_status == "unique", out.iloc[1].graph_note


def test_a_deletion_whose_reads_fit_the_plain_reference_is_unsupported_and_a_real_one_stands(tmp_path):
    """explained_one_sided's landing case (round 6 gave a one-sided clip the deletion its tails land on; inside a
    tandem array the landing is the next unit and the "deletion" an alignment slide): the row's reads fit the
    REFERENCE walk better than the deletion walk, so the deletion has no exclusive read. A real 300 bp deletion
    found the same way stands on its carriers."""
    ref_fa, bam, inv, novel = _inversion_fixture(tmp_path)
    df = pd.DataFrame([_row(type="DEL", start=33001, end=33300, size=300, support=4, reads=",".join(f"rf{k}" for k in range(4))),
                       _row(type="DEL", start=52001, end=52300, size=300, support=4, reads=",".join(f"dl{k}" for k in range(4)))])
    out = _run(df, ref_fa, bam)
    assert out.iloc[0].graph_status == "unsupported" and out.iloc[0].refine_status == UNSUPPORTED, out.iloc[0].graph_note
    assert out.iloc[0].graph_ref >= 4
    assert out.iloc[1].graph_status == "selected" and out.iloc[1].graph_support == 4, out.iloc[1].graph_note


def test_a_clip_of_a_compound_haplotype_goes_to_the_compound_walk(tmp_path):
    """M54 (near s2 271533): three reads carry a called deletion AND a called insertion 197 bp past it, one cell's
    haplotype; their clip at the deletion's start was a duplicate BND. The compound walk DEL + INS explains them
    whole; the deletion and the insertion stand on their own clean carriers; the clip is no walk."""
    rng = random.Random(78)
    ref = _rand(60000, rng)
    novel = _rand(1030, rng)
    dele = ref[:50000] + ref[52540:]
    insv = ref[:52737] + novel + ref[52737:]
    comp = ref[:50000] + ref[52540:52737] + novel + ref[52737:]
    reads = {}
    for k in range(3):
        reads[f"cp{k}"] = _err(comp[46000 - 200 * k:54500 + 200 * k], rng)
        reads[f"dl{k}"] = _err(dele[46000 - 200 * k:54500 + 200 * k], rng)
        reads[f"in{k}"] = _err(insv[48500 - 200 * k:57000 + 200 * k], rng)
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:52737-52737 INS size=1030\n{novel}\n")
    df = pd.DataFrame([_row(type="DEL", start=50001, end=52540, size=2540, support=3, reads="dl0,dl1,dl2"),
                       _row(type="INS", start=52737, end=52737, size=1030, ins_size=1030, support=3, reads="in0,in1,in2", alt_seq=_seq_id(novel)),
                       _row(type="CLIP_R_ONLY", start=50000, end=50000, size=1200, support=3, reads="cp0,cp1,cp2", refine_tail=comp[50000:51200])])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert out.iloc[0].graph_status == "selected" and out.iloc[1].graph_status == "selected", list(out.graph_note)
    assert out.iloc[2].graph_status in ("unsupported", "duplicate") and out.iloc[2].refine_status in (UNSUPPORTED, DUPLICATE), out.iloc[2].graph_note
    assert "row0+row1" in out.iloc[2].graph_note or "row0+row1" in str(out.iloc[2].graph_other), out.iloc[2].graph_note


def test_a_real_second_allele_196_bp_from_its_neighbour_stands(tmp_path):
    """Round 22's own-allele floor (2678_C 1094642): a 315 bp allele's two reads also fit the 324 bp allele 196 bp
    away within their error budget; both alleles stand on their own reads."""
    rng = random.Random(79)
    ref = _rand(60000, rng)
    A, B = _rand(315, rng), _rand(324, rng)
    hapA = ref[:30000] + A + ref[30000:]
    hapB = ref[:30196] + B + ref[30196:]
    reads = {f"a{k}": hapA[26000 - 150 * k:34000 + 150 * k] for k in range(2)}
    reads.update({f"b{k}": hapB[26000 - 150 * k:34000 + 150 * k] for k in range(3)})
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:30000-30000 INS size=315\n{A}\n>c1:30196-30196 INS size=324\n{B}\n")
    df = pd.DataFrame([_row(type="INS", start=30000, end=30000, size=315, ins_size=315, support=2, reads="a0,a1", alt_seq=_seq_id(A)),
                       _row(type="INS", start=30196, end=30196, size=324, ins_size=324, support=3, reads="b0,b1,b2", alt_seq=_seq_id(B))])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert list(out.graph_status) == ["selected", "selected"], list(out.graph_note)
    assert out.iloc[0].graph_support == 2 and out.iloc[1].graph_support == 3


def test_two_operations_of_one_haplotype_stand_through_their_compound_walk(tmp_path):
    """M63 (HG002 chr20 class A): one haplotype carries a 60 bp deletion and, 2.9 kb past it, a 150 bp insertion;
    every read carries both. Neither single walk explains a read whole; the compound walk does, and both rows stand
    through it as one HAP group."""
    rng = random.Random(80)
    ref = _rand(60000, rng)
    novel = _rand(150, rng)
    hap = ref[:30000] + ref[30060:33000] + novel + ref[33000:]
    reads = {f"h{k}": hap[26000 - 200 * k:37000 + 200 * k] for k in range(4)}
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:33000-33000 INS size=150\n{novel}\n")
    all_reads = ",".join(reads)
    df = pd.DataFrame([_row(type="DEL", start=30001, end=30060, size=60, support=4, reads=all_reads, id_min=0.98),
                       _row(type="INS", start=33000, end=33000, size=150, ins_size=150, support=4, reads=all_reads, id_min=0.98, alt_seq=_seq_id(novel))])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert list(out.graph_status) == ["selected", "selected"], list(out.graph_note)
    assert list(out.refine_status) == ["unique", "unique"]
    assert out.iloc[0].graph_hap == "row0+row1" and list(out.hap_group) == ["H1", "H1"]


def test_a_gap_inside_the_crossing_window_breaks_the_crossing():
    """A read with a 60 bp deletion placed on the reference does not cross the junction, although edlib writes
    the gap as scattered runs (the SUM of the indel bases decides); 800 bp away the gap is outside the window."""
    import edlib
    from finddel.graph import crosses
    rng = random.Random(7)
    ref = _rand(60000, rng)
    q = ref[29000:30000] + ref[30060:31000]                          # 60 bp missing at 30000
    r = edlib.align(q, ref[28000:32000], mode="HW", task="path")
    t_st, t_en = r["locations"][0][0], r["locations"][0][1] + 1
    assert not crosses(t_st, t_en, r["cigar"], 2000)                 # the junction at window index 2000
    assert crosses(t_st, t_en, r["cigar"], 2800)


def test_a_walk_explains_a_read_only_where_the_read_crosses_one_of_its_own_junctions(tmp_path):
    """circle s3 602892 (the graph as the only decision, 2026-10-05): a 25 kb deletion whose START lies 500 bp
    before the end of a long insertion's junction form, and whose first 900 bp are a copy of the 900 bp after
    END, so its carriers cross START cleanly and clip 900 bp later. On the insertion's form the carriers crossed
    the deletion's mark (not the insertion's), ran off the form's end before their own junction and were
    "explained" with their first kilobases; the deletion's walk became unnecessary and the deletion unsupported.
    A walk explains a read only where the read crosses one of the walk's OWN junctions; the deletion stands."""
    rng = random.Random(81)
    ref = list(_rand(80000, rng))
    X, S, E = 20000, 27700, 52700                                       # INS at X; DEL S..E; F = 8200 in _run
    ref[S:S + 900] = ref[E:E + 900]                                     # partial copy: START is inside a homology
    ref = "".join(ref)
    big = _rand(40000, rng)
    ins_hap = ref[:X] + big + ref[X:]
    del_hap = ref[:S] + ref[E:]
    reads = {}
    for k in range(3):                                                  # clipped reads at both junctions of the INS
        reads[f"ir{k}"] = _err(ins_hap[X - 6000 - 200 * k:X + 2500 + 100 * k], rng)
        reads[f"il{k}"] = _err(ins_hap[X + 40000 - 2500 - 100 * k:X + 40000 + 6000 + 200 * k], rng)
    reads.update(_reads_of(del_hap, S, rng, 6, "car"))
    reads.update(_reads_of(ref, S + 2000, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:{X}-{X} INS size=40000\n{big}\n")
    df = pd.DataFrame([_row(type="INS", start=X, end=X, size=40000, ins_size=40000, support=6, alt_seq=_seq_id(big),
                            reads=",".join(k for k in reads if k[0] == "i")),
                       _row(type="DEL", start=S + 1, end=E, size=E - S, support=6, reads=",".join(k for k in reads if k.startswith("car")))])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert out.iloc[0].graph_status == "selected", out.iloc[0].graph_note
    assert out.iloc[1].graph_status == "selected" and out.iloc[1].graph_support >= 5, out.iloc[1].graph_note


# ----------------------------------------------------------------- evidence per junction (haplotype first, 2026-10-05)
# shuai: "每个 junction 各要自己的证据". A walk stands only where EVERY one of its junctions has >= min_support exclusive
# crossing reads; a walk with reads at one junction only keeps a one-sided walk there (demoted: the row becomes that
# BND with the walk's own tail); an indel run a read carries inside any candidate's event span is this site's
# business and never excluded from a fit; a clipped read that also carries a neighbouring operation fits the
# one-sided walk compounded with that operation.


def test_an_inversion_with_reads_at_one_junction_only_is_demoted_to_a_bnd(tmp_path):
    """hostblock_s1 H8 (INV 538235-1094897, SUPPORT_R=0): the carriers cross the left junction, none the right.
    The INV walk is dead at junction 1; its junction 0 keeps a one-sided walk, and the row is reported as the
    one-sided breakpoint at 20000 with the inverted segment as its tail."""
    rng = random.Random(90)
    ref = _rand(60000, rng)
    seg = ref[20000:28000]
    rc = seg.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    inv = ref[:20000] + rc + ref[28000:]
    reads = {f"iv{k}": _err(inv[15000 - 150 * k:24000 + 100 * k], rng) for k in range(5)}     # end inside the segment
    reads.update(_reads_of(ref, 28000, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    df = pd.DataFrame([_row(type="INV", start=20001, end=28000, size=8000, support=5, reads=",".join(k for k in reads if k.startswith("iv")))])
    out = _run(df, ref_fa, bam)
    r = out.iloc[0]
    assert r.graph_status == "demoted" and r.refine_status == "one_sided", r.graph_note
    assert r.type == "CLIP_R_ONLY" and int(r.start) == 20000 and int(r.end) == 20000
    assert r.refine_tail.startswith(rc[:200]) and len(r.refine_tail) == 8000
    assert int(r.graph_support) == 5 and "demoted=1" in r.graph_note


def test_a_read_spanning_both_junctions_of_a_linked_inversion_counts_for_both(tmp_path):
    """grid v4 main_af0.3_d10_s2 (2026-10-07): an 8 kb inversion seen as two one-sided rows, one per junction, each
    naming the other end of the segment on the minus strand (translocation.link_walks joins them after the graph).
    As two separate walks a read crossing both junctions counts for its best walk only, so a junction whose reads
    also cross the other one fell below min support and the inversion was lost. The two rows are ONE walk of the
    inverted allele with both junctions required, chosen together, junction B with all of its reads. Like any walk
    joining two rows it needs min_support reads carrying both junctions (D7 review, 2026-10-08): here two of
    junction B's three reads span the segment (the grid case had one such read, which is below that bar)."""
    rng = random.Random(91)
    ref = _rand(60000, rng)
    seg = ref[20000:28000]
    rc = seg.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    inv = ref[:20000] + rc + ref[28000:]
    reads = {f"a{k}": _err(inv[16000 - 200 * k:23000 + 150 * k], rng) for k in range(2)}      # junction A only
    reads["b0"] = _err(inv[25000:32000], rng)                                                  # junction B only
    reads["ab"] = _err(inv[19000:29000], rng)                                                  # both junctions
    reads["ab2"] = _err(inv[18700:29400], rng)                                                 # both junctions
    reads.update(_reads_of(ref, 28000, rng, 3, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    df = pd.DataFrame([
        _row(type="CLIP_R_ONLY", start=20000, end=20000, size=3000, support=4, support_l=4, support_r=0,
             reads="a0,a1,ab,ab2", path="ref:c1:16001-20000:+|ref:c1:25001-28000:-", far_anchor="c1:25001-28000:-"),
        _row(type="CLIP_L_ONLY", start=28001, end=28001, size=3000, support=3, support_l=0, support_r=3,
             reads="b0,ab,ab2", path="ref:c1:20001-23000:-|ref:c1:28001-32000:+", far_anchor="c1:20001-23000:-")])
    out = _run(df, ref_fa, bam)
    assert list(out.graph_status) == ["selected", "selected"], out[["type", "start", "graph_status", "graph_note"]]
    assert all("~" in str(h) for h in out.graph_hap), out.graph_hap
    assert int(out.iloc[1].graph_support) == 3, out.iloc[1][["graph_support", "graph_note"]]


def test_two_bnds_of_different_molecules_in_inversion_geometry_are_not_one_walk(tmp_path):
    """D7 review (2026-10-08): two one-sided rows whose far anchors bound one segment in inversion geometry are a
    linked-inversion candidate (M133). Here they are junctions of DIFFERENT molecules: molecule 1 carries junction A
    (host .. 20000 then the 8 kb segment inverted) and runs on into sequence of its own past where junction B would be;
    molecule 2 carries junction B only (sequence of its own, then the inverted segment, then host 28001 ..). No read
    carries both junctions. Exempt from the compound-evidence rule, the linked walk explained both rows' reads with
    one walk instead of two and pooled their support into one inversion. Like any walk joining two rows it needs
    min_support reads carrying both (crossing both its junctions and fitting it better than either row alone): the
    rows stay two walks."""
    rng = random.Random(133)
    ref = _rand(60000, rng)
    rc = ref[20000:28000].translate(str.maketrans("ACGT", "TGCA"))[::-1]
    m1 = ref[:20000] + rc + _rand(12000, rng)                    # junction A only
    n2 = _rand(12000, rng)
    m2 = n2 + rc + ref[28000:]                                   # junction B only
    reads = {f"a{k}": _err(m1[16000 + 300 * k:23000 + 300 * k], rng) for k in range(3)}
    reads["a_long"] = _err(m1[19000:29500], rng)                 # through the segment into molecule 1's own sequence
    jb = len(n2) + 8000                                         # junction B on molecule 2
    reads.update({f"b{k}": _err(m2[jb - 3000 - 300 * k:jb + 4000 - 300 * k], rng) for k in range(3)})
    reads.update(_reads_of(ref, 20000, rng, 3, "refA"))
    reads.update(_reads_of(ref, 28000, rng, 3, "refB"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    df = pd.DataFrame([
        _row(type="CLIP_R_ONLY", start=20000, end=20000, size=3000, support=4, support_l=4, support_r=0,
             reads="a0,a1,a2,a_long", path="ref:c1:16001-20000:+|ref:c1:25001-28000:-", far_anchor="c1:25001-28000:-"),
        _row(type="CLIP_L_ONLY", start=28001, end=28001, size=3000, support=3, support_l=0, support_r=3,
             reads="b0,b1,b2", path="ref:c1:20001-23000:-|ref:c1:28001-32000:+", far_anchor="c1:20001-23000:-")])
    out = _run(df, ref_fa, bam)
    assert not any("~" in str(h) for h in out.graph_hap), out[["type", "start", "graph_status", "graph_hap", "graph_note"]]
    assert list(out.graph_status) == ["selected", "selected"], out[["type", "start", "graph_status", "graph_note"]]


def test_a_read_spanning_both_junctions_of_an_insertion_counts_for_both(tmp_path):
    """XJ[c][read, k]: a read crossing both junctions of the walk sets both columns; the walk's support is the
    minimum over its junctions and here equals the number of spanning reads."""
    from finddel.graph import build_candidates, fetch_reads, fit_matrix, _ins_resolver
    rng = random.Random(91)
    ref = _rand(60000, rng)
    ins = _rand(400, rng)
    hap = ref[:30000] + ins + ref[30000:]
    reads = _reads_of(hap, 30200, rng, 5, "car")
    reads.update(_reads_of(ref, 30000, rng, 3, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:30000-30000 INS\n{ins}\n")
    df = pd.DataFrame([_row(type="INS", start=30000, end=30000, size=400, ins_size=400, support=5, alt_seq=_seq_id(ins),
                            reads=",".join(k for k in reads if k.startswith("car")))])
    with pysam.FastaFile(ref_fa) as fa, pysam.AlignmentFile(bam) as fh:
        cands, untested, _ = build_candidates(df, [0], fa, "c1", len(ref), 8200, _ins_resolver(df, [str(tmp_path / "ins.fa")]),
                                              lambda i: {}, 2, bam=fh)
        got = fetch_reads(fh, "c1", [30000], len(ref))
        names, E, D, XJ, cross, _ = fit_matrix(cands, got)
    ci = next(k for k, c in enumerate(cands) if c.rows == (0,))
    assert cands[ci].junctions == [(0, 0), (0, 1)]
    car = np.array([n.startswith("car") for n in names])
    assert XJ[ci].shape == (len(names), 2)
    assert XJ[ci][car].all() and not XJ[ci][~car].any()
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert out.iloc[0].graph_status == "selected" and int(out.iloc[0].graph_support) == 5


def _h5_fixture(tmp_path, rng):
    """H5's shape (hostblock_s1 INS 2391 at 69564): the unit U = ref[30000:31500] doubled and a 643 bp novel
    sequence after the second copy. Rows: the DUP of U and the INS of the novel part at 31500, as big-events
    wrote them; the truth is their compound."""
    ref = _rand(60000, rng)
    U = ref[30000:31500]
    novel = _rand(643, rng)
    hap = ref[:31500] + U + novel + ref[31500:]
    reads = {f"car{k}": _err(hap[26000 - 200 * k:36000 + 200 * k], rng) for k in range(5)}
    reads.update(_reads_of(ref, 31500, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:31500-31500 INS\n{novel}\n")
    car = ",".join(k for k in reads if k.startswith("car"))
    df = pd.DataFrame([_row(type="DUP", start=30001, end=31500, size=1500, support=5, reads=car),
                       _row(type="INS", start=31500, end=31500, size=643, ins_size=643, support=5, reads=car, alt_seq=_seq_id(novel))])
    return ref, hap, ref_fa, bam, df, [str(tmp_path / "ins.fa")]


def test_an_indel_run_inside_a_candidates_span_is_never_left_out_of_a_fit(tmp_path):
    """The H5 artefact: against the walk of the novel part alone, mappy writes the read's extra unit copy as one
    1.5 kb insertion placed at the unit's START, 1.5 kb from the walk's own mark; "farther than MARGIN from every
    junction of the walk" excluded it as another event and the walk fitted a read it does not explain. Every
    candidate's event span is a zone of every form of the component, and a run inside a zone counts: the
    duplication's span [30000, 31500] covers the placed copy wherever the aligner puts it (here it lands on the
    duplication's own start mark, which the marks alone would also have caught; the zone covers the whole unit)."""
    from finddel.graph import build_candidates, _fit_with_minimap, _ins_resolver, error_budget, MARGIN
    rng = random.Random(92)
    ref, hap, ref_fa, bam, df, ins_fastas = _h5_fixture(tmp_path, rng)
    with pysam.FastaFile(ref_fa) as fa, pysam.AlignmentFile(bam) as fh:
        cands, untested, _ = build_candidates(df, [0, 1], fa, "c1", len(ref), 8200, _ins_resolver(df, ins_fastas), lambda i: {}, 2, bam=fh)
    ins_only = next(c for c in cands if c.rows == (1,)).forms[0]
    unit = ins_only.map_span(30000, 31500)
    assert unit and any(lo <= unit[0][0] - MARGIN and hi >= unit[0][1] + MARGIN for lo, hi in ins_only.zones), (unit, ins_only.zones)
    q = hap[26000:36000]
    budget = error_budget(len(q), 0.995, reads=1)
    assert _fit_with_minimap(q, ins_only, budget) is None            # the extra unit copy counts: no fit
    ins_only.zones = [(z[0] + 1000, z[1]) for z in ins_only.zones]   # a zone that misses the unit's start:
    assert _fit_with_minimap(q, ins_only, budget) is not None        # ... the copy is left out and the read "fits"
    assert any(c.rows == (0, 1) for c in cands)                      # the compound the DUP and the INS make


def test_h5_is_one_compound_walk_of_the_duplication_and_the_novel_part(tmp_path):
    rng = random.Random(93)
    ref, hap, ref_fa, bam, df, ins_fastas = _h5_fixture(tmp_path, rng)
    out = _run(df, ref_fa, bam, ins_fastas=ins_fastas)
    assert list(out.graph_status) == ["selected", "selected"], list(out.graph_note)
    assert out.iloc[0].graph_hap == "row0+row1" and out.iloc[1].graph_hap == "row0+row1"
    chosen = out.iloc[0].graph_note.split("chosen=")[1].split("|")
    assert chosen == ["row0+row1"], chosen
    assert int(out.iloc[0].graph_support) == 5 and int(out.iloc[1].graph_support) == 5


def test_a_long_insertion_with_reads_at_one_end_only_is_demoted(tmp_path):
    """An insertion longer than two flanks (junction forms): five reads clipped at its left junction, none at
    the right. The row becomes the one-sided breakpoint at 30000 with the allele's first F bases as its tail."""
    rng = random.Random(94)
    ref = _rand(100000, rng)
    allele = _rand(20000, rng)
    hap = ref[:30000] + allele + ref[30000:]
    reads = {f"car{k}": _err(hap[24000 - 150 * k:33000 + 100 * k], rng) for k in range(5)}
    reads.update(_reads_of(ref, 30000, rng, 3, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:30000-30000 INS\n{allele}\n")
    df = pd.DataFrame([_row(type="INS", start=30000, end=30000, size=20000, ins_size=20000, support=5, alt_seq=_seq_id(allele),
                            reads=",".join(k for k in reads if k.startswith("car")))])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    r = out.iloc[0]
    assert r.graph_status == "demoted" and r.type == "CLIP_R_ONLY" and int(r.start) == 30000, r.graph_note
    assert r.refine_tail == allele[:8200] and r.refine_status == "one_sided"


def test_a_clipped_read_carrying_a_neighbouring_deletion_fits_the_one_sided_compound(tmp_path):
    """H2's reading: reads clipped at a one-sided junction (their tails run into an insert longer than the
    reads) also carry a 300 bp deletion 2.7 kb before it. Neither the deletion's walk (the clip is unexplained)
    nor the one-sided walk (the read spans the deletion's mark without crossing it) explains them; the one-sided
    walk compounded with the deletion does, and both rows stand through it."""
    rng = random.Random(95)
    ref = _rand(60000, rng)
    novel = _rand(3000, rng)
    hap = ref[:37000] + ref[37300:40000] + novel + ref[40000:]
    reads = {f"car{k}": _err(hap[32000 - 150 * k:41200 + 100 * k], rng) for k in range(5)}   # 1.5 kb into the novel
    reads.update(_reads_of(ref, 38500, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    car = ",".join(k for k in reads if k.startswith("car"))
    df = pd.DataFrame([_row(type="DEL", start=37001, end=37300, size=300, support=5, reads=car),
                       _row(type="CLIP_R_ONLY", start=40000, end=40000, size=900, support=5, reads=car, refine_tail=novel[:900])])
    out = _run(df, ref_fa, bam)
    assert list(out.graph_status) == ["selected", "selected"], list(out.graph_note)
    assert out.iloc[0].graph_hap == "row0+row1" and out.iloc[1].graph_hap == "row0+row1"
    assert int(out.iloc[0].graph_support) == 5 and int(out.iloc[1].graph_support) == 5


# ------------------------------------------------------------ collapse and remote walks (haplotype first, step 3)
# The refine passes arbitrate_inconsistent (M64), merge_partial_operations (M67) and link_compound_haplotypes (M78)
# left on 2026-10-05: the reads choose between two placements of one deletion, the net claim of one haplotype's
# operations is one walk, near-identical walks collapse to the reads' edit vote, and a one-sided walk whose
# reads belong to a record far away is explained by that record's walk.


def test_two_placements_of_one_deletion_the_reads_choose(tmp_path):
    """M64 (HG002 chr20 60948630): a row said DEL 105 where the reads say DEL 140 = the truth. With both
    placements as rows the reads fit the 140 bp walk with no edit and the 105 bp walk with 35: the reads'
    placement is selected, the row's is unsupported (its reads went to the other)."""
    rng = random.Random(96)
    ref = _rand(60000, rng)
    donor = ref[:30000] + ref[30140:]
    reads = _reads_of(donor, 30000, rng, 6, "car")
    reads.update(_reads_of(ref, 30070, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    car = ",".join(k for k in reads if k.startswith("car"))
    df = pd.DataFrame([_row(type="DEL", start=30001, end=30105, size=105, support=6, reads=car),
                       _row(type="DEL", start=30001, end=30140, size=140, support=6, reads=car)])
    out = _run(df, ref_fa, bam)
    assert out.iloc[1].graph_status == "selected" and int(out.iloc[1].graph_support) == 6, out.iloc[1].graph_note
    assert out.iloc[0].graph_status in ("unsupported", "duplicate") and int(out.iloc[0].graph_support) == 0, out.iloc[0].graph_note


def test_near_identical_walks_collapse_to_the_reads_edit_vote(tmp_path):
    """circle s1 326222: two placements of one 300 bp deletion one base apart inside an imperfect copy are the
    same walk within one edit. Six reads prefer placement A by one edit, two prefer B by one edit: without the
    collapse each row keeps its own exclusive reads and BOTH stand as two records of one event; collapsed, the
    walk with the smaller summed edits (A, 2 vs 6) is kept and B's row is its duplicate."""
    rng = random.Random(97)
    ref = list(_rand(60000, rng))
    ref[30000] = "A"; ref[30300] = "C"                               # the two placements differ by one base
    ref = "".join(ref)
    hapA = ref[:30000] + ref[30300:]                                 # deletes 30001-30300 (1-based)
    hapB = ref[:30001] + ref[30301:]                                 # deletes 30002-30301: one base to the right
    reads = {f"a{k}": hapA[26000 - 200 * k:34000 + 200 * k] for k in range(6)}
    reads.update({f"b{k}": hapB[26000 - 250 * k:34000 + 250 * k] for k in range(2)})
    reads.update(_reads_of(ref, 30150, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    df = pd.DataFrame([_row(type="DEL", start=30001, end=30300, size=300, support=6, reads="a0,a1,a2,a3,a4,a5"),
                       _row(type="DEL", start=30002, end=30301, size=300, support=2, reads="b0,b1")])
    out = _run(df, ref_fa, bam)
    assert out.iloc[0].graph_status == "selected", out.iloc[0].graph_note
    assert out.iloc[1].graph_status == "duplicate" and out.iloc[1].refine_status == DUPLICATE, out.iloc[1].graph_note
    assert "collapsed=1" in out.iloc[0].graph_note and "~row1" in out.iloc[0].graph_hap


def test_a_collapsed_walks_kept_row_holds_the_folded_rows_reads(tmp_path):
    """A collapse folds two records of one event into one walk: the kept row's evidence is the UNION of the two
    rows' reads, not its own list alone (run 7b near_s3 161848: the kept row printed 12 reads, the union of the
    two rows was 20). The fixture of the edit-vote test, the folded row sharing one read (a5) with the kept one:
    SUPPORT = |union| = 8 (not 6, not 6 + 3), both junction counts follow, the names include the folded reads,
    the printed AF is computed from the union, and the graph's own count (graph_support) already held them. The
    identity statistics stay the kept row's (no per-read identity in the table to extend them with)."""
    rng = random.Random(97)
    ref = list(_rand(60000, rng))
    ref[30000] = "A"; ref[30300] = "C"
    ref = "".join(ref)
    hapA = ref[:30000] + ref[30300:]
    hapB = ref[:30001] + ref[30301:]
    reads = {f"a{k}": hapA[26000 - 200 * k:34000 + 200 * k] for k in range(6)}
    reads.update({f"b{k}": hapB[26000 - 250 * k:34000 + 250 * k] for k in range(2)})
    reads.update(_reads_of(ref, 30150, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    df = pd.DataFrame([_row(type="DEL", start=30001, end=30300, size=300, support=6, support_l=6, support_r=6,
                            reads="a0,a1,a2,a3,a4,a5"),
                       _row(type="DEL", start=30002, end=30301, size=300, support=3, support_l=3, support_r=3,
                            reads="a5,b0,b1")])
    out = _run(df, ref_fa, bam)
    kept, folded = out.iloc[0], out.iloc[1]
    assert kept.graph_status == "selected" and folded.graph_status == "duplicate", kept.graph_note
    assert int(kept.graph_support) == 8, kept.graph_note                  # the graph counted the union already
    assert int(kept.support) == 8 and int(kept.support_l) == 8 and int(kept.support_r) == 8, kept.to_dict()
    assert set(str(kept.reads).split(",")) == {"a0", "a1", "a2", "a3", "a4", "a5", "b0", "b1"}
    assert (float(kept.id_median), float(kept.id_min)) == (0.999, 0.995)
    out.to_csv(tmp_path / "refined.tsv", sep="\t", index=False)
    from finddel.vcf_out import write_vcf
    write_vcf(str(tmp_path / "refined.tsv"), ref_fa, str(tmp_path / "out.vcf"), bam_path=bam)
    recs = [l.split("\t") for l in (tmp_path / "out.vcf").read_text().splitlines() if not l.startswith("#")]
    assert len(recs) == 1, recs
    info = dict(x.split("=", 1) for x in recs[0][7].split(";") if "=" in x)
    assert info["SUPPORT"] == "8" and float(info["AF"]) == round(8 / (8 + int(info["SPANNING"])), 3), info


def test_fold_reads_counts_per_junction_and_never_past_a_capped_list():
    """fold_reads on its own (graph.decide_component's bookkeeping as input): an INS kept row gains the folded reads
    the graph counted for it, each at the junctions it crosses (host side R -> support_l, L -> support_r); a read two
    duplicates share joins once; a read the graph did not count for the kept row stays out; a row of a compound
    walk gains the reads counted for it; a kept list capped at MAX_READ_NAMES may hide the folded reads, so its
    counts grow only by the reads beyond what the list hides."""
    from finddel.graph import Cand, fold_reads
    from finddel.molecules import MAX_READ_NAMES
    capped = [f"k{j}" for j in range(MAX_READ_NAMES)]
    df = pd.DataFrame([
        _row(type="INS", start=1000, end=1000, support=3, support_l=2, support_r=2, reads="k0,k1,k2"),    # 0 kept
        _row(type="INS", start=1001, end=1001, support=3, support_l=3, support_r=3, reads="n0,n1,x9"),    # 1 dup
        _row(type="CLIP_R_ONLY", start=1000, end=1000, support=2, support_l=2, support_r=0, reads="n1,n2"),  # 2 dup
        _row(type="DEL", start=5001, end=5300, support=MAX_READ_NAMES + 2, support_l=MAX_READ_NAMES + 2,
             support_r=MAX_READ_NAMES + 2, reads=",".join(capped)),                                        # 3 kept, capped
        _row(type="DEL", start=5002, end=5301, support=3, support_l=3, support_r=3, reads="m0,m1,m2")])   # 4 dup
    cands = [Cand("ref", (), [], ref=True), Cand("row0", (0,), [], dup_rows=(1, 2)), Cand("row3", (3,), [], dup_rows=(4,))]
    counted = {0: {"k0": {(0, 0)}, "n0": {(0, 0)}, "n1": {(0, 0), (0, 1)}, "n2": {(0, 1)}},
               3: {"m0": {(3, 0)}, "m1": {(3, 0)}, "m2": {(3, 0)}}}
    out = {0: {"graph_status": "selected"}, 3: {"graph_status": "selected"}}
    upd = fold_reads(df, {1: 1, 2: 1, 4: 2}, cands, counted, out)
    assert set(upd[0]["reads"].split(",")) == {"k0", "k1", "k2", "n0", "n1", "n2"}      # x9 was not counted
    assert (upd[0]["support"], upd[0]["support_l"], upd[0]["support_r"]) == (6, 4, 4)
    # the capped DEL hides 2 reads: of its 3 new reads only 1 is proven new; the names stay the capped list
    assert (upd[3]["support"], upd[3]["support_l"], upd[3]["support_r"]) == (MAX_READ_NAMES + 3,) * 3
    assert upd[3]["reads"] == ",".join(capped)
    # a compound walk: both of its rows gain the reads counted for each
    cands2 = [Cand("ref", (), [], ref=True), Cand("row0+row3", (0, 3), [], dup_rows=(4,))]
    counted2 = {0: {"m0": {(0, 1)}}, 3: {"m0": {(3, 0)}, "m1": {(3, 0)}}}
    upd2 = fold_reads(df, {4: 1}, cands2, counted2, out)
    assert (upd2[0]["support"], upd2[0]["support_l"], upd2[0]["support_r"]) == (4, 2, 3)
    assert upd2[3]["support"] == MAX_READ_NAMES + 2                                    # 2 new, 2 hidden


def test_the_net_claim_of_one_haplotypes_operations_is_one_walk(tmp_path):
    """M67 (HG002 chr21 44035355): the aligner wrote one 700 bp expansion as I488 + 91 bp of array + I211 and
    big-events made two rows; the consensus walk (the net INS 700 in the reads' frame) is the same string as
    the two operations applied together. The net walk is chosen, the two partial rows are its duplicates, and
    neither partial walk alone explains a read (it spans the other's junction without crossing it)."""
    rng = random.Random(98)
    ref = _rand(60000, rng)
    spacer = ref[30000:30091]
    e1, e2 = _rand(488, rng), _rand(211, rng)
    net = e1 + spacer + e2                                           # the 700 bp expansion, spacer = the array unit
    hap = ref[:30000] + net + ref[30000:]
    reads = _reads_of(hap, 30350, rng, 6, "car")
    reads.update(_reads_of(ref, 30000, rng, 3, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:30000-30000 INS\n{e1}\n>c1:30091-30091 INS\n{e2}\n>c1:30000-30000 INS net\n{net}\n")
    car = ",".join(k for k in reads if k.startswith("car"))
    df = pd.DataFrame([_row(type="INS", start=30000, end=30000, size=488, ins_size=488, support=6, reads=car, alt_seq=_seq_id(e1)),
                       _row(type="INS", start=30091, end=30091, size=211, ins_size=211, support=6, reads=car, alt_seq=_seq_id(e2)),
                       _row(type="INS", start=30000, end=30000, size=700, ins_size=700, support=6, reads=car, alt_seq=_seq_id(net))])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert out.iloc[2].graph_status == "selected" and int(out.iloc[2].graph_support) == 6, out.iloc[2].graph_note
    assert list(out.graph_status[:2]) == ["duplicate", "duplicate"], list(out.graph_note)
    assert list(out.refine_status[:2]) == [DUPLICATE, DUPLICATE]


def test_a_one_sided_walk_whose_reads_belong_to_a_record_far_away_is_explained_by_it(tmp_path):
    """M77 (hostblock s1 348174 / 414249): an insertion [novel][block][novel] at 60000 carries a copy of the
    host block 20000-21500; reads from the insert's right half align their block part to the block's SOURCE
    copy and clip at 21500, a clip pile 38 kb from the insertion, outside its reach. The clip walk maps into the
    insertion's walk over its right junction: that walk is offered here as a candidate costing no operation,
    explains the reads, and the clip row is unsupported with graph_other naming it."""
    rng = random.Random(99)
    ref = _rand(100000, rng)
    block = ref[20000:21500]
    n1, n2 = _rand(800, rng), _rand(800, rng)
    Y = 60000
    hap = ref[:Y] + n1 + block + n2 + ref[Y:]
    reads = _reads_of(hap, Y + 1500, rng, 6, "ins")                   # span the whole 3.1 kb insert
    reads.update({f"src{k}": _err(hap[Y + 800 + 50 * k:Y + 800 + 1500 + 800 + 600 + 60 * k], rng) for k in range(5)})  # [block][n2][host 600+]
    reads.update(_reads_of(ref, 21500, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:{Y}-{Y} INS\n{n1 + block + n2}\n")
    with pysam.AlignmentFile(bam) as fh:                              # the src reads' primaries sit on the source copy
        prim = [a for a in fh.fetch("c1", 20000, 21500) if a.query_name.startswith("src") and not a.is_secondary and not a.is_supplementary]
    assert len(prim) >= 2, len(prim)
    df = pd.DataFrame([_row(type="INS", start=Y, end=Y, size=3100, ins_size=3100, support=6, alt_seq=_seq_id(n1 + block + n2),
                            reads=",".join(k for k in reads if k.startswith("ins"))),
                       _row(type="CLIP_R_ONLY", start=21500, end=21500, size=1400, support=5, refine_tail=n2 + ref[Y:Y + 600],
                            reads=",".join(k for k in reads if k.startswith("src")))])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert out.iloc[0].graph_status == "selected", out.iloc[0].graph_note
    assert out.iloc[1].graph_status == "unsupported" and out.iloc[1].refine_status == UNSUPPORTED, out.iloc[1].graph_note
    assert "remote:row0" in str(out.iloc[1].graph_other) and "remote=1" in out.iloc[1].graph_note, (out.iloc[1].graph_other, out.iloc[1].graph_note)


# ------------------------------------------------------------------------- foreign molecules, end to end (M38 / M59)
def _pipeline(d, ref, reads: dict, min_support=2):
    """signals -> big-events (the BAM's reads as windows) -> refine (the graph) on one reference: (big-events rows,
    refined rows)."""
    ref_fa, bam = _mapped(d, ref, reads)
    py = ["python", "-m", "finddel.cli"]
    subprocess.run(py + ["signals", bam, "--seq", "--ref", ref_fa, "-o", str(d / "sig.tsv")], capture_output=True, check=True)
    subprocess.run(py + ["big-events", str(d / "sig.tsv"), "--bam", bam, "--ref", ref_fa, "--min-size", "50",
                         "--min-clip", "300", "--min-support", str(min_support), "--bridge-fasta", str(d / "ins.fa"),
                         "-o", str(d / "big.tsv")], capture_output=True, check=True)
    subprocess.run(py + ["refine", str(d / "big.tsv"), "--bam", bam, "--ref", ref_fa, "--ins-fasta", str(d / "ins.fa"),
                         "--min-support", str(min_support), "-o", str(d / "refined.tsv")], capture_output=True, check=True)
    from finddel.candidates import load_candidates
    return load_candidates(str(d / "big.tsv")), load_candidates(str(d / "refined.tsv"))


def _printed(t):
    """Rows `finddel vcf` would print as a record: an event or a breakpoint the graph selected or demoted."""
    return t[t["type"].isin(["DEL", "INS", "REP", "INV", "DUP", "CLIP_R_ONLY", "CLIP_L_ONLY"])
             & t.graph_status.isin(["selected", "demoted"])]


def _shared_copy(rng, copies=2):
    """left 20 kb | F (1 kb) | C (1.5 kb element) | mid 20 kb [| C' (0.5 % apart) ] | right 20 kb, and a foreign
    genome novelA | F | C | novelB: its reads cover the shared segment (two clipped at F's start and at C's end, both
    tails novel; three begin in novelA and end inside C)."""
    left, F, C, mid, right = (_rand(n, rng) for n in (20000, 1000, 1500, 20000, 20000))
    C2 = "".join(b if rng.random() > 0.005 else rng.choice([x for x in "ACGT" if x != b]) for b in C)
    ref = left + F + C + mid + (C2 if copies == 2 else "") + right
    A, B = _rand(3000, rng), _rand(3000, rng)
    reads = {"fS0": A[-800:] + F + C + B[:800], "fS1": A[-1100:] + F + C + B[:600]}
    for k in range(3):
        reads[f"fP{k}"] = A[-900 - 100 * k:] + F + C[:600 + 200 * k]
    return ref, reads, A


def test_reads_of_another_genome_sharing_a_copy_and_its_flank_are_a_foreign_walk_and_no_record(tmp_path):
    """M38 (round 19, the near stress set's 47 false records): another genome carrying [A | F | C | B] leaves clip
    piles at F's first base and at C's last. Their consensus is anchored in host at neither end: one FOREIGN walk,
    which explains the reads in the graph and is never a record; no breakpoint is printed at either pile."""
    ref, reads, _ = _shared_copy(random.Random(19))
    big, out = _pipeline(tmp_path, ref, reads)
    assert (big["type"] == "FOREIGN").any(), big[["start", "end", "type", "status"]]
    assert _printed(out).empty, _printed(out)[["start", "end", "type", "graph_status", "graph_note"]]


def test_host_carriers_beside_a_foreign_pile_are_their_own_allele_and_stand(tmp_path):
    """The same pile plus two reads of THIS genome carrying a real insertion of A's end at F's first base and
    continuing through C into the host beyond it: the same far side as the foreign reads, another near side, so
    another allele (one molecule = reads agreeing on both sides of the junction). The host carriers' breakpoint
    stands; the foreign reads do not join it."""
    ref, reads, A = _shared_copy(random.Random(19))
    for k in range(2):
        reads[f"host{k}"] = A[-700 - 50 * k:] + ref[20000:26000 + 300 * k]
    big, out = _pipeline(tmp_path, ref, reads)
    rows = _printed(out)
    rows = rows[(rows.start - 20001).abs() <= 5]
    assert len(rows) == 1, _printed(out)[["start", "end", "type", "reads", "graph_status"]]
    names = set(str(rows.iloc[0].reads).split(","))
    assert {"host0", "host1"} <= names and not names & {"fS0", "fS1"}, names


def test_foreign_reads_at_a_single_copy_elements_ends_are_no_record_either(tmp_path):
    """M59 (round 23, the circle set's duplicate BNDs at single-copy prophage deletions): the element has ONE copy
    on the contig; the foreign walk is foreign whatever the copy number, and a reference read crossing F's start
    changes nothing."""
    rng = random.Random(23)
    ref, reads, _ = _shared_copy(rng, copies=1)
    reads["host"] = ref[16000:23500]
    big, out = _pipeline(tmp_path, ref, reads)
    assert (big["type"] == "FOREIGN").any(), big[["start", "end", "type", "status"]]
    assert _printed(out).empty, _printed(out)[["start", "end", "type", "graph_status", "graph_note"]]


# ------------------------------------------------------------------- two events of one molecule within a read (cis)
def _cis_pair(rng, both_edges=True, tsd=0, block_len=300):
    """left 20 kb | block (300 bp) | right 20 kb; cells carry nA (10 kb) after X = 20000 and nB (10 kb) after
    Y = X + block_len, each with a target-site duplication of `tsd` bp (the last tsd host bases before the insert
    repeated after it). Reads of the cell with BOTH events: [host][nA head] (ra), [nA tail][block][nB head] (mid: anchored
    in host at neither end), [nB tail][host] (lb, both_edges only); of the cell with nA alone [nA tail][block][host]
    (la), with nB alone [host][block][nB head] (rb, both_edges only); reference reads across both."""
    left, block, right = (_rand(n, rng) for n in (20000, block_len, 20000))
    ref = left + block + right
    X, Y = 20000, 20000 + block_len
    nA, nB = _rand(10000, rng), _rand(10000, rng)
    dA, dB = left[len(left) - tsd:], block[len(block) - tsd:]
    both = left + nA + dA + block + nB + dB + right       # nA at [20000, 30000); block at 30000 + tsd; nB after it
    only_a = left + nA + dA + block + right
    only_b = left + block + nB + dB + right
    bA = 30000 + tsd; bB = bA + block_len + tsd            # the block's start and nB's start on `both`
    reads = {}
    for k in range(4):
        reads[f"ra{k}"] = _err(both[X - 3000 - 100 * k:X + 5000], rng)
    for k in range(5):
        reads[f"mid{k}"] = _err(both[bA - 3500 - 150 * k:bB + 3500 + 150 * k], rng)
    for k in range(2):
        reads[f"la{k}"] = _err(only_a[bA - 4000 - 100 * k:bA + block_len + 2500], rng)
    if both_edges:
        for k in range(4):
            reads[f"lb{k}"] = _err(both[bB + 10000 - 5000:bB + 10000 + tsd + 3000 + 100 * k], rng)
        for k in range(2):
            reads[f"rb{k}"] = _err(only_b[X - 2500:X + block_len + 4000 + 100 * k], rng)
    for k in range(3):
        reads[f"ref{k}"] = _err(ref[X - 4000 - 300 * k:Y + 4000 + 300 * k], rng)
    return ref, reads, X, Y


def _names(row) -> set:
    return set(str(row.reads).split(","))


def test_a_molecule_between_two_host_junctions_is_a_cis_view_of_both_breakends(tmp_path):
    """Two insertions of one cell 300 bp apart, each longer than a read: the reads crossing the host block between
    them are anchored in host at neither end, and until 2026-10-06 they were a FOREIGN walk that swallowed the L
    carriers of the first event and the R carriers of the second (prophage s2 925251 / 927935, near s2 649258 /
    649504). Both edges of their host block are host junctions (host molecules depart there: ra at X, lb at Y), so
    the molecule is this genome's and at each edge the one-sided view of its own event: the two INS_PAIR rows hold
    the mid reads beside the single-event carriers, which agree with the view over what both hold (the 300 bp block
    is shorter than a flank), and no FOREIGN row remains."""
    ref, reads, X, Y = _cis_pair(random.Random(61))
    big, _ = _pipeline(tmp_path, ref, reads)
    assert not (big["type"] == "FOREIGN").any(), big[big["type"] == "FOREIGN"][["start", "end", "support", "reads"]]
    mid = {k for k in reads if k.startswith("mid")}
    at_x = big[(big["type"] == "INS_PAIR") & ((big.start - X).abs() <= 5)]
    at_y = big[(big["type"] == "INS_PAIR") & ((big.start - Y).abs() <= 5)]
    assert len(at_x) == 1 and len(at_y) == 1, big[["start", "end", "type", "support", "status"]]
    nx, ny = _names(at_x.iloc[0]), _names(at_y.iloc[0])
    assert mid <= nx and {"ra0", "ra1", "ra2", "ra3", "la0", "la1"} <= nx, nx
    assert mid <= ny and {"lb0", "lb1", "lb2", "lb3", "rb0", "rb1"} <= ny, ny


def test_a_molecule_whose_block_edge_no_host_molecule_leaves_stays_foreign(tmp_path):
    """The same reads without any host molecule departing at the block's right edge (no lb, no rb): a genome
    sharing [nA end | block] with this one and continuing into nB is indistinguishable from a foreign genome
    carrying a stretch of host (M38 / M59), and the walk stays FOREIGN."""
    ref, reads, X, Y = _cis_pair(random.Random(61), both_edges=False)
    big, _ = _pipeline(tmp_path, ref, reads)
    foreign = big[big["type"] == "FOREIGN"]
    assert len(foreign) >= 1, big[["start", "end", "type", "support", "status"]]
    assert {k for k in reads if k.startswith("mid")} <= set().union(*(_names(r) for _, r in foreign.iterrows())), foreign.reads
    assert not ((big["type"] == "INS_PAIR") & ((big.start - Y).abs() <= 5)).any(), big[["start", "end", "type", "support"]]


@pytest.mark.parametrize("block_len", [2000, 300])
def test_a_cis_molecule_whose_events_carry_target_site_duplications_is_a_view_too(tmp_path, block_len):
    """The same two events with a 100 bp target-site duplication each: the host departure of the first event sits
    100 bp AFTER the block's left edge (the L junction up to CLIP_TOL before the R junction, haplotype.CLIP_TOL) and
    the host return of the second 100 bp BEFORE its right edge. The edge tests read the band in that direction; with
    the band mirrored (the first version) a duplication longer than junction noise kept the molecule FOREIGN. With
    the block shorter than the band (300 bp) the single-event carriers' own junctions at the block's other edge lie
    inside the band too and are that edge's, not this one's. The views at the two edges hold the mid reads beside
    the single-event carriers; how the pairing stage then pairs the four junctions is its own matter."""
    ref, reads, X, Y = _cis_pair(random.Random(62), tsd=100, block_len=block_len)
    big, _ = _pipeline(tmp_path, ref, reads)
    assert not (big["type"] == "FOREIGN").any(), big[big["type"] == "FOREIGN"][["start", "end", "support", "reads"]]
    mid = {k for k in reads if k.startswith("mid")}
    names = [_names(r) for _, r in big.iterrows() if mid <= _names(r)]
    assert names, big[["start", "end", "type", "support", "reads"]]
    assert any({"la0", "la1"} <= n for n in names) and any({"rb0", "rb1"} <= n for n in names), names


def test_a_foreign_block_whose_edge_holds_a_host_deletion_junction_stays_foreign(tmp_path):
    """near s3 437738-439137: a foreign genome carries [A | element copy + 370 bp of flank | B]; in some cells of
    THIS genome the element is deleted. The deletion departs at the block's left edge and returns 370 bp before its
    right edge (inside the target-site band), but both its junctions land in host: no molecule of this genome
    leaves into material at either edge, so the foreign walk stays FOREIGN and no breakpoint is printed at the
    block's edges (the cis rule with the band alone wrote two one-sided BNDs of the foreign reads there)."""
    rng = random.Random(64)
    left, C, F, right = (_rand(n, rng) for n in (20000, 1030, 370, 20000))
    ref = left + C + F + right
    A, B = _rand(4000, rng), _rand(4000, rng)
    reads = {}
    for k in range(6):
        reads[f"for{k}"] = _err(A[-1500 - 200 * k:] + C + F + B[:1500 + 200 * k], rng)
    host_del = left + F + right
    for k in range(5):
        reads[f"del{k}"] = _err(host_del[20000 - 3000 - 200 * k:20000 + 3500 + 100 * k], rng)
    for k in range(3):
        reads[f"ref{k}"] = _err(ref[20000 - 3000 - 300 * k:21400 + 3000 + 300 * k], rng)
    big, out = _pipeline(tmp_path, ref, reads)
    foreign = big[big["type"] == "FOREIGN"]
    assert len(foreign) >= 1 and {f"for{k}" for k in range(6)} <= set().union(*(_names(r) for _, r in foreign.iterrows())), \
        big[["start", "end", "type", "support", "reads"]]
    dels = big[(big["type"] == "DEL") & ((big.start - 20001).abs() <= 5) & ((big.end - 21030).abs() <= 5)]
    assert len(dels) == 1 and {f"del{k}" for k in range(5)} <= _names(dels.iloc[0]), big[["start", "end", "type", "reads"]]
    printed = _printed(out)
    assert not any(n.startswith("for") for _, r in printed.iterrows() for n in _names(r)), \
        printed[["start", "end", "type", "reads", "graph_status"]]


def _cis_split_site(rng):
    """One 14 kb insertion at X (longer than the reads: its two junctions pair by distance) carried in two kinds of
    cells: carriers of the insertion alone and carriers of the insertion AND an insertion at U = X - 2.5 kb of a 1 kb
    element E with two copies elsewhere on the contig (prophage_s1 21410 with the IS_1030 at 17715 in cells 1 and
    3). The R reads of the second kind begin inside E: [E | host U+1..X | insert]: another near side, so another
    allele of the R breakend, with the same far material."""
    E = _rand(1000, rng)
    ref = _rand(60000, rng) + E + _rand(9000, rng) + E + _rand(9000, rng)
    X, U = 40000, 37500
    INS = _rand(14000, rng)
    alone = ref[:X] + INS + ref[X:]
    cis = ref[:U] + E + ref[U:X] + INS + ref[X:]
    reads = {}
    for k in range(6):                                   # R carriers of the insertion alone, crossing U in host
        reads[f"ra{k}"] = _err(alone[X - 4500 - 150 * k:X + 1800 + 200 * k], rng)
    for k in range(4):                                   # R carriers of the cis haplotype, beginning inside E
        reads[f"rc{k}"] = _err(cis[U + 300 - 100 * k:U + 1000 + (X - U) + 1800 + 200 * k], rng)
    for k in range(6):                                   # L carriers (the insert's end and the host after X)
        reads[f"la{k}"] = _err(alone[X + 14000 - 2000 - 200 * k:X + 14000 + 3500 + 150 * k], rng)
    for k in range(3):
        reads[f"ref{k}"] = _err(ref[X - 4000 - 300 * k:X + 4000 + 300 * k], rng)
    return ref, reads, X


def test_alleles_of_one_breakend_with_one_far_material_pair_as_one_junction(tmp_path):
    """Support split (2026-10-06, prophage_s1 21410 / 1012970, prophage_s3 857900): alleles_at separates a
    breakend's reads by their NEAR side too, so carriers of one insertion that differ by a cis event upstream are two
    alleles of the R breakend with the same far material. The distance pairing gave the L partner to one of them and
    step (2c) wrote the other a second INS_PAIR with the same partner: one event, two rows, two read sets. Alleles
    of one breakend whose far material agrees are one junction to the pairing: ONE row with every carrier."""
    ref, reads, X = _cis_split_site(random.Random(66))
    big, _ = _pipeline(tmp_path, ref, reads)
    rows = big[(big["type"] == "INS_PAIR") & ((big.start - X).abs() <= 50)]
    assert len(rows) == 1, big[["start", "end", "type", "support", "paired_by", "status"]]
    carriers = {k for k in reads if k[:2] in ("ra", "rc", "la")}
    assert carriers <= _names(rows.iloc[0]) and int(rows.iloc[0].support) == len(carriers), (rows.iloc[0].support, rows.iloc[0].reads)


def test_an_allele_of_other_far_material_at_the_same_breakend_stays_its_own(tmp_path):
    """The other half of (2a): a second insertion at the same base whose material differs from the first's from its
    first base (another element) is another allele, never part of the first's junction. Its reads stay out of the
    first pair's row (step (2c) may nominate it with the shared partner; the walks decide)."""
    rng = random.Random(67)
    ref = _rand(80000, rng)
    X = 40000
    INS, INS2 = _rand(14000, rng), _rand(14000, rng)
    reads = {}
    for k in range(6):
        reads[f"ra{k}"] = _err((ref[:X] + INS + ref[X:])[X - 4500 - 150 * k:X + 1800 + 200 * k], rng)
    for k in range(4):
        reads[f"rb{k}"] = _err((ref[:X] + INS2 + ref[X:])[X - 4000 - 150 * k:X + 1800 + 200 * k], rng)
    for k in range(6):
        reads[f"la{k}"] = _err((ref[:X] + INS + ref[X:])[X + 14000 - 2000 - 200 * k:X + 14000 + 3500 + 150 * k], rng)
    big, _ = _pipeline(tmp_path, ref, reads)
    rows = big[(big.start - X).abs() <= 50]
    first = [r for _, r in rows.iterrows() if {f"ra{k}" for k in range(6)} <= _names(r)]
    assert len(first) == 1 and not any(n.startswith("rb") for n in _names(first[0])), rows[["start", "type", "reads"]]
    assert any({f"rb{k}" for k in range(4)} <= _names(r) for _, r in rows.iterrows()), rows[["start", "type", "reads"]]


def test_a_short_tail_fitting_two_materials_joins_neither_junction(tmp_path):
    """(2a)'s test is against every member of a unit, and an allele fitting two units stays its own: at one R
    breakend an element with an internal block (A), the element without it (B) and a 300 bp tail that is a prefix of
    both (C). C is evidence for neither; were it A's member, B would be compared with a short tail and chained."""
    from finddel.molecules import Allele, Walker
    rng = random.Random(68)
    x1, block, x2 = _rand(800, rng), _rand(1700, rng), _rand(2000, rng)
    host = _rand(1000, rng)

    def allele(name, n, tail, pos=5000):
        reads = [f"{name}{k}" for k in range(n)]
        return Allele("c1", pos, "R", reads, {r: (host + tail, len(host)) for r in reads}, host + tail, len(host))

    a, b, c = allele("a", 6, x1 + block + x2), allele("b", 4, x1 + x2), allele("c", 2, x1[:300], pos=5003)
    w = Walker("c1", None, "", None, None, min_support=2, clip_tol=500, pair_window=20000, bridge_pair_window=20000)
    units: list = []
    out = w._junction_units([a, b, c], units)
    assert not units and {id(x) for x in out} == {id(a), id(b), id(c)}
    d = allele("d", 1, (x1 + block + x2)[:3000], pos=4998)          # one more read of A's material joins A
    units = []
    out = w._junction_units([a, b, d], units)
    assert len(units) == 1 and [len(m.reads) for m in units[0][1]] == [6, 1] and len(units[0][0].reads) == 7


# ------------------------------------------------------------------- walk support and ties (C12, 2026-10-08)
# shuai 2026-10-08 (R1): a walk whose two junctions were proven by the walks MEETING (an overlap of the two walks, both
# landed and agreeing, a read crossing the whole event: the closure the row's status records) stands on the DISTINCT
# reads crossing any of its junctions (>= min_support), every junction still holding at least one; a walk whose
# junctions no meeting joined keeps the per-junction rule (min_support at each).

def _ins_site(tmp_path, n_r, n_l, seed=95, ins_len=3000):
    """A 3 kb insertion at 30000: n_r reads clipped at its left junction (ending 800 bp inside the insert), n_l reads
    clipped at its right junction (starting 800 bp before its end), four reference reads."""
    rng = random.Random(seed)
    ref = _rand(60000, rng)
    ins = _rand(ins_len, rng)
    hap = ref[:30000] + ins + ref[30000:]
    reads = {f"carR{k}": _err(hap[24000 + 300 * k:30800], rng) for k in range(n_r)}
    reads.update({f"carL{k}": _err(hap[30000 + ins_len - 800:30000 + ins_len + 6000 - 300 * k], rng) for k in range(n_l)})
    reads.update(_reads_of(ref, 30000, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    return ref, ins, reads, ref_fa, bam


CLOSED = "bridged_allele: INS from the described haplotype (ref:c1:28001-30000:+|novel:3000|ref:c1:30001-32000:+)"


def _ins_row(ins, reads, status):
    car = ",".join(k for k in reads if k.startswith("car"))
    return pd.DataFrame([_row(type="INS", start=30000, end=30000, size=len(ins), ins_size=len(ins), alt_seq=_seq_id(ins),
                              support=car.count(",") + 1, reads=car, status=status)])


def test_walk_support_closed_walk_counts_distinct_reads_and_needs_one_at_every_junction():
    """The one definition (graph.walk_support) on its own: a closed walk stands on the distinct reads crossing any of
    its junctions when every junction has one; an unclosed walk on the minimum over its junctions."""
    from finddel.graph import Cand, walk_rules, walk_support
    c = Cand("row1", (1,), [], n_ops=1, junctions=[(1, 0), (1, 1)])
    closed_rule, open_rule = walk_rules([c], {1})[0], walk_rules([c], set())[0]
    M = np.array([[1, 0], [1, 0], [0, 1], [0, 0]], dtype=bool)            # 2 + 1
    assert walk_support(M, closed_rule) == 3 and walk_support(M, open_rule) == 1
    M = np.array([[1, 0], [0, 1]], dtype=bool)                            # 1 + 1
    assert walk_support(M, closed_rule) == 2 and walk_support(M, open_rule) == 1
    M = np.array([[1, 0], [1, 0]], dtype=bool)                            # 2 + 0: the empty junction is unproven
    assert walk_support(M, closed_rule) == 0
    M = np.array([[1, 1]], dtype=bool)                                    # one read crossing both: one read
    assert walk_support(M, closed_rule) == 1
    # a compound: the closed row's junctions are one group, the other row's junction its own
    cp = Cand("row1+row2", (1, 2), [], n_ops=2, junctions=[(1, 0), (1, 1), (2, 0)])
    M = np.array([[1, 0, 1], [0, 1, 1], [0, 0, 0]], dtype=bool)
    assert walk_support(M, walk_rules([cp], {1})[0]) == 2
    assert walk_support(M, walk_rules([cp], set())[0]) == 1


@pytest.mark.parametrize("n_r,n_l", [(2, 1), (1, 1)])
def test_a_closed_insertion_with_one_read_at_a_junction_stands(tmp_path, n_r, n_l):
    """R1 (grid_v4 main_af0.1_d10_s4 1044159: 2 + 1 crossing reads; main_af0.1_d10_s3 587973: 1 + 1): the walks met
    (bridged allele), so the walk stands on its three (two) distinct crossing reads; it was demoted to a BND (2 + 1)
    or unsupported (1 + 1)."""
    ref, ins, reads, ref_fa, bam = _ins_site(tmp_path, n_r, n_l)
    (tmp_path / "ins.fa").write_text(f">c1:30000-30000 INS\n{ins}\n")
    out = _run(_ins_row(ins, reads, CLOSED), ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    r = out.iloc[0]
    assert r.graph_status == "selected" and r.type == "INS", r.graph_note
    assert int(r.graph_support) == n_r + n_l


def test_a_closed_insertion_with_no_read_at_one_junction_is_demoted(tmp_path):
    """2 + 0: the empty junction has no evidence of its own, whatever closed the walk; the walk stands at its left
    junction only (the one-sided BND of today)."""
    ref, ins, reads, ref_fa, bam = _ins_site(tmp_path, 2, 0)
    (tmp_path / "ins.fa").write_text(f">c1:30000-30000 INS\n{ins}\n")
    out = _run(_ins_row(ins, reads, CLOSED), ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    r = out.iloc[0]
    assert r.graph_status == "demoted" and r.type == "CLIP_R_ONLY" and int(r.start) == 30000, r.graph_note


@pytest.mark.parametrize("n_r,n_l,status", [(1, 1, UNSUPPORTED), (2, 1, "demoted")])
def test_two_one_sided_breakpoints_no_walk_joined_keep_the_per_junction_rule(tmp_path, n_r, n_l, status):
    """The B-era false positive (two unrelated one-sided rows paired by distance, their walks never met): an
    INS_PAIR with its two PARTIAL tails and 1 + 1 reads is no walk; 2 + 1 is the one-sided BND of its left side."""
    ref, ins, reads, ref_fa, bam = _ins_site(tmp_path, n_r, n_l)
    rid_r = next(k for k in reads if k.startswith("carR")); rid_l = next(k for k in reads if k.startswith("carL"))
    (tmp_path / "ins.fa").write_text(f">c1:30000-30000 INS_PAIR PARTIAL side=R len=800 read={rid_r}\n{ins[:800]}\n"
                                     f">c1:30000-30000 INS_PAIR PARTIAL side=L len=800 read={rid_l}\n{ins[-800:]}\n")
    car = ",".join(k for k in reads if k.startswith("car"))
    df = pd.DataFrame([_row(type="INS_PAIR", start=30000, end=30000, size=1600, ins_size=1600, support=n_r + n_l,
                            reads=car, status="tentative pair: paired by distance")])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    r = out.iloc[0]
    got = r.refine_status if status == UNSUPPORTED else r.graph_status
    assert got == status, r.graph_note


def _spanning_site(tmp_path, seed=96):
    """repeat_seed single_af0.1_del1_susan_s2 61449's geometry: a 1,449 bp insertion at 30000, one read spanning it
    (a CIGAR insertion, no clip at either junction), one read clipped at its left junction (ending 800 bp inside),
    four reference reads; the row's walks never met (min support 2: the complete walk has 2 + 1 crossing reads and
    is demoted to its left junction)."""
    rng = random.Random(seed)
    ref = _rand(60000, rng)
    ins = _rand(1449, rng)
    hap = ref[:30000] + ins + ref[30000:]
    reads = {"span0": _err(hap[26000:26000 + 8000], rng), "carR0": _err(hap[24000:30800], rng)}
    reads.update(_reads_of(ref, 30000, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:30000-30000 INS\n{ins}\n")
    df = pd.DataFrame([_row(type="INS", start=30000, end=30000, size=len(ins), ins_size=len(ins), alt_seq=_seq_id(ins),
                            support=2, reads="span0,carR0", status="")])
    return ref, ins, reads, ref_fa, bam, df, [str(tmp_path / "ins.fa")]


def test_a_read_spanning_a_demoted_junction_without_a_clip_fits_the_one_sided_walk(tmp_path):
    """M-A (C12): a one-sided walk took only alignments soft clipped at its junction, so the read carrying the whole
    insertion as a CIGAR insertion - it crosses the junction on the complete walk - could not fit the demoted walk of
    the same junction; the walk kept one read and died (graph_unsupported, own_crossing_fits=2/1). Cut at the
    junction's query index plus the tail length, it is the sub-read a clipped read gives, and the walk stands on
    both reads as the one-sided BND."""
    ref, ins, reads, ref_fa, bam, df, ins_fastas = _spanning_site(tmp_path)
    with pysam.AlignmentFile(bam) as fh:
        sp = [a for a in fh.fetch("c1", 29000, 31000) if a.query_name == "span0" and not a.is_supplementary]
    assert sp and any(op == 1 and n > 1000 for op, n in sp[0].cigartuples) and sp[0].cigartuples[-1][0] != 4
    out = _run(df, ref_fa, bam, ins_fastas=ins_fastas)
    r = out.iloc[0]
    assert r.graph_status == "demoted" and r.type == "CLIP_R_ONLY" and int(r.start) == 30000, r.graph_note
    assert int(r.graph_support) == 2


def test_a_reference_read_through_a_one_sided_junction_is_no_fit_of_it(tmp_path):
    """The other half of M-A: an alignment that crosses the reference at the one-sided junction (no clip, no event
    there) says the reference continues; it is not cut and fitted to the one-sided walk."""
    from finddel.graph import Form, _fit_form, MARGIN
    ref, ins, reads, ref_fa, bam, df, ins_fastas = _spanning_site(tmp_path)
    tail = ins
    f = Form(seq=ref[30000 - 8200:30000] + tail, ref_lo=30000 - 8200, ref_hi=30000, pieces=[],
             marks={(0, 0): [8200]}, one_sided="R", one_sided_ref=30000, one_sided_mark=8200,
             segments=[(30000 - 8200, 30000, 0, 8200, False)])
    with pysam.AlignmentFile(bam) as fh:
        alns = {a.query_name: a for a in fh.fetch("c1", 29900, 30100) if not a.is_supplementary}
    span = alns["span0"]
    assert _fit_form(span, span.query_sequence.upper(), f, 0.995) is not None
    refs = [a for n, a in alns.items() if n.startswith("ref") and a.reference_start + MARGIN <= 30000 <= a.reference_end - MARGIN]
    assert refs and all(_fit_form(a, a.query_sequence.upper(), f, 0.995) is None for a in refs)


def _shared_junction_instance():
    """stress_near s3 227955's shape: A (row 1) occurs only together with B (row 2) 294 bp later; B also alone in
    other cells. Columns: 0 the reference, 1 the walk of B, 2 the compound A+B. Reads 0-2 carry both (cross A's two
    junctions and B's left one, fit only A+B); reads 3-6 cross B's right junction only and fit B and A+B identically;
    reads 7-9 are B-only cells' reads across B's left junction (fit only B)."""
    from finddel.graph import Cand, walk_rules
    R = 10
    E = np.zeros((R, 3)); D = np.full((R, 3), np.inf)
    E[:, 0] = 0
    for r in range(3):
        E[r, 2], D[r, 2] = 6000.0, 4.0
    for r in range(3, 7):
        E[r, 1] = E[r, 2] = 5000.0; D[r, 1] = D[r, 2] = 3.0
    for r in range(7, 10):
        E[r, 1], D[r, 1] = 5000.0, 2.0
    B = Cand("row2", (2,), [], n_ops=1, junctions=[(2, 0), (2, 1)])
    AB = Cand("row1+row2", (1, 2), [], n_ops=2, kind="pair", junctions=[(1, 0), (1, 1), (2, 0), (2, 1)])
    ref = Cand("ref", (), [], ref=True, kind="ref")
    XJ = [np.zeros((R, 0), dtype=bool), np.zeros((R, 2), dtype=bool), np.zeros((R, 4), dtype=bool)]
    XJ[2][0:3, 0:3] = True                 # A's two junctions and B's left one
    XJ[1][3:7, 1] = True; XJ[2][3:7, 3] = True     # B's right junction, on both walks
    XJ[1][7:10, 0] = True                  # B's left junction, B-only cells
    weights = np.array([0.0, 1.001, 1.002])
    return E, D, XJ, weights, walk_rules([ref, B, AB], set())


def test_a_read_tied_between_walks_that_both_hold_its_junction_counts_for_each():
    """M-B (C12): a read crossing B's right junction fits B and A+B identically; both walks HOLD that junction, so the
    read is evidence for it whichever walk it is on and counts at it for both. Before, a tie counted for nobody,
    the compound and its own member could never stand together, and A was reported as a demoted BND."""
    E, D, XJ, weights, rules = _shared_junction_instance()
    cost, feas, sup = evaluate_choice([0, 1, 2], E, D, XJ, weights, 2, rules)
    assert feas and sup[1] == 3 and sup[2] == 3, sup
    chosen, support, proven = select(E, D, XJ, weights, 2, rules=rules)
    assert proven and chosen == [0, 1, 2], (chosen, support)


def test_a_tie_between_walks_of_different_junctions_counts_for_nobody():
    """The other half of the tie rule: walks with no junction in common (two records of one event written at different
    junctions, unrelated walks a read fits equally) - a tied read counts for neither, so the two cannot both stand on
    it."""
    from finddel.graph import Cand, walk_rules
    R = 4
    E = np.full((R, 3), 5000.0); E[:, 0] = 0
    D = np.full((R, 3), 3.0); D[:, 0] = np.inf
    a = Cand("row1", (1,), [], n_ops=1, junctions=[(1, 0)])
    b = Cand("row2", (2,), [], n_ops=1, junctions=[(2, 0)])
    ref = Cand("ref", (), [], ref=True, kind="ref")
    XJ = [np.zeros((R, 0), dtype=bool), np.ones((R, 1), dtype=bool), np.ones((R, 1), dtype=bool)]
    rules = walk_rules([ref, a, b], set())
    cost, feas, sup = evaluate_choice([0, 1, 2], E, D, XJ, np.array([0.0, 1.0, 1.0]), 2, rules)
    assert not feas and sup[1] == 0 and sup[2] == 0
    chosen, _, _ = select(E, D, XJ, np.array([0.0, 1.0, 1.0]), 2, rules=rules)
    assert len(chosen) == 2


# ------------------------------------------------------------------- review fixes of dev_C12 (2026-10-08)

def test_a_closed_walk_whose_weak_junction_read_is_tied_at_a_shared_junction_stands(tmp_path):
    """A closed insertion A with 2 + 1 crossing reads (R1) whose one right-junction read fits a second allele B of the
    same breakend (an insert ending in the same 1 kb) equally. Until M180 (2026-11-04) the tie between walks holding
    different junction IDS counted for nobody, A's right junction had 0 exclusive reads, the complete walk was
    infeasible and A was kept as the demoted one-sided BND of its left junction. The two walks join the same reference
    base from the same side with the same material: ONE physical junction (`junction_keys`), so the read is evidence
    for it on both walks (the M-B rule) and A stands complete (2 + 1 under the closed rule), B too."""
    rng = random.Random(97)
    ref = _rand(60000, rng)
    ins = _rand(3000, rng)
    insb = _rand(2000, rng) + ins[-1000:]
    hap = ref[:30000] + ins + ref[30000:]
    hapb = ref[:30000] + insb + ref[30000:]
    reads = {f"carR{k}": _err(hap[24000 + 300 * k:30800], rng) for k in range(2)}
    reads["carL0"] = _err(hap[30000 + 3000 - 800:30000 + 3000 + 6000], rng)
    reads.update({f"bR{k}": _err(hapb[24000 + 300 * k:30800], rng) for k in range(2)})
    reads.update({f"bL{k}": _err(hapb[30000 + 3000 - 1500:30000 + 3000 + 6000 - 300 * k], rng) for k in range(2)})
    reads.update(_reads_of(ref, 30000, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:30000-30000 INS\n{ins}\n>c1:30000-30000 INS\n{insb}\n")
    df = pd.DataFrame([_row(type="INS", start=30000, end=30000, size=3000, ins_size=3000, alt_seq=_seq_id(ins), support=3,
                            reads="carR0,carR1,carL0", status=CLOSED),
                       _row(type="INS", start=30000, end=30000, size=3000, ins_size=3000, alt_seq=_seq_id(insb), support=4,
                            reads="bR0,bR1,bL0,bL1", status=CLOSED)])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    a = out.iloc[0]
    assert a.graph_status == "selected" and a.type == "INS", a.graph_note
    assert int(a.graph_support) >= 2
    assert out.iloc[1].graph_status == "selected", out.iloc[1].graph_note


def _aln(seq, cigar, start, name="r"):
    hdr = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "c1", "LN": 60000}]})
    a = pysam.AlignedSegment(hdr)
    a.query_name, a.query_sequence, a.reference_id, a.reference_start = name, seq, 0, start
    a.cigarstring, a.mapping_quality = cigar, 60
    return a


def _os_form(seq, side, ref_pos, mark):
    from finddel.graph import Form
    return Form(seq=seq, ref_lo=0, ref_hi=60000, pieces=[], marks={(0, 0): [mark]}, one_sided=side,
                one_sided_ref=ref_pos, one_sided_mark=mark, segments=[])


def test_m139_cuts_only_a_read_whose_insertion_sits_at_the_junction():
    """Review fix 2: the CIGAR cut of a one-sided walk applies only to an alignment whose INSERTION of >= LARGE bases
    sits at the junction (within CLIP_SLACK): R side, L side and a hard-clipped supplementary fit; a read with a
    deletion starting at the junction, and a read with an unrelated insertion 150 bp from it, are no fits of the
    one-sided walk even when its tail happens to match their bases."""
    from finddel.graph import _fit_form
    rng = random.Random(98)
    ref = _rand(60000, rng)
    ins = _rand(600, rng)
    read = ref[29000:30000] + ins + ref[30000:31000]
    fr = _os_form(ref[21800:30000] + ins, "R", 30000, 8200)
    fl = _os_form(ins + ref[30000:38200], "L", 30000, len(ins))
    a = _aln(read, f"1000M{len(ins)}I1000M", 29000)
    assert _fit_form(a, read, fr, 0.995) is not None
    assert _fit_form(a, read, fl, 0.995) is not None
    h = _aln(read, f"500H1000M{len(ins)}I1000M", 29000)                     # a supplementary, hard clipped
    assert _fit_form(h, read, fr, 0.995) is not None and _fit_form(h, read, fl, 0.995) is not None
    # a deletion starting at the junction: a form whose tail is the reference after the deleted bases
    dread = ref[29000:30000] + ref[30300:31300]
    fd = _os_form(ref[21800:30000] + ref[30300:32300], "R", 30000, 8200)
    assert _fit_form(_aln(dread, "1000M300D1000M", 29000), dread, fd, 0.995) is None
    # an unrelated insertion 150 bp past the junction: a form whose tail runs through it
    x = _rand(100, rng)
    nread = ref[29000:30150] + x + ref[30150:31000]
    fn = _os_form(ref[21800:30000] + ref[30000:30150] + x + ref[30150:32000], "R", 30000, 8200)
    assert _fit_form(_aln(nread, "1150M100I850M", 29000), nread, fn, 0.995) is None


def test_rows_held_by_a_chosen_compound_keep_its_group_when_their_own_walks_stand_too(tmp_path):
    """Review fix 3 (stress_near s3 172790, the M140 replay): two deletions A and B carried together by a relative's
    reads AND each alone by clean reads; the graph chooses A's walk, B's walk and the compound A + B. Each row is
    reported through its own walk, and both are still held by the chosen compound: they keep its group (HAP tag),
    which they lost when a member's own walk came first."""
    rng = random.Random(6)
    ref = _rand(80000, rng)
    hapAB = ref[:30000] + ref[30200:33000] + ref[33300:]             # A = 30001-30200, B = 33001-33300
    hapA = ref[:30000] + ref[30200:]
    hapB = ref[:33000] + ref[33300:]
    reads = _reads_of(hapAB, 31500, rng, 3, "ab", length=9000)
    reads.update(_reads_of(hapA, 30000, rng, 5, "a"))
    reads.update(_reads_of(hapB, 33000, rng, 5, "b"))
    reads.update(_reads_of(ref, 31500, rng, 4, "ref", length=9000))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    ab = ",".join(k for k in reads if k.startswith("ab"))
    a = ",".join(k for k in reads if k.startswith("a") and not k.startswith("ab"))
    b = ",".join(k for k in reads if k.startswith("b"))
    df = pd.DataFrame([_row(type="DEL", start=30001, end=30200, size=200, support=8, reads=ab + "," + a),
                       _row(type="DEL", start=33001, end=33300, size=300, support=8, reads=ab + "," + b)])
    out = _run(df, ref_fa, bam)
    assert list(out.graph_status) == ["selected", "selected"], list(out.graph_note)
    chosen = out.iloc[0].graph_note.split("chosen=")[1].split()[0].split("|")
    assert set(chosen) == {"row0", "row1", "row0+row1"}, chosen
    assert list(out.graph_hap) == ["row0", "row1"]
    assert list(out.hap_group) == ["H1", "H1"] and "hap_members" not in out.columns


def test_closure_is_read_from_the_closed_by_column_its_writers_set():
    """Review fix 4: the closure R1 reads is a structured column `closed_by` written by the writers themselves
    (haplotype.rows_from_path from the path's `by`, cmd_extend's closures: tests/test_extend_seeds.py); the status text
    is only the fallback for tables written before the column existed, so a rewording cannot turn R1 off."""
    from finddel.graph import closure_evidence
    from finddel.haplotype import Event, Path, rows_from_path
    two = Path(seq="A" * 10, contig="c1", pieces=[], anchoring="two_sided", jr=100, jl=101)
    ev = Event(type="INS", start=100, end=100, alt="ACGT" * 20, ins_size=80, jr=100, jl=101)
    rows = rows_from_path(two, [ev], ["r1", "r2"], 1, 1, by="crossing_read")
    assert rows[0]["closed_by"] == "crossing_read"
    assert closure_evidence(rows[0]["status"], rows[0]["closed_by"]) == "crossing_read"
    one = Path(seq="A" * 400, contig="c1", pieces=[], anchoring="one_sided_R", jr=100, jr_q=0)
    r1 = rows_from_path(one, [], ["r1"], 1, 0, by="junction_consensus")
    assert r1[0]["closed_by"] == "" and closure_evidence(r1[0]["status"], r1[0]["closed_by"]) == ""
    # the column decides when present: a reworded status still closes, a row the writers left open stays open
    assert closure_evidence("closed by two reads meeting (reworded)", "bridged_allele") == "bridged_allele"
    assert closure_evidence("crossing_read: INS from the described haplotype (x)", "") == ""
    assert closure_evidence("anything", "foreign_walk") == ""
    # an old table without the column: the status text
    assert closure_evidence("crossing_read: INS from the described haplotype (x)") == "crossing_read"
    assert closure_evidence("bridged after 2 rounds (overlap 500 dangle=0,0, seeds 1+1)") == "extension"
    assert closure_evidence("tentative pair: paired by distance") == ""


def test_two_clip_rows_at_one_breakend_are_walked_from_their_own_reads(tmp_path):
    # M116 (stress_circle s1 849399): two one-sided alleles at one breakend, [host..30000][novel A] and
    # [host..30000][novel B], each its own CLIP_R_ONLY row without a refine tail. A clip row's walk was built from
    # the longest clip of EVERY read at the position (B's, the longer), so both rows were one walk, one was folded
    # into the other as a duplicate and the kept row printed the other allele's reads. A row's walk is its reads'.
    rng = random.Random(116)
    ref = _rand(60000, rng)
    nov_a, nov_b = _rand(3000, rng), _rand(3000, rng)
    reads = {}
    for k in range(4):
        st = 30000 - 4000 - rng.randrange(1500)
        reads[f"a{k}"] = _err(ref[st:30000] + nov_a[:1200 + rng.randrange(300)], rng)
        st = 30000 - 4000 - rng.randrange(1500)
        reads[f"b{k}"] = _err(ref[st:30000] + nov_b[:2000 + rng.randrange(500)], rng)
    reads.update(_reads_of(ref, 30000, rng, 6, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    df = pd.DataFrame([_row(type="CLIP_R_ONLY", start=30000, end=30000, size=1200, support=4, support_l=4, support_r=0,
                            reads="a0,a1,a2,a3"),
                       _row(type="CLIP_R_ONLY", start=30000, end=30000, size=2000, support=4, support_l=4, support_r=0,
                            reads="b0,b1,b2,b3")])
    out = _run(df, ref_fa, bam)
    assert list(out.graph_status) == ["selected", "selected"], list(out.graph_note)
    assert list(out.graph_support) == [4, 4]
    assert out.iloc[0].graph_hap != out.iloc[1].graph_hap


# ------------------------------------------------------------ round 28, 5c (M60): a DUP is proven by reads that reach the host
def _dup_fixture(tmp_path, rng, carriers: str):
    """A tandem duplication of U = ref[30000:31500] as a DUP row. `concatemer`: the only reads crossing the S|S junction
    are windows of U U U U that end (or begin) at a unit boundary, so they fit the duplication's form end to end and
    cross its mark with MARGIN on each side, and never touch a host base (a free circle, a concatemer, an array
    elsewhere; a window ending inside a unit fits no form at all). `host`: reads from the left host flank through S S
    into the right flank. Four reference reads either way."""
    ref = _rand(60000, rng)
    U = ref[30000:31500]
    if carriers == "concatemer":
        conc = U * 4
        reads = {f"cat{k}": _err(conc[200 + 200 * k:3000], rng) for k in range(3)}                    # U[200+200k:] U
        reads.update({f"cat{3 + k}": _err(conc[1500:3000 + 1300 - 200 * k], rng) for k in range(2)})   # U U[:1300-200k]
    else:
        hap = ref[:31500] + U + ref[31500:]
        reads = {f"car{k}": _err(hap[26000 - 200 * k:36000 + 200 * k], rng) for k in range(4)}
    reads.update(_reads_of(ref, 30750, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    car = [k for k in reads if not k.startswith("ref")]
    df = pd.DataFrame([_row(type="DUP", start=30001, end=31500, size=1500, support=len(car), reads=",".join(car))])
    return df, ref_fa, bam


def test_m60_reads_of_a_multi_copy_molecule_do_not_prove_a_host_duplication(tmp_path):
    """M60 (run2 soil_s3_2 417_L: a DUP whose only two crossing reads are 3 and 4 tandem copies without flank): the
    graph marks a tandem duplication at the S|S junction in the middle of the doubled unit, and reads of a multi-copy
    molecule aligned onto the single host copy cross that mark without ever touching the host. A read supports the
    DUP only when its placement also reaches a host flank base; with none, the DUP is unsupported and takes the
    demotion path (its one-sided breakends, the conservative DUP rule)."""
    rng = random.Random(96)
    df, ref_fa, bam = _dup_fixture(tmp_path, rng, "concatemer")
    out = _run(df, ref_fa, bam)
    r = out.iloc[0]
    assert r.graph_status in ("unsupported", "demoted"), (r.graph_status, r.graph_note)
    assert r.type != "DUP" or r.refine_status == UNSUPPORTED, (r.type, r.refine_status)


def test_m60_reads_from_the_host_flank_through_both_copies_prove_the_duplication(tmp_path):
    rng = random.Random(97)
    df, ref_fa, bam = _dup_fixture(tmp_path, rng, "host")
    out = _run(df, ref_fa, bam)
    r = out.iloc[0]
    assert r.graph_status == "selected" and int(r.graph_support) == 4 and int(r.graph_ref) == 4, (r.graph_status, r.graph_note)


def test_m60_reads_inside_the_doubled_unit_are_explained_by_the_duplication_and_make_no_second_record(tmp_path):
    """Round 28, 5c refined (stress_circle s2 682311): the reads that cross S|S without reaching a host flank do not
    SUPPORT the duplication (M60), but the duplication's walk still EXPLAINS them: they are reads of the doubled
    molecule, which the flank-reaching reads place at the host. Dropping them from the walk's fits altogether left
    them unexplained there, so a one-sided clip row describing the same S|S junction held them as exclusive reads and
    was chosen beside the DUP (a second record of one event). Here: four reads from flank through S S to flank, three
    windows inside S S, one clip row at the junction holding those three. Expected: the DUP selected with
    graph_support 4, the clip row not selected, no unexplained read."""
    rng = random.Random(98)
    ref = _rand(60000, rng)
    U = ref[30000:31500]
    hap = ref[:31500] + U + ref[31500:]                       # the doubled unit is hap[30000:33000], S|S at 31500
    inner = {f"in{k}": _err(hap[30300 + 100 * k:32700 - 100 * k], rng) for k in range(3)}   # 300+ bp short of either flank
    reads = {f"car{k}": _err(hap[26000 - 200 * k:36000 + 200 * k], rng) for k in range(4)}
    reads.update(inner)
    reads.update(_reads_of(ref, 30750, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    car = ",".join(f"car{k}" for k in range(4))
    df = pd.DataFrame([_row(type="DUP", start=30001, end=31500, size=1500, support=7, reads=car + "," + ",".join(inner)),
                       _row(type="CLIP_R_ONLY", start=31500, end=31500, size=900, support=3, support_l=3, support_r=0,
                            reads=",".join(inner), refine_tail=U[:900])])
    out = _run(df, ref_fa, bam)
    dup, clip = out.iloc[0], out.iloc[1]
    assert dup.graph_status == "selected" and int(dup.graph_support) == 4, (dup.graph_status, dup.graph_note)
    assert clip.graph_status != "selected" and clip.refine_status in (UNSUPPORTED, DUPLICATE), (clip.graph_status, clip.refine_status, clip.graph_note)
    assert "unexplained" not in str(dup.graph_note), dup.graph_note


# ------------------------------------------------------------ round 28, item 6: refine annotates, the graph decides
def _m137_site(tmp_path, rng, mixed=True, repeat=False):
    """M137's shape (stress_near s1 963873): cell 0 deleted a 1,448 bp element and reinserted it, inverted, 84 bp
    past the deletion; other cells carry the deletion alone. The reads of cell 0 carry both operations whole; refine
    read the reinsertion's inner junction (the 84 bp spacer, cut by the deletion's jump) as a repeat and the row
    arrives `mixed` with the L junction unique (or, forced here, `repeat` at both junctions). Returns (df, ref_fa,
    bam, ins_fa, A, B)."""
    ref = _rand(80000, rng)
    A, B = 30000, 31448
    IS = ref[A:B]
    rc = IS.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    hap0 = ref[:A] + ref[B:B + 84] + rc + ref[B + 84:]
    hapD = ref[:A] + ref[B:]
    reads = _reads_of(hap0, B, rng, 7, "c0_")
    reads.update(_reads_of(hapD, A, rng, 5, "d"))
    reads.update(_reads_of(ref, B, rng, 5, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:{B + 84}-{B + 84} INS size=1448\n{rc}\n")
    c0 = ",".join(k for k in reads if k.startswith("c0_"))
    d = ",".join(k for k in reads if k.startswith("d"))
    df = pd.DataFrame([
        _row(type="DEL", start=A + 1, end=B, size=1448, support=12, reads=c0 + "," + d),
        dict(_row(type="INS", start=B + 84, end=B + 84, size=1448, ins_size=1448, support=7, reads=c0, alt_seq=_seq_id(rc),
                  refine_status="repeat" if repeat else ("mixed" if mixed else "unique"), refine_tail=rc[-600:] if mixed else ""),
             mixed_side="L" if mixed and not repeat else "", mixed_pos=B + 85 if mixed and not repeat else "")])
    return df, ref_fa, bam, str(tmp_path / "ins.fa"), A, B


def test_a_mixed_insertion_stands_through_the_compound_walk_its_reads_carry(tmp_path):
    """Round 28, 6a (M137, stress_near s1 963873): the `mixed` INS row is a candidate with both its two-sided walk and
    its one-sided form at the unique junction; neither explains cell 0's reads (they carry the deletion too), the
    compound DEL + INS does, and the insertion stands through it: graph_status selected, refine_status `unique` with
    the anchor's note, the row's type and position untouched. Before 6a refine had rewritten it one-sided and the
    graph never saw an INS to compound."""
    df, ref_fa, bam, ins_fa, A, B = _m137_site(tmp_path, random.Random(137))
    out = _run(df, ref_fa, bam, ins_fastas=[ins_fa])
    ins = out.iloc[1]
    assert ins.graph_status == "selected" and ins.graph_hap == "row0+row1", list(out.graph_note)
    assert ins.type == "INS" and int(ins.start) == B + 84 and ins.refine_status == "unique", dict(ins)
    assert "mixed anchor" in ins.refine_note and ins.refine_tail == ""
    assert out.iloc[0].graph_status == "selected" and int(ins.graph_support) >= 5
    assert _chosen(out) == ["row0", "row0+row1"]         # the deletion alone (cell 1) and the compound (cell 0)


def test_a_mixed_insertion_with_reads_at_its_unique_junction_only_is_rewritten_one_sided(tmp_path):
    """The other outcome of 6a: every read of a `mixed` INS sits at its unique (L) junction, so the two-sided walk
    explains no read better than the one-sided form (both hold the insert's end and the right flank) and is no
    candidate; the one-sided form is chosen and the row becomes the CLIP_L_ONLY breakpoint the old rewrite wrote,
    now as the graph's decision (graph_status demoted)."""
    rng = random.Random(138)
    ref = _rand(60000, rng)
    novel = _rand(3000, rng)
    P = 30000
    hap = ref[:P] + novel + ref[P:]
    reads = {f"l{k}": _err(hap[P + 1500 + 120 * k:P + 1500 + 120 * k + 6000], rng) for k in range(5)}   # begin inside the insert
    reads.update(_reads_of(ref, P, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:{P}-{P} INS size=3000\n{novel}\n")
    base = dict(_row(type="INS", start=P, end=P, size=3000, ins_size=3000, support=5, reads=",".join(k for k in reads if k.startswith("l")),
                     refine_status="mixed", refine_tail=novel[-800:]), mixed_side="L", mixed_pos=P + 1)
    out = _run(pd.DataFrame([dict(base, alt_seq=_seq_id(novel))]), ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    r = out.iloc[0]
    assert r.graph_status == "demoted" and r.graph_hap == "row0>L", dict(r)
    assert r.type == "CLIP_L_ONLY" and int(r.start) == P + 1 and r.refine_status == "one_sided" and len(r.refine_tail) >= 200
    # a mixed row the graph cannot judge (its insert is not resolvable) keeps the pre-item outcome: the one-sided
    # rewrite at its unique junction with the deciding read's tail
    out2 = _run(pd.DataFrame([dict(base, alt_seq="")]), ref_fa, bam, ins_fastas=None)
    r2 = out2.iloc[0]
    assert r2.graph_status == "untested" and r2.type == "CLIP_L_ONLY" and int(r2.start) == P + 1, dict(r2)
    assert r2.refine_status == "one_sided" and r2.refine_tail == novel[-800:] and "graph untested" in r2.refine_note


def test_a_repeat_rows_operation_joins_the_compound_walk_its_reads_carry(tmp_path):
    """Round 28, 6b: a `repeat` row (both junctions placed inside repeat copies by refine) has no walk of its own, but
    its operation joins the compound walks with a neighbour and the reads carrying both operations are the evidence.
    M137's shape with the reinsertion row judged `repeat`: the compound DEL + INS is chosen, the INS is selected through
    it with refine's verdict kept (vcf prints a selected row whatever the verdict), and the row is never a walk alone."""
    df, ref_fa, bam, ins_fa, A, B = _m137_site(tmp_path, random.Random(139), repeat=True)
    out = _run(df, ref_fa, bam, ins_fastas=[ins_fa])
    ins = out.iloc[1]
    assert ins.graph_status == "selected" and ins.graph_hap == "row0+row1", list(out.graph_note)
    assert ins.type == "INS" and ins.refine_status == "repeat" and int(ins.graph_support) >= 5
    assert _chosen(out) == ["row0", "row0+row1"]         # the deletion alone and the compound; never the repeat row alone
    assert out.iloc[0].graph_status == "selected" and out.iloc[0].hap_group == "H1"
    # two repeat rows make no compound, and a repeat row no compound holds is untested with its verdict kept
    df2 = df.copy()
    df2.loc[0, "refine_status"] = "repeat"
    out2 = _run(df2, ref_fa, bam, ins_fastas=[ins_fa])
    assert list(out2.graph_status) == ["untested", "untested"] and list(out2.refine_status) == ["repeat", "repeat"]
    assert "repeat row" in out2.iloc[1].graph_note


def test_one_read_carrying_both_operations_makes_the_compound_a_candidate(tmp_path):
    """shuai (2026-10-09), round 28 6b: a compound walk is a CANDIDATE when one read fits it strictly better than
    every member; min_support stays the bar at choice time. Reads a1 / a2 cross A only and b1 / b2 cross B only (each
    fits its own walk and the compound alike), one read ab0 carries both: before, the compound needed min_support
    such reads and died, the choice was {A, B} with ab0 unexplained; now the compound is a candidate, explains all
    five reads with one walk and is chosen, every read exclusive to it."""
    rng = random.Random(140)
    ref = _rand(60000, rng)
    novel = _rand(300, rng)
    hap = ref[:30000] + ref[30200:33000] + novel + ref[33000:]        # A = DEL 30001-30200, B = INS 300 at 33000
    reads = {"ab0": _err(hap[26000:37000], rng)}
    reads.update({f"a{k}": _err(hap[25500 - 300 * k:32500 - 300 * k], rng) for k in (1, 2)})      # end before B's mark
    reads.update({f"b{k}": _err(hap[30700 + 300 * k:38000 + 300 * k], rng) for k in (1, 2)})      # begin after A's junction
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:33000-33000 INS size=300\n{novel}\n")
    df = pd.DataFrame([_row(type="DEL", start=30001, end=30200, size=200, support=3, reads="ab0,a1,a2"),
                       _row(type="INS", start=33000, end=33000, size=300, ins_size=300, support=3, reads="ab0,b1,b2", alt_seq=_seq_id(novel))])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert list(out.graph_status) == ["selected", "selected"], list(out.graph_note)
    assert list(out.graph_hap) == ["row0+row1", "row0+row1"] and "unexplained" not in out.iloc[0].graph_note
    assert list(out.hap_group) == ["H1", "H1"]
    assert _chosen(out) == ["row0+row1"]


def test_a_long_alleles_junction_joins_a_compound_with_a_neighbour_within_its_reach(tmp_path):
    """Round 28, 6c (M136, stress_prophage s3 537503 at a reach where 20 kb exceeds two flanks): a 25 kb insertion
    (> 2F at reach 8000) 600 bp past a 500 bp insertion of the same cell. Every read crossing the long insertion's
    left junction carries the short one too, so it fits neither the long walk's left junction form (the short
    insertion's mark is spanned, not crossed) nor the short walk (its clip into the insert is unexplained); compounds
    were built among pieces <= 2F only, so the junction died and the insertion was demoted to a BND at its right end.
    Now the long walk's junction form joins a compound with a short piece within 2F of THAT junction: the compound
    holds both junction forms (the near one extended by the neighbour) and the insertion stands through it."""
    rng = random.Random(136)
    ref = _rand(80000, rng)
    P = 40000
    Q = P - 600
    is2, novel = _rand(500, rng), _rand(25000, rng)
    hap = ref[:Q] + is2 + ref[Q:P] + novel + ref[P:]
    reads = {f"left{k}": _err(hap[Q - 3000 - 200 * k:Q + 5000 - 200 * k], rng) for k in range(5)}            # IS + left junction, 4 kb into the insert
    reads.update({f"right{k}": _err(hap[P + 25000 + 500 - 3000 - 200 * k:P + 25000 + 500 + 5000 - 200 * k], rng) for k in range(4)})
    reads.update({f"is{k}": _err(hap[Q - 6000 - 200 * k:Q + 400 + 100 * k], rng) for k in range(3)})          # the IS alone
    reads.update(_reads_of(ref, P, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:{Q}-{Q} INS size=500\n{is2}\n>c1:{P}-{P} INS size=25000\n{novel}\n")
    lefts = ",".join(k for k in reads if k.startswith("left"))
    df = pd.DataFrame([
        _row(type="INS", start=Q, end=Q, size=500, ins_size=500, support=8, reads=lefts + "," + ",".join(k for k in reads if k.startswith("is")), alt_seq=_seq_id(is2)),
        _row(type="INS", start=P, end=P, size=25000, ins_size=25000, support=9, reads=lefts + "," + ",".join(k for k in reads if k.startswith("right")), alt_seq=_seq_id(novel))])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    long_ = out.iloc[1]
    assert long_.graph_status == "selected" and long_.type == "INS" and int(long_.start) == P, list(out.graph_note)
    assert long_.graph_hap == "row0+row1" and int(long_.graph_support) >= 4
    assert out.iloc[0].graph_status == "selected"
    assert _chosen(out) == ["row0+row1"]


@pytest.mark.parametrize("into_b, linked", [(100, False), (900, True)])
def test_a_compounds_deciding_read_must_cross_a_junction_of_every_member(tmp_path, into_b, linked):
    """Round 28, 6b refined (R28_heuristic_components.md, fix A): a pair compound is a candidate only when a read
    fitting it strictly better than every member crosses a junction of EACH member row - the read carrying both
    operations is the compound's evidence. Reads a1 / a2 cross A only, b1 / b2 cross B only (ties between each member
    and the compound); the read `half` crosses A and runs `into_b` bases into B's insert. At 100 bp it does not cross
    B's junction (MARGIN 200 each side), yet it fits the compound strictly better than A (A cannot explain its last
    100 bases): before the fix that one read made the compound a candidate, and since every member read ties onto
    the compound its fit set welded the two members' interaction groups (2678_C C11 9 -> 24 candidates, the node
    budget ran out, 298116 was lost) and here the solver chose the compound, linking two operations no read joins.
    At 900 bp the read crosses B's junction too and the compound stands (the positive case)."""
    rng = random.Random(141)
    ref = _rand(60000, rng)
    novel = _rand(1200, rng)
    hap = ref[:30000] + ref[30200:33000] + novel + ref[33000:]        # A = DEL 30001-30200, B = INS 1200 at 33000
    reads = {"half": _err(hap[26000:32800 + into_b], rng)}           # B's insert begins at hap 32800
    reads.update({f"a{k}": _err(hap[25500 - 300 * k:32500 - 300 * k], rng) for k in (1, 2)})      # end before B's mark
    reads.update({f"b{k}": _err(hap[30700 + 300 * k:38000 + 300 * k], rng) for k in (1, 2)})      # begin after A's junction
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:33000-33000 INS size=1200\n{novel}\n")
    df = pd.DataFrame([_row(type="DEL", start=30001, end=30200, size=200, support=3, reads="half,a1,a2"),
                       _row(type="INS", start=33000, end=33000, size=1200, ins_size=1200, support=2, reads="b1,b2",
                            alt_seq=_seq_id(novel))])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert "solver=exact" in out.iloc[0].graph_note, list(out.graph_note)
    assert list(out.graph_status) == ["selected", "selected"], list(out.graph_note)
    if linked:
        assert _chosen(out) == ["row0+row1"]
    else:
        assert _chosen(out) == ["row0", "row1"], list(out.graph_note)
        assert list(out.graph_hap) == ["row0", "row1"]
# ------------------------------------------------------------------ three counting defects (2026-10-14, M171 / M172)
def test_a_demoted_row_counts_the_reads_crossing_its_own_junction(tmp_path):
    """M171: a two-sided row the graph demotes to a one-sided BND kept the UNION support of the original row (corpus:
    SUPPORT 18 beside GRAPH_SUPPORT 4). The demoted record's support, read list and identity statistics are the reads
    that cross the junction it is demoted to, the definition every other row uses (haplotype.crosses, graph.walk_support)."""
    rng = random.Random(95)
    ref = _rand(60000, rng)
    ins = _rand(3000, rng)
    hap = ref[:30000] + ins + ref[30000:]
    reads = {f"carR{k}": _err(hap[24000 + 300 * k:30800], rng) for k in range(4)}            # cross the left junction
    reads.update({"carL0": _err(hap[30000 + 3000 - 800:30000 + 3000 + 6000], rng)})           # the right junction: one read
    reads.update(_reads_of(ref, 30000, rng, 13, "ref"))                                       # reference reads
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:30000-30000 INS\n{ins}\n")
    names = list(reads)                                                                        # the union list: 18 reads
    df = pd.DataFrame([_row(type="INS", start=30000, end=30000, size=3000, ins_size=3000, alt_seq=_seq_id(ins),
                            support=18, support_l=9, support_r=9, reads=",".join(names), id_median=0.9, id_min=0.8,
                            status="tentative pair: paired by distance")])     # unclosed: the per-junction rule applies
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    r = out.iloc[0]
    assert r.graph_status == "demoted" and r.type == "CLIP_R_ONLY" and int(r.start) == 30000, r.graph_note
    assert int(r.graph_support) == 4
    assert int(r.support) == 4 and int(r.support_l) == 4 and int(r.support_r) == 0
    assert sorted(r.reads.split(",")) == [f"carR{k}" for k in range(4)]
    assert 0.99 <= float(r.id_min) <= float(r.id_median) <= 1.0           # the carriers' own identities, not the row's


def test_graph_af_counts_the_allele_and_the_reference_at_the_same_points(tmp_path):
    """M172: GRAPH_AF's denominator counted a deletion's reference reads at BOTH flanks (a reference read spanning the
    whole deletion once, but for a deletion longer than the reads the two flanks' reads add up) while a carrier is
    counted once at its single adjacency: 10 carriers against 10 + 10 flank reads gave 0.33. Counted the way the VCF's
    AF is (M120, `_alt_observations`: the allele and the reference at the same points, a deletion's adjacency at both
    of its reference positions): 20 / (20 + 20) = 0.5. GRAPH_REF stays the number of distinct reference reads."""
    rng = random.Random(7)
    ref = _rand(80000, rng)
    donor = ref[:30000] + ref[45000:]                                  # a 15 kb deletion, longer than any 8 kb read
    reads = _reads_of(donor, 30000, rng, 10, "car")
    reads.update(_reads_of(ref, 30000, rng, 10, "refL"))               # reference reads at the left flank only
    reads.update(_reads_of(ref, 45000, rng, 10, "refR"))               # ... and at the right flank only
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    df = pd.DataFrame([_row(type="DEL", start=30001, end=45000, size=15000, support=10,
                            reads=",".join(k for k in reads if k.startswith("car")))])
    out = _run(df, ref_fa, bam)
    r = out.iloc[0]
    assert r.graph_status == "selected" and int(r.graph_support) == 10 and int(r.graph_ref) == 20, r.graph_note
    assert abs(float(r.graph_af) - 0.5) < 1e-6


# ------------------------------------------------------------------- M180 (2026-11-04): a junction is physical

def test_a_tie_at_a_junction_two_alleles_share_counts_for_both():
    """M180, matrix level: walk a (an insertion at p) and walk b (a replacement ending at p with the same insert) hold
    one PHYSICAL right junction under two ids; 4 reads cross a's own left junction, 4 cross b's, 11 cross the shared
    junction and fit both equally. Each alone is feasible; both together were infeasible (the ties counted for nobody,
    support 0 / 0) and the solver kept one allele. With junction keys the ties count for both: 4 / 4, both chosen."""
    from finddel.graph import Cand, walk_rules
    R = 19
    E = np.full((R, 3), 5000.0); E[:, 0] = 0.0
    D = np.full((R, 3), np.inf)
    D[0:4, 1] = 2.0; D[4:8, 2] = 2.0
    D[8:19, 1] = 2.0; D[8:19, 2] = 2.0
    ref = Cand("ref", (), [], ref=True, kind="ref")
    a = Cand("row1", (1,), [], n_ops=2, junctions=[(1, 0), (1, 1)])
    b = Cand("row2", (2,), [], n_ops=2, junctions=[(2, 0), (2, 1)])
    XJ = [np.zeros((R, 0), dtype=bool), np.zeros((R, 2), dtype=bool), np.zeros((R, 2), dtype=bool)]
    XJ[1][0:4, 0] = True; XJ[2][4:8, 0] = True
    XJ[1][8:19, 1] = True; XJ[2][8:19, 1] = True
    keys_of = {(1, 0): frozenset({(29999, "R")}), (1, 1): frozenset({(30000, "L")}),
               (2, 0): frozenset({(27999, "R")}), (2, 1): frozenset({(30000, "L")})}
    w = np.array([0.0, 1.002, 1.002])
    rules = walk_rules([ref, a, b], set(), keys_of)
    _, feas_a, sup_a = evaluate_choice([0, 1], E, D, XJ, w, 2, rules)
    _, feas_ab, sup_ab = evaluate_choice([0, 1, 2], E, D, XJ, w, 2, rules)
    assert feas_a and sup_a[1] == 4
    assert feas_ab and sup_ab[1] == 4 and sup_ab[2] == 4, sup_ab
    chosen, support, proven = select(E, D, XJ, w, 2, rules=rules)
    assert proven and chosen == [0, 1, 2], (chosen, support)
    # without keys the old rule stands: the tie counts for nobody and the two cannot both be chosen
    _, feas_old, sup_old = evaluate_choice([0, 1, 2], E, D, XJ, w, 2, walk_rules([ref, a, b], set()))
    assert not feas_old and sup_old[1] == 0 and sup_old[2] == 0


def test_an_insertion_and_a_replacement_carrying_the_same_insert_both_stand(tmp_path):
    """M180, end to end (the overlap grid's SJR sites, sj_a0.3_0.1_d30_s1 REP 286466 / INS 288465): the same 9 kb
    insert as an INS at 30000 and as a REP 28001-30000. The insert is longer than a read, so a carrier crosses ONE
    junction; the reads at the shared right junction (insert | 30001) tie between the walks. Before: the INS was
    `unsupported` (own_crossing_fits=4/11, unexplained=4) beside the REP; now both are selected on their own left
    junctions' reads. With a 3 kb insert (reads crossing both junctions) both stood already."""
    rng = random.Random(180)
    ref = _rand(60000, rng)
    ins = _rand(9000, rng)
    d_ins = ref[:30000] + ins + ref[30000:]
    d_rep = ref[:28000] + ins + ref[30000:]
    reads = _reads_of(d_ins, 30000, rng, 4, "ail")
    reads.update(_reads_of(d_ins, 30000 + 9000, rng, 6, "air"))
    reads.update(_reads_of(d_rep, 28000, rng, 4, "arl"))
    reads.update(_reads_of(d_rep, 28000 + 9000, rng, 5, "arr"))
    reads.update(_reads_of(ref, 29000, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:30000-30000 INS\n{ins}\n>c1:28001-30000 REP\n{ins}\n")
    df = pd.DataFrame([
        _row(type="INS", start=30000, end=30000, size=9000, ins_size=9000, support=10, alt_seq=_seq_id(ins),
             reads=",".join(k for k in reads if k.startswith("ai"))),
        _row(type="REP", start=28001, end=30000, size=2000, ins_size=9000, support=9, alt_seq=_seq_id(ins),
             reads=",".join(k for k in reads if k.startswith("ar")))])
    out = _run(df, ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert list(out.graph_status) == ["selected", "selected"], list(out.graph_status)
    assert out.iloc[0].graph_support >= 4 and out.iloc[1].graph_support >= 4


def test_a_net_insertion_row_is_fitted_as_the_molecule_between_its_anchors_m213(tmp_path):
    """HG002 chr22 INS 31019812 (2026-12-04, M213): 124 + 292 bp inserted around an 84 bp spacer of the array, written
    by big-events as ONE insertion (M67: the net change, ALT = the payloads joined, POS = the first departure), 26
    reads. As a string that record is the molecule with the spacer moved across the second payload; the row's own
    reads paid that on top of their own edits (369-391 against budgets of 359-375) and the row was
    `graph_unsupported` with own_crossing_fits 0 / 0. The walk the reads are asked about is the molecule between
    the row's outer anchors (`junction_r`, `junction_l`, the pieces of `path`); a row that does not name it keeps
    the record's edit and, with these reads, stays unsupported."""
    rng = random.Random(213)
    ref = _rand(30000, rng)
    X, p1, p2 = 15000, _rand(124, rng), _rand(292, rng)       # X = the base before the material (1-based)
    hap = ref[:X] + p1 + ref[X:X + 84] + p2 + ref[X + 84:]
    reads = _reads_of(hap, X, rng, 5, "car")
    reads.update(_reads_of(ref, X, rng, 5, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:{X}-{X} INS ins_size=416 del_size=0 reads=5 by=junction_consensus\n{p1 + p2}\n")
    carriers = ",".join(n for n in reads if n.startswith("car"))
    row = _row(type="INS", start=X, end=X, size=416, ins_size=416, support=5, reads=carriers, alt_seq=_seq_id(p1 + p2),
               closed_by="junction_consensus", junction_r=X, junction_l=X + 85,
               path=f"ref:c1:{X - 9000}-{X}:+|novel:124|ref:c1:{X + 1}-{X + 84}:+|novel:292|ref:c1:{X + 85}-{X + 9000}:+")
    out = _run(pd.DataFrame([row]), ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert out.graph_status[0] == "selected" and int(out.graph_support[0]) == 5, out[list(COLUMNS)].to_dict("records")
    assert int(out.graph_ref[0]) == 5
    # the same row without the molecule's description: the record's edit, which its own reads do not fit
    out = _run(pd.DataFrame([dict(row, path="", junction_r=None, junction_l=None)]), ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert out.graph_status[0] == "unsupported", out[list(COLUMNS)].to_dict("records")
    # a repeat block inside the material is not rebuilt (its bases are not the reference's): the record's edit again
    out = _run(pd.DataFrame([dict(row, path=row["path"].replace(f"|ref:c1:{X + 1}-", f"|rep:c1:{X + 1}-"))]), ref_fa, bam,
               ins_fastas=[str(tmp_path / "ins.fa")])
    assert out.graph_status[0] == "unsupported"


def test_a_net_insertion_row_yields_to_the_rows_of_its_parts_m215(tmp_path):
    """M215 (2026-12-04): since M213 a net insertion row and the compound walk of the rows of its parts are ONE string,
    and the reads fit both alike (HG002 chr22 41140918: net row INS 305 against INS 176 at 41141093 + INS 128 at
    41141444, 20 reads on each, summed edits 1472 against 1476). They were not recognized as one walk (the forms
    differ in LENGTH by the reference between the net row's anchors and the parts, and `collapse_walks` compared
    lengths), so the solver chose, and one walk of one operation is cheaper than a compound of two: the net row was
    the record and the two insertions the benchmark writes were lost. The net row is the fallback description of
    an array's departures; where other rows spell the same string, they are the record and the net row their
    duplicate. Alone (M213's test above) the net row stands."""
    rng = random.Random(214)
    ref = _rand(30000, rng)
    X, p1, p2 = 15000, _rand(124, rng), _rand(292, rng)
    hap = ref[:X] + p1 + ref[X:X + 84] + p2 + ref[X + 84:]
    reads = _reads_of(hap, X, rng, 5, "car")
    reads.update(_reads_of(ref, X, rng, 5, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:{X}-{X} INS ins_size=416 del_size=0 reads=5 by=junction_consensus\n{p1 + p2}\n"
                                     f">c1:{X}-{X} INS ins_size=124 del_size=0 reads=5 by=junction_consensus\n{p1}\n"
                                     f">c1:{X + 84}-{X + 84} INS ins_size=292 del_size=0 reads=5 by=junction_consensus\n{p2}\n")
    carriers = ",".join(n for n in reads if n.startswith("car"))
    net = _row(type="INS", start=X, end=X, size=416, ins_size=416, support=5, reads=carriers, alt_seq=_seq_id(p1 + p2),
               closed_by="junction_consensus", junction_r=X, junction_l=X + 85,
               path=f"ref:c1:{X - 9000}-{X}:+|novel:124|ref:c1:{X + 1}-{X + 84}:+|novel:292|ref:c1:{X + 85}-{X + 9000}:+")
    part1 = _row(type="INS", start=X, end=X, size=124, ins_size=124, support=5, reads=carriers, alt_seq=_seq_id(p1),
                 closed_by="junction_consensus")
    part2 = _row(type="INS", start=X + 84, end=X + 84, size=292, ins_size=292, support=5, reads=carriers, alt_seq=_seq_id(p2),
                 closed_by="junction_consensus")
    for rows in ([net, part1, part2], [part1, net, part2], [part1, part2, net]):      # whatever the table order
        out = _run(pd.DataFrame(rows), ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
        by = {int(r["size"]): r for r in out.to_dict("records")}
        assert by[124]["graph_status"] == "selected" and by[292]["graph_status"] == "selected", out[list(COLUMNS)].to_dict("records")
        assert int(by[124]["graph_support"]) == 5 and int(by[292]["graph_support"]) == 5
        assert by[416]["graph_status"] == "duplicate", out[list(COLUMNS)].to_dict("records")


def test_a_small_event_beside_a_long_insertion_is_not_the_insertion_s_noise_m215(tmp_path):
    """The net length change is compared only for a pair with a net insertion row, and never for a walk against a
    compound holding all its rows. The first form of M215 (9a19fa2) compared it for every pair: the collapse budget
    grows with the longest allele, so the walk of a long insertion and the compound of that insertion with a small
    event near it were "one string" (HG002 chr22 23852614: INS 24,269 = INS 24,269 + DEL 89 at 23844977 =
    INS 24,269 + REP 754 / 527, the deletion's support 22 -> 8, 16 reads unexplained, the replacement a duplicate
    of the insertion). Here two haplotypes carry a 6 kb insertion, one of them also a 60 bp deletion 800 bp before
    it: two walks, and the deletion stands on the reads of its haplotype."""
    rng = random.Random(2141)
    ref = _rand(40000, rng)
    X, ins = 20000, _rand(6000, rng)
    hap_a = ref[:X] + ins + ref[X:]
    hap_b = ref[:X - 860] + ref[X - 800:X] + ins + ref[X:]
    reads = {}
    for name, hap, shift in (("ia", hap_a, 0), ("ib", hap_b, -60)):
        for k in range(5):
            st = X - 3500 + rng.randrange(2000) + shift
            reads[f"{name}{k}"] = _err(hap[st:st + 11000], rng)
    reads.update(_reads_of(ref, X, rng, 4, "ref"))
    ref_fa, bam = _mapped(tmp_path, ref, reads)
    (tmp_path / "ins.fa").write_text(f">c1:{X}-{X} INS ins_size=6000 del_size=0 reads=10 by=junction_consensus\n{ins}\n")
    both = ",".join(n for n in reads if n.startswith("i"))
    insr = _row(type="INS", start=X, end=X, size=6000, ins_size=6000, support=10, reads=both, alt_seq=_seq_id(ins),
                closed_by="junction_consensus")
    dele = _row(type="DEL", start=X - 859, end=X - 800, size=60, ins_size=0, support=5,
                reads=",".join(n for n in reads if n.startswith("ib")))
    out = _run(pd.DataFrame([insr, dele]), ref_fa, bam, ins_fastas=[str(tmp_path / "ins.fa")])
    assert list(out.graph_status) == ["selected", "selected"], out[list(COLUMNS)].to_dict("records")
    assert "~" not in out.graph_note[0] and "collapsed" not in out.graph_note[0], out.graph_note[0]
    assert int(out.graph_support[1]) == 5, out[list(COLUMNS)].to_dict("records")
