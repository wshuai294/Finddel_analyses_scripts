"""bench/evaluate.py: matching rule (TP / partial / mistyped / duplicate / FP), VCF reading, metrics."""
import importlib.util, os, sys
import pandas as pd
import pytest

spec = importlib.util.spec_from_file_location("evaluate", os.path.join(os.path.dirname(__file__), "..", "bench", "evaluate.py"))
ev = importlib.util.module_from_spec(spec); spec.loader.exec_module(ev)

VCF_HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"


def _truth(tmp_path):
    rows = [dict(contig="c1", start=10000, end=10000, type="INS", size=3000, ins_size=3000, af=1.0, seq="A" * 10, allele=""),
            dict(contig="c1", start=50001, end=60000, type="DEL", size=10000, ins_size=0, af=1.0, seq="", allele=""),
            dict(contig="c1", start=100001, end=105000, type="REP", size=5000, ins_size=3000, af=1.0, seq="C" * 10, allele=""),
            dict(contig="c1", start=200001, end=208000, type="INV", size=8000, ins_size=0, af=1.0, seq="", allele="")]
    p = tmp_path / "truth.tsv"; pd.DataFrame(rows).to_csv(p, sep="\t", index=False)
    return ev.read_truth(str(p))


def _vcf(tmp_path, name, records):
    p = tmp_path / name
    p.write_text(VCF_HEAD + "".join("\t".join(map(str, r)) + "\tGT\t./.\n" for r in records))
    return str(p)


def test_read_vcf_sizes_filters_and_bnd(tmp_path):
    recs = [("c1", 9999, "ins", "A", "A" + "T" * 3000, ".", "PASS", "SVTYPE=INS;SVLEN=3000;SUPPORT=5"),
            ("c1", 50000, "del", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=60000;SVLEN=-10000;SUPPORT=7"),
            ("c1", 200000, "inv", "N", "<INV>", "19", "PASS", "SVTYPE=INV;END=208000;SUPPORT=3"),       # SVIM style: no SVLEN
            ("c1", 300000, "bnd", "N", "N" + "A" * 900 + ".", ".", "PASS", "SVTYPE=BND;ONE_SIDED=R;PARTIAL_R=900;SUPPORT=4"),
            ("c1", 400000, "lb", "N", "<INS>", ".", "LOWER_BOUND", "SVTYPE=INS;SVLEN=2500;INSLEN=2500;LOWER_BOUND;SUPPORT=6"),
            ("c1", 500000, "low", "N", "<DEL>", ".", "LOW_IDENTITY", "SVTYPE=DEL;END=501000;SVLEN=-1000;SUPPORT=2"),
            ("c1", 550000, "weak", "N", "N" + "G" * 30000, ".", "WEAK_CLOSURE", "SVTYPE=INS;SVLEN=30000;INSLEN=30000;SUPPORT=60;CLOSURE=overlap;OVERLAP=333"),
            ("c1", 600000, "tiny", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=600030;SVLEN=-30;SUPPORT=9")]
    v = _vcf(tmp_path, "a.vcf", recs)
    f = ev.read_vcf(v, "Finddel")
    assert list(f.id) == ["ins", "del", "inv", "bnd", "lb", "weak"]    # LOW_IDENTITY out, 30 bp out, WEAK_CLOSURE kept with its size
    assert bool(f[f.id == "weak"].iloc[0].has_size) and int(f[f.id == "weak"].iloc[0]["size"]) == 30000
    assert int(f[f.id == "inv"].iloc[0]["size"]) == 8000 and bool(f[f.id == "inv"].iloc[0].has_size)
    assert not bool(f[f.id == "bnd"].iloc[0].has_size) and int(f[f.id == "bnd"].iloc[0]["size"]) == 900
    assert not bool(f[f.id == "lb"].iloc[0].has_size)
    c = ev.read_vcf(v, "cuteSV")
    assert list(c.id) == ["ins", "del", "inv", "bnd"]                  # competitors: PASS only


def test_matching_statuses(tmp_path):
    truth = _truth(tmp_path)
    recs = [("c1", 10000, "tp_ins", "A", "A" + "T" * 2900, ".", "PASS", "SVTYPE=INS;SVLEN=2900"),                 # ratio 0.97, dist 0 -> TP
            ("c1", 50000, "tp_del", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=60000;SVLEN=-10000"),            # TP
            ("c1", 50300, "dup_del", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=60250;SVLEN=-9950"),            # second call at an event already TP -> duplicate
            ("c1", 100000, "rep_as_del", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=105000;SVLEN=-5000"),      # competitor at a REP -> partial
            ("c1", 200000, "inv_small", "N", "<INV>", ".", "PASS", "SVTYPE=INV;END=204000;SVLEN=4000"),         # END 4 kb off (tol 800) -> not a candidate -> near truth -> mistyped
            ("c1", 700000, "fp", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=702000;SVLEN=-2000")]                # nothing near -> FP
    calls = ev.read_vcf(_vcf(tmp_path, "b.vcf", recs), "cuteSV")
    rows, status = ev.match_case(truth, calls, "cuteSV")
    by_type = {r["type"]: r for r in rows}
    assert by_type["INS"]["status"] == "TP" and by_type["INS"]["call_id"] == "tp_ins"
    assert by_type["DEL"]["status"] == "TP" and by_type["DEL"]["call_id"] == "tp_del"
    assert by_type["REP"]["status"] == "partial" and by_type["REP"]["call_id"] == "rep_as_del"
    assert by_type["INV"]["status"] == "FN"
    st = dict(zip(calls.id, status))
    assert st == {"tp_ins": "TP", "tp_del": "TP", "dup_del": "duplicate", "rep_as_del": "partial", "inv_small": "mistyped", "fp": "FP"}


def test_finddel_rep_and_lower_bound_and_size_ratio(tmp_path):
    truth = _truth(tmp_path)
    recs = [("c1", 100000, "rep_ok", "N", "<REP>", ".", "PASS", "SVTYPE=REP;END=105000;SVLEN=-5000;INSLEN=2900"),     # both ratios >= 0.7 -> TP
            ("c1", 9990, "ins_lb", "N", "<INS>", ".", "LOWER_BOUND", "SVTYPE=INS;SVLEN=1200;LOWER_BOUND"),            # right place, no size -> partial
            ("c1", 50010, "del_short", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=60010;SVLEN=-6000")]                 # ratio 0.6 -> mistyped
    calls = ev.read_vcf(_vcf(tmp_path, "c.vcf", recs), "Finddel")
    rows, status = ev.match_case(truth, calls, "Finddel")
    by_type = {r["type"]: r for r in rows}
    assert by_type["REP"]["status"] == "TP"
    assert by_type["INS"]["status"] == "partial"
    assert by_type["DEL"]["status"] == "mistyped"
    # a REP called by Finddel as a plain DEL is mistyped (Finddel reports replacements), unlike a competitor
    recs2 = [("c1", 100000, "rep_as_del", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=105000;SVLEN=-5000")]
    rows2, _ = ev.match_case(truth, ev.read_vcf(_vcf(tmp_path, "d.vcf", recs2), "Finddel"), "Finddel")
    assert {r["type"]: r["status"] for r in rows2}["REP"] == "mistyped"


def test_tolerance_scales_with_size(tmp_path):
    truth = _truth(tmp_path)
    # DEL of 10 kb: tol = 1000; a call 900 bp off at both ends is still a candidate (the event is seen: imprecise,
    # since 2026-09-23 a TP needs both breakpoints within 50 bp), 1100 bp is not (FN + FP)
    ok = [("c1", 49100, "near", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=59100;SVLEN=-10000")]
    far = [("c1", 48900, "far", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=58900;SVLEN=-10000")]
    r1, s1 = ev.match_case(truth, ev.read_vcf(_vcf(tmp_path, "e.vcf", ok), "SVIM"), "SVIM")
    r2, s2 = ev.match_case(truth, ev.read_vcf(_vcf(tmp_path, "f.vcf", far), "SVIM"), "SVIM")
    assert {r["type"]: r["status"] for r in r1}["DEL"] == "imprecise" and s1 == ["imprecise"]
    assert {r["type"]: r["status"] for r in r2}["DEL"] == "FN" and s2 == ["FP"]


def test_metrics_table_counts(tmp_path):
    truth = _truth(tmp_path)
    recs = [("c1", 10000, "a", "A", "A" + "T" * 3000, ".", "PASS", "SVTYPE=INS;SVLEN=3000"),
            ("c1", 700000, "b", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=702000;SVLEN=-2000")]
    calls = ev.read_vcf(_vcf(tmp_path, "g.vcf", recs), "SVIM")
    rows, status = ev.match_case(truth, calls, "SVIM")
    m = pd.DataFrame(rows); m["af"] = 1.0; m["depth"] = 30; m["set"] = "main"
    c = pd.DataFrame([dict(caller="SVIM", status=s, type=ty, size=int(sz), size_bin=ev.size_bin(int(sz)), af=1.0, depth=30, set="main")
                      for s, sz, ty in zip(status, calls["size"], calls["type"])])
    met = ev.metrics_table(m, c, "t")
    o = met[(met.stratum_kind == "overall")].iloc[0]
    assert (o.TP, o.FN, o.FP, o.mistyped, o.n_truth) == (1, 3, 1, 0, 4)
    assert o.precision_strict == 0.5 and o.recall == 0.25 and abs(o.f1 - 2 * 0.5 * 0.25 / 0.75) < 1e-3
    ins = met[(met.stratum_kind == "type") & (met.stratum == "INS")].iloc[0]
    assert ins.TP == 1 and ins.recall == 1.0
    assert ev.size_bin(499) == "50-500" and ev.size_bin(500) == "500-2k" and ev.size_bin(60000) == ">50k"
    assert not len(met[met.stratum_kind == "in_repeat"])          # column absent: the stratum is skipped, not empty-keyed

    rep = pd.DataFrame([dict(contig="c1", start=9000, end=11000, kind="interspersed")])
    assert ev.in_repeat(rep, "c1", 10000, 10000) == "yes"          # breakpoint inside the feature
    assert ev.in_repeat(rep, "c1", 700000, 702000) == "no"
    assert ev.in_repeat(rep, "c1", 8000, 9500) == "yes"            # one of the two breakpoints is enough
    assert ev.in_repeat(None, "c1", 10000, 10000) == "unknown"
    m["in_repeat"] = ["yes", "no", "no", "no"]; c["in_repeat"] = "yes"
    met2 = ev.metrics_table(m, c, "t")
    assert set(met2[met2.stratum_kind == "in_repeat"].stratum) == {"yes", "no"}


def test_deletions_are_left_aligned_before_matching(tmp_path):
    """A 300 bp deletion inside a 60 bp x 60 tandem array has 55 equivalent placements: the simulator cuts at one,
    a caller reports another, and the two are the same donor sequence. Both sides are left-aligned first."""
    from bench.evaluate import left_align
    import random
    rng = random.Random(11)
    flank = "".join(rng.choice("ACGT") for _ in range(4000))
    ref = flank + "TTTTGGGGCCCCAAAA" * 60 + "".join(rng.choice("ACGT") for _ in range(4000))
    arr_start = 4000 + 1                                                # 1-based first base of the array
    a1 = left_align(ref, arr_start + 16 * 20, arr_start + 16 * 20 + 79)  # 80 bases (5 units) missing, unit 21 on
    a2 = left_align(ref, arr_start + 16 * 40, arr_start + 16 * 40 + 79)  # the same 80 bases, unit 41 on
    assert a1 == a2, (a1, a2)
    assert a1[0] == arr_start, a1                                        # shifted to the first base of the array
    assert left_align(ref, 100, 199)[0] >= 90                            # random flank: nothing much to shift


def test_a_one_sided_call_matches_either_breakpoint(tmp_path):
    """A BND is ONE breakpoint and describes the event from whichever side its reads saw. At the right breakpoint
    of a replacement it was END - POS away from the truth's POS and scored `mistyped`, i.e. counted as a wrong
    record (grid v3 main_af0.2_d10_s1: finddel_BND_3 at 355187 carries the 3,002 bp inserted sequence of the
    replacement 350187-355186 in its tail)."""
    truth = _truth(tmp_path)
    recs = [("c1", 105000, "bnd_at_end", "N", "N" + "A" * 3000 + ".", ".", "PASS", "SVTYPE=BND;ONE_SIDED=R;PARTIAL_R=3000;SUPPORT=2")]
    calls = ev.read_vcf(_vcf(tmp_path, "b.vcf", recs), "Finddel")
    rows, status = ev.match_case(truth, calls, "Finddel")
    rep = [r for r in rows if r["type"] == "REP"][0]
    assert rep["status"] == "partial" and status == ["partial"]
    # a BND at neither breakpoint of the event is still not a detection of it
    far = ev.read_vcf(_vcf(tmp_path, "c.vcf", [("c1", 102500, "bnd_inside", "N", "N" + "A" * 900 + ".", ".", "PASS",
                                                "SVTYPE=BND;ONE_SIDED=R;PARTIAL_R=900;SUPPORT=2")]), "Finddel")
    rows2, status2 = ev.match_case(truth, far, "Finddel")
    assert [r for r in rows2 if r["type"] == "REP"][0]["status"] == "FN" and status2 != ["partial"]


def test_overlapping_truth_events_do_not_steal_each_others_record(tmp_path):
    """The cells stress test (2026-09-23): deletions carried by different cells overlap, so two truth events lie
    within each other's tolerance. Truth A (50001-60000) has no record, its overlapping neighbour B (50301-60600) has
    an exact one. Truth by truth, A (first in the table) took B's record as TP and B was FN; the assignment within a
    pass is global by distance now, so B keeps its record and A is the FN, whatever the row order."""
    for order in ((0, 1), (1, 0)):
        rows = [dict(contig="c1", start=50001, end=60000, type="DEL", size=10000, ins_size=0, af=0.2, seq="", allele=""),
                dict(contig="c1", start=50301, end=60600, type="DEL", size=10300, ins_size=0, af=0.1, seq="", allele="")]
        p = tmp_path / f"truth{order[0]}.tsv"; pd.DataFrame([rows[k] for k in order]).to_csv(p, sep="\t", index=False)
        truth = ev.read_truth(str(p))
        v = _vcf(tmp_path, f"b{order[0]}.vcf", [("c1", 50300, "delB", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=60600;SVLEN=-10300;SUPPORT=3")])
        m, st = ev.match_case(truth, ev.read_vcf(v, "Finddel"), "Finddel")
        by_start = {r["start"]: r["status"] for r in m}
        assert by_start[50301] == "TP" and by_start[50001] == "FN", (order, by_start)
        assert st == ["TP"]


def test_a_breakpoint_more_than_50_bp_off_is_imprecise_not_tp(tmp_path):
    """shuai 2026-09-23: a call whose breakpoint lies more than 50 bp from the truth's is not a correct call. The
    wide tolerance (max(500, 10 %)) still finds the event, so the record is `imprecise` (seen, wrong breakpoint) and
    counts against precision; within 50 bp at both breakpoints it is TP as before. A BND (partial) obeys the same
    bar."""
    truth = _truth(tmp_path)
    recs = [("c1", 50040, "del40", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=60045;SVLEN=-10005")]     # 40 / 45 bp off -> TP
    r, s = ev.match_case(truth, ev.read_vcf(_vcf(tmp_path, "h.vcf", recs), "SVIM"), "SVIM")
    assert {x["type"]: x["status"] for x in r}["DEL"] == "TP" and s == ["TP"]
    recs = [("c1", 50000, "del60", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=60060;SVLEN=-10060")]     # END 60 bp off -> imprecise
    r, s = ev.match_case(truth, ev.read_vcf(_vcf(tmp_path, "i.vcf", recs), "SVIM"), "SVIM")
    assert {x["type"]: x["status"] for x in r}["DEL"] == "imprecise" and s == ["imprecise"]
    recs = [("c1", 10070, "ins70", "A", "A" + "T" * 3000, ".", "PASS", "SVTYPE=INS;SVLEN=3000"),          # POS 70 bp off -> imprecise
            ("c1", 200100, "bnd", "N", "N" + "A" * 900 + ".", ".", "PASS", "SVTYPE=BND;ONE_SIDED=R;PARTIAL_R=900")]   # 100 bp off -> imprecise, not partial
    r, s = ev.match_case(truth, ev.read_vcf(_vcf(tmp_path, "j.vcf", recs), "Finddel"), "Finddel")
    st = {x["type"]: x["status"] for x in r}
    assert st["INS"] == "imprecise" and st["INV"] == "imprecise" and s == ["imprecise", "imprecise"]
    # a wider --tp-tol restores the old behaviour
    r, s = ev.match_case(truth, ev.read_vcf(_vcf(tmp_path, "j.vcf", recs), "Finddel"), "Finddel", tp_tol=500)
    assert s == ["TP", "partial"]
    # metrics: imprecise counts against precision_strict and precision_dedup, not against precision_lenient
    m = pd.DataFrame(r); m["af"] = 1.0; m["depth"] = 30; m["set"] = "main"
    c = pd.DataFrame([dict(caller="Finddel", status="imprecise", type="INS", size=3000, size_bin="2k-10k", af=1.0, depth=30, set="main")])
    o = ev.metrics_table(m[m.type == "INS"].assign(status="imprecise"), c, "t")
    o = o[o.stratum_kind == "overall"].iloc[0]
    assert o.imprecise == 1 and o.TP == 0 and o.precision_strict == 0.0 and o.precision_lenient == ""


def test_a_singleton_truth_row_is_no_event_to_recall_but_marks_a_manufactured_record(tmp_path):
    """simulate_is_family.py --singletons (2026-09-24): an insertion carried by ONE read is written to truth.tsv with
    singleton=1. It leaves the truth table (never FN, never TP) and a record at its site is FP, flagged
    at_singleton by the case loop (2678_C 485993: two single reads 402 bp apart became a 2-read BND)."""
    rows = [dict(contig="c1", start=50001, end=60000, type="DEL", size=10000, ins_size=0, af=0.2, seq="", allele="", cells="1,2", singleton=0),
            dict(contig="c1", start=80000, end=80000, type="INS", size=900, ins_size=900, af=0.01, seq="", allele="", cells="", singleton=1)]
    p = tmp_path / "truth.tsv"; pd.DataFrame(rows).to_csv(p, sep="\t", index=False)
    truth, sing = ev.split_singletons(ev.read_truth(str(p)))
    assert len(truth) == 1 and sing == [("c1", 80000)]
    v = _vcf(tmp_path, "s.vcf", [("c1", 50000, "del", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=60000;SVLEN=-10000;SUPPORT=3"),
                                 ("c1", 80010, "bnd", "N", "N" + "A" * 700 + ".", ".", "PASS", "SVTYPE=BND;ONE_SIDED=R;PARTIAL_R=700;SUPPORT=2")])
    m, st = ev.match_case(truth, ev.read_vcf(v, "Finddel"), "Finddel")
    assert [r["status"] for r in m] == ["TP"] and st == ["TP", "FP"]          # the singleton site's record is FP, not partial
    t2, _ = ev.split_singletons(ev.read_truth(str(p)).drop(columns=["singleton"]))
    assert len(t2) == 2                                                       # without the column nothing changes


def test_calls_at_a_circle_junction_are_their_own_status(tmp_path):
    """The circle set (simulate_is_family.py, 2026-09-25): a deleted element that also circulates. Its circle's reads
    run off the element's end through the att core into its start, so they clip at END + att (R) and at START (L) and
    make one-sided records there, or a DUP of [START, END] for a caller that reports one. Those are a real adjacency of
    a molecule that is not the chromosome: status circle_junction, taken out before matching (they must not become
    the DEL's duplicate, nor its `partial` when the DEL itself is missed) and never counted against precision. A CIRC
    row (circulating, never excised) is no event to recall. An opposite-orientation BND at the same place is the
    deletion's own breakpoint and is matched as before."""
    rows = [dict(contig="c1", start=50001, end=60000, type="DEL", size=10000, ins_size=0, af=0.2, seq="", allele="", cells="1,2", circle=1.0, att=20),
            dict(contig="c1", start=90001, end=95000, type="CIRC", size=5000, ins_size=0, af=0.0, seq="", allele="", cells="", circle=3.0, att=15),
            dict(contig="c1", start=20000, end=20000, type="INS", size=900, ins_size=900, af=0.3, seq="", allele="", cells="3", circle=0.0, att=0)]
    p = tmp_path / "truth.tsv"; pd.DataFrame(rows).to_csv(p, sep="\t", index=False)
    truth, sites = ev.split_circles(ev.read_truth(str(p)))
    assert list(truth.type) == ["DEL", "INS"] and sites == [("c1", 50001, 60000, 20), ("c1", 90001, 95000, 15)]
    v = _vcf(tmp_path, "c.vcf", [("c1", 50000, "del", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=60000;SVLEN=-10000;SUPPORT=3"),
                                 ("c1", 60020, "circR", "N", "N" + "A" * 700 + ".", ".", "PASS", "SVTYPE=BND;ONE_SIDED=R;PARTIAL_R=700;SUPPORT=9"),
                                 ("c1", 50001, "circL", "N", "." + "A" * 700 + "N", ".", "PASS", "SVTYPE=BND;ONE_SIDED=L;PARTIAL_L=700;SUPPORT=9"),
                                 ("c1", 60001, "ownL", "N", "." + "A" * 700 + "N", ".", "PASS", "SVTYPE=BND;ONE_SIDED=L;PARTIAL_L=700;SUPPORT=2"),
                                 ("c1", 90000, "dup", "N", "<DUP>", ".", "PASS", "SVTYPE=DUP;END=95000;SVLEN=5000;SUPPORT=12"),
                                 ("c1", 95000, "svim_bnd", "N", "N[c1:90001[", ".", "PASS", "SVTYPE=BND")])
    calls = ev.read_vcf(v, "Finddel")
    assert list(calls.side) == ["", "R", "L", "L", "", "R"]
    cj = [ev.at_circle_junction(c, sites) for _, c in calls.iterrows()]
    assert cj == [False, True, True, False, True, True]
    m, st = ev.match_case(truth, calls[[not x for x in cj]], "Finddel")
    assert [r["status"] for r in m] == ["TP", "FN"] and [r["circle"] for r in m] == [1.0, 0.0]
    assert st == ["TP", "duplicate"]                     # the deletion's own L breakpoint stays the DEL's second record


def test_insertions_with_an_att_core_are_left_aligned_before_matching(tmp_path):
    """An element integrated at a direct repeat O (an att core / TSD) reads hl O body O hr: "body O after O" (a
    caller anchored at the R junction) and "O body before O" (the simulator's truth) are one haplotype, |O| bp apart.
    Both are left-aligned (bcftools norm), so a 100 bp core is a TP and not an imprecise call."""
    import random
    rng = random.Random(4)
    hl = "".join(rng.choice("ACGT") for _ in range(3000))
    core = "".join(rng.choice("ACGT") for _ in range(100))
    hr = "".join(rng.choice("ACGT") for _ in range(3000))
    body = "".join(rng.choice("ACGT") for _ in range(2000))
    ref = hl + core + hr
    rf = tmp_path / "ref.fa"; rf.write_text(">c1\n" + ref + "\n")
    p_truth = len(hl)                         # base before O; insert O + body
    p_call = len(hl) + len(core)              # last base of O; insert body + O
    assert ev.left_align_insertion(ref, p_truth, core + body) == ev.left_align_insertion(ref, p_call, body + core)
    t = pd.DataFrame([dict(contig="c1", start=p_truth, end=p_truth, type="INS", size=2100, ins_size=2100, af=0.2,
                           seq=core + body, allele="")])
    tp = tmp_path / "truth.tsv"; t.to_csv(tp, sep="\t", index=False)
    truth = ev._normalize(ev.read_truth(str(tp)), ref, ("bp_pos", "bp_end"))
    v = _vcf(tmp_path, "c.vcf", [("c1", p_call, "ins", ref[p_call - 1], ref[p_call - 1] + body + core, ".", "PASS",
                                  "SVTYPE=INS;SVLEN=2100;SUPPORT=5")])
    calls = ev._normalize(ev.read_vcf(v, "Finddel"), ref, ("pos", "end"))
    rows, st = ev.match_case(truth, calls, "Finddel")
    assert st == ["TP"], st


def test_a_symbolic_insertion_still_matches_the_truth_as_written(tmp_path):
    """The truth insertion is left-aligned over its att core; a caller writing a symbolic <INS> at the position as
    the simulator wrote it cannot be left-aligned and is matched against that position (pos_raw)."""
    import random
    rng = random.Random(8)
    hl = "".join(rng.choice("ACGT") for _ in range(3000)); hr = "".join(rng.choice("ACGT") for _ in range(3000))
    core = "".join(rng.choice("ACGT") for _ in range(100)); body = "".join(rng.choice("ACGT") for _ in range(2000))
    ref = hl + core + hr
    p_rc = len(hl) + len(core)                 # truth written at the R junction: body + O after O
    t = pd.DataFrame([dict(contig="c1", start=p_rc, end=p_rc, type="INS", size=2100, ins_size=2100, af=0.2, seq=body + core, allele="")])
    tp = tmp_path / "truth.tsv"; t.to_csv(tp, sep="\t", index=False)
    truth = ev._normalize(ev.read_truth(str(tp)), ref, ("bp_pos", "bp_end"))
    assert int(truth.iloc[0].bp_pos) <= len(hl)                 # left-aligned over the core
    v = _vcf(tmp_path, "s.vcf", [("c1", p_rc, "ins", "N", "<INS>", ".", "PASS", "SVTYPE=INS;SVLEN=2100;SUPPORT=5")])
    calls = ev._normalize(ev.read_vcf(v, "sniffles2"), ref, ("pos", "end"))
    rows, st = ev.match_case(truth, calls, "sniffles2")
    assert st == ["TP"], st


def test_case_contigs_scores_only_the_listed_contigs(tmp_path):
    """--case-contigs: a competitor's call on a relative's contig of the F2 / F3 reference (strain_v1) is not a record of
    the case; the truth lives on host_win. restrict_to_contigs keeps the listed contigs' calls, refuses a missing or
    empty list, and the CLI drops the off-contig FP end to end."""
    import subprocess
    (tmp_path / "contigs.txt").write_text("host_win\n")
    calls = pd.DataFrame([dict(contig="host_win", pos=1, end=1, type="INS", size=100, ins_size=None, has_size=True, filter="PASS",
                               support=3, id="a", side="", ins_seq="", ins_equiv=False),
                          dict(contig="rel_ctg", pos=5, end=5, type="INS", size=100, ins_size=None, has_size=True, filter="PASS",
                               support=3, id="b", side="", ins_seq="", ins_equiv=False)])
    kept = ev.restrict_to_contigs(calls, str(tmp_path / "contigs.txt"))
    assert list(kept.id) == ["a"]
    assert len(ev.restrict_to_contigs(calls.iloc[0:0], str(tmp_path / "contigs.txt"))) == 0
    with pytest.raises(SystemExit):
        ev.restrict_to_contigs(calls, str(tmp_path / "nope.txt"))
    (tmp_path / "empty.txt").write_text("\n")
    with pytest.raises(SystemExit):
        ev.restrict_to_contigs(calls, str(tmp_path / "empty.txt"))
    # end to end: truth on host_win, a caller with one TP on host_win and one call on rel_ctg
    rows = [dict(contig="host_win", start=10000, end=10000, type="INS", size=3000, ins_size=3000, af=1.0, seq="A" * 10, allele="")]
    pd.DataFrame(rows).to_csv(tmp_path / "truth.tsv", sep="\t", index=False)
    _vcf(tmp_path, "sim.finddel.vcf", [("host_win", 10000, "ins", "A", "A" + "T" * 3000, ".", "PASS", "SVTYPE=INS;SVLEN=3000;SUPPORT=5"),
                                      ("rel_ctg", 777, "x", "A", "A" + "T" * 3000, ".", "PASS", "SVTYPE=INS;SVLEN=3000;SUPPORT=5")])
    pd.DataFrame([dict(case_dir=str(tmp_path), set="t", af=1.0, depth=20, seed=1)]).to_csv(tmp_path / "man.tsv", sep="\t", index=False)
    script = os.path.join(os.path.dirname(__file__), "..", "bench", "evaluate.py")
    for flag, n_calls, fp in (([], 2, 1), (["--case-contigs"], 1, 0)):
        out = tmp_path / ("out" + ("_cc" if flag else ""))
        subprocess.run([sys.executable, script, "--manifest", str(tmp_path / "man.tsv"), "--run", "r", "--out-dir", str(out)] + flag,
                       check=True, capture_output=True)
        c = pd.read_csv(out / "r_calls.tsv", sep="\t")
        assert len(c) == n_calls and int((c.status == "FP").sum()) == fp
        m = pd.read_csv(out / "r_matches.tsv", sep="\t")
        assert list(m.status) == ["TP"]
