"""finddel/satellite.py: the satellite module rule shared by `finddel annotate` (class phage_satellite) and the
screen bench/satellite_screen/. Gene orders below are the real elements of the 2026-11-09 screen, reduced to their
marker categories (ladder/reports/satellite_screen_2026-11-09.md)."""
import os

import finddel.satellite as S


def _cats(n, **at):
    """n genes, categories at 1-based positions: _cats(24, terS=7, prirep=13, regulator=(20, 22, 23), int_tyr=24)."""
    cats = [set() for _ in range(n)]
    for cat, pos in at.items():
        for p in (pos if isinstance(pos, tuple) else (pos,)):
            cats[p - 1].add(cat)
    return cats


def _coords(n, step=700):
    return [(1 + i * step, (i + 1) * step - 50) for i in range(n)]


# ------------------------------------------------------------------ the module (the chain of marker genes)
def test_s_epidermidis_pici_module_spans_ters_to_the_integrase():
    # infant_18_3_C DEL_18 (16,787 bp, 24 CDS): TerS at gene 7, pri-rep at 13, three HTH repressors, integrase at 24.
    # A 15-gene window from the integrase missed the TerS 17 genes away; the chain (members <= 10 genes apart) does not.
    cats = _cats(24, terS=7, prirep=13, regulator=(20, 22, 23), int_tyr=24)
    m = S.satellite_module(cats, _coords(24))
    assert (m.lo, m.hi) == (6, 23) and m.core == ("prirep", "terS") and m.forbidden == 0 and m.terL == 0
    assert m.anchor_type == "tyr" and m.anchor_at_end
    j = S.judge_module(m, seq_len=16787)
    assert j.satellite and j.family == "PICI" and j.confidence == "high" and not j.composite and not j.cargo


def test_a_gap_above_ten_genes_breaks_the_chain():
    cats = _cats(30, terS=2, prirep=14, regulator=(20, 24, 28), int_tyr=30)   # 11 genes between TerS and the primase
    m = S.satellite_module(cats, _coords(30))
    assert m.lo == 13 and "terS" not in m.core and m.core == ("prirep",)
    assert not S.judge_module(m, seq_len=20000).satellite


def test_klebsiella_p4_module_beside_its_helper_is_a_composite():
    # infant_2_11_C REP_113 (56 kb): alpha primase, Ash, AlpA, Sid, Ogr/Delta, Psu, integrase at gene 12; a lambdoid
    # helper (TerS, TerL, portal, capsid, tails, holins) from gene 50 on
    cats = _cats(75, prirep=2, ash=5, alpA=6, sid=7, ogr_delta=8, psu=9, int_tyr=(12, 17), regulator=(30, 31),
                 terS=50, terL=51, portal=52, capsid=54, headtail=55, tail=(57, 58, 59, 60), holin=(45, 46))
    m = S.satellite_module(cats, _coords(75))
    assert m.lo == 1 and m.hi <= 31 and m.forbidden == 0 and m.terL == 0
    assert set(m.core) >= {"alpA", "ash", "sid", "ogr_delta", "psu", "prirep"}
    j = S.judge_module(m, seq_len=56009)
    assert j.satellite and j.family == "P4-like" and j.composite and "helper" in j.notes[0]


def test_a_prophage_layout_without_a_packaging_or_subversion_marker_is_not_a_satellite():
    # cow_bioreactor_2 292_L INS_2 (60 kb): integrase, HTH repressors, excisionase, primase at one end, the virion
    # block 50 genes later: the lambdoid gene order, not a satellite + helper
    cats = _cats(98, int_tyr=1, regulator=(5, 6, 10), alpA=9, prirep=21, terS=67, terL=69, portal=70, headtail=76)
    m = S.satellite_module(cats, _coords(98))
    assert m.core == ("alpA", "prirep") and m.virion_outside >= 2
    j = S.judge_module(m, seq_len=60400)
    assert not j.satellite and j.refused.startswith("prophage layout")


def test_a_virion_gene_within_five_genes_forbids_the_module():
    cats = _cats(20, int_tyr=1, alpA=3, prirep=5, tail=9)   # the tail gene is 4 genes past the last member
    m = S.satellite_module(cats, _coords(20))
    assert m.forbidden == 1
    assert "virion gene" in S.judge_module(m, seq_len=15000).refused


def test_cf_pici_keeps_its_own_capsid_terl_portal_and_head_tail_but_no_tail():
    # asthma_5_14_C DEL_33 (L. rhamnosus, 14.1 kb): head closure, head-tail connector, capsid, portal, TerL, TerS,
    # primase, three HTH, integrase; no tail / holin
    cats = _cats(22, headtail=(3, 4), capsid=5, portal=6, terL=8, terS=9, prirep=13, regulator=(19, 20, 21), int_tyr=22)
    m = S.satellite_module(cats, _coords(22))
    assert m.cfpici and m.tail_like == 0 and m.forbidden == 3   # portal + two head-tail genes are counted, then allowed
    j = S.judge_module(m, seq_len=14129)
    assert j.satellite and j.family == "cf-PICI"
    cats[15].add("tail")   # one tail gene in reach and the pattern is a phage, not a cf-PICI
    j = S.judge_module(S.satellite_module(cats, _coords(22)), seq_len=14129)
    assert not j.satellite


def test_relaxase_and_t4ss_exclude():
    cats = _cats(12, alpA=1, prirep=3, int_tyr=12)
    m = S.satellite_module(cats, _coords(12))
    assert S.judge_module(m, seq_len=10300, n_relaxase=1).refused.endswith("a mobilizable element")
    assert "ICE" in S.judge_module(m, seq_len=10300, n_t4ss=3).refused
    assert S.judge_module(m, seq_len=10300).satellite


def test_one_core_marker_is_unproven_and_ta_or_regulators_do_not_count():
    cats = _cats(12, int_ser=1, regulator=(2, 3), ta=5, prirep=7)
    m = S.satellite_module(cats, _coords(12))
    assert m.n_core == 1 and m.regulators == 2 and m.ta == 1
    assert S.judge_module(m, seq_len=9000).refused == "one core marker only"


def test_the_weak_primase_counts_only_beside_a_family_marker():
    weak = _cats(10, int_tyr=1, alpA=3, prirep_weak=5)
    assert S.satellite_module(weak, _coords(10)).core == ("alpA",)          # AAA ATPase alone: no primase
    with_ters = _cats(10, int_tyr=1, terS=3, prirep_weak=5)
    assert S.satellite_module(with_ters, _coords(10)).core == ("prirep", "terS")


def test_picji_is_a_label_on_a_module_inside_a_larger_element_never_a_size_rule():
    # infant_3_4_C REP_19 (34.8 kb): two integrases at the start, AlpA, primase, then 30 genes of fimbrial cargo
    cats = _cats(38, int_tyr=(1, 5), alpA=3, prirep=9)
    m = S.satellite_module(cats, _coords(38))
    j = S.judge_module(m, seq_len=34820)
    assert j.satellite and j.family == "PICJI-like" and j.cargo
    # the same module filling a small element is "minimal": nothing about size decides whether it IS a satellite
    small = S.satellite_module(_cats(9, int_tyr=1, alpA=3, prirep=5), _coords(9))
    js = S.judge_module(small, seq_len=6000)
    assert js.satellite and js.family == "minimal" and not js.cargo


def test_no_integrase_no_module():
    assert S.satellite_module(_cats(8, terS=2, prirep=4), _coords(8)) is None
    assert not S.judge_module(None, seq_len=5000).satellite


# ------------------------------------------------------------------ the HMM table and the product strings
DOMTBL = """#                                                                            --- full sequence --- -------------- this domain -------------   hmm coord   ali coord   env coord
# target name        accession   tlen query name           accession   qlen   E-value  score  bias   #  of  c-Evalue  i-Evalue  score  bias  from    to  from    to  from    to  acc description of target
#------------------- ---------- ----- -------------------- ---------- ----- --------- ------ ----- --- --- --------- --------- ------ ----- ----- ----- ----- ----- ----- ----- ---- ---------------------
FINDEL_001           -            392 Phage_integrase      PF00589.25   172   1.2e-40  138.0   0.0   1   1   2.0e-43   1.5e-40  137.4   0.0     1   172   210   388   210   388 0.95 Integrase
FINDEL_002           -            245 sid                  -            245   3.0e-09   35.0   0.0   1   1   1.0e-12   5.0e-09   34.1   0.0    10   160    12   165    10   168 0.88 -
FINDEL_003           -            245 sid                  -            245   3.0e-04   20.0   0.0   1   1   1.0e-06   5.0e-03   19.1   0.0    10    50    12    55    10    58 0.80 -
FINDEL_004           -            620 Toprim               PF01751.26    84   4.0e-08   33.0   0.0   1   1   2.0e-11   8.0e-08   32.0   0.0     2    84   300   380   299   381 0.90 -
FINDEL_004           -            620 zf-CHC2              PF01807.24    58   1.0e-12   47.0   0.0   1   1   5.0e-16   2.0e-12   46.0   0.0     1    58    30    88    30    88 0.97 -
FINDEL_005           -            140 Terminase_2          PF03592.19   118   2.0e-20   72.0   0.0   1   1   1.0e-23   4.0e-20   71.0   0.0     1   118     5   125     5   125 0.96 -
"""
TABLE = {"Phage_integrase": ("int_tyr", "ga"), "sid": ("sid", "evalue"), "Toprim": ("toprim", "ga"),
         "zf-CHC2": ("zf_chc2", "ga"), "Terminase_2": ("terS", "ga")}


def test_read_domtbl_applies_the_custom_filter_and_the_dnag_rule(tmp_path):
    p = tmp_path / "m.domtbl"
    p.write_text(DOMTBL)
    hits = S.read_domtbl(str(p), TABLE)
    assert set(hits["FINDEL_001"]) == {"int_tyr"}
    assert set(hits["FINDEL_002"]) == {"sid"}                       # i-evalue 5e-9, coverage 151/245 = 0.62
    assert "FINDEL_003" not in hits                                 # coverage 41/245 < 0.4: a custom hit must cover 40 %
    assert "prirep" in hits["FINDEL_004"]                            # Toprim AND zf-CHC2 in one protein = DnaG-type primase
    assert set(hits["FINDEL_005"]) == {"terS"}
    assert S.read_domtbl(str(tmp_path / "missing.domtbl"), TABLE) == {}


def test_product_strings_name_the_categories_bakta_names_reliably():
    assert S.product_categories("phage terminase small subunit P27 family") == {"terS"}
    assert S.product_categories("Terminase large subunit") == {"terL"}
    assert S.product_categories("head-tail connector protein") == {"headtail"}      # the joint, not a tail gene
    assert S.product_categories("phage tail tape measure protein") == {"tail"}
    assert S.product_categories("Pathogenicity island replication protein") == {"prirep"}
    assert S.product_categories("AlpA family transcriptional regulator") == {"alpA"}
    assert S.product_categories("Polarity suppression protein") == {"psu"}
    assert S.product_categories("Resolvase/invertase-type recombinase catalytic domain-containing protein") == {"int_ser"}
    assert S.product_categories("Site-specific integrase") == {"int_tyr"}
    assert S.product_categories("Site-specific recombinase XerC") == {"int_tyr"}      # a tyrosine recombinase
    assert S.product_categories("Recombinase family protein") == {"int_ser"}
    assert S.product_categories("hypothetical protein") == set()
    assert S.product_categories("tail-specific protease") == set()


def test_the_marker_set_is_built_and_every_profile_has_a_category():
    if not os.path.exists(S.MARKER_TABLE):
        import pytest
        pytest.skip("marker set not built on this machine")
    table = S.load_marker_table()
    assert len(table) >= 150 and table["Phage_integrase"] == ("int_tyr", "ga") and table["sid"] == ("sid", "evalue")
    assert all(cat in S.CATEGORIES for cat, _ in table.values())
