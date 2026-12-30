"""finddel/annotate.py: sequence extraction, tool-output parsing, the rule table and the two tables.

Everything here runs without bakta or geNomad: the parsers are fed synthetic tool output with the real headers,
the classifier is fed Evidence objects directly. The one end-to-end check on the Sacchari-3 example is guarded by
the binaries, the databases and FINDDEL_SLOW_TESTS.
"""
import os
import pathlib
import shutil

import pytest

from finddel import annotate as A
from finddel import satellite as SAT

CTG = "ctg1"
VCF_HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"


def _ref(tmp_path, seq):
    import pysam
    p = tmp_path / "ref.fa"
    p.write_text(f">{CTG}\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    pysam.faidx(str(p))
    return str(p)


def _vcf(tmp_path, rows, name="in.vcf"):
    p = tmp_path / name
    p.write_text(VCF_HEADER + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return str(p)


def _seq(n, seed=1):
    import random
    rnd = random.Random(seed)
    return "".join(rnd.choice("ACGT") for _ in range(n))


# ------------------------------------------------------------------ sequence extraction
def test_del_sequence_comes_from_the_reference(tmp_path):
    ref = _seq(3000)
    fa = _ref(tmp_path, ref)
    # POS = anchor base (start - 1), the deleted segment is the 1-based closed interval [POS+1, END]
    vcf = _vcf(tmp_path, [[CTG, 1000, "finddel_DEL_1", "<DEL>", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=2000;SVLEN=-1000"]])
    svs = A.load_sv_sequences(vcf, fa, min_len=10)
    assert len(svs) == 1
    assert svs[0].seq == ref[1000:2000]
    assert len(svs[0].seq) == 1000 == abs(svs[0].svlen)
    assert svs[0].seq_source == "reference_deleted_segment"


def test_del_ref_field_and_reference_agree(tmp_path):
    ref = _seq(3000, seed=2)
    fa = _ref(tmp_path, ref)
    ref_field = ref[999:2000]  # anchor + deleted segment, as vcf_out.py writes it
    vcf = _vcf(tmp_path, [[CTG, 1000, "finddel_DEL_1", ref_field, ref[999], ".", "PASS",
                           "SVTYPE=DEL;END=2000;SVLEN=-1000"]])
    svs = A.load_sv_sequences(vcf, fa, min_len=10)
    assert svs[0].seq == ref_field[1:]


def test_ins_alt_anchor_is_stripped_and_symbolic_skipped(tmp_path):
    ref = _seq(3000, seed=3)
    fa = _ref(tmp_path, ref)
    ins = _seq(800, seed=4)
    vcf = _vcf(tmp_path, [
        [CTG, 500, "finddel_INS_1", ref[499], ref[499] + ins, ".", "PASS", "SVTYPE=INS;END=500;SVLEN=800;INSLEN=800"],
        [CTG, 900, "finddel_INS_2", ref[899], "<INS>", ".", "LOWER_BOUND", "SVTYPE=INS;END=900;SVLEN=5000;INSLEN=5000;LOWER_BOUND"],
        [CTG, 1500, "finddel_REP_3", ref[1499], "<REP>", ".", "PASS", "SVTYPE=REP;END=1700;SVLEN=-200;INSLEN=900"],
    ])
    svs = A.load_sv_sequences(vcf, fa, min_len=10)
    assert [s.sv_id for s in svs] == ["finddel_INS_1"]
    assert svs[0].seq == ins and len(svs[0].seq) == svs[0].inslen
    assert svs[0].seq_source == "alt_inserted_sequence"


def test_resolved_rep_keeps_only_the_insert(tmp_path):
    ref = _seq(3000, seed=5)
    fa = _ref(tmp_path, ref)
    ins = _seq(400, seed=6)
    vcf = _vcf(tmp_path, [[CTG, 1000, "finddel_REP_1", ref[999:1500], ref[999] + ins, ".", "PASS",
                           "SVTYPE=REP;END=1500;SVLEN=-500;INSLEN=400"]])
    svs = A.load_sv_sequences(vcf, fa, min_len=10)
    assert svs[0].seq == ins and svs[0].seq_source == "alt_inserted_sequence"


def test_bnd_excluded_by_default_included_on_request(tmp_path):
    ref = _seq(3000, seed=7)
    fa = _ref(tmp_path, ref)
    tail_r, tail_l = _seq(600, seed=8), _seq(700, seed=9)
    vcf = _vcf(tmp_path, [
        [CTG, 700, "finddel_BND_1", ref[699], ref[699] + tail_r + ".", ".", "PASS", "SVTYPE=BND;ONE_SIDED=R;PARTIAL_R=600"],
        [CTG, 1200, "finddel_BND_2", ref[1199], "." + tail_l + ref[1199], ".", "PASS", "SVTYPE=BND;ONE_SIDED=L;PARTIAL_L=700"],
    ])
    assert A.load_sv_sequences(vcf, fa, min_len=10) == []
    svs = A.load_sv_sequences(vcf, fa, min_len=10, include_bnd=True)
    assert [s.seq for s in svs] == [tail_r, tail_l]
    assert {s.seq_source for s in svs} == {"bnd_tail"}


def test_multi_allelic_bnd_gets_one_record_per_allele(tmp_path):
    ref = _seq(2000, seed=10)
    fa = _ref(tmp_path, ref)
    a1, a2 = _seq(500, seed=11), _seq(900, seed=12)
    alt = ",".join(ref[499] + t + "." for t in (a1, a2))
    vcf = _vcf(tmp_path, [[CTG, 500, "finddel_BND_1", ref[499], alt, ".", "PASS", "SVTYPE=BND;ONE_SIDED=R;ALLELES=2"]])
    svs = A.load_sv_sequences(vcf, fa, min_len=10, include_bnd=True)
    assert [s.sv_id for s in svs] == ["finddel_BND_1.1", "finddel_BND_1.2"]
    assert [s.seq for s in svs] == [a1, a2]


def test_inv_is_not_annotated(tmp_path):
    ref = _seq(2000, seed=13)
    fa = _ref(tmp_path, ref)
    vcf = _vcf(tmp_path, [[CTG, 500, "finddel_INV_1", ref[499], "<INV>", ".", "PASS", "SVTYPE=INV;END=1500;SVLEN=1000"]])
    assert A.load_sv_sequences(vcf, fa, min_len=10) == []


def test_min_len_filter(tmp_path):
    ref = _seq(2000, seed=14)
    fa = _ref(tmp_path, ref)
    ins = _seq(120, seed=15)
    vcf = _vcf(tmp_path, [[CTG, 500, "finddel_INS_1", ref[499], ref[499] + ins, ".", "PASS",
                           "SVTYPE=INS;END=500;SVLEN=120;INSLEN=120"]])
    assert A.load_sv_sequences(vcf, fa, min_len=200) == []
    assert len(A.load_sv_sequences(vcf, fa, min_len=100)) == 1


def test_invalid_bases_rejected_with_the_sv_id(tmp_path):
    ref = _seq(2000, seed=16)
    fa = _ref(tmp_path, ref)
    vcf = _vcf(tmp_path, [[CTG, 500, "finddel_INS_9", ref[499], ref[499] + "ACGT" * 60 + "XXXX", ".", "PASS",
                           "SVTYPE=INS;END=500;SVLEN=244;INSLEN=244"]])
    with pytest.raises(ValueError, match="finddel_INS_9"):
        A.load_sv_sequences(vcf, fa, min_len=10)


def test_fasta_ids_fall_back_when_genomad_would_be_ambiguous():
    mk = lambda i: A.SvSeq(sv_id=i, contig=CTG, pos=1, end=1, svtype="INS", svlen=1, inslen=1,
                           seq_source="alt_inserted_sequence", seq="ACGT", info={}, filt="PASS")
    svs = [mk("finddel_INS_3"), mk("finddel_INS_3_1")]
    A.assign_fasta_ids(svs, log=lambda m: None)
    assert [s.fasta_id for s in svs] == ["sv0001", "sv0002"]
    svs = [mk("finddel_INS_3"), mk("finddel_DEL_1")]
    A.assign_fasta_ids(svs, log=lambda m: None)
    assert [s.fasta_id for s in svs] == ["finddel_INS_3", "finddel_DEL_1"]


def test_duplicate_ids_fall_back():
    mk = lambda i: A.SvSeq(sv_id=i, contig=CTG, pos=1, end=1, svtype="INS", svlen=1, inslen=1,
                           seq_source="alt_inserted_sequence", seq="ACGT", info={}, filt="PASS")
    svs = [mk("x"), mk("x")]
    A.assign_fasta_ids(svs, log=lambda m: None)
    assert [s.fasta_id for s in svs] == ["sv0001", "sv0002"]


# ------------------------------------------------------------------ tool-output parsers
BAKTA_TSV = """# Annotated with Bakta
# Software: v1.12.1
# Database: v6.0, full
# DOI: 10.1099/mgen.0.000685
# URL: github.com/oschwengers/bakta
#Sequence Id\tType\tStart\tStop\tStrand\tLocus Tag\tGene\tProduct\tDbXrefs
finddel_INS_3\tcds\t100\t1200\t+\tFINDEL_00001\ttnp\tIS3 family IS150 transposase\tIS:IS150, SO:0001217, UniRef:UniRef50_X
finddel_INS_3\tcds\t1300\t1900\t-\tFINDEL_00002\t\thypothetical protein\tSO:0001217
finddel_INS_3\ttRNA\t2000\t2075\t+\tFINDEL_00003\t\ttRNA-Gln(ttg)\t
finddel_INS_3\toriT\t2100\t2350\t+\t\t\torigin of transfer\t
finddel_DEL_1\tcds\t50\t900\t+\tFINDEL_00010\thsdR\ttype I restriction enzyme HsdR subunit\tVFDB:VFG000001, VFDB:VFC0235
finddel_DEL_1\tcrispr\t1000\t1400\t+\t\t\tCRISPR array\t
finddel_DEL_1\tcrispr-repeat\t1000\t1028\t+\t\t\tCRISPR repeat\t
finddel_DEL_1\tcrispr-spacer\t1029\t1060\t+\t\t\tCRISPR spacer\t
"""


def test_parse_bakta_tsv(tmp_path):
    p = tmp_path / "finddel_sv.tsv"
    p.write_text(BAKTA_TSV)
    feats = A.parse_bakta_tsv(str(p))
    assert set(feats) == {"finddel_INS_3", "finddel_DEL_1"}
    f = feats["finddel_INS_3"][0]
    assert f.ftype == "cds" and f.start == 100 and f.stop == 1200 and f.gene == "tnp"
    assert f.db_xrefs == ("IS:IS150", "SO:0001217", "UniRef:UniRef50_X")  # ', ' separated
    assert [x.ftype for x in feats["finddel_DEL_1"]] == ["cds", "crispr", "crispr-repeat", "crispr-spacer"]


def test_bakta_product_prefixes_do_not_break_the_regexes():
    f = A.Feature("x", "cds", 1, 100, "+", "T", "", "(3' truncated) IS3 family IS150 transposase")
    assert "transposase" in A.tag_gene(f)
    f = A.Feature("x", "cds", 1, 100, "+", "T", "", "(pseudo) integrase")
    assert "integrase" in A.tag_gene(f)


def test_pfam_domain_families_are_recognised():
    # Pfam names are '_'-separated, so a plain \bintegrase\b never matches "Integrase_H2C2" (the RHZ 965 kb
    # retroelement, which the curators labelled retrotransposon-related, hangs on exactly this)
    f = A.Feature("x", "cds", 1, 900, "+", "T", "", "hypothetical protein", (), ("RT_RNaseH", "Integrase_H2C2"))
    assert "integrase" in A.tag_gene(f)
    assert "transposase" in A.tag_gene(A.Feature("x", "cds", 1, 9, "+", "T", "", "hypothetical protein", (),
                                                 ("DDE_Tnp_1",)))
    assert "phage_structural" in A.tag_gene(A.Feature("x", "cds", 1, 9, "+", "T", "", "hypothetical protein", (),
                                                      ("Terminase_1",)))


def test_phage_shock_protein_is_not_structural():
    assert "phage_structural" not in A.tag_gene(A.Feature("x", "cds", 1, 9, "+", "T", "pspA", "phage shock protein A"))
    assert "phage_structural" in A.tag_gene(A.Feature("x", "cds", 1, 9, "+", "T", "", "phage major capsid protein"))


def _genomad_tree(tmp_path, prefix="finddel_sv"):
    d = tmp_path / "genomad"
    (d / f"{prefix}_aggregated_classification").mkdir(parents=True)
    (d / f"{prefix}_aggregated_classification" / f"{prefix}_aggregated_classification.tsv").write_text(
        "seq_name\tchromosome_score\tplasmid_score\tvirus_score\n"
        "finddel_INS_3\t0.0500\t0.9000\t0.0500\n"
        "finddel_DEL_1\t0.9500\t0.0300\t0.0200\n"
        "finddel_INS_3_1\t0.1000\t0.1000\t0.8000\n")
    (d / f"{prefix}_summary").mkdir()
    (d / f"{prefix}_summary" / f"{prefix}_plasmid_summary.tsv").write_text(
        "seq_name\tlength\ttopology\tn_genes\tgenetic_code\tplasmid_score\tfdr\tn_hallmarks\tmarker_enrichment\t"
        "conjugation_genes\tamr_genes\n"
        "finddel_INS_3\t12000\tNo terminal repeats\t14\t11\t0.9000\tNA\t2\t5.4\tMOBP1;t4cp1\tNA\n")
    (d / f"{prefix}_summary" / f"{prefix}_virus_summary.tsv").write_text(
        "seq_name\tlength\ttopology\tcoordinates\tn_genes\tgenetic_code\tvirus_score\tfdr\tn_hallmarks\t"
        "marker_enrichment\ttaxonomy\n")
    (d / f"{prefix}_annotate").mkdir()
    (d / f"{prefix}_annotate" / f"{prefix}_genes.tsv").write_text(
        "gene\tstart\tend\tlength\tstrand\tgc_content\tgenetic_code\trbs_motif\tmarker\tevalue\tbitscore\tuscg\t"
        "plasmid_hallmark\tvirus_hallmark\ttaxid\ttaxname\tannotation_conjscan\tannotation_amr\t"
        "annotation_accessions\tannotation_description\n"
        "finddel_INS_3_1\t100\t1200\t1101\t1\t0.5\t11\tNA\tGENOMAD.001\t1e-30\t120\t0\t1\t0\t1\tBacteria\tNA\tNA\tPF00001\tIS3 transposase\n"
        "finddel_INS_3_2\t1300\t1900\t601\t-1\t0.5\t11\tNA\tNA\tNA\tNA\t0\t1\t0\tNA\tNA\tMOBP1\tNA\tNA\tNA\n"
        "finddel_DEL_1_1\t50\t900\t851\t1\t0.5\t11\tNA\tGENOMAD.002\t1e-20\t90\t1\t0\t0\tNA\tNA\tNA\tNF000270\tNA\trestriction enzyme\n")
    (d / f"{prefix}_find_proviruses").mkdir()
    (d / f"{prefix}_find_proviruses" / f"{prefix}_provirus.tsv").write_text(
        "seq_name\tsource_seq\tstart\tend\tlength\tn_genes\tv_vs_c_score\tin_seq_edge\tintegrases\n"
        "finddel_DEL_1|provirus_1\tfinddel_DEL_1\t100\t5099\t5000\t8\t1.2\tNo\t1\n")
    return str(d)


def test_parse_genomad_tables(tmp_path):
    g = A.parse_genomad(_genomad_tree(tmp_path))
    assert g.ran
    # every sequence has a score, including one that reaches no summary
    assert g.scores["finddel_DEL_1"] == (0.95, 0.03, 0.02)
    assert g.flag == {"finddel_INS_3": "plasmid"}
    assert g.summary["finddel_INS_3"]["marker_enrichment"] == "5.4"
    # gene -> sequence is rsplit('_', 1): an id ending in _1 must not swallow another sequence's genes
    assert [x.gene for x in g.genes["finddel_INS_3"]] == ["finddel_INS_3_1", "finddel_INS_3_2"]
    assert sum(x.plasmid_hallmark for x in g.genes["finddel_INS_3"]) == 2
    assert [x.conjscan for x in g.genes["finddel_INS_3"]] == ["", "MOBP1"]
    assert g.genes["finddel_DEL_1"][0].amr == "NF000270"
    assert g.provirus["finddel_DEL_1"] == [(100, 5099, 1)]


def test_evidence_joins_bakta_and_genomad(tmp_path):
    p = tmp_path / "finddel_sv.tsv"
    p.write_text(BAKTA_TSV)
    feats = A.parse_bakta_tsv(str(p))
    g = A.parse_genomad(_genomad_tree(tmp_path))
    sv = A.SvSeq(sv_id="finddel_INS_3", contig=CTG, pos=1, end=1, svtype="INS", svlen=2400, inslen=2400,
                 seq_source="alt_inserted_sequence", seq=_seq(2400), info={}, filt="PASS", fasta_id="finddel_INS_3")
    ev, rows = A.collect_evidence(sv, feats["finddel_INS_3"], g, ran_bakta=True, ran_genomad=True)
    assert ev.n_cds == 2 and ev.n_hypothetical == 1 and ev.n_trna == 1 and ev.has_orit
    assert ev.n_is == 1 and ev.is_families == ("IS150",) and ev.n_transposase == 1
    assert ev.plasmid_score == 0.9 and ev.genomad_flag == "plasmid" and ev.gn_plasmid_hallmarks == 2
    assert ev.n_relaxase == 1 and ev.conjscan_values == ("MOBP1",)
    assert len(rows) == 4 and rows[0]["genomad_gene"] == "finddel_INS_3_1"
    assert "IS" in rows[0]["tags"] and "transposase" in rows[0]["tags"]


def test_genes_file_rows_are_ordered_and_tagged(tmp_path):
    p = tmp_path / "finddel_sv.tsv"
    p.write_text(BAKTA_TSV)
    feats = A.parse_bakta_tsv(str(p))
    sv = A.SvSeq(sv_id="finddel_DEL_1", contig=CTG, pos=1, end=1, svtype="DEL", svlen=-1500, inslen=0,
                 seq_source="reference_deleted_segment", seq=_seq(1500), info={}, filt="PASS",
                 fasta_id="finddel_DEL_1")
    ev, rows = A.collect_evidence(sv, feats["finddel_DEL_1"], A.GenomadTables(), ran_bakta=True, ran_genomad=False)
    assert [r["gene_index"] for r in rows] == [1, 2, 3, 4]
    assert [r["start"] for r in rows] == sorted(r["start"] for r in rows)
    assert "defense" in rows[0]["tags"] and "virulence" in rows[0]["tags"]
    assert ev.n_crispr == 1 and ev.n_defense >= 2 and ev.n_virulence == 1


# ------------------------------------------------------------------ the rule table
def _ev(**kw):
    kw.setdefault("ran_bakta", True)
    kw.setdefault("ran_genomad", True)
    kw.setdefault("seq_len", 10000)
    return A.Evidence(fasta_id="x", **kw)


def test_classify_is_transposon_small():
    c = A.classify(_ev(seq_len=1300, n_cds=1, n_is=1, n_transposase=1, is_families=("IS150",)))
    assert (c.sv_class, c.rule, c.confidence) == ("IS_transposon", "R1_is_small", "high")
    assert "n_is=1" in c.evidence


def test_classify_prophage_strong():
    c = A.classify(_ev(seq_len=42000, n_cds=60, n_phage_structural=12, n_phage_core=3, n_integrase=1,
                       gn_virus_hallmarks=4, genomad_flag="virus", virus_score=0.98))
    assert (c.sv_class, c.rule, c.confidence) == ("prophage", "R2_prophage_strong", "high")


def test_classify_ice_beats_plasmid():
    c = A.classify(_ev(seq_len=28000, n_cds=31, n_t4ss=6, n_relaxase=1, n_integrase=1, genomad_flag="plasmid",
                       plasmid_score=0.85, gn_plasmid_hallmarks=1,
                       conjscan_values=("T_virB4", "T_virB9", "MOBP1", "t4cp1")))
    assert (c.sv_class, c.rule, c.confidence) == ("ICE_conjugative", "R3_ice", "high")


def test_classify_plasmid():
    c = A.classify(_ev(seq_len=18000, n_cds=20, genomad_flag="plasmid", plasmid_score=0.93, gn_plasmid_hallmarks=2,
                       n_replication=1, has_orit=True))
    assert (c.sv_class, c.rule, c.confidence) == ("plasmid", "R4_plasmid", "high")
    assert "not a free replicon" in c.notes


def test_a_prophage_needs_virion_genes_not_a_score():
    # shuai 2026-09-24: "prophage需要有structural gene". One virion gene and a virus score was R5_prophage_weak
    c = A.classify(_ev(seq_len=9000, n_cds=12, n_phage_structural=1, gn_virus_hallmarks=1, virus_score=0.4))
    assert c.sv_class != "prophage" and "below the prophage rule" in c.notes
    # geNomad's flag, hallmarks and provirus call alone
    c = A.classify(_ev(seq_len=42000, n_cds=60, gn_virus_hallmarks=4, genomad_flag="virus", virus_score=0.98,
                       provirus_bp=40000))
    assert c.sv_class != "prophage"
    # three tail genes but no terminase, portal or major capsid
    assert A.classify(_ev(seq_len=20000, n_cds=25, n_phage_structural=3)).sv_class != "prophage"
    # a terminase, a portal and a tail tube
    c = A.classify(_ev(seq_len=20000, n_cds=25, n_phage_structural=3, n_phage_core=2))
    assert (c.sv_class, c.confidence) == ("prophage", "medium")


def test_a_plasmid_needs_a_marker_gene_not_a_score():
    # shuai 2026-09-24: "plasmid需要有marker gene"; 81 of 86 run2 plasmid calls were the geNomad flag alone
    c = A.classify(_ev(seq_len=18000, n_cds=20, genomad_flag="plasmid", plasmid_score=0.93, gn_plasmid_hallmarks=2))
    assert c.sv_class != "plasmid" and "without a replication initiator" in c.notes
    c = A.classify(_ev(seq_len=18000, n_cds=20, n_replication=1, plasmid_score=0.8))
    assert (c.sv_class, c.confidence) == ("plasmid", "medium")
    # a Rep beside an integrase with chromosome-like composition: the Tn916 / IME architecture
    c = A.classify(_ev(seq_len=8000, n_cds=6, n_replication=1, n_integrase=1, plasmid_score=0.35))
    assert c.sv_class == "integrative_element" and "without plasmid composition" in c.notes
    # the bakta symbol repA on a generic ATPase is no marker
    assert "replication" not in A.tag_gene(A.Feature("x", "cds", 1, 900, "+", "T", "repA", "AAA domain-containing protein"))
    # a relaxase alone is a mobilizable element, not a plasmid
    c = A.classify(_ev(seq_len=18000, n_cds=20, n_relaxase=1, genomad_flag="plasmid"))
    assert (c.sv_class, c.rule) == ("integrative_element", "R8_integrative")


@pytest.mark.parametrize("product,pfam,gdesc", [
    ("Phage protein", (), ""),
    ("Phage integrase family protein", (), ""),
    ("Holin", (), ""),
    ("phage replisome organizer", (), ""),
    ("ATP-dependent Clp protease proteolytic subunit", (), "Phage head maturation protease"),
    ("hypothetical protein", (), "Phage integrase family; Phage portal protein"),
    ("IS982 family IS1187 transposase", (), "phage portal protein, HK97 family"),
])
def test_what_is_not_a_virion_gene(product, pfam, gdesc):
    gg = A.GenomadGene("x", "x_1", 1, 900, "1", "GENOMAD.1", 0, 0, 1, "", "", "", gdesc, "") if gdesc else None
    tags = A.tag_gene(A.Feature("x", "cds", 1, 900, "+", "T", "", product, (), pfam), gg)
    assert "phage_structural" not in tags and "phage_core" not in tags


@pytest.mark.parametrize("product,pfam,core", [
    ("phage portal protein", (), True), ("Terminase large subunit", (), True), ("Major capsid protein", (), True),
    ("Phage tail tape measure protein", (), False), ("Baseplate protein J-like domain-containing protein", (), False),
    ("hypothetical protein", ("TerL_ATPase", "TerL_nuclease"), True),
])
def test_what_is_a_virion_gene(product, pfam, core):
    tags = A.tag_gene(A.Feature("x", "cds", 1, 900, "+", "T", "", product, (), pfam))
    assert "phage_structural" in tags and ("phage_core" in tags) == core


@pytest.mark.parametrize("gene,product,pfam,marker", [
    ("repA", "Replication protein RepA", (), True),
    ("", "Rolling Circle replication initiation protein N-terminal domain-containing protein", (), True),
    ("", "Replication initiator A N-terminal domain-containing protein", (), True),
    ("", "hypothetical protein", ("Rep_3",), True),
    ("", "ParM/StbA family protein", (), True),
    ("dnaA", "chromosomal replication initiator protein DnaA", (), False),
    ("", "ParB/RepB/Spo0J family partition protein", (), False),
    ("", "Chromosome partitioning protein ParB", (), False),
    ("", "ParA family protein", (), False),
    ("", "DNA replication protein DnaC", (), False),
    ("", "Very short patch repair endonuclease", (), False),
    ("", "RepB-like DNA primase domain-containing protein", (), False),
    ("", "Bacteriophage lambda Replication protein O N-terminal domain-containing protein", (), False),
])
def test_what_is_a_plasmid_marker(gene, product, pfam, marker):
    assert ("replication" in A.tag_gene(A.Feature("x", "cds", 1, 900, "+", "T", gene, product, (), pfam))) == marker


def test_classify_composite_transposon():
    c = A.classify(_ev(seq_len=9000, n_cds=8, n_is=2, n_transposase=2, is_families=("IS150",)))
    assert (c.sv_class, c.rule, c.confidence) == ("IS_transposon", "R6_is_dominant", "high")
    assert "composite transposon" in c.notes


def test_classify_defense_island():
    c = A.classify(_ev(seq_len=15000, n_cds=14, n_defense=4, n_crispr=1))
    assert (c.sv_class, c.rule, c.confidence) == ("defense_island", "R7_defense", "high")


def test_is_inside_a_prophage_stays_prophage():
    c = A.classify(_ev(seq_len=40000, n_cds=55, n_phage_structural=8, n_phage_core=2, n_is=1, n_transposase=1, n_integrase=1,
                       gn_virus_hallmarks=3, genomad_flag="virus"))
    assert c.sv_class == "prophage"


def test_classify_accessory_and_unclassified():
    assert A.classify(_ev(n_cds=10, n_hypothetical=9)).rule == "R9_accessory"
    c = A.classify(_ev(n_cds=5, n_hypothetical=0, chromosome_score=0.99, plasmid_score=0.005, virus_score=0.005))
    assert (c.sv_class, c.rule) == ("unclassified", "R10_none")


def test_no_orf_is_never_a_plasmid():
    c = A.classify(_ev(seq_len=596, n_cds=0, plasmid_score=0.81, genomad_flag="plasmid"))
    assert (c.sv_class, c.rule, c.confidence) == ("unclassified", "R0_no_orf", "low")
    assert "no ORF" in c.notes


def test_confidence_capped_when_a_tool_was_skipped():
    c = A.classify(_ev(seq_len=1300, n_cds=1, n_is=1, n_transposase=1, is_families=("IS150",), ran_genomad=False))
    assert c.confidence == "medium" and "only bakta ran" in c.notes
    c = A.classify(_ev(seq_len=42000, n_phage_structural=8, n_phage_core=2, n_integrase=1, genomad_flag="virus",
                       ran_bakta=False))
    assert c.confidence == "medium" and "only geNomad ran" in c.notes


def test_classification_is_deterministic():
    ev = _ev(seq_len=28000, n_cds=31, n_t4ss=6, n_relaxase=1, n_integrase=1)
    assert A.classify(ev) == A.classify(ev)


@pytest.mark.parametrize("ev,expected", [
    (_ev(seq_len=1300, n_cds=1, n_is=1, n_transposase=1, is_families=("IS150",)), "R1_is_small"),
    (_ev(seq_len=42000, n_cds=60, n_phage_structural=12, n_phage_core=3, n_integrase=1), "R2_prophage_strong"),
    (_ev(seq_len=28000, n_cds=31, n_t4ss=6, n_relaxase=1, n_integrase=1), "R3_ice"),
    (_ev(seq_len=18000, n_cds=20, n_replication=1, genomad_flag="plasmid"), "R4_plasmid"),
    (_ev(seq_len=9000, n_cds=8, n_is=2, n_transposase=2, is_families=("IS150",)), "R6_is_dominant"),
    (_ev(seq_len=15000, n_cds=14, n_defense=4, n_crispr=1), "R7_defense"),
    (_ev(seq_len=7095, n_cds=6, n_hypothetical=6, n_integrase=1), "R8_integrative"),
    (_ev(seq_len=15000, n_cds=10, n_hypothetical=9), "R9_accessory"),
    (_ev(seq_len=15000, n_cds=5, chromosome_score=0.99), "R10_none"),
])
def test_every_rule_is_reachable(ev, expected):
    assert A.classify(ev).rule == expected


# ------------------------------------------------------------------ profile sentence and tables
def _sv(source="alt_inserted_sequence", **kw):
    d = dict(sv_id="finddel_INS_3", contig=CTG, pos=1000, end=1000, svtype="INS", svlen=7095, inslen=7095,
             seq_source=source, seq="ACGT", info={"AF": "0.545", "SUPPORT": "6"}, filt="PASS",
             fasta_id="finddel_INS_3")
    d.update(kw)
    return A.SvSeq(**d)


@pytest.mark.parametrize("ev,must_contain", [
    (_ev(seq_len=1300, n_cds=1, n_is=1, n_transposase=1, is_families=("IS150",)), ["1.3 kb", "IS_transposon", "(high)", "IS IS150"]),
    (_ev(seq_len=42000, n_cds=60, n_phage_structural=12, n_phage_core=3, n_integrase=1, gn_virus_hallmarks=4,
         virus_score=0.98),
     ["42.0 kb", "prophage", "12 phage structural genes", "geNomad virus 0.98"]),
    (_ev(seq_len=28000, n_cds=31, n_t4ss=6, n_relaxase=1, n_integrase=1, conjscan_values=("T_virB4", "MOBP1")),
     ["ICE_conjugative", "6 T4SS genes", "CONJscan"]),
    (_ev(seq_len=15000, n_cds=14, n_defense=4, n_crispr=1), ["defense_island", "4 defense genes", "1 CRISPR array"]),
    (_ev(seq_len=596, n_cds=0, plasmid_score=0.81, genomad_flag="plasmid"), ["596 bp", "unclassified", "0 CDS"]),
])
def test_profile_sentence(ev, must_contain):
    s = A.profile_sentence(_sv(), ev, A.classify(ev))
    for frag in must_contain:
        assert frag in s, s
    assert s and not s.endswith(":")


def test_profile_marks_a_deleted_segment():
    ev = _ev(seq_len=10009, n_cds=12, n_defense=4, n_crispr=1)
    s = A.profile_sentence(_sv(source="reference_deleted_segment", svtype="DEL"), ev, A.classify(ev))
    assert s.startswith("10.0 kb deleted segment,")


def test_payload_is_spelled_out():
    ev = _ev(seq_len=28000, n_cds=31, n_t4ss=6, n_relaxase=1, n_integrase=1, n_amr=1, amr_genes=("tet(M)",),
             n_metal=2, metal_genes=("merA", "merR"))
    s = A.profile_sentence(_sv(), ev, A.classify(ev))
    assert "payload AMR tet(M)" in s and "metal resistance merA, merR" in s


def test_tables_have_the_frozen_columns(tmp_path):
    ev = _ev(seq_len=1300, n_cds=1, n_is=1, n_transposase=1, is_families=("IS150",), key_genes=("tnp",))
    sv = _sv()
    full, prof = A.build_rows(sv, ev, A.classify(ev))
    out = tmp_path / "ann.tsv"
    A.write_tables([full], [prof], [], str(out), str(tmp_path / "ann.profile.tsv"))
    assert out.read_text().splitlines()[0] == "\t".join(A.COLUMNS)
    head = (tmp_path / "ann.profile.tsv").read_text().splitlines()[0].split("\t")
    assert head == list(A.PROFILE_COLUMNS) and len(head) == 13
    assert prof["af"] == "0.545" and prof["support"] == "6" and prof["size_kb"] == 1.3


def test_command_strings():
    b = A.bakta_command("/g/x.fna", "/g/out", threads=8, bakta_bin="/env/bin/bakta", tmp_dir="/g/tmp")
    for flag in ("--keep-contig-headers", "--meta", "--partial", "--skip-plot", "--force", "--threads 8"):
        assert flag in b
    assert b.startswith("PATH=/env/bin:$PATH ") and "--compliant" not in b and "timeout" not in b
    g = A.genomad_command("/g/x.fna", "/g/out", threads=8)
    # the image's own bin must lead the PATH or geNomad does not find mmseqs2 inside the container
    assert g.startswith("SINGULARITYENV_PREPEND_PATH=/opt/conda/bin APPTAINERENV_PREPEND_PATH=/opt/conda/bin ")
    assert g.endswith("genomad end-to-end --cleanup --threads 8 /g/x.fna /g/out " + A.GENOMAD_DB)
    assert "--enable-score-calibration" not in g
    assert "--restart" in A.genomad_command("/g/x.fna", "/g/out", restart=True)


def test_skip_both_tools_still_writes_the_tables(tmp_path):
    ref = _seq(4000, seed=21)
    fa = _ref(tmp_path, ref)
    ins = _seq(900, seed=22)
    vcf = _vcf(tmp_path, [
        [CTG, 1000, "finddel_DEL_1", "<DEL>", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=2000;SVLEN=-1000;SUPPORT=2;AF=0.15"],
        [CTG, 2500, "finddel_INS_2", ref[2499], ref[2499] + ins, ".", "PASS",
         "SVTYPE=INS;END=2500;SVLEN=900;INSLEN=900;SUPPORT=6;AF=0.55"],
    ])
    out = tmp_path / "ann.tsv"
    prof = A.annotate(str(vcf), fa, str(out), workdir=str(tmp_path / "work"), skip_bakta=True, skip_genomad=True,
                      genes_out=str(tmp_path / "genes.tsv"), min_len=100, log=lambda m: None)
    assert len(prof) == 2
    assert list(prof.sv_id) == ["finddel_DEL_1", "finddel_INS_2"]
    assert set(prof.sv_class) == {"unclassified"}
    assert (tmp_path / "work" / "finddel_sv.fna").exists()
    assert (tmp_path / "work" / "sv_seqs.map.tsv").exists()
    assert out.read_text().splitlines()[0] == "\t".join(A.COLUMNS)
    # rerunning must not rewrite the FASTA
    m0 = os.path.getmtime(tmp_path / "work" / "finddel_sv.fna")
    A.annotate(str(vcf), fa, str(out), workdir=str(tmp_path / "work"), skip_bakta=True, skip_genomad=True,
               min_len=100, log=lambda m: None)
    assert os.path.getmtime(tmp_path / "work" / "finddel_sv.fna") == m0


# ------------------------------------------------------------------ real data (Sacchari-3 / RHZ example)
EX = pathlib.Path("/groups/banfield/projects/multienv/findel/results/geneious_example")


@pytest.mark.skipif(not os.environ.get("FINDDEL_SLOW_TESTS"), reason="bakta needs its 39 GB database")
def test_sacchari3_end_to_end(tmp_path):
    if not (EX / "remap.finddel.vcf").exists():
        pytest.skip("example not available")
    if not (shutil.which(A.GENOMAD_BIN) and os.access(A.BAKTA_BIN, os.X_OK)
            and os.path.isdir(A.BAKTA_DB) and os.path.isdir(A.GENOMAD_DB)):
        pytest.skip("bakta / geNomad not available")
    out = tmp_path / "ann.tsv"
    prof = A.annotate(str(EX / "remap.finddel.vcf"), str(EX / "ref.fa"), str(out), workdir=str(tmp_path / "work"),
                      threads=8, log=lambda m: None)
    assert list(prof.sv_id) == ["finddel_DEL_1", "finddel_INS_3"]
    import pandas as pd
    full = pd.read_csv(out, sep="\t")
    assert list(full.seq_len) == [10009, 7095]
    assert list(full.seq_source) == ["reference_deleted_segment", "alt_inserted_sequence"]
    assert (full.n_cds >= 5).all()
    # the probe for a silent geNomad name mismatch: the three scores of a sequence sum to 1
    tot = full.gn_chromosome_score + full.gn_plasmid_score + full.gn_virus_score
    assert ((tot - 1).abs() < 1e-3).all()


# ------------------------------------------------------------------ bakta hypotheticals / Pfam domains
HYP_TSV = """#Annotated with Bakta v1.12.1, https://github.com/oschwengers/bakta
#Database v6.0, https://doi.org/10.5281/zenodo.4247252
#Sequence Id\tStart\tStop\tStrand\tLocus Tag\tMol Weight [kDa]\tIso El. Point\tPfam hits\tDbxrefs
finddel_INS_3\t1300\t1900\t-\tFINDEL_00002\t20.6\t9.0\tPF00239.28|Resolvase, PF02796.20|HTH_7\tPFAM:PF00239.28, PFAM:PF02796.20
finddel_DEL_1\t50\t900\t+\tFINDEL_00010\t18.9\t8.9\t\t
"""


def test_pfam_domains_of_hypothetical_proteins_are_read_back(tmp_path):
    (tmp_path / "finddel_sv.tsv").write_text(BAKTA_TSV)
    (tmp_path / "finddel_sv.hypotheticals.tsv").write_text(HYP_TSV)
    feats = A.parse_bakta_tsv(str(tmp_path / "finddel_sv.tsv"))
    pfam = A.parse_bakta_hypotheticals(str(tmp_path / "finddel_sv.hypotheticals.tsv"))
    assert pfam[("finddel_INS_3", 1300, 1900, "-")] == ("Resolvase", "HTH_7")
    assert ("finddel_DEL_1", 50, 900, "+") not in pfam  # no hit, no entry
    A.attach_pfam(feats, pfam)
    hypo = feats["finddel_INS_3"][1]
    assert hypo.product == "hypothetical protein" and hypo.pfam == ("Resolvase", "HTH_7")
    # a bakta-nameless recombinase is only visible through its domain
    assert "integrase" in A.tag_gene(hypo)


def test_pfam_domains_reach_the_evidence_and_the_profile(tmp_path):
    (tmp_path / "finddel_sv.tsv").write_text(BAKTA_TSV)
    (tmp_path / "finddel_sv.hypotheticals.tsv").write_text(HYP_TSV)
    feats = A.parse_bakta_tsv(str(tmp_path / "finddel_sv.tsv"))
    A.attach_pfam(feats, A.parse_bakta_hypotheticals(str(tmp_path / "finddel_sv.hypotheticals.tsv")))
    sv = A.SvSeq(sv_id="finddel_INS_3", contig=CTG, pos=1, end=1, svtype="INS", svlen=2400, inslen=2400,
                 seq_source="alt_inserted_sequence", seq=_seq(2400), info={}, filt="PASS", fasta_id="finddel_INS_3")
    ev, rows = A.collect_evidence(sv, feats["finddel_INS_3"], A.GenomadTables(), ran_bakta=True, ran_genomad=False)
    assert ev.n_integrase == 1 and "Resolvase" in ev.pfam_domains
    assert any("hypothetical protein with Resolvase" in p for p in ev.top_products)
    assert "Pfam:Resolvase/HTH_7" in ev.key_genes
    assert rows[1]["pfam"] == "Resolvase;HTH_7"


def test_profile_lists_domains_when_nothing_is_named():
    ev = _ev(seq_len=10009, n_cds=12, n_hypothetical=12, pfam_domains=("GIY-YIG", "HTH_3", "SHOCT"),
             chromosome_score=0.25)
    s = A.profile_sentence(_sv(source="reference_deleted_segment", svtype="DEL"), ev, A.classify(ev))
    assert "domains GIY-YIG, HTH_3, SHOCT" in s


def test_profile_uses_the_last_non_empty_taxonomic_rank():
    ev = _ev(seq_len=42000, n_cds=60, n_phage_structural=12, n_phage_core=3, gn_virus_hallmarks=4, genomad_flag="virus",
             virus_score=0.84, gn_taxonomy="Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;")
    s = A.profile_sentence(_sv(), ev, A.classify(ev))
    assert "Caudoviricetes" in s and ", ;" not in s


def test_classify_integrative_element():
    # the RHZ 7,095 bp insertion: a serine recombinase and six otherwise nameless genes
    c = A.classify(_ev(seq_len=7095, n_cds=6, n_hypothetical=6, n_integrase=1, plasmid_score=0.43,
                       virus_score=0.30, chromosome_score=0.27))
    assert (c.sv_class, c.rule, c.confidence) == ("integrative_element", "R8_integrative", "medium")
    assert "mobility gene present" in c.notes
    # too short to say anything: low confidence, still an integrative element
    assert A.classify(_ev(seq_len=1200, n_cds=2, n_transposase=0, n_integrase=1)).confidence == "low"
    # phage or plasmid evidence still wins
    assert A.classify(_ev(seq_len=42000, n_cds=60, n_integrase=1, n_phage_structural=5,
                          n_phage_core=1)).sv_class == "prophage"


def test_integrative_element_profile_names_the_mobility_gene():
    ev = _ev(seq_len=7095, n_cds=6, n_hypothetical=6, n_integrase=1, pfam_domains=("Resolvase", "Recombinase"),
             plasmid_score=0.43, virus_score=0.30)
    s = A.profile_sentence(_sv(), ev, A.classify(ev))
    assert "integrative_element (medium)" in s and "1 integrase/recombinase" in s
    assert "domains Resolvase, Recombinase" in s


def test_key_genes_fall_back_to_pfam_domains(tmp_path):
    p = tmp_path / "finddel_sv.tsv"
    p.write_text("#Sequence Id\tType\tStart\tStop\tStrand\tLocus Tag\tGene\tProduct\tDbXrefs\n"
                 "s1\tcds\t100\t900\t+\tFINDEL_1\t\thypothetical protein\t\n")
    (tmp_path / "hyp.tsv").write_text(
        "#Sequence Id\tStart\tStop\tStrand\tLocus Tag\tMol Weight [kDa]\tIso El. Point\tPfam hits\tDbxrefs\n"
        "s1\t100\t900\t+\tFINDEL_1\t30.0\t7.0\tPF09851.14|SHOCT, PF14470.12|bPH_3\t\n")
    feats = A.parse_bakta_tsv(str(p))
    A.attach_pfam(feats, A.parse_bakta_hypotheticals(str(tmp_path / "hyp.tsv")))
    sv = A.SvSeq(sv_id="s1", contig=CTG, pos=1, end=1, svtype="BND", svlen=0, inslen=0, seq_source="bnd_tail",
                 seq=_seq(5838), info={}, filt="PASS", fasta_id="s1")
    ev, _ = A.collect_evidence(sv, feats["s1"], A.GenomadTables(), ran_bakta=True, ran_genomad=False)
    assert ev.key_genes == ("Pfam:SHOCT", "Pfam:bPH_3")  # no tag fired, the domains are all there is


@pytest.mark.skipif(not (EX / "annot_bnd" / "work" / "bakta" / "finddel_sv.tsv").exists(),
                    reason="Sacchari-3 annotation workdir not available")
def test_sacchari3_calls_are_pinned(tmp_path):
    """Re-classify the finished bakta / geNomad output of the RHZ example and pin every call.

    No external binary: the tool output is read from the workdir, only the parsers and the rule table run. These
    are the classifications shuai checked on 2026-09-16 (docs/BENCH.md); a rule change that moves any of them has
    to be a deliberate one.
    """
    prof = A.annotate(str(EX / "remap.id98.finddel.vcf"), str(EX / "ref.fa"), str(tmp_path / "ann.tsv"),
                      workdir=str(EX / "annot_bnd" / "work"), include_bnd=True, skip_bakta=True, skip_genomad=True,
                      skip_markers=True, log=lambda m: None)   # skip_markers: pytest must not write into the shared workdir
    got = {r.sv_id: (r.sv_class, r.confidence) for r in prof.itertuples()}
    assert got == {
        # DEL_1 (3,265 bp) and BND_3 (a 5,616 bp tail) carry ONE virion gene each, a terminase small subunit, and
        # were prophage by geNomad's hallmarks / virus flag; since 2026-09-24 a prophage needs >= 3 virion genes
        # incl. a terminase / portal / major capsid, so they are what their boundary recombinase says
        "finddel_DEL_1": ("integrative_element", "high"),      # recombinase 2 bp in
        "finddel_DEL_2": ("integrative_element", "high"),      # the known 10,009 bp deletion; resolvase 2 bp from the end
        "finddel_BND_3": ("integrative_element", "high"),      # geNomad virus 0.84, one terminase small subunit
        "finddel_INS_4": ("integrative_element", "high"),      # the 7,095 bp insertion; resolvase 1 bp from the end
        "finddel_BND_5": ("other_accessory", "low"),
        "finddel_BND_6": ("unclassified", "low"),              # geNomad chromosome 0.93: host DNA
        "finddel_BND_9": ("defense_island", "medium"),         # two adenine-specific methyltransferases
        "finddel_BND_10": ("integrative_element", "high"),
        "finddel_BND_11": ("other_accessory", "low"),          # 594 bp, one hypothetical CDS
        "finddel_BND_13": ("integrative_element", "medium"),   # curated "retrotransposon-related"
    }
    # the recombinase sits on the boundary in five of them; the retroelement's integrase is internal, as it should be
    edge = {r.sv_id: r.mobility_edge for r in prof.itertuples()}
    assert edge["finddel_DEL_2"] == "end(2bp)" and edge["finddel_INS_4"] == "end(1bp)"
    assert edge["finddel_DEL_1"] == "start(2bp)" and edge["finddel_BND_13"] == ""
    # the curators called 964844 retrotransposon-related by hand; the domains have to keep saying the same
    row = prof[prof.sv_id == "finddel_BND_13"].iloc[0]
    assert "RT_RNaseH" in row.key_genes and "Integrase_H2C2" in row.key_genes


# ------------------------------------------------------------------ called_by: how was the class decided?
def test_called_by_names_the_source_that_decided_the_class():
    # virion genes that only geNomad's marker descriptions named (bakta left the proteins hypothetical)
    c = A.classify(_ev(seq_len=42000, n_cds=60, n_phage_structural=4, n_phage_core=2, genomad_flag="virus",
                       tag_sources={"phage_core": ("genomad",), "phage_structural": ("genomad",)}))
    assert c.sv_class == "prophage" and c.called_by == "genomad"
    # a bakta-named gene
    c = A.classify(_ev(seq_len=1300, n_cds=1, n_is=1, n_transposase=1, is_families=("IS150",),
                       tag_sources={"transposase": ("bakta_gene",)}))
    assert c.sv_class == "IS_transposon" and c.called_by == "bakta_gene"
    # only the Pfam domain of a protein bakta left as hypothetical (the RHZ case)
    c = A.classify(_ev(seq_len=7095, n_cds=6, n_hypothetical=6, n_integrase=1,
                       tag_sources={"integrase": ("pfam_domain",)}))
    assert c.sv_class == "integrative_element" and c.called_by == "pfam_domain"
    # both a product name and geNomad's markers
    c = A.classify(_ev(seq_len=42000, n_cds=60, n_phage_structural=5, n_phage_core=1, n_integrase=1,
                       gn_virus_hallmarks=3, genomad_flag="virus",
                       tag_sources={"phage_structural": ("bakta_gene",), "phage_core": ("genomad",),
                                    "integrase": ("bakta_gene",)}))
    assert c.called_by == "bakta_gene+genomad"


def test_called_by_is_derived_from_the_real_evidence(tmp_path):
    (tmp_path / "finddel_sv.tsv").write_text(BAKTA_TSV)
    (tmp_path / "finddel_sv.hypotheticals.tsv").write_text(HYP_TSV)
    feats = A.parse_bakta_tsv(str(tmp_path / "finddel_sv.tsv"))
    A.attach_pfam(feats, A.parse_bakta_hypotheticals(str(tmp_path / "finddel_sv.hypotheticals.tsv")))
    sv = A.SvSeq(sv_id="finddel_INS_3", contig=CTG, pos=1, end=1, svtype="INS", svlen=2400, inslen=2400,
                 seq_source="alt_inserted_sequence", seq=_seq(2400), info={}, filt="PASS", fasta_id="finddel_INS_3")
    ev, _ = A.collect_evidence(sv, feats["finddel_INS_3"], A.GenomadTables(), ran_bakta=True, ran_genomad=False)
    # IS150 is a bakta cross-reference, the recombinase is only a Pfam domain
    assert ev.tag_sources["IS"] == ("bakta_gene",) and ev.tag_sources["integrase"] == ("pfam_domain",)


def test_genomad_marker_description_counts_as_genomad():
    f = A.Feature("x", "cds", 1, 900, "+", "T", "", "hypothetical protein")
    gg = A.GenomadGene("x", "x_1", 1, 900, "1", "GENOMAD.1", 0, 0, 1, "", "", "", "phage terminase large subunit", "")
    srcs = A.tag_gene_sources(f, gg)
    assert srcs["phage_structural"] == ("genomad",)


def test_called_by_ignores_counters_that_are_zero_or_absent():
    # R9 reads n_amr / n_virulence / n_metal / n_defense; all of them are 0 here, the row exists only because the
    # chromosome score sits under 0.9 - an absence of information, so no layer is credited
    c = A.classify(_ev(seq_len=594, n_cds=1, n_hypothetical=1, chromosome_score=0.13))
    assert c.sv_class == "other_accessory" and c.called_by == "none"
    # same for a sequence that is other_accessory only because most of its genes are hypothetical
    c = A.classify(_ev(seq_len=15000, n_cds=10, n_hypothetical=9, ran_genomad=False))
    assert c.sv_class == "other_accessory" and c.called_by == "none"
    # one real payload gene and bakta is credited
    c = A.classify(_ev(seq_len=15000, n_cds=10, n_hypothetical=9, n_defense=1,
                       tag_sources={"defense": ("bakta_gene",)}))
    assert c.called_by == "bakta_gene"


def test_unclassified_never_claims_an_evidence_source():
    # the fallback rule decides nothing
    assert A.classify(_ev(seq_len=15000, n_cds=5, chromosome_score=0.99)).rule == "R10_none"
    assert A.classify(_ev(seq_len=15000, n_cds=5, chromosome_score=0.99)).called_by == "none"
    # and neither does "bakta called no ORF at all"
    c = A.classify(_ev(seq_len=596, n_cds=0, plasmid_score=0.81, genomad_flag="plasmid"))
    assert c.rule == "R0_no_orf" and c.called_by == "none"
    # the score is still REPORTED, it just credits nobody
    assert "plasmid_score=0.81" in c.evidence


def test_label_prefers_anything_over_hypothetical_protein():
    plain = A.Feature("x", "cds", 1, 900, "+", "T", "", "hypothetical protein")
    gg = A.GenomadGene("x", "x_1", 1, 900, "1", "GENOMAD.1", 0, 0, 1, "", "", "",
                       "Putative bacteriophage terminase small subunit", "")
    assert A._label(plain, gg) == "Putative bacteriophage terminase small subunit"
    # a Pfam domain still wins over geNomad's description
    dom = A.Feature("x", "cds", 1, 900, "+", "T", "", "hypothetical protein", (), ("Resolvase", "Recombinase"))
    assert A._label(dom, gg) == "Pfam:Resolvase/Recombinase"
    # nothing anywhere: the product stands
    assert A._label(plain) == "hypothetical protein"
    # a bakta symbol always wins
    assert A._label(A.Feature("x", "cds", 1, 9, "+", "T", "traD", "conjugal transfer protein TraD"), gg) == "traD"


def test_long_product_names_are_cut_on_a_word_boundary():
    long_name = "Restriction endonuclease type IV Mrr domain-containing protein with an unusually long description"
    f = A.Feature("x", "cds", 1, 900, "+", "T", "", long_name)
    lab = A._label(f)
    assert len(lab) <= 93 and lab.endswith("...") and not lab[:-3].endswith(" ")
    assert " ".join(lab[:-3].split()) in long_name  # no word was cut in half


# ------------------------------------------------------------------ mobility gene on the element boundary
def _feats_rows(spec, seq_len):
    """spec: [(start, stop, product, pfam)] in coordinate order -> (features, gene rows) as collect_evidence builds them."""
    feats = [A.Feature("s1", "cds", st, sp, "+", f"T{i}", "", prod, (), pf) for i, (st, sp, prod, pf) in enumerate(spec)]
    rows = [dict(gene="", product=f.product, tags=";".join(A.tag_gene(f))) for f in feats]
    return feats, rows


def test_mobility_gene_at_the_element_boundary_is_detected():
    # the RHZ 7,095 bp insertion: resolvase is the last gene, ending 1 bp before the boundary
    feats, rows = _feats_rows([(149, 1213, "hypothetical protein", ()),
                               (5601, 7094, "hypothetical protein", ("Resolvase", "Recombinase"))], 7095)
    assert A._mobility_at_edge(feats, rows, 7095) == ("end", "Pfam:Resolvase/Recombinase", 1)
    # ... and the mirror image, a recombinase 2 bp into the sequence
    feats, rows = _feats_rows([(3, 1577, "Recombinase family protein", ()),
                               (2488, 3039, "hypothetical protein", ())], 3265)
    assert A._mobility_at_edge(feats, rows, 3265)[:1] == ("start",)
    # an internal integrase is not boundary evidence (the RHZ retroelement)
    feats, rows = _feats_rows([(192, 380, "hypothetical protein", ()),
                               (2469, 3386, "hypothetical protein", ("RT_RNaseH", "Integrase_H2C2")),
                               (5330, 5836, "hypothetical protein", ())], 5838)
    assert A._mobility_at_edge(feats, rows, 5838) == ("", "", None)
    # too far from the boundary to be an att site
    feats, rows = _feats_rows([(3000, 4000, "integrase", ()), (4200, 4800, "hypothetical protein", ())], 5000)
    assert A._mobility_at_edge(feats, rows, 5000) == ("", "", None)


def test_mobility_at_both_ends():
    feats, rows = _feats_rows([(3, 1200, "integrase", ()), (2000, 3260, "transposase", ())], 3265)
    where, label, dist = A._mobility_at_edge(feats, rows, 3265)
    assert where == "both" and dist == 2


def test_boundary_mobility_gene_raises_the_confidence():
    base = dict(seq_len=7095, n_cds=6, n_hypothetical=6, n_integrase=1, tag_sources={"integrase": ("pfam_domain",)})
    assert A.classify(_ev(**base)).confidence == "medium"
    c = A.classify(_ev(mobility_edge="end", mobility_edge_gene="Pfam:Resolvase/Recombinase", mobility_edge_dist=1,
                       **base))
    assert c.confidence == "high" and "mobility gene at the end" in c.notes and "mobility_edge=end@1bp" in c.evidence
    # it is architectural evidence for mobile elements only
    d = A.classify(_ev(seq_len=15000, n_cds=14, n_defense=4, n_crispr=1, mobility_edge="end", mobility_edge_dist=1))
    assert d.sv_class == "defense_island" and d.confidence == "high"  # already high, unchanged
    # and it cannot lift a run that skipped a tool past medium
    e = A.classify(_ev(mobility_edge="end", mobility_edge_dist=1, ran_genomad=False, **base))
    assert e.confidence == "medium"


def test_profile_reports_the_boundary_mobility_gene():
    ev = _ev(seq_len=7095, n_cds=6, n_hypothetical=6, n_integrase=1, pfam_domains=("Resolvase", "Recombinase"),
             mobility_edge="end", mobility_edge_gene="Pfam:Resolvase/Recombinase", mobility_edge_dist=1)
    s = A.profile_sentence(_sv(), ev, A.classify(ev))
    assert "mobility gene at the end of the element (1 bp from the boundary)" in s
    assert "integrative_element (high)" in s


def test_every_column_is_actually_filled(tmp_path):
    """The header alone is not enough: a column name can be in COLUMNS while build_rows never writes the key,
    and pandas then fills the whole column with NaN in silence. That is how mobility_edge / mobility_edge_gene /
    mobility_edge_dist shipped empty in every sv_annotation.tsv between 054bd76 and this test."""
    ev = _ev(seq_len=7095, n_cds=6, n_hypothetical=6, n_integrase=1, pfam_domains=("Resolvase",),
             key_genes=("Pfam:Resolvase",), mobility_edge="end", mobility_edge_gene="Pfam:Resolvase",
             mobility_edge_dist=1)
    full, prof = A.build_rows(_sv(), ev, A.classify(ev))
    assert set(full) == set(A.COLUMNS), "build_rows and COLUMNS disagree"
    assert set(prof) == set(A.PROFILE_COLUMNS)
    # and the values really travel into the files
    out = tmp_path / "ann.tsv"
    A.write_tables([full], [prof], [], str(out), str(tmp_path / "ann.profile.tsv"))
    import pandas as pd
    row = pd.read_csv(out, sep="\t").iloc[0]
    assert row.mobility_edge == "end" and row.mobility_edge_gene == "Pfam:Resolvase" and row.mobility_edge_dist == 1
    assert pd.read_csv(tmp_path / "ann.profile.tsv", sep="\t").iloc[0].mobility_edge == "end(1bp)"


# ------------------------------------------------------------------ the phage_satellite class (R1b, 2026-11-09)
def test_classify_phage_satellite_from_the_module_judgement():
    c = A.classify(_ev(seq_len=16787, n_cds=24, n_integrase=1, sat_satellite=True, sat_family="PICI",
                       sat_core=("prirep", "terS"), n_sat_core=2, sat_confidence="high", sat_module="5453-16720",
                       tag_sources={"sat_core": ("hmm_marker", "bakta_gene")}))
    assert (c.sv_class, c.rule, c.confidence) == ("phage_satellite", "R1b_phage_satellite", "high")
    assert "sat_family=PICI" in c.evidence and "sat_core=prirep,terS" in c.evidence
    assert c.called_by == "bakta_gene+hmm_marker"


def test_a_satellite_beside_its_helper_is_a_satellite_before_it_is_a_prophage():
    # the Klebsiella REP_113: a complete P4 module plus 13 virion genes of the lambdoid helper in one element
    c = A.classify(_ev(seq_len=56009, n_cds=75, n_integrase=4, n_phage_structural=13, n_phage_core=3,
                       sat_satellite=True, sat_family="P4-like", sat_core=("alpA", "ogr_delta", "prirep", "psu", "sid"),
                       n_sat_core=5, sat_confidence="high", sat_virion_outside=13,
                       sat_notes=("satellite + helper in one element: 13 virion genes outside the module",)))
    assert c.sv_class == "phage_satellite" and "helper" in c.notes
    # the helper's virion genes are not "below the prophage rule" (3 core genes would satisfy R2): the note says
    # that the satellite module decided first and where the virion genes sit
    assert "below the prophage rule" not in c.notes and "decides before the prophage rule" in c.notes
    assert "13 outside the module" in c.notes
    # a satellite without virion genes that geNomad flags as viral: the flag is explained, not "below the rule"
    c = A.classify(_ev(seq_len=10034, n_cds=9, n_integrase=1, genomad_flag="virus", sat_satellite=True,
                       sat_family="P4-like", sat_core=("ash", "prirep"), n_sat_core=2, sat_confidence="high"))
    assert c.sv_class == "phage_satellite" and "without virion genes" in c.notes and "below the prophage rule" not in c.notes


def test_a_refused_satellite_module_is_said_not_called():
    c = A.classify(_ev(seq_len=7095, n_cds=6, n_hypothetical=4, n_integrase=1, sat_core=("prirep",), n_sat_core=1,
                       sat_family="int+markers", sat_refused="one core marker only"))
    assert c.sv_class == "integrative_element" and "satellite-like module (prirep" in c.notes and "not called" in c.notes
    c = A.classify(_ev(seq_len=10300, n_cds=12, n_integrase=1, n_relaxase=1, sat_core=("alpA", "prirep"), n_sat_core=2,
                       sat_family="minimal", sat_refused="1 relaxase / mobilization gene(s): a mobilizable element"))
    assert c.sv_class == "integrative_element" and "mobilizable" in c.notes


def test_r1b_is_reachable_and_sits_between_r1_and_r2():
    sat = _ev(seq_len=42000, n_cds=60, n_phage_structural=12, n_phage_core=3, n_integrase=1, sat_satellite=True,
              sat_family="PICI", sat_core=("prirep", "terS"), n_sat_core=2, sat_confidence="high")
    assert A.classify(sat).rule == "R1b_phage_satellite"                 # before R2 although R2 would fire
    is_ = _ev(seq_len=1300, n_cds=1, n_is=1, n_transposase=1, is_families=("IS150",), sat_satellite=True,
              sat_core=("alpA", "prirep"), n_sat_core=2, sat_confidence="medium")
    assert A.classify(is_).rule == "R1_is_small"                         # after R1


def test_the_small_terminase_is_structural_but_not_core_and_is_a_satellite_marker():
    # the PICI's own TerS (bakta: "phage terminase small subunit P27 family") anchored prophage calls until 2026-11-09
    tags = A.tag_gene(A.Feature("x", "cds", 1, 500, "+", "T", "", "phage terminase small subunit P27 family", (), ()))
    assert "phage_structural" in tags and "phage_core" not in tags and "sat_terS" in tags
    tags = A.tag_gene(A.Feature("x", "cds", 1, 500, "+", "T", "", "hypothetical protein", (), ("Terminase_2",)))
    assert "phage_structural" in tags and "phage_core" not in tags
    tags = A.tag_gene(A.Feature("x", "cds", 1, 1500, "+", "T", "", "Terminase large subunit", (), ()))
    assert "phage_core" in tags and "sat_terL" in tags
    # TerS alone cannot carry a prophage call any more: three tail genes + TerS is below R2
    c = A.classify(_ev(seq_len=12000, n_cds=14, n_phage_structural=4, n_phage_core=0))
    assert c.sv_class != "prophage"


def test_marker_categories_come_from_the_hmm_set_and_from_the_product_string():
    f = A.Feature("x", "cds", 1, 900, "+", "FINDEL_001", "", "hypothetical protein", (), (), markers=("ash",))
    srcs = A.tag_gene_sources(f)
    assert srcs["sat_ash"] == (A.SRC_HMM,)
    f = A.Feature("x", "cds", 1, 900, "+", "FINDEL_002", "", "AlpA family transcriptional regulator", (), (), markers=("alpA",))
    assert set(A.tag_gene_sources(f)["sat_alpA"]) == {A.SRC_HMM, A.SRC_GENE}
    # a bakta-named tail gene without a Pfam hit is still forbidden in a satellite module
    f = A.Feature("x", "cds", 1, 900, "+", "FINDEL_003", "", "phage tail tape measure protein", (), ())
    assert "virion_forbidden" in A.tag_gene_sources(f) and "tail" in A.gene_module_categories(f, A.tag_gene(f))
    # a protein the HMM set calls TerS stays TerS although bakta wrote only "Putative phage terminase" (the
    # S. epidermidis DEL_16 case: the generic virion category would have forbidden its own module)
    f = A.Feature("x", "cds", 1, 500, "+", "FINDEL_005", "", "Putative phage terminase", (), (), markers=("terS",))
    tags = A.tag_gene(f)
    assert "sat_terS" in tags and "virion_forbidden" not in tags and A.gene_module_categories(f, tags) == {"terS"}
    # a head-tail connector is a head-tail joint, allowed in a cf-PICI, not a tail gene
    f = A.Feature("x", "cds", 1, 900, "+", "FINDEL_004", "", "head-tail connector protein", (), ())
    assert A.gene_module_categories(f, A.tag_gene(f)) == {"headtail"}


def test_collect_evidence_builds_the_module_from_the_cds_in_order():
    # the S. epidermidis DEL_18 as 24 bakta features with their marker categories
    prods = {7: "phage terminase small subunit P27 family", 13: "Pathogenicity island replication protein",
             20: "Helix-turn-helix domain-containing protein", 24: "Integrase"}
    mk = {20: ("regulator",), 22: ("regulator",), 24: ("int_tyr",)}
    feats = [A.Feature("s1", "cds", 300 + 700 * (i - 1), 900 + 700 * (i - 1), "+", f"FINDDEL_{i:03d}", "",
                       prods.get(i, "hypothetical protein"), (), (), markers=mk.get(i, ())) for i in range(1, 25)]
    sv = A.SvSeq(sv_id="s1", contig=CTG, pos=1, end=16787, svtype="DEL", svlen=-16787, inslen=0,
                 seq_source="reference_deleted_segment", seq=_seq(16787), info={}, filt="PASS", fasta_id="s1")
    ev, rows = A.collect_evidence(sv, feats, A.GenomadTables(), ran_bakta=True, ran_genomad=False, ran_markers=True)
    assert ev.sat_satellite and ev.sat_family == "PICI" and ev.sat_core == ("prirep", "terS") and ev.n_sat_core == 2
    assert ev.sat_module_genes == 18 and ev.sat_int_type == "tyr" and ev.sat_int_at_end
    assert rows[6]["markers"] == "terS" and rows[23]["markers"] == "int_tyr"
    call = A.classify(ev)
    assert call.sv_class == "phage_satellite" and call.rule == "R1b_phage_satellite"
    full, prof = A.build_rows(sv, ev, call)
    assert full["sat_family"] == "PICI" and full["n_sat_core"] == 2 and "PICI satellite module" in prof["profile"]


def test_attach_markers_joins_by_locus_tag_and_run_markers_is_skipped_without_proteins(tmp_path):
    feats = {"s1": [A.Feature("s1", "cds", 1, 900, "+", "FINDEL_001", "", "hypothetical protein", (), ()),
                    A.Feature("s1", "cds", 1000, 1900, "+", "FINDEL_002", "", "hypothetical protein", (), ())]}
    n = A.attach_markers(feats, {"FINDEL_002": {"psu": {"Psu"}, "regulator": {"HTH_3"}}})
    assert n == 1 and feats["s1"][1].markers == ("psu", "regulator") and feats["s1"][0].markers == ()
    # the driver without bakta proteins: the marker step is a logged no-op and the tables are still written
    ref = _seq(4000, seed=31)
    fa = _ref(tmp_path, ref)
    vcf = _vcf(tmp_path, [[CTG, 1000, "finddel_DEL_1", "<DEL>", "<DEL>", ".", "PASS",
                           "SVTYPE=DEL;END=2000;SVLEN=-1000;SUPPORT=2;AF=0.15"]])
    msgs = []
    A.annotate(str(vcf), fa, str(tmp_path / "ann.tsv"), workdir=str(tmp_path / "work"), skip_bakta=True,
               skip_genomad=True, min_len=100, log=msgs.append)
    assert any("satellite markers not searched" in m for m in msgs)


def test_run_markers_on_zero_proteins_writes_an_empty_table(tmp_path):
    # SRR17126970_1_C / soil_s4_2_1657_C: the only segment was a tRNA-only / CRISPR-array DEL, bakta wrote a 0-byte
    # finddel_sv.faa and pyhmmer raised "Could not determine format", which aborted the genome's annotation
    if not (os.path.exists(SAT.MARKER_HMMS) and os.path.exists(SAT.MARKER_TABLE)):
        pytest.skip("satellite-marker HMM set not built")
    faa = tmp_path / "finddel_sv.faa"
    faa.write_text("")
    out = tmp_path / "markers.domtbl"
    A.run_markers(str(faa), str(out))
    assert out.exists() and SAT.read_domtbl(str(out), SAT.load_marker_table(SAT.MARKER_TABLE)) == {}


# ------------------------------------------------------------------ work folders written before the rename
def test_a_work_folder_annotated_before_the_rename_is_reused_under_its_own_stem(tmp_path, monkeypatch):
    """A folder holding the old stem (<old>_sv.fna, bakta/<old>_sv.tsv) is resumed without running bakta, geNomad is
    skipped by option here, and no file under the new stem appears (bakta and geNomad derive every output name from
    the stem, so one folder never mixes the two). A new folder gets the new stem."""
    import time
    from finddel import naming
    old = naming.LEGACY_ANNOTATION_PREFIX
    sv = A.SvSeq(sv_id="finddel_INS_3", contig=CTG, pos=1, end=1, svtype="INS", svlen=2400, inslen=2400,
                 seq_source="alt_inserted_sequence", seq=_seq(2400), info={}, filt="PASS")
    work = tmp_path / "legacy_work"
    (work / "bakta").mkdir(parents=True)
    A.assign_fasta_ids([sv])
    A.write_sv_fasta([sv], str(work / f"{old}.fna"))
    time.sleep(0.01)
    (work / "bakta" / f"{old}.tsv").write_text(BAKTA_TSV)          # newer than the FASTA: bakta's output is fresh
    calls = []
    monkeypatch.setattr(A, "_run", lambda *a, **k: calls.append(a))
    prof = A.annotate_sequences([sv], str(tmp_path / "legacy.tsv"), workdir=str(work), skip_genomad=True, skip_markers=True)
    assert calls == []                                               # bakta was not run again
    assert sorted(p.name for p in work.glob("*_sv.*")) == [f"{old}.fna"]
    assert not list((work / "bakta").glob(f"{naming.ANNOTATION_PREFIX}*"))
    assert prof is not None and (tmp_path / "legacy.tsv").exists()
    # a new folder: the new stem, and bakta is asked for it
    sv2 = A.SvSeq(sv_id="finddel_INS_3", contig=CTG, pos=1, end=1, svtype="INS", svlen=2400, inslen=2400,
                  seq_source="alt_inserted_sequence", seq=_seq(2400), info={}, filt="PASS")
    work2 = tmp_path / "new_work"
    A.annotate_sequences([sv2], str(tmp_path / "new.tsv"), workdir=str(work2), skip_genomad=True, skip_markers=True)
    assert len(calls) == 1 and f"--prefix {naming.ANNOTATION_PREFIX}" in calls[0][0]
    assert (work2 / f"{naming.ANNOTATION_PREFIX}.fna").exists() and not list(work2.glob(f"{old}*"))
