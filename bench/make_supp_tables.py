#!/usr/bin/env python
"""Supplementary Tables S1-S4 of the paper as ONE Excel file, one sheet per table (shuai 2026-12-05).

  Table S1  the sequencing datasets (one row per read set): the HiFi datasets, then the public RNA-seq runs of
            bench/supp_rna_runs.tsv (shuai 2026-12-17: the six groundwater metatranscriptomes of the LOOT RNA figure)
  Table S2  the 1,926 complete circular prokaryote genomes of the survey (one row per genome)
  Table S3  the lineage of the 219 complete circular CPR genomes, ggKbase group and GTDB r232 (shuai 2026-12-18: "这个ggkbase的命名表，
            也作为supp table", "可以把他们的GTDB lineage也作为一列放进去"): bench/cpr_ggkbase_group_levels_release.tsv (broad group, subgroup, subgroup status) as shuai
            gave it + gtdb_taxonomy
  Table S4  the isolate pairs of the benchmark, PacBio HiFi and Oxford Nanopore (one row per pair)

Order and titles of the four tables = the list of the manuscript shuai gave on 2026-12-18 ("附表是这个顺序"). The benchmark isolates were
Table S3 from 2026-12-17 to 2026-12-18 (and S4 before that).

Table S2 holds ONLY the genomes the paper analyses (shuai 2026-12-17: "S2 和 S3 只放 1,926 个基因组"): prokaryote genomes
of metagenomes with depth >= 5x, the survey set of Figure 2. The viruses, the genomes below 5x, the mock community's
genomes and the release's 30 pure-culture isolates are not in it. The table of the indel records (Table S3 until
2026-12-17, 41,262 rows) is no longer a supplementary table (shuai 2026-12-17: "S3不放附表"): the records are the
release table complete_indels_ge500bp.tsv, to be deposited with the VCFs. The isolates of the benchmark have their own
table (S4).

Everything is read from the release (complete_indels_2026-12-22), the sample table (public/datasets.tsv, written by
bench/dataset_table.py), the isolate-pair benchmarks (HiFi: sim/iso_pair_v1, the cases of the benchmark figure;
Nanopore: sim/iso_pair_ont_v1, the clean held-out pairs of fig_benchmark_ont and the public isolate tables under
ont_isolates) and the source data of Figure 2 (events_before_filter.csv, the phylum-merged per-genome
table); nothing is computed here except counts per row. Since 2026-12-22 (a reader's requests, at shuai's word) S1 has the
number of reads used (reads_after_filtering), S2 the CheckM2 completeness and contamination of each genome (bench/release_checkm2_reports.tsv,
collected from the existing reports by bench/collect_release_checkm2.py) and S3 reads "not assigned" where a genome has no subgroup. Sheets: row 1 = title, row 2 = legend, row 4 = header.

The tables are kept SIMPLE (shuai 2026-12-17: "附表越简单越好"): only the columns a reader needs to find the data, to link
the tables and to recount the figures (S1 11 columns, S2 11, S3 5, S4 11), short legends, a
short note only where the habitat does not say what was sampled. Everything left out is in the release tables (genomes.tsv, complete_indels_ge500bp.tsv,
stats/per_genome.tsv) and in the source data of the figures.

Table S2, column cpr_lineage (shuai 2026-12-18): the lineage name of a CPR genome in the paper is its ggKbase broad group
("cpr lineage name use the broad group name"; bench/cpr_names.py; the row of Figure 2 when the group has one); empty for
the other genomes. `taxonomy` stays the GTDB r232 string. The subgroup within Parcubacteria and its status (Supported,
Provisional) are in Table S3, which holds every CPR
genome of the release: 219, two of them outside the survey set of Table S2.

Left out on purpose: file paths, the names of in-house BAM files and movies, and the `host_removed` column of the
sample table (the MODIFI host removal of the run2 samples was a no-op, found 2026-11-11).

Run (openpyxl lives in the env methy3):
  /home/shuaiw/miniconda3/envs/methy3/bin/python bench/make_supp_tables.py
The xlsx goes to bench/figures/paper_final_v2/ (git-ignored; it is NOT committed, shuai 2026-12-05).
"""
import argparse
import os
import re
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from release_complete_indels import EXCLUDED_SAMPLE_PREFIXES  # noqa: E402
import cpr_names  # noqa: E402

DATA = "/groups/banfield/projects/multienv/findel"
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG2 = f"{REPO}/bench/figures/paper_final_v2/fig2_indel_landscape/source_data"

# the same rules as bench/indel_landscape_data.py (Figure 2)
SAMPLE_MERGE = {"soil_115": "soil_s1_2", "soil_60": "soil_s3_1", "soil_80": "soil_s4_1", "soil_90": "soil_s3_2"}
PHYLUM_MERGE = r"^(.+)_[A-Z]{1,2}$"
PHYLUM_RENAME = {"Nanoarchaeota": "Nanobdellota"}
LINEAGE = {"bacteria (other)": "other bacteria", "archaea (other)": "other archaea"}
HABITAT = {"mock": "mock community (control)"}
ISOLATE_SET = "isolate"       # per_genome.tsv `set` of the release's pure-culture isolates: not in the tables
SPECIES = {"eco": "Escherichia coli", "kpn": "Klebsiella pneumoniae", "sau": "Staphylococcus aureus",
           "cje": "Campylobacter jejuni"}
# public read sets that are not in SRA / ENA (shuai 2026-12-05): dataset_id -> (where the reads are, description)
PUBLIC_ELSEWHERE = {
    "ocean_1": ("https://img.jgi.doe.gov/cgi-bin/mer/main.cgi?section=TaxonDetail&page=taxonDetail&taxon_oid=3300066022",
                "JGI IMG/M taxon 3300066022 (PI: Torben Nielsen)"),
    "96plex": ("https://downloads.pacbcloud.com/public/dataset/2021-11-Microbial-96plex/",
               "PacBio public dataset 2021-11-Microbial-96plex (96-plex isolate mix)"),
}
# what was sampled, where the deposited title does not say it (shuai 2026-12-17: kept in the analysis, stated as it is). Read from the
# NCBI BioSample / BioProject records and the papers on 2026-12-17 (<data>/release/_rebuild_2026-12-17_habitat_labels/
# public_sample_records_2026-12-17.tsv; <data>/ladder/reports/habitat_audit_papers_2026-12-17.md, habitat_audit_nopaper_2026-12-17.md).
# genome_id -> the note of Table S2 (shuai 2026-12-22: the table gives the metrics of the curated genome, "note加一句，这个是curated 过"; the
# methods text does not tell the story of the replaced contig). ynp_cb016_3_59_R_C replaces the release contig ynp_cb016_3_59_C, a tandem
# dimer of 1,341,290 bp (CheckM2 92.82 / 83.06; `REPLACED_GENOMES` of bench/release_complete_indels.py)
GENOME_NOTE = {
    "ynp_cb016_3_59_R_C": ("Manually curated from the reads: the assembled circular contig (1,341,290 bp) held two copies of this genome, "
                           "head to tail. All values of this row are those of the curated genome."),
}
# dataset_id -> the note of Table S1 (short)
SAMPLE_NOTE = {
    **{k: "cultured bacterial communities isolated from sugarcane (DNA pool of three communities)"
       for k in ("SRR23446539_sugarcane", "SRR23446540_sugarcane")},
    "humangut_1": "ZymoBIOMICS Fecal Reference (pooled human stool, reference material)",
    "humangut_2": "stool of a 27-month-old child, Malawi",
    "sludge_1": "granular sludge of a lab-scale anammox bioreactor",
    "antarctic_1": "geothermal soil, Mt. Rittmann, Antarctica",
    "antarctic_2": "geothermal soil, Mt. Melbourne, Antarctica",
    **{k: "mixed liquor of a pilot-scale biological nutrient removal plant, Virginia, USA" for k in ("bnr_1", "bnr_2")},
    **{k: "dried sludge of a municipal wastewater treatment plant, Helsinki, Finland" for k in ("wwtp_slu1", "wwtp_slu2", "wwtp_slu3")},
    **{k: "sewage sludge, Denmark" for k in ("wwtp_eu1003", "wwtp_eu1008", "wwtp_eu1010")},
    **{k: "sludge of a pilot-scale biological nutrient removal reactor, Madison, USA"
       for k in ("madison_200212a", "madison_200212b", "madison_200702a", "madison_210120b", "madison_210127a", "madison_211005b",
                 "madison_211020a", "sludge_2")},
    "ERR12723528_mice": "gnotobiotic mice with a defined community (altered Schaedler flora, eight strains, and strain UBA3401)",
    "ERR12723529_mice": "gnotobiotic mice with a defined community (altered Schaedler flora, eight strains)",
    **{k: "coral holobiont, Tara Pacific" for k in ("coral_1", "coral_2")},
}
HIFI, ONT = "PacBio HiFi", "Oxford Nanopore R10.4.1"     # Table S4 `platform`
PAIR_COLUMNS = ["platform", "species", "reference_isolate", "second_isolate", "ani_percent", "truth_insertions", "truth_deletions",
              "reference_reads_accession", "reference_assembly", "second_reads_accession", "second_assembly"]
GENOME_SET = {"survey": "metagenome, prokaryote", "phage": "metagenome, virus", "mock": "mock community"}

NOT_ASSIGNED = "not assigned"                            # Table S3: a CPR genome without a ggKbase subgroup

TITLES = {          # the titles of the manuscript's list of supplementary tables (shuai 2026-12-18)
    "S1": "Table S1 | PacBio HiFi sequencing datasets analyzed in this study.",
    "S2": "Table S2 | Circular complete genomes analyzed with Finddel.",
    "S3": "Table S3 | ggKbase and GTDB taxonomy lineages of CPR genomes.",
    "S4": "Table S4 | Pairs of bacterial isolates used to benchmark Finddel.",
}
SHEETS = {"S1": "Table S1 Datasets", "S2": "Table S2 Genomes", "S3": "Table S3 CPR lineages", "S4": "Table S4 Benchmark isolates"}


def legends(n):
    return {
        "S1": (f"One row per read set: {n['metagenomes']:,} PacBio HiFi metagenomes, one mock community and {n['rna']} public "
               "RNA-seq runs (metatranscriptome; used only to test the transcription of the LOOT RNA). accession is the SRA / "
               "ENA run, or the address of a public read set held elsewhere. reads_after_filtering is the number of HiFi reads used, after quality "
               "filtering and, for the public datasets, removal of host reads. genomes counts the genomes of Table S2 and "
               "indels their indels. note says what was sampled where the habitat does not."),
        "S2": (f"One row per genome: the {n['genomes']:,} complete circular prokaryotic genomes with read depth >= 5x; "
               "dataset_id links to Table S1. Taxonomy is GTDB release 232. cpr_lineage is the lineage of a CPR genome (its ggKbase broad group, Table S3). "
               "checkm2_completeness and checkm2_contamination (%) are those of CheckM2 1.0.1, which underestimates the completeness of CPR and DPANN genomes. "
               "depth is the mean read depth. n_indels counts "
               f"the complete insertions, deletions and replacements of 500 bp to 100 kb at allele fraction < 1 ({n['records']:,} in total). "
               "note marks a genome that was curated manually."),
        "S4": (f"One row per pair. PacBio HiFi: {n['pairs']} pairs of {n['pair_isolates']} isolates, assembled here with "
               f"hifiasm ({n['truth_ins']} insertions, {n['truth_del']} deletions). Oxford Nanopore R10.4.1: {n['ont_pairs']} "
               f"pairs of {n['ont_pair_isolates']} isolates with public genomes ({n['ont_truth_ins']} insertions, "
               f"{n['ont_truth_del']} deletions). The reads of the two isolates were mixed and mapped to the genome of the "
               "reference isolate; the truth is the insertions and deletions >= 500 bp between the two genomes. "
               "ani_percent is the average nucleotide identity of the two genomes (skani)."),
        "S3": (f"One row per genome: the {n['cpr_genomes']} complete circular genomes of CPR bacteria, {n['cpr_in_s2']} of them in Table S2. "
               "ggkbase_broad_group is the lineage of the genome, named as in ggKbase, and the name used throughout this study. "
               f"ggkbase_subgroup is the lineage within Parcubacteria, for the {n['cpr_subgroup']} of its {n['cpr_parcu']} genomes that are placed in one "
               f"(subgroup_status: Supported {n['cpr_supported']}, Provisional {n['cpr_provisional']}); the other genomes read \"not assigned\" in both columns. gtdb_taxonomy is the classification of "
               "the genome in GTDB release 232; a GTDB class is not a ggKbase group under another name."),
    }


def num(df, cols, integer=True):
    for c in cols:
        df[c] = pd.to_numeric(df[c], errors="coerce")
        if integer and df[c].notna().all():
            df[c] = df[c].astype(int)
    return df


def merged_phylum(s):
    s = s.replace(PHYLUM_RENAME)
    return s.str.replace(PHYLUM_MERGE, r"\1", regex=True)


def benchmark_pairs(iso, cases, studies=""):
    """Table S4, the HiFi rows: the clean pairs of sim/iso_pair_v1 and the truth events of the benchmark figure's cases."""
    import glob
    p = pd.read_csv(f"{iso}/pairs_grid_clean.tsv", sep="\t", dtype=str)
    e = pd.read_csv(f"{cases}/eval_clean/events.tsv", sep="\t", dtype=str)
    e = e[e.core == "True"].drop_duplicates("event_id")
    e["pair"] = e.case.str.split("/").str[0]
    e["size"] = e["size"].astype(int)
    c = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in sorted(glob.glob(f"{iso}/candidates_*.tsv"))])
    c = c.drop_duplicates("isolate").set_index("isolate")
    p["pair"] = "pair_" + p.code + "_" + p.host + "_" + p.rel
    assert set(p.pair) == set(e.pair) and set(e.type) == {"INS", "DEL"}
    out = pd.DataFrame({"platform": HIFI, "species": p.code.map(SPECIES), "reference_isolate": p.host,
                        "second_isolate": p.rel, "ani_percent": p.ani.astype(float)})
    study = {}
    if studies and os.path.exists(studies):          # run -> BioProject, looked up once in the SRA records (the file names its date)
        study = dict(pd.read_csv(studies, sep="\t", dtype=str)[["run_accession", "study_accession"]].values)
    for col, sel in (("truth_insertions", e.type == "INS"), ("truth_deletions", e.type == "DEL"),
                     ("truth_events_ge10kb", e["size"] >= 10000)):
        out[col] = p.pair.map(e[sel].groupby("pair").size()).fillna(0).astype(int).values
    for role, key in (("reference", "host"), ("second", "rel")):
        x = c.loc[p[key]]
        assert (x.chrom_circular == "True").all()
        out[f"{role}_reads_accession"] = p[key].values           # a HiFi isolate is named by its run
        out[f"{role}_bioproject"] = p[key].map(study).fillna("").values
        out[f"{role}_assembly"] = "hifiasm (this study)"
        out[f"{role}_assembly_size_bp"] = x.asm_size.astype(int).values
        out[f"{role}_contigs"] = x.n_contigs.astype(int).values
        out[f"{role}_chromosome_length_bp"] = x.chrom_len.astype(int).values
        out[f"{role}_completeness"] = x.completeness.astype(float).values
        out[f"{role}_contamination"] = x.contamination.astype(float).values
        out[f"{role}_chromosome_depth"] = x.chrom_depth.astype(float).round(1).values
    out = out.sort_values(["species", "ani_percent", "reference_isolate"], ascending=[True, False, True],
                          kind="stable").reset_index(drop=True)
    n = dict(pairs=len(out), pair_isolates=len(set(out.reference_isolate) | set(out.second_isolate)),
             truth_ins=int(out.truth_insertions.sum()), truth_del=int(out.truth_deletions.sum()))
    return out, n


def benchmark_pairs_ont(clean_pairs, events, isolates):
    """Table S4, the Nanopore rows: the clean held-out pairs of fig_benchmark_ont (pairs_heldout_clean.tsv of
    bench/ont_isolates/heldout_clean_pairs.py), the truth events of their scored cases, and per isolate the public
    accessions (isolates_public.tsv), CheckM2 of the public genome (species_choice.tsv) and the depth of the run used
    (qc_isolates.tsv), all three under `isolates` (= <data>/ont_isolates). Same columns as the HiFi rows."""
    p = pd.read_csv(clean_pairs, sep="\t", dtype=str)
    e = pd.read_csv(events, sep="\t", dtype=str)
    e = e[(e.core == "True") & e.type.isin(["INS", "DEL"])].drop_duplicates("event_id")   # REP: a class of its own
    e["pair"] = e.event_id.str.replace(r"_[A-Z]+\d+$", "", regex=True)
    e["size"] = e["size"].astype(int)
    p["pair"] = p.host + "__" + p.rel
    assert set(e.pair) <= set(p.pair)
    pub = pd.read_csv(f"{isolates}/isolates_public.tsv", sep="\t", dtype=str).set_index("isolate")
    chk = pd.read_csv(f"{isolates}/species_choice.tsv", sep="\t", dtype=str).set_index("sample")
    qc = pd.read_csv(f"{isolates}/qc_isolates.tsv", sep="\t", dtype=str).set_index("isolate")
    out = pd.DataFrame({"platform": ONT, "species": p.species, "reference_isolate": p.host, "second_isolate": p.rel,
                        "ani_percent": p.ani.astype(float)})
    for col, sel in (("truth_insertions", e.type == "INS"), ("truth_deletions", e.type == "DEL"),
                     ("truth_events_ge10kb", e["size"] >= 10000)):
        out[col] = p.pair.map(e[sel].groupby("pair").size()).fillna(0).astype(int).values
    for role, key in (("reference", "host"), ("second", "rel")):
        x = pub.loc[p[key]]
        assert (x.chrom_circular == "True").all()
        out[f"{role}_reads_accession"] = qc.loc[p[key], "runs"].values          # the run given to the callers
        out[f"{role}_bioproject"] = x.study.values
        out[f"{role}_assembly"] = x.assembly.values
        out[f"{role}_assembly_size_bp"] = x.asm_size.astype(int).values
        out[f"{role}_contigs"] = x.n_contigs.astype(int).values
        out[f"{role}_chromosome_length_bp"] = x.chrom_len.astype(int).values
        out[f"{role}_completeness"] = chk.loc[p[key], "completeness"].astype(float).values
        out[f"{role}_contamination"] = chk.loc[p[key], "contamination"].astype(float).values
        out[f"{role}_chromosome_depth"] = qc.loc[p[key], "chrom_depth"].astype(float).round(1).values
    out = out.sort_values(["species", "ani_percent", "reference_isolate"], ascending=[True, False, True],
                          kind="stable").reset_index(drop=True)
    n = dict(ont_pairs=len(out), ont_pair_isolates=len(set(out.reference_isolate) | set(out.second_isolate)),
             ont_truth_ins=int(out.truth_insertions.sum()), ont_truth_del=int(out.truth_deletions.sum()))
    return out, n


def reads_used(r):
    """Table S1, reads_after_filtering (2026-12-22, a reader's request; shuai: "不用统计raw reads数目了，只放过滤后的"): the reads of the
    file the assembly and Finddel used, i.e. after the quality filter of the assembly pipeline (BBDuk: reads of mean quality < 20 removed,
    both ends trimmed to Q20) and, for a public dataset, after the removal of host reads. Public dataset: step host_removed of
    <sample folder>/dehost.tsv (the `reads` of the sample table is the deposited, unfiltered count there). In-house dataset: the `reads` of
    the sample table = seqkit stats of the filtered reads file (public/own_reads_stats.tsv). The count BEFORE the filter is not given, at
    shuai's word: the public datasets have it (step raw; the filter trims bases and removes at most 10 reads of a dataset), the in-house
    ones were never counted."""
    if r.source != "public":
        assert r.source == "own" and str(r.reads).isdigit(), (r.sample, r.source, r.reads)
        return int(r.reads)
    st = pd.read_csv(f"{r.path}/dehost.tsv", sep="\t", dtype=str).set_index("step")
    assert list(st.index[:3]) == ["raw", "qc", "host_removed"], (r.sample, list(st.index))
    n_ = [int(st.reads[k]) for k in ("raw", "qc", "host_removed")]
    assert n_[0] >= n_[1] >= n_[2] > 0, (r.sample, n_)
    return n_[2]


def build(release, datasets_tsv, fig2, cpr_r232, rna_runs, checkm2):
    g = pd.read_csv(f"{release}/genomes.tsv", sep="\t", dtype=str)
    t = pd.read_csv(f"{release}/complete_indels_ge500bp.tsv", sep="\t", dtype=str)
    pg = pd.read_csv(f"{release}/stats/per_genome.tsv", sep="\t", dtype=str)
    d = pd.read_csv(datasets_tsv, sep="\t", dtype=str)
    ev = pd.read_csv(f"{fig2}/events_before_filter.csv", dtype=str)
    sv = pd.read_csv(f"{fig2}/phylum_merged_2026-11-25/indel_landscape_source_data.csv", dtype=str)

    bad = [s for s in g["sample"].unique() if s.startswith(tuple(EXCLUDED_SAMPLE_PREFIXES))]
    assert not bad, f"excluded samples in the release: {bad}"
    assert g.genome_id.is_unique and t.record_uid.is_unique
    assert set(t.genome_id) <= set(g.genome_id)
    # metagenomes (and the mock community) only: the release's pure-culture isolates are left out
    isolate = set(pg.genome_id[pg["set"] == ISOLATE_SET])
    assert isolate and set(g.dataset[g.genome_id.isin(isolate)]) == {"isolate"}
    g = g[~g.genome_id.isin(isolate)].copy()
    t = t[~t.genome_id.isin(isolate)].copy()
    ev = ev[ev["set"] != ISOLATE_SET]
    print(f"left out: {len(isolate)} isolate genomes")

    # ---- Table S2: genomes
    g = g.merge(pg[["genome_id", "set", "habitat", "in_stats", "phylum"]]
                .rename(columns={"habitat": "habitat_fig", "phylum": "phylum_pg"}),
                on="genome_id", validate="1:1")
    g = g.merge(sv[["genome_id", "phylum", "cpr_class", "cpr_group", "phylum_model", "cluster", "cluster_size", "is_representative"]]
                .rename(columns={"phylum": "phylum_fig"}), on="genome_id", how="left", validate="1:1")
    g["dataset_id"] = g["sample"].replace(SAMPLE_MERGE)
    g["habitat"] = g.habitat_fig.replace(HABITAT)
    g["lineage_group"] = g.host_group.replace(LINEAGE)
    # phylum as in Figure 2: the GTDB name (per_genome.tsv: Patescibacteria -> Patescibacteriota). A CPR genome stands in
    # the figure under its ggKbase broad group since 2026-12-18 (shuai; bench/cpr_names.py), not under its GTDB r232 class (the
    # class is still checked against the figure's table: Paceibacteria, ABY1 are older names of the soil genomes);
    # figure_lineage = the row of the figure
    g["phylum"] = g.phylum_pg.fillna("")
    r232 = pd.read_csv(cpr_r232, sep="\t", dtype=str).set_index("user_genome").classification.str.extract(r"c__([^;]*)")[0]
    is_cpr = g.host_group.eq("CPR")
    g["class"] = g.tax_class.where(~is_cpr, g.genome_id.map(r232).fillna(g.tax_class))
    assert not g.loc[is_cpr, "class"].isin(["Paceibacteria", "ABY1", ""]).any() and g.loc[is_cpr, "class"].notna().all()
    in_fig = g.phylum_fig.notna()
    assert (g.phylum_fig[in_fig] == g.phylum[in_fig]).all()
    assert (g.cpr_class[in_fig & is_cpr] == g["class"][in_fig & is_cpr]).all()
    g["cpr_lineage"] = [cpr_names.group(i) if c else "" for i, c in zip(g.genome_id, is_cpr)]       # KeyError: a CPR genome without a group
    assert (g.cpr_group[in_fig & is_cpr] == g.cpr_lineage[in_fig & is_cpr]).all() and g.cpr_group[in_fig & ~is_cpr].fillna("").eq("").all()
    g["figure_lineage"] = merged_phylum(g.phylum).where(~is_cpr, g.cpr_lineage)
    shown = in_fig & (g.phylum_model != "other")
    assert (g.figure_lineage[shown] == g.phylum_model[shown]).all(), g[shown & (g.figure_lineage != g.phylum_model)][
        ["genome_id", "figure_lineage", "phylum_model"]].head()
    g["genome_set"] = g["set"].map(GENOME_SET)
    in_survey = (g["set"] == "survey") & (g.in_stats == "True")
    assert (in_survey == g.cluster.notna()).all()
    g["in_survey_set"] = in_survey.map({True: "yes", False: "no"})
    g["in_model_set"] = (g.is_representative == "1").map({True: "yes", False: "no"})
    # n_indels: the records counted in Figure 2 (events_before_filter.csv, set survey: AF < 1; the release table also holds the few
    # records at AF = 1 of these genomes)
    assert set(ev.record_uid) <= set(t.record_uid)
    counted = t[t.record_uid.isin(set(ev[ev["set"] == "survey"].record_uid))]
    assert set(counted.genome_id) <= set(g.genome_id[in_survey])
    g["n_indels"] = g.genome_id.map(counted.groupby("genome_id").size()).fillna(0).astype(int)
    g = num(g, ["genome_length", "reads_used", "cluster_size"])
    g = num(g, ["depth_used"], integer=False)
    # CheckM2 completeness and contamination (2026-12-22, a reader's request at shuai's word), from the reports every assembly got when it
    # was made (CheckM2 1.0.1, contig by contig; collected by bench/collect_release_checkm2.py, nothing rerun). The values describe the
    # genomes, they select nothing: a genome is in the table because it is a closed circle. Three CPR circles of a second soil assembly
    # were in no report and were scored on their own (the collector's docstring)
    cm = pd.read_csv(checkm2, sep="\t", dtype=str).set_index("genome_id")
    assert cm.index.is_unique
    g["checkm2_completeness"] = pd.to_numeric(g.genome_id.map(cm.checkm2_completeness))
    g["checkm2_contamination"] = pd.to_numeric(g.genome_id.map(cm.checkm2_contamination))
    g = g.sort_values(["genome_set", "habitat", "dataset_id", "genome_id"], kind="stable").reset_index(drop=True)
    s2 = g[g.in_survey_set == "yes"].rename(columns={"genome_length": "genome_length_bp", "depth_used": "depth"})[
        ["genome_id", "dataset_id", "lineage_group", "taxonomy", "cpr_lineage", "genome_length_bp", "checkm2_completeness",
         "checkm2_contamination", "depth", "n_indels"]].reset_index(drop=True)
    assert set(GENOME_NOTE) <= set(s2.genome_id), sorted(set(GENOME_NOTE) - set(s2.genome_id))
    s2["note"] = s2.genome_id.map(GENOME_NOTE).fillna("")
    assert s2.checkm2_completeness.between(0, 100).all() and s2.checkm2_contamination.ge(0).all(), "a genome of Table S2 without a CheckM2 row"
    assert s2.cpr_lineage[s2.lineage_group == "CPR"].ne("").all() and s2.cpr_lineage[s2.lineage_group != "CPR"].eq("").all()

    # ---- Table S1: sequencing datasets
    d = d[d["sample"].isin(set(g["sample"]))].copy()
    assert d["sample"].is_unique and set(d["sample"]) == set(g["sample"])
    d["dataset_id"] = d["sample"].replace(SAMPLE_MERGE)
    for _, x in d.groupby("dataset_id"):                      # two names of one read set: the same reads file
        assert x.runs.nunique(dropna=False) == 1 and x.reads.nunique() == 1, x["sample"].tolist()
    d = d[d["sample"] == d.dataset_id].copy()                  # the row of the hifiasm-meta assembly
    assert len(d) == g.dataset_id.nunique()
    d["reads_after_filtering"] = [reads_used(r) for r in d.itertuples()]
    accession = d.runs.where(d.runs.fillna("").str.fullmatch(r"[SED]RR\d+(\s*[,;]\s*[SED]RR\d+)*"), "")
    d["accession"] = accession
    assert set(PUBLIC_ELSEWHERE) <= set(d.dataset_id)
    for k, (url, text) in PUBLIC_ELSEWHERE.items():
        assert (d.loc[d.dataset_id == k, "accession"] == "").all()
        d.loc[d.dataset_id == k, "accession"] = url
    d["data_source"] = (d.accession != "").map({True: "public", False: "in-house"})
    d["habitat"] = d.dataset_id.map(g.groupby("dataset_id").habitat.agg(lambda s: s.mode().iloc[0]))
    by = s2.groupby("dataset_id")                              # the genomes of Table S2; none for the mock community
    d["genomes"] = d.dataset_id.map(by.size()).astype("Int64")
    d["indels"] = d.dataset_id.map(by.n_indels.sum()).astype("Int64")
    d["_ctrl"] = d.habitat.isin(HABITAT.values())
    d = d.sort_values(["_ctrl", "habitat", "dataset_id"], kind="stable").reset_index(drop=True)
    s1 = d[
        ["dataset_id", "habitat", "data_source", "accession", "bioproject", "instrument", "reads_after_filtering", "genomes", "indels"]].copy()
    s1["reads_after_filtering"] = s1.reads_after_filtering.astype("Int64")

    n = dict(datasets=len(s1),
             metagenomes=int((~s1.habitat.isin(HABITAT.values())).sum()), genomes=len(s2), records=int(s2.n_indels.sum()))
    assert s1.genomes.sum() == len(s2) and s1.indels.sum() == n["records"] == len(counted)
    assert s1.genomes[~s1.habitat.isin(HABITAT.values())].notna().all()          # every metagenome has a genome in Table S2
    # the RNA-seq runs: appended after the HiFi rows (the counts above are those of the HiFi datasets); no assembly, genome or indel of their own
    s1.insert(2, "library", s1.habitat.isin(HABITAT.values()).map({True: "mock community", False: "metagenome"}))
    assert set(SAMPLE_NOTE) <= set(s1.dataset_id)
    # note: only curated text, what was sampled where the habitat does not say it (SAMPLE_NOTE) and where a read set outside SRA / ENA
    # is (PUBLIC_ELSEWHERE); the working notes and deposited titles of the sample table are left out
    s1["note"] = s1.dataset_id.map({**{k: v[1] for k, v in PUBLIC_ELSEWHERE.items()}, **SAMPLE_NOTE}).fillna("")
    r = pd.read_csv(rna_runs, sep="\t", dtype=str, comment="#")
    rna = pd.DataFrame({
        "dataset_id": r["sample"], "habitat": r.habitat, "library": "metatranscriptome", "data_source": "public",
        "accession": r.run, "bioproject": r.bioproject, "instrument": r.instrument,
        "note": r.isolation_source + ", " + r.location})
    assert rna.accession.is_unique and rna.dataset_id.is_unique and not set(rna.dataset_id) & set(s1.dataset_id)
    assert rna.accession.str.fullmatch(r"[SED]RR\d+").all() and set(rna.columns) <= set(s1.columns)
    s1 = pd.concat([s1.astype(object), rna.reindex(columns=s1.columns).astype(object)], ignore_index=True)
    n["rna"] = len(rna)
    return {"S1": s1, "S2": s2}, n


def write(tables, n, out):
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter

    bad = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")
    wb = Workbook()
    wb.remove(wb.active)
    leg = legends(n)
    for key, df in tables.items():
        ws = wb.create_sheet(SHEETS[key])
        ncol = len(df.columns)
        ws.cell(1, 1, TITLES[key]).font = Font(bold=True, size=12)
        c = ws.cell(2, 1, leg[key])
        c.alignment = Alignment(wrap_text=True, vertical="top")
        ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=min(ncol, 12))
        ws.row_dimensions[2].height = 75
        for j, name in enumerate(df.columns, 1):
            h = ws.cell(4, j, name)
            h.font = Font(bold=True)
            h.fill = PatternFill("solid", fgColor="D9D9D9")
        obj = df.astype(object).where(df.notna(), None)
        for row in obj.itertuples(index=False, name=None):
            ws.append([bad.sub("", v) if isinstance(v, str) else (None if v == "" else v) for v in row])
        assert ws.max_row == 4 + len(df)
        if "species" in df.columns and key == "S4":             # species names in italics
            j = list(df.columns).index("species") + 1
            for i in range(5, 5 + len(df)):
                ws.cell(i, j).font = Font(italic=True)
        if "accession" in df.columns:                           # a URL is a link
            j = list(df.columns).index("accession") + 1
            for i, v in enumerate(df.accession, 5):
                if isinstance(v, str) and v.startswith("http"):
                    ws.cell(i, j).hyperlink = v
                    ws.cell(i, j).font = Font(color="0563C1", underline="single")
        ws.freeze_panes = ws.cell(5, 2)
        ws.auto_filter.ref = f"A4:{get_column_letter(ncol)}{4 + len(df)}"
        for j, name in enumerate(df.columns, 1):
            width = df[name].head(2000).map(lambda v: len(str(v)) if pd.notna(v) else 0).max()
            ws.column_dimensions[get_column_letter(j)].width = min(max(len(name), int(width or 0)) + 2, 45)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    wb.save(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--release", default=f"{DATA}/release/complete_indels_2026-12-22")
    ap.add_argument("--datasets", default=f"{DATA}/public/datasets.tsv")
    ap.add_argument("--fig2-source", default=FIG2)
    ap.add_argument("--rna-runs", default=f"{REPO}/bench/supp_rna_runs.tsv",
                    help="the public RNA-seq runs appended to Table S1 (one row per run, kept by hand from the NCBI records)")
    ap.add_argument("--cpr-r232", default=f"{DATA}/cpr_genome_tree/2026-11-11/gtdbtk_classify/gtdbtk.bac120.summary.tsv",
                    help="GTDB-Tk r232 summary of the CPR genomes (as bench/indel_landscape_data.py)")
    ap.add_argument("--iso-pair", default=f"{DATA}/sim/iso_pair_v1", help="the isolate-pair benchmark (pairs, candidates)")
    ap.add_argument("--iso-cases", default=f"{DATA}/sim/iso_pair_v1/cases_M195_2cccb49",
                    help="its scored cases, those of the benchmark figure (bench/plot_fig_benchmark.py)")
    ap.add_argument("--iso-studies", default=f"{DATA}/sim/iso_pair_v1/isolate_studies_2026-12-15.tsv",
                    help="run_accession, study_accession of the HiFi isolates (the BioProject of each run in its NCBI SRA record, looked up 2026-12-15); absent = no bioproject for them")
    ont = f"{DATA}/sim/iso_pair_ont_v1/eval_heldout_73d1c35_ext1"
    ap.add_argument("--ont-pairs", default=f"{ont}/self/pairs_heldout_clean.tsv", help="the clean Nanopore pairs (fig_benchmark_ont)")
    ap.add_argument("--ont-events", default=f"{ont}/eval_clean/events.tsv", help="their scored truth events")
    ap.add_argument("--ont-isolates", default=f"{DATA}/ont_isolates", help="isolates_public.tsv, species_choice.tsv, qc_isolates.tsv")
    ap.add_argument("--checkm2", default=f"{REPO}/bench/release_checkm2_reports.tsv",
                    help="CheckM2 values of the release's prokaryote genomes, from the existing reports (bench/collect_release_checkm2.py)")
    ap.add_argument("--out", default=f"{REPO}/bench/figures/paper_final_v2/Supplementary_Tables_S1-S4.xlsx")
    a = ap.parse_args()
    tables, n = build(a.release, a.datasets, a.fig2_source, a.cpr_r232, a.rna_runs, a.checkm2)
    hifi, n4 = benchmark_pairs(a.iso_pair, a.iso_cases, a.iso_studies)
    ont_, n5 = benchmark_pairs_ont(a.ont_pairs, a.ont_events, a.ont_isolates)
    assert list(hifi.columns) == list(ont_.columns)
    pairs = pd.concat([hifi, ont_], ignore_index=True)[PAIR_COLUMNS]
    # Table S3: the name table shuai gave, as it is (the file bench/cpr_names.py reads); its genomes = the CPR genomes of the release
    s4 = pd.read_csv(cpr_names.RELEASE_TABLE, sep="\t", dtype=str)
    s4 = s4.fillna("")
    assert list(s4.columns) == ["genome_id", "ggkbase_broad_group", "ggkbase_subgroup", "subgroup_status"] and s4.genome_id.is_unique
    rel = pd.read_csv(f"{a.release}/genomes.tsv", sep="\t", dtype=str, usecols=["genome_id", "host_group", "taxonomy_source", "taxonomy"])
    assert set(s4.genome_id) == set(rel.genome_id[rel.host_group == "CPR"])
    # + the GTDB r232 lineage of the genome (shuai 2026-12-18: "可以把他们的GTDB lineage也作为一列放进去"): the release's taxonomy string, the
    # same cell as `taxonomy` of Table S2, so that a reader sees both names of a genome side by side
    tax = rel.set_index("genome_id").loc[s4.genome_id]
    assert tax.taxonomy_source.eq("GTDB").all() and tax.taxonomy.str.startswith("d__Bacteria;p__Patescibacteriota;c__").all()
    s4["gtdb_taxonomy"] = tax.taxonomy.to_numpy()
    s2c = tables["S2"][tables["S2"].lineage_group == "CPR"]
    assert set(s2c.genome_id) <= set(s4.genome_id) and (s2c.set_index("genome_id").cpr_lineage == s4.set_index("genome_id").ggkbase_broad_group.reindex(s2c.genome_id)).all()
    assert (s2c.set_index("genome_id").taxonomy == s4.set_index("genome_id").gtdb_taxonomy.reindex(s2c.genome_id)).all()
    tables["S3"] = s4
    tables["S4"] = pairs
    has_sub = s4.ggkbase_subgroup.ne("")
    st = s4.subgroup_status[has_sub].value_counts()
    assert set(st.index) == {"Supported", "Provisional"} and s4.subgroup_status[~has_sub].eq("").all()
    # a genome without a subgroup reads "not assigned" in both columns, not an empty cell (2026-12-22, a reader's request at shuai's word);
    # the name table itself (bench/cpr_ggkbase_group_levels_release.tsv, read by bench/cpr_names.py) keeps its empty cells
    s4.loc[~has_sub, ["ggkbase_subgroup", "subgroup_status"]] = NOT_ASSIGNED
    assert s4.ggkbase_broad_group[has_sub].eq("Parcubacteria").all()            # the legend says so
    n.update(cpr_genomes=len(s4), cpr_in_s2=len(s2c), cpr_parcu=int(s4.ggkbase_broad_group.eq("Parcubacteria").sum()), cpr_subgroup=int(has_sub.sum()),
             cpr_supported=int(st["Supported"]), cpr_provisional=int(st["Provisional"]))
    n.update(n4); n.update(n5)
    write(tables, n, a.out)
    for key, df in tables.items():
        print(f"{TITLES[key]}  rows {len(df):,}  columns {len(df.columns)}")
    print(n)
    print(a.out)


if __name__ == "__main__":
    main()
