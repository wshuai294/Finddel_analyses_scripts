#!/usr/bin/env python
"""CheckM2 completeness and contamination of the release's prokaryote genomes, collected from the EXISTING reports.

For the columns checkm2_completeness / checkm2_contamination of Supplementary Table S2 (bench/make_supp_tables.py; a
reader's request, shuai 2026-12-22). The release is not rescored (shuai 2026-12-22: "checkM2不用重新跑"): every assembly
was scored when it was made, by CheckM2 1.0.1 on its contigs one by one, and a complete circular genome is one contig,
so its row of that report is the genome's score. The reports:

  public dataset          <sample folder>/checkM2/quality_report.tsv          (sample folder = `path` of public/datasets.tsv)
  in-house, run2 sample   <RUN2>/<sample>/checkM2/quality_report.tsv          (run2 is under /groups/sachdeva/projects/methylation
                                                                               since 2026-12; the sample table still holds the old root)
  CoronaMine (susan, susan2)   /groups/banfield/projects/environmental/coronamine/2024/analysis/checkm2_PB_{100nm,2500nm}/
  rice field (RES)        <data root>/batch/rice/qc/checkm2/quality_report.tsv

A genome is looked up by its contig name in the assembly, then by its genome_id. A genome that is in none of them is
a circle taken from a second assembly of a sample (SR-VP soil, metaMDBG / hifiasm-meta of the SR-VP folder), which was
never scored: three genomes (soil_1_1267_C, soil_115_408986_C, soil_115_409006_C), scored on their own on 2026-12-22
at shuai's word ("那3个单独跑一下CheckM2补上"), same version and database, on the login node:

  checkm2 predict --input <NOT_SCORED>/input -x fna --output-directory <NOT_SCORED>/run --threads 8 \
      --database_path /shared/db/checkm2/1.0.1/CheckM2_database/uniref100.KO.1.dmnd --force
  (input = the genome_fasta of genomes.tsv, copied as <genome_id>.fna; <NOT_SCORED> below)

The curated genome ynp_cb016_3_59_R_C (release 2026-12-22, in place of the dimer contig ynp_cb016_3_59_C; bench/
release_complete_indels.py REPLACED_GENOMES) is in no assembly either and was scored the same way on 2026-12-22
(release_checkm2/complete_indels_2026-12-22_curated).

Their rows are read from those reports (OWN_SCORED_REPORTS), only for a genome that its assembly's report does not hold.
The viruses and the pure-culture isolates are not looked up.

Output (committed, read by make_supp_tables.py): bench/release_checkm2_reports.tsv = genome_id, checkm2_completeness,
checkm2_contamination, report.

Usage: python bench/collect_release_checkm2.py [--release <dir>] [--out bench/release_checkm2_reports.tsv]
"""
import argparse
import os

import pandas as pd

DATA = "/groups/banfield/projects/multienv/findel"
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUN2 = "/groups/sachdeva/projects/methylation/data/borg/paper/run2"
CORONAMINE = "/groups/banfield/projects/environmental/coronamine/2024/analysis"
OWN_REPORTS = {"susan": f"{CORONAMINE}/checkm2_PB_100nm/quality_report.tsv",
               "susan2": f"{CORONAMINE}/checkm2_PB_2500nm/quality_report.tsv"}
RICE = f"{DATA}/batch/rice/qc/checkm2/quality_report.tsv"
OWN_SCORED_REPORTS = [f"{DATA}/release_checkm2/{d}/run/quality_report.tsv"                 # Name = genome_id
                      for d in ("complete_indels_2026-12-13_not_scored", "complete_indels_2026-12-22_curated")]
NOT_PROKARYOTE_SETS = {"phage", "isolate"}          # `dataset` of genomes.tsv: no lookup


def report_of(dataset, sample, d):
    """The CheckM2 report of the assembly a genome of `sample` was taken from."""
    if d.source == "public":
        return f"{d.path}/checkM2/quality_report.tsv"
    assert d.source == "own", (sample, d.source)
    if sample in OWN_REPORTS:
        return OWN_REPORTS[sample]
    if "/run2/" in d.path:                          # the reads file of a run2 sample: .../run2/<sample>/<sample>.hifi.qc.HR.fq.gz
        return f"{RUN2}/{os.path.basename(os.path.dirname(d.path))}/checkM2/quality_report.tsv"
    assert dataset == "rice" or sample.startswith("RES_"), (dataset, sample, d.path)
    return RICE


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--release", default=f"{DATA}/release/complete_indels_2026-12-22")
    ap.add_argument("--datasets", default=f"{DATA}/public/datasets.tsv")
    ap.add_argument("--out", default=f"{REPO}/bench/release_checkm2_reports.tsv")
    a = ap.parse_args()
    g = pd.read_csv(f"{a.release}/genomes.tsv", sep="\t", dtype=str)
    g = g[~g.dataset.isin(NOT_PROKARYOTE_SETS)]
    d = pd.read_csv(a.datasets, sep="\t", dtype=str).drop_duplicates("sample").set_index("sample")
    cache, rows, missing = {}, [], []
    extra = pd.concat([pd.read_csv(p, sep="\t", dtype=str).assign(report=p) for p in OWN_SCORED_REPORTS]).set_index("Name")
    assert extra.index.is_unique
    used_extra = set()
    for r in g.itertuples():
        rep = report_of(r.dataset, r.sample, d.loc[r.sample])
        if rep not in cache:
            assert os.path.exists(rep), (r.sample, rep)
            cache[rep] = pd.read_csv(rep, sep="\t", dtype=str).set_index("Name")
            assert cache[rep].index.is_unique, rep
        t = cache[rep]
        key = next((k for k in (r.contig, r.genome_id) if k in t.index), None)
        if key is None and r.genome_id in extra.index:
            t, key, rep = extra, r.genome_id, extra.report[r.genome_id]
            used_extra.add(key)
        if key is None:
            missing.append((r.genome_id, r.contig, rep))
            continue
        comp, cont = float(t.Completeness[key]), float(t.Contamination[key])
        assert 0 <= comp <= 100 and cont >= 0, (r.genome_id, comp, cont)
        # the report's Genome_Size is the contig's length: the row is this genome, not a namesake
        assert int(t.Genome_Size[key]) == int(r.genome_length), (r.genome_id, t.Genome_Size[key], r.genome_length)
        rows.append((r.genome_id, t.Completeness[key], t.Contamination[key], rep))
    out = pd.DataFrame(rows, columns=["genome_id", "checkm2_completeness", "checkm2_contamination", "report"])
    assert out.genome_id.is_unique and used_extra == set(extra.index), sorted(set(extra.index) - used_extra)
    out.to_csv(a.out, sep="\t", index=False)
    print(f"{len(g):,} prokaryote genomes of metagenomes, {len(out):,} with a CheckM2 row from {len(cache)} reports -> {a.out}")
    print(f"scored on their own (not in an assembly's report): {sorted(used_extra)}")
    print(f"without a row: {len(missing)}")
    for m in missing:
        print("  ", *m, sep="\t")


if __name__ == "__main__":
    main()
