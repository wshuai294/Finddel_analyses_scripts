#!/usr/bin/env python
"""Select the complete genomes of the batch dataset and write its manifests (shuai, 2026-11-04).

The batch dataset (/groups/banfield/projects/multienv/findel/batch/) holds, per category (human / CPR / DPANN /
phage), one self-contained folder: `manifest.tsv`, `reads/<sample>.fq.gz` (symlinks to the whole-metagenome HiFi
reads of every sample of the category) and `genomes/<genome_id>/` (the contig, its non-competitive BAM; written by
scripts/run_batch_nc_map_slurm.sh). This script recomputes the genome selection from the primary sources, so the
selection is reproducible and not a hand-made table:

- human: every circular contig (`_C`) of the run2 infant_* hifiasm assemblies (asthma_* excluded, shuai 2026-11-20) that CheckM2 rates
  complete >= 90 % and contaminated <= 5 % (272 genomes on 2026-11-04).
- CPR / DPANN: every circular contig >= 500 kb of (a) the ggkbase soil assemblies
  (/home/shuaiw/borg/paper/curated_genome/unique, classified per contig by GTDB-Tk in /home/shuaiw/borg/paper/gg_run3)
  and (b) the two CoronaMine assemblies (susan = 100 nm, susan2 = 2500 nm; GTDB-Tk in results/*/gtdb_out) whose
  GTDB phylum is Patescibacteria(ota) (CPR) or one of the DPANN phyla below. Both CoronaMine assemblies are kept
  without deduplication (shuai). CheckM2 is not used for these: it under-scores CPR and DPANN, the circle is the
  completeness evidence.
- phage (shuai 2026-11-06): every circular contig (`_C`) >= 10 kb of the run2 hifiasm assemblies that the MODIFI ECE
  annotation (/home/shuaiw/MODIFI/benchmark/ece_anno, refilter_v2.py; table ECE_PASS) passes as a virus called by
  geNomad (provirus regions excluded) with >= 2 of {terminase large or small, major capsid, portal} from Pfam v37
  UNION VOGdb r98, not chromosomal (no rRNA, < 5 single-copy core genes) and <= 10 % zero-coverage positions
  (1082 phages on 2026-11-06). Taxonomy = geNomad's (virus_summary.tsv of the sample).

- public environments (shuai 2026-11-11): one category per environment of bench/public_hifi/samples.tsv (anaerobic
  digester, sludge, hot spring, peat, public soil, marine sediment, estuary, seawater, hypersaline, lichen, sheep /
  chicken / human adult / panda / pig / insect gut, cheese rind, coral, sponge), the run2-environment rule on the
  assemblies of scripts/run_public_assemble_slurm.sh under <data>/public/<environment>/<sample>/.
- run2 environments (shuai 2026-11-09, "as for the human infants, every run2 sample"): the 20 run2 samples that are not
  infant_* / asthma_*, one category per environment (mock = 96plex, mouse, sugarcane, cow = cow_1 + cow_bioreactor_*,
  ocean, soil = soil_1, soil_2, soil_s*). A genome = a circular contig (`_C`) that CheckM2 rates >= 90 / <= 5, OR that
  is >= 500 kb with a CPR / DPANN GTDB phylum (CheckM2 under-scores those). run2 soil assemblies are hifiasm, not the
  ggkbase versions of CPR / DPANN, so an organism can occur in both categories (kept, as susan / susan2).
- rice (shuai 2026-11-09): the same rule on Jack's five RES samples that yielded the curated Saccharibacteria genomes
  (RHA_A19 / A82 / A145 / A148 / A167); their circles are copied to <root>/rice/assemblies/<sample>.circular.fa and
  rated by scripts/run_rice_genome_qc_slurm.sh (<root>/rice/qc/checkm2, qc/gtdb).
- mine (shuai 2026-11-10): CoronaMine's other complete genomes, a circle of susan / susan2 that CheckM2 (the CoronaMine
  project's checkm2_PB_100nm / _2500nm reports) rates >= 90 / <= 5 and whose phylum is not CPR / DPANN (select_mine).
- isolate (shuai 2026-11-10): the circular chromosome of each pure batch2 HiFi isolate on which the earlier isolate round
  (results/isolates_batch2) found a complete INS / DEL / REP (select_isolate); reads `<iso>.hifi.qc.fq.gz`.
- linear (shuai 2026-11-21): NON-circular contigs >= 500 kb with a CPR / DPANN / Omnitrophota GTDB phylum from every
  source above (run2, public, ggkbase soil, CoronaMine), one contig = one genome (select_linear); the rice contigs
  are the category linear_rice. linear_other / linear_other_rice (shuai 2026-11-22): the same rule for every other
  GTDB phylum (chicken gut left out).

Reads are the quality-filtered, human-removed HiFi reads (`*.hifi.qc.HR.fq.gz` for run2 samples, the hifiasm input;
`*.pb-hifi.qc.fq.gz` for CoronaMine). The 2022 soil depth samples (metaMDBG assemblies) were sequenced on three
movies with two barcodes each; run2 holds their reads as soil_s1_*/s3_*/s4_* fastqs, and the depth <-> run2 sample
pairing comes from --soil-reads (a TSV written after a read-name check, never guessed).

Usage: python bench/batch_select_genomes.py --root /groups/banfield/projects/multienv/findel/batch
           --soil-reads <tsv: depth_cm<TAB>run2_sample> [--categories human,CPR,DPANN,phage,mock,mouse,sugarcane,cow,ocean,soil,rice,mine,isolate] [--dry-run]
"""
from __future__ import annotations

import argparse
import collections
import csv
import os
import sys

# GTDB-Tk 2.7 writes every related reference of a genome into one field (other_related_references); with one contig
# per bin a field reaches 272 kb (public sludge_2), above the csv module's 131,072-character default, and the reader
# raised "field larger than field limit" on the first public sample.
csv.field_size_limit(sys.maxsize)

RUN2 = "/home/shuaiw/borg/paper/run2"
# shuai 2026-12-13: the SR-VP assemblies of GG_UNIQUE are a second assembly of the reads of run2 soil samples (soil_1,
# soil_2, soil_115 / 60 / 80 / 90 = run2 soil_s1_2 / s3_1 / s4_1 / s3_2). Their rows stay in the CPR / DPANN manifests
# (the runs exist), but no release holds them: release_complete_indels.EXCLUDED_ASSEMBLY_DIRS. The CPR / DPANN genomes
# of those samples are the run2 circles of the `soil` manifest.
GG_UNIQUE = "/home/shuaiw/borg/paper/curated_genome/unique"
GG_RUN3 = "/home/shuaiw/borg/paper/gg_run3"
GG_RUN4 = "/home/shuaiw/borg/paper/gg_run4"
RESULTS = "/groups/banfield/projects/multienv/findel/results"
SEQ2025 = "/groups/banfield/sequences/2025"

CPR_PHYLA = {"p__Patescibacteria", "p__Patescibacteriota"}
# both spellings of a renamed phylum: Nanoarchaeota = Nanobdellota and Nanohaloarchaeota = Nanohalarchaeota from GTDB
# r226 on (the second pair was missing until 2026-11-24: the 7 saltern Nanosalinaceae circles were "archaea (other)")
DPANN_PHYLA = {"p__Nanoarchaeota", "p__Nanobdellota", "p__Micrarchaeota", "p__Aenigmatarchaeota", "p__Nanohaloarchaeota",
               "p__Nanohalarchaeota", "p__Iainarchaeota", "p__Undinarchaeota", "p__Huberarchaeota", "p__Altiarchaeota",
               "p__EX4484-52", "p__SpSt-1190", "p__B1Sed10-29"}
MIN_LEN_CPR_DPANN = 500_000
# One GTDB release for every genome (2026-12-13, bench/gtdb_r232_unify.py): the source folders below were classified on
# r220 (run2 except soil_2, the isolates), r226 (run2 soil_2, gg_run3) and r232 (CoronaMine, rice, public). The genomes
# are still SELECTED on their source's lineage (run2 is read-only; no circle >= 500 kb enters or leaves the CPR / DPANN
# rule under r232, checked on 669 candidates), and the manifest then takes the r232 lineage of this table.
GTDB_R232 = "/groups/banfield/projects/multienv/findel/batch/gtdb_r232/gtdb_r232.tsv"
MIN_LEN_PHAGE = 10_000
ECE_PASS = "/home/shuaiw/borg/revision/ece_anno/expanded/filterpass_FINAL.csv"
HQ_COMPLETENESS, HQ_CONTAMINATION = 90.0, 5.0

# ggkbase soil assemblies: sample -> (assembly basename, depth source)
GG_SOIL = {
    "soil_1": "SR-VP_9_9_2021_81_5A_0_75m_PACBIO-HIFI_HIFIASM-META",
    "soil_2": "SR-VP_9_9_2021_34_2B_1_4m_PACBIO-HIFI_HIFIASM-META",
    "soil_60": "SR-VP_07_25_2022_A1_60cm_PACBIO-HIFI",
    "soil_80": "SR-VP_07_25_2022_A1_80cm_PACBIO-HIFI",
    "soil_90": "SR-VP_07_25_2022_A1_90cm_PACBIO-HIFI",
    "soil_100": "SR-VP_07_25_2022_A1_100cm_PACBIO-HIFI",
    "soil_110": "SR-VP_07_25_2022_A1_110cm_PACBIO-HIFI",
    "soil_115": "SR-VP_07_25_2022_A1_115cm_PACBIO-HIFI",
}
CORONAMINE = {
    "susan": dict(prefix="CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB",
                  ref="/home/shuaiw/methylation/curation/data/susan/CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_scaffold.fa",
                  gtdb=f"{RESULTS}/susan_nc/gtdb_out/gtdbtk.all.summary.tsv"),
    "susan2": dict(prefix="CoronaMine_BoilerAditFilter_2500nm_15_12_2024_PB",
                   ref="/groups/banfield/projects/environmental/coronamine/2024/assembly.d/"
                       "CoronaMine_BoilerAditFilter_2500nm_15_12_2024_PB_HighMem/CoronaMine_BoilerAditFilter_2500nm_15_12_2024_PB_scaffold.fa",
                   gtdb=f"{RESULTS}/susan2/gtdb_out/gtdbtk.all.summary.tsv"),
}
MANIFEST_COLS = ["category", "sample", "genome_id", "contig", "length", "phylum", "classification", "depth_est",
                 "ref_fa", "reads_fq", "out_dir"]


def read_fai(path: str) -> dict[str, int]:
    with open(path) as fh:
        return {line.split("\t")[0]: int(line.split("\t")[1]) for line in fh if line.strip()}


def read_gtdb(*paths: str) -> dict[str, str]:
    """user_genome -> classification; an ar53 row (d__Archaea) wins over a bac120 'Unclassified' for the same contig."""
    out: dict[str, str] = {}
    for p in paths:
        if not p or not os.path.exists(p):
            continue
        with open(p) as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for row in rd:
                cl = row["classification"]
                prev = out.get(row["user_genome"])
                if prev is None or (cl.startswith("d__") and not prev.startswith("d__")):
                    out[row["user_genome"]] = cl
    return out


def phylum_of(classification: str) -> str:
    parts = classification.split(";")
    return parts[1] if len(parts) > 1 and parts[1].startswith("p__") else ""


def read_mean_depth_csv(path: str) -> dict[str, float]:
    out: dict[str, float] = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for row in csv.DictReader(fh):
            try:
                out[row["contig"]] = float(row["depth"])
            except (KeyError, ValueError):
                pass
    return out


def short_name(contig: str) -> str:
    """`<prefix>_1230_C` -> `1230_C` (the last two underscore fields; `_RC` and FINAL_*_complete names are kept whole)."""
    parts = contig.split("_")
    if len(parts) >= 2 and parts[-1] in ("C", "RC", "L") and parts[-2].isdigit():
        return f"{parts[-2]}_{parts[-1]}"
    return contig


# shuai 2026-11-20: the asthma cohort (run2 asthma_*) is excluded from every analysis; the same prefix as
# release_complete_indels.EXCLUDED_SAMPLE_PREFIXES (not imported: that module imports this one)
def select_human() -> list[dict]:
    rows = []
    samples = sorted(d for d in os.listdir(RUN2) if d.startswith("infant_"))
    for s in samples:
        ref = f"{RUN2}/{s}/{s}.hifiasm.p_ctg.rename.fa"
        fai = read_fai(ref + ".fai")
        checkm = {}
        with open(f"{RUN2}/{s}/checkM2/quality_report.tsv") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                checkm[row["Name"]] = (float(row["Completeness"]), float(row["Contamination"]))
        gtdb = read_gtdb(f"{RUN2}/{s}/GTDB/gtdbtk.bac120.summary.tsv", f"{RUN2}/{s}/GTDB/gtdbtk.ar53.summary.tsv")
        depth = read_mean_depth_csv(f"{RUN2}/{s}/{s}_methylation4/mean_depth.csv")
        for contig, length in fai.items():
            if not contig.endswith("_C") or contig not in checkm:
                continue
            comp, cont = checkm[contig]
            if comp < HQ_COMPLETENESS or cont > HQ_CONTAMINATION:
                continue
            cl = gtdb.get(contig, "NOT_IN_GTDB")
            rows.append(dict(category="human", sample=s, genome_id=contig, contig=contig, length=length,
                             phylum=phylum_of(cl), classification=cl, depth_est=depth.get(contig, "NA"), ref_fa=ref,
                             reads_src=f"{RUN2}/{s}/{s}.hifi.qc.HR.fq.gz"))
    return rows


RUN2_ENV = {"96plex": "mock", "ERR12723528_mice": "mouse", "ERR12723529_mice": "mouse",
            "SRR23446539_sugarcane": "sugarcane", "SRR23446540_sugarcane": "sugarcane", "ocean_1": "ocean"}
RICE_SAMPLES = ["RES_22_06_09_W1_D1_B_MG_PACBIO", "RES_22_07_14_D1_D1_B_MG_PACBIO", "RES_RHZ_22_06_09_W1_R3_MG_PACBIO",
                "RES_RHZ_22_07_05_W1_R2_MG_PACBIO", "RES_RHZ_22_07_14_D2_R1_MG_PACBIO"]
SEQ2026 = "/groups/banfield/sequences/2026"
ENV_CATEGORIES = ("mock", "mouse", "sugarcane", "cow", "ocean", "soil")


def run2_env_of(sample: str) -> str | None:
    if sample.startswith(("infant_", "asthma_")):
        return None
    if sample.startswith("cow_"):
        return "cow"
    if sample.startswith("soil_"):
        return "soil"
    return RUN2_ENV.get(sample)


def read_checkm2(path: str) -> dict[str, tuple[float, float]]:
    with open(path) as fh:
        return {r["Name"]: (float(r["Completeness"]), float(r["Contamination"])) for r in csv.DictReader(fh, delimiter="\t")}


def is_complete_genome(contig: str, length: int, checkm: dict, gtdb: dict) -> bool:
    """A circle rated high quality by CheckM2, or a circle >= 500 kb of a CPR / DPANN phylum (CheckM2 under-scores them)."""
    if not contig.endswith("_C"):
        return False
    comp, cont = checkm.get(contig, (0.0, 100.0))
    if comp >= HQ_COMPLETENESS and cont <= HQ_CONTAMINATION:
        return True
    return length >= MIN_LEN_CPR_DPANN and category_of(gtdb.get(contig, "")) is not None


def select_run2_env() -> list[dict]:
    rows = []
    for s in sorted(os.listdir(RUN2)):
        cat = run2_env_of(s)
        if cat is None or not os.path.isdir(f"{RUN2}/{s}"):
            continue
        ref = f"{RUN2}/{s}/{s}.hifiasm.p_ctg.rename.fa"
        checkm = read_checkm2(f"{RUN2}/{s}/checkM2/quality_report.tsv")
        gtdb = read_gtdb(f"{RUN2}/{s}/GTDB/gtdbtk.bac120.summary.tsv", f"{RUN2}/{s}/GTDB/gtdbtk.ar53.summary.tsv")
        depth = read_mean_depth_csv(f"{RUN2}/{s}/{s}_methylation4/mean_depth.csv")
        for contig, length in read_fai(ref + ".fai").items():
            if not is_complete_genome(contig, length, checkm, gtdb):
                continue
            cl = gtdb.get(contig, "NOT_IN_GTDB")
            rows.append(dict(category=cat, sample=s, genome_id=contig, contig=contig, length=length, phylum=phylum_of(cl),
                             classification=cl, depth_est=depth.get(contig, "NA"), ref_fa=ref,
                             reads_src=f"{RUN2}/{s}/{s}.hifi.qc.HR.fq.gz"))
    return rows


PUBLIC = "/groups/banfield/projects/multienv/findel/public"
PUBLIC_SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "public_hifi", "samples.tsv")


def public_samples() -> list[tuple[str, str]]:
    """(sample, environment) of bench/public_hifi/samples.tsv, the public HiFi metagenomes of 2026-11-11."""
    out = []
    with open(PUBLIC_SAMPLES) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if line.startswith("#") or f[0] in ("sample", "") or len(f) < 2:
                continue
            out.append((f[0], f[1]))
    return out


def select_public(cats: list[str]) -> list[dict]:
    """The public environments (shuai 2026-11-11: more environments, CPR not required): category = the environment
    of samples.tsv, the same rule as the run2 environments on folders that scripts/run_public_assemble_slurm.sh lays
    out like run2 (<env>/<s>/<s>.hifiasm.p_ctg.rename.fa, checkM2/, GTDB/). A sample whose assembly chain has not
    finished (no annotation.done) is skipped and named; depth_est is NA (no methylation run on public reads)."""
    rows = []
    for s, env in public_samples():
        if env not in cats:
            continue
        d = f"{PUBLIC}/{env}/{s}"
        if not os.path.exists(f"{d}/annotation.done"):
            print(f"[{env}] {s}: assembly / CheckM2 / GTDB not finished, skipped", file=sys.stderr)
            continue
        ref = f"{d}/{s}.hifiasm.p_ctg.rename.fa"
        checkm = read_checkm2(f"{d}/checkM2/quality_report.tsv")
        gtdb = read_gtdb(f"{d}/GTDB/gtdbtk.bac120.summary.tsv", f"{d}/GTDB/gtdbtk.ar53.summary.tsv")
        for contig, length in read_fai(ref + ".fai").items():
            if not is_complete_genome(contig, length, checkm, gtdb):
                continue
            cl = gtdb.get(contig, "NOT_IN_GTDB")
            rows.append(dict(category=env, sample=s, genome_id=contig, contig=contig, length=length, phylum=phylum_of(cl),
                             classification=cl, depth_est="NA", ref_fa=ref, reads_src=f"{d}/{s}.hifi.qc.HR.fq.gz"))
    return rows


def select_rice(root: str) -> list[dict]:
    qc = f"{root}/rice/qc"
    checkm = read_checkm2(f"{qc}/checkm2/quality_report.tsv")
    gtdb = read_gtdb(f"{qc}/gtdb/gtdbtk.bac120.summary.tsv", f"{qc}/gtdb/gtdbtk.ar53.summary.tsv")
    rows = []
    for s in RICE_SAMPLES:
        ref = f"{root}/rice/assemblies/{s}.circular.fa"
        for contig, length in read_fai(ref + ".fai").items():
            if not is_complete_genome(contig, length, checkm, gtdb):
                continue
            cl = gtdb.get(contig, "NOT_IN_GTDB")
            rows.append(dict(category="rice", sample=s, genome_id=contig, contig=contig, length=length, phylum=phylum_of(cl),
                             classification=cl, depth_est="NA", ref_fa=ref,
                             reads_src=f"{SEQ2026}/{s}/raw.d/{s}.pb-hifi.qc.fq.gz"))
    return rows


def coronamine_depths() -> tuple[dict, dict]:
    """susan: short contig name -> depth_full of results/susan_nc/circular/*/depth.tsv; susan2: contig -> meandepth of
    results/susan2_nc/coverage_all.tsv (estimates only; the map wrapper measures the depth used)."""
    susan_depth, susan2_depth = {}, {}
    circ_dir = f"{RESULTS}/susan_nc/circular"
    if os.path.isdir(circ_dir):
        for d in os.listdir(circ_dir):
            p = f"{circ_dir}/{d}/depth.tsv"
            if os.path.exists(p):
                with open(p) as fh:
                    for row in csv.DictReader(fh, delimiter="\t"):
                        susan_depth[row["contig"]] = row["depth_full"]
    cov = f"{RESULTS}/susan2_nc/coverage_all.tsv"
    if os.path.exists(cov):
        with open(cov) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                susan2_depth[row["#rname"]] = f"{float(row['meandepth']):.1f}"
    return susan_depth, susan2_depth


CORONAMINE_CHECKM2 = {"susan": "/groups/banfield/projects/environmental/coronamine/2024/analysis/checkm2_PB_100nm/quality_report.tsv",
                      "susan2": "/groups/banfield/projects/environmental/coronamine/2024/analysis/checkm2_PB_2500nm/quality_report.tsv"}


def select_mine() -> list[dict]:
    """CoronaMine's other complete genomes (shuai 2026-11-10): a circle that CheckM2 rates >= 90 / <= 5 and whose GTDB
    phylum is not CPR / DPANN (those are the CPR / DPANN categories already). Every circle of both assemblies is in the
    CheckM2 report; GTDB-Tk covers every circle >= 100 kb."""
    rows = []
    susan_depth, susan2_depth = coronamine_depths()
    for s, info in CORONAMINE.items():
        checkm = read_checkm2(CORONAMINE_CHECKM2[s])
        gtdb = read_gtdb(info["gtdb"])
        reads = f"{SEQ2025}/{info['prefix']}/raw.d/{info['prefix']}.pb-hifi.qc.fq.gz"
        for contig, length in read_fai(info["ref"] + ".fai").items():
            if not contig.endswith("_C") or contig not in checkm:
                continue
            comp, cont = checkm[contig]
            cl = gtdb.get(contig, "NOT_IN_GTDB")
            if comp < HQ_COMPLETENESS or cont > HQ_CONTAMINATION or category_of(cl) is not None:
                continue
            short = short_name(contig)
            dep = susan_depth.get(short, "NA") if s == "susan" else susan2_depth.get(contig, "NA")
            rows.append(dict(category="mine", sample=s, genome_id=f"{s}_{short}", contig=contig, length=length,
                             phylum=phylum_of(cl), classification=cl, depth_est=dep, ref_fa=info["ref"], reads_src=reads))
    return rows


ISO_BATCH2 = "/home/shuaiw/borg/paper/isolation/batch2_results"
ISO_PREV = f"{RESULTS}/isolates_batch2"


def select_isolate() -> list[dict]:
    """Pure HiFi isolates (shuai 2026-11-10: the circular complete pure isolates, chromosome only, and only those on which
    the earlier isolate round found an InDel). The earlier round (results/isolates_batch2, code 50cffa7, PROGRESS
    2026-10-09) ran the deepest pure isolate (CheckM2 contamination < 5 %) of every GTDB species; an isolate enters when
    its longest contig (the chromosome) is circular and that round's complete_indels.tsv has an INS / DEL / REP on it.
    Purity, taxonomy and the chromosome are re-read from the isolate's own folder (checkM2/, GTDB/, the hifiasm FASTA)."""
    prev = collections.defaultdict(int)
    with open(f"{ISO_PREV}/complete_indels.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["type"] in ("INS", "DEL", "REP"):
                prev[(r["sample"], r["contig"])] += 1
    rows = []
    for iso in sorted({s for s, _ in prev}):
        d = f"{ISO_BATCH2}/{iso}"
        cont = float(next(csv.DictReader(open(f"{d}/checkM2/quality_report.tsv"), delimiter="\t"))["Contamination"])
        if cont >= 5.0:
            continue
        ref = f"{d}/{iso}.hifiasm.p_ctg.rename.fa"
        fai = read_fai(ref + ".fai")
        chrom = max(fai, key=fai.get)
        if not chrom.endswith("_C") or (iso, chrom) not in prev:
            continue
        cl = next(iter(read_gtdb(f"{d}/GTDB/gtdbtk.bac120.summary.tsv", f"{d}/GTDB/gtdbtk.ar53.summary.tsv").values()), "NOT_IN_GTDB")
        depth = read_mean_depth_csv(f"{d}/{iso}_methylation4/mean_depth.csv")
        rows.append(dict(category="isolate", sample=iso, genome_id=chrom, contig=chrom, length=fai[chrom],
                         phylum=phylum_of(cl), classification=cl, depth_est=depth.get(chrom, "NA"), ref_fa=ref,
                         reads_src=f"{d}/{iso}.hifi.qc.fq.gz"))
    return rows


def select_cpr_dpann(soil_reads: dict[str, str]) -> list[dict]:
    rows = []
    # (a) ggkbase soil assemblies
    for s, base in GG_SOIL.items():
        ref = f"{GG_UNIQUE}/{base}.contigs.fa"
        fai = read_fai(ref + ".fai")
        gtdb = read_gtdb(f"{GG_RUN3}/{s}/GTDB/gtdbtk.bac120.summary.tsv", f"{GG_RUN3}/{s}/GTDB/gtdbtk.ar53.summary.tsv")
        depth = read_mean_depth_csv(f"{GG_RUN4}/{s}/{s}_methylation4/mean_depth.csv") or \
            read_mean_depth_csv(f"{GG_RUN3}/{s}/{s}_methylation4/mean_depth.csv")
        reads = soil_reads.get(s)
        for contig, length in fai.items():
            circular = contig.endswith(("_C", "_RC")) or contig.endswith("complete")
            if not circular or length < MIN_LEN_CPR_DPANN:
                continue
            cl = gtdb.get(contig, "NOT_IN_GTDB")
            cat = category_of(cl)
            if cat is None:
                continue
            rows.append(dict(category=cat, sample=s, genome_id=f"{s}_{short_name(contig)}", contig=contig, length=length,
                             phylum=phylum_of(cl), classification=cl, depth_est=depth.get(contig, "NA"), ref_fa=ref,
                             reads_src=reads))
    # (b) CoronaMine
    susan_depth, susan2_depth = coronamine_depths()
    for s, info in CORONAMINE.items():
        fai = read_fai(info["ref"] + ".fai")
        gtdb = read_gtdb(info["gtdb"])
        reads = f"{SEQ2025}/{info['prefix']}/raw.d/{info['prefix']}.pb-hifi.qc.fq.gz"
        for contig, length in fai.items():
            if not contig.endswith("_C") or length < MIN_LEN_CPR_DPANN:
                continue
            cl = gtdb.get(contig, "NOT_IN_GTDB")
            cat = category_of(cl)
            if cat is None:
                continue
            short = short_name(contig)
            dep = susan_depth.get(short, "NA") if s == "susan" else susan2_depth.get(contig, "NA")
            rows.append(dict(category=cat, sample=s, genome_id=f"{s}_{short}", contig=contig, length=length,
                             phylum=phylum_of(cl), classification=cl, depth_est=dep, ref_fa=info["ref"], reads_src=reads))
    return rows


LINEAR_PHYLA = CPR_PHYLA | DPANN_PHYLA | {"p__Omnitrophota"}
MIN_LEN_LINEAR = 500_000
LINEAR_OTHER_SKIP_PREFIXES = ("chicken_",)   # select_linear(other=True): chicken_gut stopped by shuai (2026-11-20 / 21)
# the rice samples of the linear round: the five of select_rice (RHA_A58 was added on 2026-11-21 and excluded again the
# same day, release_complete_indels.EXCLUDED_SAMPLE_PREFIXES)
RICE_LINEAR_SAMPLES = list(RICE_SAMPLES)


def is_linear(contig: str) -> bool:
    return not (contig.endswith(("_C", "_RC")) or contig.endswith("complete"))


def select_linear(root: str, soil_reads: dict[str, str], rice: bool = False, other: bool = False) -> list[dict]:
    """Category `linear` (shuai 2026-11-21: "对于注释成 DPANN CPR 和 omnitrophota 的 contig，即使不是 circular，我们也跑下
    finddel，看是否能找到更多 indel"; length >= 500 kb by shuai's choice): every NON-circular contig >= 500 kb whose
    per-contig GTDB-Tk phylum is CPR (Patescibacteria), DPANN or Omnitrophota, in every assembly the batch dataset
    draws from: run2 (asthma_* excluded), the finished public samples (EXCLUDED_SAMPLE_PREFIXES of
    release_complete_indels, i.e. asthma_ / pozobravo_1), the ggkbase soil assemblies, CoronaMine susan / susan2, and
    the six rice samples (linear contigs >= 500 kb cut to rice/assemblies/<s>.linear500k.fa, classified by
    scripts/run_gtdbtk_contigs_slurm.sh in rice/qc_linear500k). The rice rows are their own category `linear_rice`
    (rice=True returns only them): shuai ran the others before the rice GTDB-Tk had finished, and a second selection
    into the same manifest would shift the row numbers that a running array reads. A contig is one "genome" exactly as a circle is; ggkbase
    ids carry `_gg_` because the run2 hifiasm assembly of soil_1 / soil_2 has the same short contig names.
    other=True (shuai 2026-11-22: "类似的，按照同样的标准，对非CPR DPANN 等的物种的linear contig，也跑下finddel"): the same
    sources and the same >= 500 kb rule, but every contig whose GTDB phylum is NOT CPR / DPANN / Omnitrophota (a contig
    without a GTDB phylum, i.e. unclassified or not in GTDB, is left out); categories linear_other / linear_other_rice.
    The chicken gut samples are left out (LINEAR_OTHER_SKIP_PREFIXES): shuai stopped chicken_gut twice (2026-11-20 / 21)."""
    from release_complete_indels import EXCLUDED_SAMPLE_PREFIXES

    def take(rows, s, ref, gtdb, reads, gid_of, depth=None):
        for contig, length in read_fai(ref + ".fai").items():
            if not is_linear(contig) or length < MIN_LEN_LINEAR:
                continue
            cl = gtdb.get(contig, "NOT_IN_GTDB")
            ph = phylum_of(cl)
            if not (ph.startswith("p__") and ph not in LINEAR_PHYLA) if other else (ph not in LINEAR_PHYLA):
                continue
            if other and s.startswith(LINEAR_OTHER_SKIP_PREFIXES):
                continue
            rows.append(dict(category="linear_other" if other else "linear", sample=s, genome_id=gid_of(contig), contig=contig, length=length,
                             phylum=phylum_of(cl), classification=cl, depth_est=(depth or {}).get(contig, "NA"),
                             ref_fa=ref, reads_src=reads))

    rows: list[dict] = []
    if rice:
        qc = f"{root}/rice/qc_linear500k/gtdb"
        rice_gtdb = read_gtdb(f"{qc}/gtdbtk.bac120.summary.tsv", f"{qc}/gtdbtk.ar53.summary.tsv")
        if not rice_gtdb:
            raise SystemExit(f"[linear_rice] no rice GTDB in {qc} (scripts/run_gtdbtk_contigs_slurm.sh)")
        for s in RICE_LINEAR_SAMPLES:
            take(rows, s, f"{root}/rice/assemblies/{s}.linear500k.fa", rice_gtdb,
                 f"{SEQ2026}/{s}/raw.d/{s}.pb-hifi.qc.fq.gz", lambda c: c)
        for r in rows:
            r["category"] = "linear_other_rice" if other else "linear_rice"
        return rows
    for s in sorted(os.listdir(RUN2)):
        if s.startswith(EXCLUDED_SAMPLE_PREFIXES) or not os.path.exists(f"{RUN2}/{s}/{s}.hifiasm.p_ctg.rename.fa.fai"):
            continue
        take(rows, s, f"{RUN2}/{s}/{s}.hifiasm.p_ctg.rename.fa",
             read_gtdb(f"{RUN2}/{s}/GTDB/gtdbtk.bac120.summary.tsv", f"{RUN2}/{s}/GTDB/gtdbtk.ar53.summary.tsv"),
             f"{RUN2}/{s}/{s}.hifi.qc.HR.fq.gz", lambda c: c,
             read_mean_depth_csv(f"{RUN2}/{s}/{s}_methylation4/mean_depth.csv"))
    for s, env in public_samples():
        d = f"{PUBLIC}/{env}/{s}"
        if s.startswith(EXCLUDED_SAMPLE_PREFIXES):
            continue
        if not os.path.exists(f"{d}/annotation.done"):
            print(f"[linear] {s}: assembly / CheckM2 / GTDB not finished, skipped", file=sys.stderr)
            continue
        take(rows, s, f"{d}/{s}.hifiasm.p_ctg.rename.fa",
             read_gtdb(f"{d}/GTDB/gtdbtk.bac120.summary.tsv", f"{d}/GTDB/gtdbtk.ar53.summary.tsv"),
             f"{d}/{s}.hifi.qc.HR.fq.gz", lambda c: c)
    for s, base in GG_SOIL.items():
        take(rows, s, f"{GG_UNIQUE}/{base}.contigs.fa",
             read_gtdb(f"{GG_RUN3}/{s}/GTDB/gtdbtk.bac120.summary.tsv", f"{GG_RUN3}/{s}/GTDB/gtdbtk.ar53.summary.tsv"),
             soil_reads.get(s), lambda c, s=s: f"{s}_gg_{short_name(c)}",
             read_mean_depth_csv(f"{GG_RUN4}/{s}/{s}_methylation4/mean_depth.csv")
             or read_mean_depth_csv(f"{GG_RUN3}/{s}/{s}_methylation4/mean_depth.csv"))
    for s, info in CORONAMINE.items():
        take(rows, s, info["ref"], read_gtdb(info["gtdb"]),
             f"{SEQ2025}/{info['prefix']}/raw.d/{info['prefix']}.pb-hifi.qc.fq.gz",
             lambda c, s=s: f"{s}_{short_name(c)}")
    return rows


def read_genomad_taxonomy(sample: str) -> dict[str, str]:
    """contig -> geNomad taxonomy of the sample's non-provirus virus calls."""
    d = f"{RUN2}/{sample}/Genomad/{sample}.hifiasm.p_ctg.rename_summary"
    out = {}
    p = f"{d}/{sample}.hifiasm.p_ctg.rename_virus_summary.tsv"
    if os.path.exists(p):
        with open(p) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if "|provirus" not in row["seq_name"]:
                    out[row["seq_name"]] = row["taxonomy"]
    return out


def select_phage() -> list[dict]:
    """The circular geNomad phages of run2 that pass the MODIFI ECE filter with the virus marker rule (see module doc)."""
    rows, tax, fais, depths = [], {}, {}, {}
    with open(ECE_PASS) as fh:
        for r in csv.DictReader(fh):
            contig, s = r["MGE"], r["sample"]
            if not (contig.endswith("_C") and int(r["mge_len"]) >= MIN_LEN_PHAGE and r["MGE_type"] == "virus"
                    and "genomad_virus" in r["methods"].split(",") and r["p3"] == "1" and r["pass"] == "1"):
                continue
            ref = f"{RUN2}/{s}/{s}.hifiasm.p_ctg.rename.fa"
            if s not in fais:
                fais[s] = read_fai(ref + ".fai")
                tax[s] = read_genomad_taxonomy(s)
                depths[s] = read_mean_depth_csv(f"{RUN2}/{s}/{s}_methylation4/mean_depth.csv")
            if contig not in fais[s]:
                raise SystemExit(f"[phage] {contig} not in {ref}.fai")
            length = fais[s][contig]
            if length != int(r["mge_len"]):
                raise SystemExit(f"[phage] {contig}: length {length} in the assembly, {r['mge_len']} in {ECE_PASS}")
            cl = tax[s].get(contig, "NOT_IN_GENOMAD")
            ranks = [x for x in cl.split(";") if x]
            rows.append(dict(category="phage", sample=s, genome_id=contig, contig=contig, length=length,
                             phylum=ranks[-1] if ranks else "NA", classification=cl, depth_est=depths[s].get(contig, "NA"),
                             ref_fa=ref, reads_src=f"{RUN2}/{s}/{s}.hifi.qc.HR.fq.gz"))
    return rows


def apply_gtdb_r232(rows: list[dict]) -> int:
    """classification / phylum of the genomes of GTDB_R232 -> their r232 lineage, in place; returns how many changed."""
    if not os.path.exists(GTDB_R232):
        return 0
    with open(GTDB_R232) as fh:
        r232 = {r["genome_id"]: r["classification"] for r in csv.DictReader(fh, delimiter="\t")}
    n = 0
    for r in rows:
        cl = r232.get(r["genome_id"])
        if cl is None or r["category"] in ("phage",) or cl == r["classification"]:
            continue
        assert category_of(cl) == category_of(r["classification"]), f"{r['genome_id']}: CPR / DPANN group changes under r232"
        r["classification"], r["phylum"] = cl, phylum_of(cl)
        n += 1
    return n


def category_of(classification: str) -> str | None:
    ph = phylum_of(classification)
    if ph in CPR_PHYLA:
        return "CPR"
    if ph in DPANN_PHYLA:
        return "DPANN"
    return None


def read_soil_reads(path: str | None) -> dict[str, str]:
    """depth_cm<TAB>run2_sample -> {soil_<depth>: <run2 qc.HR fastq>}; soil_1 / soil_2 always come from run2 directly."""
    out = {"soil_1": f"{RUN2}/soil_1/soil_1.hifi.qc.HR.fq.gz", "soil_2": f"{RUN2}/soil_2/soil_2.hifi.qc.HR.fq.gz"}
    if path:
        with open(path) as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                depth, run2_sample = line.split()[:2]
                out[f"soil_{depth}"] = f"{RUN2}/{run2_sample}/{run2_sample}.hifi.qc.HR.fq.gz"
    return out


def write_category(root: str, cat: str, rows: list[dict], dry_run: bool) -> None:
    cdir = f"{root}/{cat}"
    reads_dir, genomes_dir = f"{cdir}/reads", f"{cdir}/genomes"
    if not dry_run:
        os.makedirs(reads_dir, exist_ok=True)
        os.makedirs(genomes_dir, exist_ok=True)
    missing = []
    for r in rows:
        src = r.pop("reads_src", None)
        link = f"{reads_dir}/{r['sample']}.fq.gz"
        if src is None:
            missing.append(f"{r['sample']}: no reads known (pass --soil-reads)")
        elif not os.path.exists(src):
            missing.append(f"{r['sample']}: {src} missing")
        elif not dry_run and not os.path.islink(link):
            os.symlink(src, link)
        if not os.path.exists(r["ref_fa"]):
            missing.append(f"{r['genome_id']}: {r['ref_fa']} missing")
        r["reads_fq"] = link
        r["out_dir"] = f"{genomes_dir}/{r['genome_id']}"
    if missing:
        for m in sorted(set(missing)):
            print(f"[{cat}] MISSING {m}", file=sys.stderr)
        if not dry_run:
            raise SystemExit(f"[{cat}] inputs missing, nothing written")
    rows.sort(key=lambda r: (-int(r["length"]) if r["sample"].startswith(("soil", "susan")) else 0, r["sample"], r["genome_id"]))
    n232 = apply_gtdb_r232(rows)
    if n232:
        print(f"[{cat}] {n232} genomes take their GTDB r232 lineage from {GTDB_R232}")
    if dry_run:
        print(f"[{cat}] would write {len(rows)} rows to {cdir}/manifest.tsv")
        return
    with open(f"{cdir}/manifest.tsv", "w") as fh:
        w = csv.DictWriter(fh, fieldnames=MANIFEST_COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in MANIFEST_COLS})
    print(f"[{cat}] {len(rows)} genomes, {len({r['sample'] for r in rows})} samples -> {cdir}/manifest.tsv")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True)
    ap.add_argument("--soil-reads", help="TSV depth_cm<TAB>run2_sample for the 2022 soil depth samples")
    ap.add_argument("--categories", default="human,CPR,DPANN")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    cats = a.categories.split(",")
    by_cat: dict[str, list[dict]] = {c: [] for c in cats}
    if "human" in cats:
        by_cat["human"] = select_human()
    if "CPR" in cats or "DPANN" in cats:
        for r in select_cpr_dpann(read_soil_reads(a.soil_reads)):
            if r["category"] in by_cat:
                by_cat[r["category"]].append(r)
    if "phage" in cats:
        by_cat["phage"] = select_phage()
    if any(c in ENV_CATEGORIES for c in cats):
        for r in select_run2_env():
            if r["category"] in by_cat:
                by_cat[r["category"]].append(r)
    if "rice" in cats:
        by_cat["rice"] = select_rice(a.root)
    if "mine" in cats:
        by_cat["mine"] = select_mine()
    if "isolate" in cats:
        by_cat["isolate"] = select_isolate()
    if "linear" in cats:
        by_cat["linear"] = select_linear(a.root, read_soil_reads(a.soil_reads))
    if "linear_rice" in cats:
        by_cat["linear_rice"] = select_linear(a.root, read_soil_reads(a.soil_reads), rice=True)
    if "linear_other" in cats:
        by_cat["linear_other"] = select_linear(a.root, read_soil_reads(a.soil_reads), other=True)
    if "linear_other_rice" in cats:
        by_cat["linear_other_rice"] = select_linear(a.root, read_soil_reads(a.soil_reads), rice=True, other=True)
    public_envs = {env for _, env in public_samples()}
    if any(c in public_envs for c in cats):
        for r in select_public(cats):
            by_cat[r["category"]].append(r)
    for cat in cats:
        write_category(a.root, cat, by_cat[cat], a.dry_run)
    for cat in cats:
        rows = by_cat[cat]
        per_sample: dict[str, int] = {}
        for r in rows:
            per_sample[r["sample"]] = per_sample.get(r["sample"], 0) + 1
        print(f"  {cat}: " + ", ".join(f"{s} {n}" for s, n in sorted(per_sample.items())))


if __name__ == "__main__":
    main()
