#!/usr/bin/env python
"""A shareable folder of every complete InDel >= 500 bp found by Finddel on the circular complete genomes of the batch
dataset (shuai 2026-11-10: "为了方便其他人分析，整理所有的complete indel，放在一个文件夹 ... 所有complete indel >500 放在一个文件
里，同时文件夹里放一个readme"; + "phage的也放", "表里也要包含宿主genome的路径"; 2026-11-10 "corona mine的其他基因组也跑一下
... 最后放进去" and the pure circular isolates on which the earlier isolate round found an InDel).

Sets (one-genome non-competitive mapping, Finddel at analysis identity 0.995, min support 2):
  CPR, DPANN, human                       batch run 2026-11-05_a2a5675
  phage                                   batch run 2026-11-06_a900177
  mock, mouse, sugarcane, ocean, cow,
  soil, rice                              batch run 2026-11-09_f87bb97
  mine (CoronaMine non-CPR / DPANN), isolate  batch run 2026-11-10_bcb4dd0
  public HiFi metagenomes, 12 environments  batch run 2026-11-11_014a30a
  public HiFi metagenomes, 5 environments   batch run 2026-11-13_3323e5a   (the PUBLIC sets, added 2026-11-16)
Not included: the curated Saccharibacteria x 30 RES samples round (curated_cpr/), the smoke runs.

The PUBLIC sets are still being run. shuai 2026-11-16: "只跑已有的结果", "没有注释的，不计入": a genome of a PUBLIC set
is in the release only when it has BOTH its final VCF and its annotation (annot/sv_annotation.profile.tsv) at build
time; the others are listed in genomes_not_included.tsv with the reason and enter at the next build. The sets of the
2026-11-11 release keep the rule they were built with (every manifest genome is a row of genomes.tsv).

Incremental builds (shuai 2026-11-16: "新的计算只集中在新的 genome 上，已有的 genome 不要重复计算"):
  --sets public <out dir>            a delta release: the PUBLIC sets only, same layout (the input of every per-genome
                                     / per-record step downstream)
  --merge <base> <delta> <out dir>   base rows copied as they are + delta rows, VCFs hard-linked, README rewritten

Record selection (per final VCF <run>/<dataset>/<genome>/<genome>.finddel.vcf, or .findel.vcf in a run from before the rename):
  type INS / DEL / REP, event_bp = max(|SVLEN|, INSLEN) >= 500;
  table     complete (bench/summarize_batch.is_complete: no LOWER_BOUND) and event_bp < 100 kb
  excluded  LOWER_BOUND (incomplete: one side or the whole insert not assembled) or event_bp >= 100 kb (the giant
            records; the audited ones were mostly false, FP_CATALOG M192-M194)
Sequences = the VCF's own (pad base stripped; symbolic records cut from the genome FASTA; an ALT_FROM_REFERENCE
dispersed duplication takes its SOURCE segment), the logic of bench/cpr_elements/build_catalogue.py `sequences`.
Annotation = the existing finddel annotate folders, nothing re-run (scopes in the README).

usage: python bench/release_complete_indels.py [--sets old|public|all] [--not-in <base release>] <out dir>   (env finddel)
       python bench/release_complete_indels.py --merge <base release> <delta release> <out dir>
       python bench/release_complete_indels.py --drop-excluded <base release> <out dir>
         (the base without the genomes of an excluded sample cohort, EXCLUDED_SAMPLE_PREFIXES, of the second assembly
         of a sample, EXCLUDED_ASSEMBLY_DIRS, or replaced by a curated genome, REPLACED_GENOMES; rows byte-identical, VCFs
         hard-linked)
       python bench/release_complete_indels.py --retaxonomy <base release> <out dir>
         (the three tables and the README of the base with the taxonomy columns on GTDB r232, GTDB_R232 below; every
         other field byte-identical; stops when a host_group would change)
"""
import collections, csv, os, random, re, shutil, subprocess, sys, datetime

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import _naming as naming                            # noqa: E402  (the one module that knows the old name)
from summarize_batch import is_complete            # noqa: E402  (the repo's definition of a complete record)
from batch_select_genomes import CPR_PHYLA, DPANN_PHYLA   # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
B = f"{F}/batch"
R05, R06, R09, R10 = (f"{B}/runs/{t}" for t in ("2026-11-05_a2a5675", "2026-11-06_a900177", "2026-11-09_f87bb97",
                                                  "2026-11-10_bcb4dd0"))
R11, R13, R20 = f"{B}/runs/2026-11-11_014a30a", f"{B}/runs/2026-11-13_3323e5a", f"{B}/runs/2026-11-20_8b2c83f"
# the public HiFi environments (bench/public_hifi, docs/DATASETS.md): dataset = the manifest category = the environment
PUBLIC = {**{c: R11 for c in ("cheese_rind", "coral", "freshwater_estuary", "hot_spring", "hypersaline", "insect_gut",
                              "lichen", "peat", "pig_gut", "seawater", "sludge", "soil_public")},
          **{c: R13 for c in ("a2o_wwtp", "sludge_madison", "sludge_wwtp", "wastewater_bnr", "wastewater_influent")},
          # release 2026-11-24 (shuai: the circular genomes finished since the 2026-11-16 build). Not listed: chicken_gut
          # (run R11; stopped 2026-11-21 at 71 of 133 VCFs, the timed-out genomes missing; shuai 2026-11-24 "chicken_gut
          # 去掉") and hypersaline_mat (run R20; both of its genomes are of the excluded sample pozobravo_1).
          **{c: R11 for c in ("anaerobic_digester", "human_adult_gut", "panda_gut", "sheep_gut")},
          **{c: R13 for c in ("hot_spring_antarctic", "hot_spring_ynp", "wastewater_effluent")},
          **{c: R20 for c in ("hot_spring_japan", "sludge_pomona")}}
# dataset -> (run dir, annotation folder, annotation min bp, annotation note)
SETS = {
    "CPR": (R05, "annot", 10000, "finddel annotate >= 10 kb, DEL < 100 kb (2026-11-05/06)"),
    "DPANN": (R05, "annot", 10000, "finddel annotate >= 10 kb, DEL < 100 kb (2026-11-05/06)"),
    "human": (R05, "annot_ge1kb", 1000, "finddel annotate >= 1 kb, < 100 kb (2026-11-09/10, code of run 2026-11-09_f87bb97)"),
    "phage": (R06, "annot", 1000, "finddel annotate >= 1 kb, DEL < 100 kb (2026-11-06/07)"),
    **{c: (R09, "annot", 1000, "finddel annotate >= 1 kb, < 100 kb all types (2026-11-10)")
       for c in ("mock", "mouse", "sugarcane", "ocean", "cow", "soil", "rice")},
    **{c: (R10, "annot", 500, "finddel annotate >= 500 bp, < 100 kb all types (2026-11-10/11)") for c in ("mine", "isolate")},
    # scope.txt of every annot/ folder of the two runs: maxlen=100000 (all types) minlen=0
    **{c: (r, "annot", 0, "finddel annotate, every complete record < 100 kb, all types (2026-11-12 to 24)")
       for c, r in PUBLIC.items()},
}
OLD_SETS = tuple(c for c in SETS if c not in PUBLIC)       # the sets of the 2026-11-11 release
MINBP, MAXBP = 500, 100000
# shuai 2026-11-20: the asthma cohort (run2 asthma_* = the TIPS children) is excluded from EVERY analysis. The selector
# is the sample prefix only (never the habitat or the dataset: `human` also holds the infant_* genomes, which stay).
# shuai 2026-11-21: the public sample pozobravo_1 (Pozo Bravo hypersaline mat, ERR4921265) is excluded the same way.
# shuai 2026-11-21 ("以后的样本也不要再包含 A58了"): the rice sample RHA_A58 = RES_22_07_11_W2_D1_B_MG_PACBIO as well
# (its 11 circles ran in batch run 2026-11-21_4c75ff3, rice/manifest_RHA_A58.tsv; data kept, never released).
EXCLUDED_SAMPLE_PREFIXES = ("asthma_", "pozobravo_1", "RES_22_07_11_W2_D1_B_MG_PACBIO")
EXCLUDED_REASON = "sample excluded (shuai 2026-11-20 / 2026-11-21)"


def excluded_sample(sample):
    return sample.startswith(EXCLUDED_SAMPLE_PREFIXES)


# shuai 2026-12-13 ("去除gg_run3 组装，留run2"): one sample must enter with ONE assembly. The SR-VP soil genomes of the
# CPR / DPANN sets (assemblies under curated_genome/unique, hifiasm-meta or metaMDBG) are built from the READS of six
# run2 soil samples (soil_1, soil_2, and soil_115 / 60 / 80 / 90 = run2 soil_s1_2 / s3_1 / s4_1 / s3_2: the links of
# batch/CPR/reads and batch/DPANN/reads), whose own hifiasm assembly is the `soil` set. 46 of these 49 genomes were a
# second copy of a circular `soil` genome (skani ANI >= 99.9 %, aligned fraction >= 95 % both ways, the same depth), so releases
# up to 2026-11-24 counted 20 CPR and 26 DPANN genomes and their records twice
# (ladder/reports/soil_two_assemblies_twins_2026-12-13.md). The run2 assembly stays. The selector is the genome's
# SOURCE ASSEMBLY, never the sample name: `soil_1` and `soil_2` name both assemblies.
EXCLUDED_ASSEMBLY_DIRS = ("/home/shuaiw/borg/paper/curated_genome/unique/",)
EXCLUDED_ASSEMBLY_REASON = "second assembly of a run2 soil sample (shuai 2026-12-13)"
# shuai 2026-12-13 ("在run2里，把原有的linear contig，换成这 3 个 SR-VP 基因组。不用重新跑"): three SR-VP circles have no CIRCULAR
# run2 twin. The run2 assembly holds each of them as one linear contig (minimap2 asm5: the whole circle at >= 99.9 %
# identity; two contigs end in a 9 to 12 kb terminal overlap = a circle hifiasm did not close, the third is 0.3 kb
# short). The SR-VP circle stands in for that linear contig: it stays in the release with its rows and its Finddel run
# as they are, and it is the only assembly of that genome among the circles (no double count). The linear round had
# already paired them (bench/linear_dedup.py: class a_circle_species, circle_partner = the SR-VP circle, no record).
# SR-VP circle -> the run2 linear contig it replaces
SRVP_FOR_RUN2_LINEAR = {"soil_1_1267_C": "soil_1_1284_L", "soil_115_408986_C": "soil_s1_2_3071_L",
                        "soil_115_409006_C": "soil_s1_2_1506_L"}


def excluded_assembly(source_assembly):
    return str(source_assembly).startswith(EXCLUDED_ASSEMBLY_DIRS)


# A release contig replaced by its curated genome (shuai 2026-12-22: "ynp_cb016_3_59_C 标记为 ynp_cb016_3_59_R_C 按批量流程重跑
# Finddel 和注释，出新 release"): old genome_id -> new genome_id. The old one leaves every release from complete_indels_2026-12-22
# on (`--drop-excluded`, and the build skips its manifest row); the new one is a manifest row of its own (the row after the
# last of its category, so no array index of the run moves) and enters like any genome of its set.
# ynp_cb016_3_59_C (CPR, Berkelbacteria, 1,341,290 bp, CheckM2 contamination 83 %) was a tandem dimer: the assembler went
# twice around one ~670 kb circle of a strain-diverse population (two copies, 93 % aligned at ~99 % identity). The curated
# genome is the second copy with four majority alleles applied, 654,799 bp, closed and spanned by the reads at every position
# (batch/hot_spring_ynp/curated/README.md; the steps: curated_genomes_wip/ynp_cb016_3_59_C_2026-12-22/README.md).
REPLACED_GENOMES = {"ynp_cb016_3_59_C": "ynp_cb016_3_59_R_C"}


def replaced_reason(genome_id):
    return f"replaced by its curated genome {REPLACED_GENOMES[genome_id]} (shuai 2026-12-22)"


def excluded_genome(sample, source_assembly, genome_id=""):
    """the reason a genome is out of every release ('' = it stays): its sample, its assembly, or its curated replacement"""
    if genome_id in REPLACED_GENOMES:
        return replaced_reason(genome_id)
    if excluded_sample(sample):
        return EXCLUDED_REASON
    if excluded_assembly(source_assembly) and genome_id not in SRVP_FOR_RUN2_LINEAR:
        return EXCLUDED_ASSEMBLY_REASON
    return ""
TYPES = ("INS", "DEL", "REP")
PROFILE_COLS = ("sv_class", "confidence", "mobility_edge", "key_genes")
FULL_COLS = ("mobility_edge_gene", "mobility_edge_dist", "n_integrase", "n_transposase", "n_t4ss", "gn_conjscan_genes",
             "n_relaxase", "has_orit", "n_cds")


def info(field, key):
    m = re.search(rf"(?:^|;){key}=([^;]+)", field)
    return m.group(1) if m else ""


def flag(field, key):
    return bool(re.search(rf"(?:^|;){key}(?:;|$)", field))


def sequences(f, fasta):
    """(removed, inserted, note) of a VCF line, pad base stripped; None = not available.
    Copy of bench/cpr_elements/build_catalogue.py `sequences` (2026-11-09)."""
    chrom, pos, typ = f[0], int(f[1]), info(f[7], "SVTYPE")
    ref, alt = f[3], f[4]
    end = int(info(f[7], "END") or pos)
    removed = inserted = None
    note = ""
    sym = alt.startswith("<") or alt in (".", "*")
    if typ == "INS":
        if not sym and len(alt) > 1:
            inserted = alt[1:] if alt[0] == ref[0] else alt
            if alt[0] != ref[0]:
                note = "alt_pad_mismatch"
        elif sym and flag(f[7], "ALT_FROM_REFERENCE") and info(f[7], "SOURCE"):
            m = re.match(r"(.+):(\d+)-(\d+):([+-])$", info(f[7], "SOURCE").split(",")[0])
            if m and m.group(1) in fasta.references:
                seg = fasta.fetch(m.group(1), int(m.group(2)) - 1, int(m.group(3))).upper()
                if m.group(4) == "-":
                    seg = seg[::-1].translate(str.maketrans("ACGTacgtN", "TGCAtgcaN"))
                inserted = seg
                note = "inserted_from_SOURCE_reference_segment"
    elif typ in ("DEL", "REP"):
        if len(ref) > 1:
            removed = ref[1:]
        elif end > pos:
            removed = fasta.fetch(chrom, pos, end).upper()   # 0-based [POS, END) = 1-based POS+1 .. END
            note = "removed_from_reference"
        if typ == "REP" and not sym and len(alt) > 1:
            inserted = alt[1:] if alt[0] == ref[0] else alt
    if (typ in ("INS", "REP") and inserted is None):
        note = (note + ";" if note else "") + "inserted_sequence_not_in_vcf (symbolic ALT)"
    return removed, inserted, note


def habitat(sample, dataset=""):
    """habitat from the sample name (no other metadata is used); a PUBLIC set is one environment, its own name"""
    s = sample
    assert not excluded_sample(s), f"{s}: an excluded cohort sample must never get a habitat"
    if dataset in PUBLIC:
        return dataset.replace("_", " ")
    if re.fullmatch(r"(SRR|ERR|DRR)\d+", s):
        return "pure culture isolate"
    if s.startswith("susan"):
        return "mine (CoronaMine boiler adit filter)"
    if s.startswith("soil"):
        return "soil"
    if s.startswith("infant_"):
        return "human gut (infant)"
    if s.startswith("cow_bioreactor"):
        return "cow bioreactor"
    if s.startswith("cow_"):
        return "cow"
    if s.startswith("ocean"):
        return "ocean"
    if "mice" in s:
        return "mouse"
    if "sugarcane" in s:
        return "sugarcane"
    if s == "96plex":
        return "mock community (96-plex isolate mix)"
    if s.startswith("RES_RHZ"):
        return "rice field, rhizosphere (RES)"
    if s.startswith("RES_"):
        return "rice field (RES)"
    return "unknown"


RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")

# One GTDB release for every genome (shuai 2026-12-13: "全部统一到 r232"). A manifest's `classification` is the GTDB-Tk
# output of the genome's SOURCE folder, and the sources were classified at three times with whatever `latest` pointed
# to: run2 except soil_2 and the isolates on r220, run2 soil_2 and the SR-VP assemblies on r226, CoronaMine / rice /
# the public sets on r232. The release carried the three spellings side by side (17 CPR genomes as
# p__Patescibacteria with c__Paceibacteria / c__ABY1, Nanoarchaeota beside Nanobdellota, Bacillota_A beside Bacillota)
# and the figures renamed what they noticed. This table (bench/gtdb_r232_unify.py: GTDB-Tk 2.7.2 / r232 on every
# genome whose source log is not r232) replaces the manifest value of the genomes it holds, at every build.
GTDB_R232 = f"{B}/gtdb_r232/gtdb_r232.tsv"
GTDB_NOTE = ("Taxonomy: GTDB release 232 (GTDB-Tk 2.7.2) for every genome. The genomes whose source folder had been "
             "classified on an older release (r220: run2 except soil_2, the isolates; r226: run2 soil_2, the SR-VP "
             "assemblies) take their lineage from `batch/gtdb_r232/gtdb_r232.tsv` (bench/gtdb_r232_unify.py), which also "
             "keeps the older lineage of each of them.")


def gtdb_r232():
    """genome_id -> GTDB r232 lineage of the genomes that their source folder classified on an older release."""
    return {r["genome_id"]: r["classification"] for r in tsv(GTDB_R232)} if os.path.exists(GTDB_R232) else {}


def taxonomy(dataset, cls, phylum):
    """-> (source, host_group, rank dict). GTDB strings 'd__..;p__..'; the phage set carries geNomad's
    'Viruses;realm;kingdom;phylum;class;order;family'."""
    t = {r: "" for r in RANKS}
    if dataset == "phage":
        parts = (cls.split(";") + [""] * 7)[:7]
        t.update(domain="Viruses", phylum=parts[3], **{"class": parts[4]}, order=parts[5], family=parts[6])
        return "geNomad", "virus", t
    for p in cls.split(";"):
        if "__" in p:
            k, v = p.split("__", 1)
            key = {"d": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus",
                   "s": "species"}.get(k)
            if key:
                t[key] = v
    ph = f"p__{t['phylum']}" if t["phylum"] else phylum
    grp = "CPR" if ph in CPR_PHYLA else "DPANN" if ph in DPANN_PHYLA else \
        "archaea (other)" if t["domain"] == "Archaea" else "bacteria (other)" if t["domain"] == "Bacteria" else "unknown"
    return "GTDB", grp, t


def tsv(fn):
    with open(fn) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_annotation(d):
    """annotation folder -> (status, {sv_id: row}, input ids)"""
    prof, full = f"{d}/sv_annotation.profile.tsv", f"{d}/sv_annotation.tsv"
    if not os.path.isdir(d):
        return "no_folder", {}, set()
    ids = set()
    if os.path.exists(f"{d}/input.vcf"):
        ids = {naming.normalize_id(l.split("\t")[2]) for l in open(f"{d}/input.vcf") if not l.startswith("#")}   # ids of either spelling
    if not os.path.exists(prof):
        return ("failed" if ids else "empty"), {}, ids
    rows = {naming.normalize_id(r["sv_id"]): dict(r) for r in tsv(prof)}
    if os.path.exists(full):
        for r in tsv(full):
            if naming.normalize_id(r["sv_id"]) in rows:
                rows[naming.normalize_id(r["sv_id"])].update({k: r.get(k, "") for k in FULL_COLS})
    return "ok", rows, ids


def main(out, sets, held=frozenset()):
    """held = genome ids of a base release: they are left out (the delta of a release that already holds some of the
    genomes of a set)."""
    os.makedirs(f"{out}/vcf", exist_ok=True)
    table, excluded, genomes, seqs = [], [], [], []
    missing_vcf, not_included = [], []
    r232 = gtdb_r232()
    for ds, (run, adir, amin, anote) in SETS.items():
        if ds not in sets:
            continue
        for m in tsv(f"{B}/{ds}/manifest.tsv"):
            g = m["genome_id"]; d = f"{run}/{ds}/{g}"; vcf = naming.find_vcf(f"{d}/{g}")   # a run from before the rename holds {g}.findel.vcf
            if g in held:
                continue
            why = excluded_genome(m["sample"], m.get("ref_fa", ""), g)
            if why:
                not_included.append(dict(dataset=ds, sample=m["sample"], genome_id=g, reason=why,
                                         run=os.path.basename(run)))
                continue
            if ds in PUBLIC:                       # only what is finished: the final VCF and the annotation
                why = "" if os.path.exists(vcf) else "no final VCF"
                why = why or ("" if os.path.exists(f"{d}/{adir}/sv_annotation.profile.tsv") else "no annotation")
                if why:
                    not_included.append(dict(dataset=ds, sample=m["sample"], genome_id=g, reason=why,
                                             run=os.path.basename(run)))
                    continue
            if ds != "phage" and g in r232:        # the manifest holds the lineage of an older GTDB release
                m = dict(m, classification=r232[g], phylum="")
            src, grp, tx = taxonomy(ds, m["classification"], m["phylum"])
            run_tsv = tsv(f"{d}/run.tsv")[0] if os.path.exists(f"{d}/run.tsv") else {}
            gfa = run_tsv.get("ref_fa") or f"{B}/{ds}/genomes/{g}/{g}.fa"
            depth = tsv(f"{d}/depth.tsv")[0] if os.path.exists(f"{d}/depth.tsv") else {}
            base = dict(dataset=ds, habitat=habitat(m["sample"], ds), sample=m["sample"], genome_id=g, contig=m["contig"],
                        genome_length=m["length"], host_group=grp, taxonomy_source=src, taxonomy=m["classification"],
                        **{f"tax_{r}": tx[r] for r in RANKS})
            gen = dict(base, genome_fasta=gfa, source_assembly=run_tsv.get("assembly", m.get("ref_fa", "")),
                       depth_used=depth.get("depth_used", ""), reads_used=depth.get("reads_used", ""),
                       run=os.path.basename(run), finddel_code=run_tsv.get("code", ""),
                       annotation_folder=f"{d}/{adir}", annotation_scope=anote, vcf="", n_vcf_records=0,
                       n_in_table=0, n_excluded=0)
            if not os.path.exists(vcf):
                missing_vcf.append(g); gen["vcf"] = "MISSING"; genomes.append(gen); continue
            os.makedirs(f"{out}/vcf/{ds}", exist_ok=True)
            shutil.copy(vcf, f"{out}/vcf/{ds}/{g}{naming.VCF_SUFFIX}")   # a new release names its VCFs by the new name
            gen["vcf"] = f"vcf/{ds}/{g}{naming.VCF_SUFFIX}"
            ast, ann, ann_ids = read_annotation(f"{d}/{adir}")
            fa = pysam.FastaFile(gfa)
            lines = [l.rstrip("\n").split("\t") for l in open(vcf) if not l.startswith("#")]
            gen["n_vcf_records"] = len(lines)
            for f in lines:
                typ = info(f[7], "SVTYPE")
                if typ not in TYPES:
                    continue
                svlen = info(f[7], "SVLEN"); inslen = info(f[7], "INSLEN")
                size = abs(int(svlen)) if re.fullmatch(r"-?\d+", svlen or "") else 0
                ins = int(inslen) if (inslen or "").isdigit() else 0
                ev = max(size, ins)
                if ev < MINBP:
                    continue
                pos = int(f[1]); end = int(info(f[7], "END") or pos)
                e = dict(type=typ, filter=f[6], size=size)
                rec = dict(base, record_uid=f"{g}|{f[2]}", record_id=f[2], type=typ,
                           start=pos if typ == "INS" else pos + 1, end=pos if typ == "INS" else end,
                           vcf_pos=pos, vcf_end=end, event_bp=ev, filter=f[6])
                if not is_complete(e) or ev >= MAXBP:
                    reason = "incomplete_LOWER_BOUND" if "LOWER_BOUND" in f[6] else f"ge_{MAXBP // 1000}kb"
                    excluded.append(dict(rec, reason=reason, support=info(f[7], "SUPPORT"), af=info(f[7], "AF")))
                    gen["n_excluded"] += 1
                    continue
                removed, inserted, note = sequences(f, fa)
                rid = naming.normalize_id(f[2])   # the annotation tables are keyed by normalized ids
                if ast == "ok" and rid in ann:
                    status = "yes"
                elif ev < amin:
                    status = f"no: below the annotation scope (< {amin} bp)"
                elif ast == "failed":
                    status = "no: annotation failed for this genome"
                elif rid not in ann_ids and ann_ids:
                    status = "no: not in the annotation input"
                elif ast in ("no_folder", "empty"):
                    status = "no: genome not annotated"
                elif typ == "REP" and inserted is not None and len(inserted) < 200:
                    status = "no: REP with an inserted side < 200 bp (annotate reads only a REP's inserted side)"
                else:
                    status = "no: annotate skipped it (no sequence or < 200 bp)"
                a = ann.get(rid, {}) if status == "yes" else {}
                rec.update(removed_bp=end - pos if typ in ("DEL", "REP") else 0,
                           inserted_bp=(len(inserted) if inserted is not None else ins) if typ in ("INS", "REP") else 0,
                           support=info(f[7], "SUPPORT"), support_left=info(f[7], "SUPPORT_L"),
                           support_right=info(f[7], "SUPPORT_R"), af=info(f[7], "AF"),
                           read_identity_median=info(f[7], "ID_MEDIAN"), read_identity_min=info(f[7], "ID_MIN"),
                           closure=info(f[7], "CLOSURE"), event=info(f[7], "EVENT"), svclass=info(f[7], "SVCLASS"),
                           sequence_note=note, has_sequence=int(removed is not None or inserted is not None),
                           annotated=status, **{k: a.get(k, "") for k in PROFILE_COLS + FULL_COLS},
                           genome_fasta=gfa, annotation_folder=f"{d}/{adir}" if status == "yes" else "")
                table.append(rec); gen["n_in_table"] += 1
                if removed is not None:
                    seqs.append((f"{rec['record_uid']}|removed" if typ == "REP" else rec["record_uid"], removed))
                if inserted is not None:
                    seqs.append((f"{rec['record_uid']}|inserted" if typ == "REP" else rec["record_uid"], inserted))
            genomes.append(gen)
    write(f"{out}/complete_indels_ge500bp.tsv", table, TCOLS)
    write(f"{out}/excluded.tsv", excluded, ECOLS)
    write(f"{out}/genomes.tsv", genomes, list(genomes[0]))
    write(f"{out}/genomes_not_included.tsv", not_included, NCOLS)
    with open(f"{out}/complete_indels_ge500bp.fna", "w") as fo:
        for n, s in seqs:
            fo.write(f">{n}\n{s}\n")
    verify(out, table, genomes)
    readme(out, table, excluded, genomes, missing_vcf, TCOLS, not_included, sets)


TCOLS = ["record_uid", "dataset", "habitat", "sample", "genome_id", "contig", "genome_length", "host_group",
         "taxonomy_source", "taxonomy"] + [f"tax_{r}" for r in RANKS] + \
    ["record_id", "type", "start", "end", "vcf_pos", "vcf_end", "event_bp", "removed_bp", "inserted_bp", "filter",
     "support", "support_left", "support_right", "af", "read_identity_median", "read_identity_min", "closure",
     "event", "svclass", "has_sequence", "sequence_note", "annotated"] + list(PROFILE_COLS) + list(FULL_COLS) + \
    ["genome_fasta", "annotation_folder"]
ECOLS = ["record_uid", "reason", "dataset", "habitat", "sample", "genome_id", "contig", "host_group", "taxonomy",
         "record_id", "type", "start", "end", "vcf_pos", "vcf_end", "event_bp", "filter", "support", "af"]
NCOLS = ["dataset", "sample", "genome_id", "reason", "run"]


def merge(base, delta, out):
    """base release + delta release -> out. The base rows are copied as they are (no genome of the base is read
    again); the two must not share a genome or a record. VCFs are hard links (one filesystem)."""
    os.makedirs(f"{out}/vcf", exist_ok=True)
    rows = {}
    for fn, key in (("complete_indels_ge500bp.tsv", "record_uid"), ("excluded.tsv", "record_uid"),
                    ("genomes.tsv", "genome_id")):
        hb = open(f"{base}/{fn}").readline(); hd = open(f"{delta}/{fn}").readline()
        assert naming.normalize_tool(hb) == naming.normalize_tool(hd), f"{fn}: the columns of base and delta differ"   # finddel_code vs the old column name
        b, d = tsv(f"{base}/{fn}"), tsv(f"{delta}/{fn}")
        kb, kd = [r[key] for r in b], [r[key] for r in d]
        assert not set(kb) & set(kd), f"{fn}: base and delta share {sorted(set(kb) & set(kd))[:5]}"
        assert len(set(kd)) == len(kd)
        with open(f"{out}/{fn}", "wb") as fo:                   # bytes of the base, then the delta without its header
            fo.write(open(f"{base}/{fn}", "rb").read())         # (binary: the tables end their lines with \r\n)
            fo.writelines(open(f"{delta}/{fn}", "rb").readlines()[1:])
        rows[fn] = [{naming.normalize_tool(k): v for k, v in r.items()} for r in b + d]
    with open(f"{out}/complete_indels_ge500bp.fna", "w") as fo:
        for src in (base, delta):
            with open(f"{src}/complete_indels_ge500bp.fna") as fh:
                shutil.copyfileobj(fh, fo)
    for src in (base, delta):
        for ds in sorted(os.listdir(f"{src}/vcf")):
            os.makedirs(f"{out}/vcf/{ds}", exist_ok=True)
            for v in os.listdir(f"{src}/vcf/{ds}"):
                if not os.path.exists(f"{out}/vcf/{ds}/{v}"):
                    os.link(f"{src}/vcf/{ds}/{v}", f"{out}/vcf/{ds}/{v}")
    ni = tsv(f"{delta}/genomes_not_included.tsv")
    write(f"{out}/genomes_not_included.tsv", ni, NCOLS)
    table, genomes = rows["complete_indels_ge500bp.tsv"], rows["genomes.tsv"]
    n_seq = sum(l.startswith(">") for l in open(f"{out}/complete_indels_ge500bp.fna"))
    n_vcf = sum(len(os.listdir(f"{out}/vcf/{ds}")) for ds in os.listdir(f"{out}/vcf"))
    assert n_vcf == sum(g["vcf"] != "MISSING" for g in genomes), "VCF files and genomes.tsv differ"
    print(f"merge: {len(tsv(f'{base}/genomes.tsv'))} + {len(tsv(f'{delta}/genomes.tsv'))} genomes, {n_seq} sequences, "
          f"{n_vcf} VCFs", flush=True)
    missing = [g["genome_id"] for g in genomes if g["vcf"] == "MISSING"]
    readme(out, table, rows["excluded.tsv"], genomes, missing, TCOLS, ni, set(g["dataset"] for g in genomes),
           built=f"merge of `{os.path.basename(base)}` (rows copied as they are) and `{os.path.basename(delta)}`")


def retaxonomy(base, out):
    """base release -> out/{genomes.tsv, complete_indels_ge500bp.tsv, excluded.tsv, README.md} with the taxonomy
    columns of the GTDB_R232 genomes on r232. Line copies of the base (binary line ends, same order); only the fields
    taxonomy and tax_<rank> of those genomes change. host_group is recomputed and must be the row's own: a genome that
    changes its group also changes the gene-calling mode and the sets of the downstream steps, which is not a rename."""
    assert not os.path.exists(out), f"{out} exists"
    r232 = gtdb_r232()
    gen = {g["genome_id"]: g for g in tsv(f"{base}/genomes.tsv")}
    assert r232 and set(r232) <= set(gen), "GTDB_R232 holds a genome that the release does not"
    new = {}
    for g, cl in r232.items():
        assert gen[g]["taxonomy_source"] == "GTDB" and cl.startswith("d__"), (g, cl)
        _, grp, tx = taxonomy(gen[g]["dataset"], cl, "")
        assert grp == gen[g]["host_group"], f"{g}: host_group {gen[g]['host_group']} -> {grp}"
        new[g] = dict(taxonomy=cl, **{f"tax_{r}": tx[r] for r in RANKS})
    os.makedirs(out)
    for fn in ("genomes.tsv", "complete_indels_ge500bp.tsv", "excluded.tsv"):
        lines = open(f"{base}/{fn}", "rb").readlines()
        cols = lines[0].decode().rstrip("\r\n").split("\t")
        gi, idx = cols.index("genome_id"), {c: cols.index(c) for c in ["taxonomy"] + [f"tax_{r}" for r in RANKS] if c in cols}
        n_rows, n_fields, touched = 0, collections.Counter(), set()
        with open(f"{out}/{fn}", "wb") as fo:
            fo.write(lines[0])
            for l in lines[1:]:
                s = l.decode()
                body = s.rstrip("\r\n")
                f = body.split("\t")
                assert len(f) == len(cols), f"{fn}: a row of {len(f)} fields"
                n = new.get(f[gi])
                diff = [c for c, i in idx.items() if n and f[i] != n[c]]
                if not diff:
                    fo.write(l)
                    continue
                for c in diff:
                    f[idx[c]] = n[c]; n_fields[c] += 1
                n_rows += 1; touched.add(f[gi])
                fo.write(("\t".join(f) + s[len(body):]).encode())
        print(f"{fn}: {len(lines) - 1:,} rows, {n_rows:,} rewritten ({len(touched):,} genomes); fields "
              + ", ".join(f"{c} {k:,}" for c, k in n_fields.items()), flush=True)
    doc = open(f"{base}/README.md").read()
    old = next(l for l in doc.split("\n") if l.startswith("| `taxonomy_source` |"))
    doc = doc.replace(old, f"| `taxonomy_source` | {COLDOC['taxonomy_source']} |")
    head, rest = doc.split("\n## ", 1)
    stamp = datetime.date.today().isoformat()
    with open(f"{out}/README.md", "w") as fo:
        fo.write(f"{head.rstrip()}\n\n{GTDB_NOTE} Taxonomy columns rewritten {stamp} ({len(new):,} genomes reclassified, "
                 f"no host_group changed, no record added or removed).\n\n## {rest}")


def drop_excluded(base, out):
    """base release -> out without the genomes / records that `excluded_genome` refuses (an excluded sample cohort,
    EXCLUDED_SAMPLE_PREFIXES, or the second assembly of a sample, EXCLUDED_ASSEMBLY_DIRS). The genomes are chosen in
    genomes.tsv (sample, source_assembly) and every table is filtered by genome_id. The tables are line copies of the
    base (binary: \r\n line ends), the rows of the remaining genomes byte-identical and in the same order; VCFs are
    hard links; genomes_not_included.tsv = the base's rows + one row per dropped genome."""
    assert not os.path.exists(out), f"{out} exists"
    os.makedirs(f"{out}/vcf")
    gen = tsv(f"{base}/genomes.tsv")
    drop_g = {g["genome_id"]: g for g in gen if excluded_genome(g["sample"], g["source_assembly"], g["genome_id"])}
    assert drop_g, "nothing to drop"
    assert len({g["genome_id"] for g in gen}) == len(gen), "genome_id is not unique in the base"
    kept = {}
    for fn in ("genomes.tsv", "complete_indels_ge500bp.tsv", "excluded.tsv"):
        lines = open(f"{base}/{fn}", "rb").readlines()
        cols = lines[0].decode().rstrip("\r\n").split("\t")
        gi = cols.index("genome_id")
        keep, n_drop = [lines[0]], 0
        for l in lines[1:]:
            if l.decode().split("\t")[gi] in drop_g:
                n_drop += 1
            else:
                keep.append(l)
        with open(f"{out}/{fn}", "wb") as fo:
            fo.writelines(keep)
        kept[fn] = (len(lines) - 1, n_drop)
        print(f"{fn}: {len(lines) - 1:,} rows, {n_drop:,} dropped, {len(keep) - 1:,} kept", flush=True)
    drop_rec = {r["record_uid"] for r in tsv(f"{base}/complete_indels_ge500bp.tsv") if r["genome_id"] in drop_g}
    assert kept["complete_indels_ge500bp.tsv"][1] == len(drop_rec)
    assert all(r.split("|", 1)[0] in drop_g for r in drop_rec), "a dropped record whose genome is not dropped"
    n_in = n_out = 0                      # headers: <record_uid> or <record_uid>|removed / |inserted
    dropped_uids = set()
    with open(f"{base}/complete_indels_ge500bp.fna", "rb") as fi, open(f"{out}/complete_indels_ge500bp.fna", "wb") as fo:
        skip = False
        for l in fi:
            if l.startswith(b">"):
                n_in += 1
                h = l[1:].decode().rstrip("\r\n")
                uid = h.rsplit("|", 1)[0] if h.endswith(("|removed", "|inserted")) else h
                skip = uid in drop_rec
                if skip:
                    n_out += 1; dropped_uids.add(uid)
            if not skip:
                fo.write(l)
    tb = {r["record_uid"]: r for r in tsv(f"{base}/complete_indels_ge500bp.tsv")}
    with_seq = {u for u in drop_rec if tb[u]["has_sequence"] == "1"}
    assert dropped_uids == with_seq, "the dropped sequences are not those of the dropped records with has_sequence = 1"
    print(f"complete_indels_ge500bp.fna: {n_in:,} sequences, {n_out:,} dropped ({len(with_seq):,} records with a sequence)",
          flush=True)
    subprocess.run(["samtools", "faidx", f"{out}/complete_indels_ge500bp.fna"], check=True)
    n_link = 0
    for ds in sorted(os.listdir(f"{base}/vcf")):
        os.makedirs(f"{out}/vcf/{ds}", exist_ok=True)
        for v in os.listdir(f"{base}/vcf/{ds}"):
            if naming.strip_vcf_suffix(v) in drop_g:
                continue
            os.link(f"{base}/vcf/{ds}/{v}", f"{out}/vcf/{ds}/{v}")
            n_link += 1
    ni = tsv(f"{base}/genomes_not_included.tsv")
    ni += [dict(dataset=g["dataset"], sample=g["sample"], genome_id=gid,
                reason=excluded_genome(g["sample"], g["source_assembly"], gid), run=g["run"]) for gid, g in drop_g.items()]
    write(f"{out}/genomes_not_included.tsv", ni, NCOLS)
    genomes, table, exc = tsv(f"{out}/genomes.tsv"), tsv(f"{out}/complete_indels_ge500bp.tsv"), tsv(f"{out}/excluded.tsv")
    assert n_link == sum(g["vcf"] != "MISSING" for g in genomes), "VCF files and genomes.tsv differ"
    print(f"drop-excluded: {len(drop_g)} genomes dropped ({collections.Counter(g['dataset'] for g in drop_g.values())}), "
          f"{len(genomes):,} genomes, {len(table):,} records, {len(exc):,} excluded rows, {n_link:,} VCFs", flush=True)
    missing = [g["genome_id"] for g in genomes if g["vcf"] == "MISSING"]
    readme(out, table, exc, genomes, missing, TCOLS, ni, set(g["dataset"] for g in genomes),
           built=f"`{os.path.basename(base)}` without {len(drop_g)} genomes: "
                 + "; ".join(f"{n} {w}" for w, n in collections.Counter(
                     excluded_genome(g["sample"], g["source_assembly"], g["genome_id"]) for g in drop_g.values()).most_common())
                 + "; rows copied as they are")


def write(fn, rows, cols):
    with open(fn, "w") as fo:
        w = csv.DictWriter(fo, cols, delimiter="\t", restval="", extrasaction="ignore"); w.writeheader(); w.writerows(rows)


def verify(out, table, genomes):
    """30 random DEL rows: the removed sequence written equals the genome FASTA at start..end (1-based closed)."""
    rnd = random.Random(1)
    dels = [r for r in table if r["type"] == "DEL" and r["has_sequence"]]
    seq = {}
    for l in open(f"{out}/complete_indels_ge500bp.fna"):
        if l.startswith(">"):
            n = l[1:].strip()
        else:
            seq[n] = l.strip()
    bad = 0
    for r in rnd.sample(dels, min(30, len(dels))):
        fa = pysam.FastaFile(r["genome_fasta"])
        g = fa.fetch(r["contig"], int(r["start"]) - 1, int(r["end"])).upper()
        bad += g != seq[r["record_uid"]].upper()
    print(f"check: {min(30, len(dels))} random DEL rows vs genome FASTA, {bad} mismatches", flush=True)
    for gen in genomes:
        assert gen["vcf"] == "MISSING" or gen["n_in_table"] + gen["n_excluded"] <= gen["n_vcf_records"]


README = """# Complete InDels >= 500 bp on circular complete genomes (Finddel batch dataset)

Built {date} by `bench/release_complete_indels.py` (Finddel repo, commit {commit}){built}. Every number
below is computed by that script from the files in this folder.

{gtdb_note}

## What is in here
| file | what it is |
|---|---|
| `complete_indels_ge500bp.tsv` | **the table**: one row per complete insertion / deletion / replacement >= 500 bp ({n_rows:,} rows) |
| `complete_indels_ge500bp.fna` | the sequence of every row: DEL = the deleted segment, INS = the inserted segment, REP = both, headers `<record_uid>` (REP: `<record_uid>|removed` and `<record_uid>|inserted`) |
| `genomes.tsv` | one row per genome analysed ({n_gen:,}), also those without any record: habitat, sample, taxonomy, genome FASTA path, depth used, Finddel run, VCF, annotation folder, record counts |
| `excluded.tsv` | INS / DEL / REP records >= 500 bp of the same VCFs that are NOT in the table, with the reason ({n_exc:,} rows) |
| `genomes_not_included.tsv` | genomes of the public-environment datasets that are not in this release yet ({n_ni:,}): no final VCF or no annotation when it was built |
| `vcf/<dataset>/<genome_id>.finddel.vcf` (`.findel.vcf` for the genomes of releases built before the rename) | the complete Finddel output of each genome (VCF 4.2, every record type incl. BND / INV / DUP; the INFO header lines define every field) |

## How the InDels were found
- Genomes: circular (`_C`) contigs of metagenome assemblies, one contig = one complete genome (selection rules per
  dataset below).
- Reads: all HiFi reads of the genome's own metagenome, mapped to that ONE genome only (`finddel map --ref genome.fa`,
  minimap2 `--secondary=no`, identity >= 0.98, subsampled to <= 300x): a read of a related genome of the community is
  free to land here, which is the point (strain variation is seen as InDels against the assembled genome).
- Finddel (analysis identity 0.995, min support 2 reads): deletions from CIGAR / split reads, insertions longer than a
  read assembled by iterative extension from the raw read pool until both sides join (`closure` column).
- A record describes a difference between some cells of the population and the assembled genome; the assembly may
  carry either allele. DEL = the genome has a segment some cells lack; INS = some cells carry a segment the genome
  lacks; REP = some cells carry a different segment in place of a genome segment.

## Datasets
| dataset | genomes | records in table | source / selection |
|---|---|---|---|
{ds_rows}

Habitat is derived from the sample name only (a public-environment dataset is one environment, its own name):
{hab_rows}.

## Selection of the table rows
- Types INS, DEL, REP (DUP / INV / BND are in the VCFs, not in the table).
- Size = `event_bp` = max(|SVLEN|, INSLEN) >= 500 bp and < 100 kb.
- Complete: not FILTER LOWER_BOUND (an insertion whose sequence could not be closed). Records >= 100 kb are excluded:
  the ones checked by reads were mostly false pairings of different copies of a repeat (mechanism M192-M194 of the
  Finddel FP catalogue). Both go to `excluded.tsv`.
- Every FILTER value other than LOWER_BOUND is kept; definitions are in the VCF header. Rows by FILTER: {filt_rows}.
  Filter on `filter == PASS` for the conservative set.

## Coordinates
All positions are 1-based closed intervals on `contig` of `genome_fasta`:
- DEL / REP: `start` = first deleted / replaced base, `end` = last one (= VCF POS + 1 .. VCF END).
- INS: `start` = `end` = the base BEFORE the insertion (= VCF POS).
- `vcf_pos`, `vcf_end` are the raw VCF values.

## Columns of complete_indels_ge500bp.tsv
| column | meaning |
|---|---|
{col_rows}

## Annotation (preliminary element type)
Nothing was re-annotated for this folder; the existing `finddel annotate` runs (bakta + geNomad + Pfam / CONJscan
rules, `finddel/annotate.py`) cover different size ranges per dataset:
{ann_rows}
For a REP, annotate classifies the INSERTED side only; the replaced genome segment is not annotated (a REP whose
inserted side is < 200 bp therefore has no class). Rows outside a dataset's scope have an empty class and `annotated`
says why (counts below). Annotated: {n_ann:,} of {n_rows:,} rows.
Classes (finddel annotate `sv_class`): ICE_conjugative, plasmid, prophage, phage_satellite, integrative_element,
IS_transposon, defense_island, other_accessory, unclassified. They are rule-based first guesses from the genes on the
segment (see `confidence`), not curated calls.

Rows by `annotated`:
{why_rows}

Rows by class (annotated rows only):
{cls_rows}

## Caveats
- One genome per organism and sample: the same organism assembled in several samples appears as several genomes (the
  rice, soil and human datasets share species across samples), and the same element can appear in several rows.
- The phage dataset: the genome is the phage itself (habitat = its sample's); a phage's LOWER_BOUND insertions are
  typically the host chromosome next to an integrated prophage and are in excluded.tsv as incomplete.
- The isolate dataset is a pure culture, so its InDels are within-culture variants (e.g. prophage excision,
  phase-variable or IS movement in a subpopulation), typically at low AF; it is a preselected set (only isolates with an
  InDel in an earlier run), not a survey. Habitat is "pure culture isolate"; the source environment is not recorded.
- AF = allele fraction among the reads mapped to this genome, which can include reads of close relatives.
- One sample enters with one assembly. The SR-VP soil assemblies (ggkbase; the `soil_*` genomes that the CPR / DPANN
  sets held up to release 2026-11-24) are a second assembly of the reads of six run2 soil samples and are out since
  release 2026-12-13 (genomes_not_included.tsv); the CPR / DPANN genomes of those samples are the ones of the run2
  hifiasm assembly in the `soil` set. Releases up to 2026-11-24 held 46 genomes twice (20 CPR, 26 DPANN). Exception:
  three SR-VP circles of the CPR set stay (soil_1_1267_C, soil_115_408986_C, soil_115_409006_C; samples soil_1 and
  soil_115 = run2 soil_s1_2): the run2 assembly holds the same genome only as a linear contig (soil_1_1284_L,
  soil_s1_2_3071_L, soil_s1_2_1506_L), which the circle replaces.
- Genomes without a final VCF: {missing}.
- The public-environment datasets (runs 2026-11-11_014a30a and 2026-11-13_3323e5a) were still running when this was
  built: only genomes with both the final VCF and the annotation are in the release. Not included: {ni_rows}.
"""

COLDOC = {
    "record_uid": "unique id `<genome_id>|<record_id>`; FASTA headers use it",
    "dataset": "genome set (CPR, DPANN, human, phage, mock, mouse, sugarcane, ocean, cow, soil, rice, mine, isolate, and one per public environment)",
    "habitat": "environment of the sample (from the sample name)", "sample": "metagenome sample the genome was assembled from",
    "genome_id": "the genome (= its circular contig)", "contig": "contig name inside genome_fasta (coordinates refer to it)",
    "genome_length": "bp", "host_group": "CPR / DPANN / bacteria (other) / archaea (other) / virus",
    "taxonomy_source": "GTDB (GTDB-Tk 2.7.2 lineage of the genome, release 232 for every genome) or geNomad (virus taxonomy, phage dataset)",
    "taxonomy": "full lineage string as given by the source",
    "record_id": "Finddel record ID in the VCF", "type": "INS / DEL / REP",
    "start": "1-based first base (DEL / REP) or the base before the insertion (INS)", "end": "1-based last base (DEL / REP); = start for INS",
    "vcf_pos": "VCF POS", "vcf_end": "VCF INFO END",
    "event_bp": "max(|SVLEN|, INSLEN): the size used for the >= 500 bp cut",
    "removed_bp": "genome bases removed (DEL / REP)", "inserted_bp": "bases inserted (INS / REP)",
    "filter": "VCF FILTER (PASS or the warning; definitions in the VCF header)",
    "support": "reads supporting the record", "support_left": "reads at the left junction", "support_right": "reads at the right junction",
    "af": "allele fraction (supporting reads over all reads at the same points)",
    "read_identity_median": "median alignment identity of the supporting reads (event gap excluded)",
    "read_identity_min": "minimum alignment identity of the supporting reads",
    "closure": "how an insertion was closed (spanning_read, overlap of the two extended sides, ...)",
    "event": "VCF EVENT: records of one event (e.g. a translocation's source and target)",
    "svclass": "VCF SVCLASS (e.g. DISPERSED_DUP, TRANSLOCATION)",
    "has_sequence": "1 = the sequence is in the FASTA", "sequence_note": "how the sequence was obtained when not straight from the VCF",
    "annotated": "yes, or why there is no class", "sv_class": "finddel annotate element class",
    "confidence": "high / medium / low of that class", "mobility_edge": "integrase / transposase / recombinase at an element end (side and distance)",
    "key_genes": "a few informative genes on the segment", "mobility_edge_gene": "that gene", "mobility_edge_dist": "its distance to the end (bp)",
    "n_integrase": "integrase genes", "n_transposase": "transposase genes", "n_t4ss": "type IV secretion genes (CONJscan / Pfam)",
    "gn_conjscan_genes": "geNomad CONJscan genes", "n_relaxase": "relaxase genes", "has_orit": "origin of transfer found",
    "n_cds": "protein-coding genes on the segment", "genome_fasta": "path of the genome FASTA the coordinates refer to (the mapping reference)",
    "annotation_folder": "the finddel annotate folder of the row (gene table sv_genes.tsv, full table sv_annotation.tsv)",
}
for _r in RANKS:
    COLDOC[f"tax_{_r}"] = f"{_r} of the host (blank when unassigned)"

DS_SOURCE = {
    "CPR": "run 2026-11-05_a2a5675; CoronaMine (susan, susan2) assemblies, circular genomes of CPR phyla "
           "(Patescibacteriota), and three SR-VP soil circles whose run2 counterpart is a linear contig. The other SR-VP "
           "soil genomes of this run are out since 2026-12-13: they are a second assembly of run2 soil samples, whose "
           "CPR / DPANN genomes are in the `soil` set",
    "DPANN": "run 2026-11-05_a2a5675; same samples, DPANN archaea",
    "human": "run 2026-11-05_a2a5675; run2 infant gut hifiasm circles, CheckM2 >= 90 % / <= 5 %",
    "phage": "run 2026-11-06_a900177; run2 circular virus contigs >= 10 kb (MODIFI ECE filter, geNomad virus with structural genes)",
    "mock": "run 2026-11-09_f87bb97; run2 96-plex isolate mix, CheckM2 >= 90 / <= 5 circles",
    "mouse": "run 2026-11-09_f87bb97; run2 mouse samples, same rule", "sugarcane": "run 2026-11-09_f87bb97; run2 sugarcane samples, same rule",
    "ocean": "run 2026-11-09_f87bb97; run2 ocean_1, same rule", "cow": "run 2026-11-09_f87bb97; run2 cow_1 and cow bioreactors, same rule",
    "soil": "run 2026-11-09_f87bb97; run2 soil samples, same rule + CPR / DPANN circles >= 500 kb",
    "rice": "run 2026-11-09_f87bb97; 5 RES rice-field samples (the sources of the curated Saccharibacteria), CheckM2 + GTDB-Tk r232 on their circles, same rule",
    "mine": "run 2026-11-10_bcb4dd0; CoronaMine (susan 100 nm, susan2 2500 nm filters) circles rated CheckM2 >= 90 / <= 5 that are not CPR / DPANN (those are in CPR / DPANN)",
    **{c: f"run {os.path.basename(r)}; public PacBio HiFi metagenomes of this environment (docs/DATASETS.md), "
          "assembled as the run2 samples (hifiasm-meta), circles rated CheckM2 >= 90 / <= 5" for c, r in PUBLIC.items()},
    "isolate": "run 2026-11-10_bcb4dd0; pure HiFi isolates (public SRA, CheckM2 contamination < 5 %): the circular chromosome of each isolate on which an earlier Finddel round (one isolate per species) found a complete InDel; sample = SRA run",
}


def readme(out, table, excluded, genomes, missing, tcols, not_included=(), sets=None, built=""):
    import subprocess
    commit = subprocess.run(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    ng = collections.Counter(g["dataset"] for g in genomes); nr = collections.Counter(r["dataset"] for r in table)
    sets = [d for d in SETS if sets is None or d in sets]
    ds_rows = "\n".join(f"| {d} | {ng[d]} | {nr[d]:,} | {DS_SOURCE[d]} |" for d in sets)
    hab = collections.Counter(r["habitat"] for r in genomes)
    hab_rows = ", ".join(f"{k} ({v} genomes)" for k, v in hab.most_common())
    col_rows = "\n".join(f"| `{c}` | {COLDOC.get(c, '')} |" for c in tcols)
    ann_rows = "\n".join(f"- {d}: {SETS[d][3]}" for d in sets)
    why = collections.Counter((r["dataset"], r["reason"]) for r in not_included)
    ni_rows = "; ".join(f"{d} {n} ({w})" for (d, w), n in sorted(why.items())) or "none"
    cls = collections.Counter(r["sv_class"] for r in table if r["annotated"] == "yes")
    cls_rows = "\n".join(f"- {k}: {v:,}" for k, v in cls.most_common())
    txt = README.format(date=datetime.date.today().isoformat(), commit=commit, gtdb_note=GTDB_NOTE, n_rows=len(table), n_gen=len(genomes),
                        n_exc=len(excluded), ds_rows=ds_rows, hab_rows=hab_rows,
                        filt_rows=", ".join(f"{k} {v:,}" for k, v in collections.Counter(r["filter"] for r in table).most_common()),
                        col_rows=col_rows, ann_rows=ann_rows,
                        n_ann=sum(r["annotated"] == "yes" for r in table), cls_rows=cls_rows,
                        why_rows="\n".join(f"- {k}: {v:,}" for k, v in collections.Counter(r["annotated"] for r in table).most_common()),
                        missing=", ".join(missing) or "none", n_ni=len(not_included), ni_rows=ni_rows,
                        built=f" ({built})" if built else "")
    open(f"{out}/README.md", "w").write(txt)
    print(f"{len(table)} rows, {len(excluded)} excluded, {len(genomes)} genomes ({len(missing)} without VCF)", flush=True)
    print(collections.Counter((r["dataset"], r["annotated"].split(":")[0]) for r in table), flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "--merge":
        merge(*a[1:4])
    elif a[0] == "--drop-excluded":
        drop_excluded(*a[1:3])
    elif a[0] == "--retaxonomy":
        retaxonomy(*a[1:3])
    else:
        which, held = "all", frozenset()
        if a[0] == "--sets":
            which, a = a[1], a[2:]
        if a[0] == "--not-in":          # the genomes of this (base) release are left out
            held, a = frozenset(r["genome_id"] for r in tsv(f"{a[1]}/genomes.tsv")), a[2:]
        main(a[0], {"old": set(OLD_SETS), "public": set(PUBLIC), "all": set(SETS)}[which], held)
