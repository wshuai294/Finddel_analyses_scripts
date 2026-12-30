#!/usr/bin/env python3
"""The genome x time point manifest of the two infant gut cohorts (shuai 2026-11-15: "现在把婴儿两个队列的'基因组 x
时间点'清单建出来，只在登录节点生成清单和估算"). Same design as the Madison time series (bench/madison_ts_derep.py +
bench/curated_cpr_manifest.sh): every complete circular genome of a subject is mapped ALONE with the reads of EVERY time
point of that subject, so one element has one coordinate and an AF (or a read-level absence) at each time point.

Subjects (>= 2 samples; the maternal sample MAT... is left out):
  NICU  run2 infant_*  NANO_<batch>_INF<infant>_<k>G1: the infants with >= 2 time points; k is an index (days unknown)
  TIPS  run2 asthma_*  TIPS_<child>_<1Mo|12Mo>: ten children x two visits; asthma_6 / 16 / 17 are absent from
        public/datasets.tsv and take the assignment of bench/asthma_phenotype_data.py (INFERRED: movie / elimination)
Genomes: the rows of batch/human/manifest.tsv (the complete circular genomes the batch selected) of those samples, FASTA
batch/human/genomes/<gid>/<gid>.fa. Inside ONE subject they are dereplicated like the Madison genomes (skani triangle,
ANI >= 99 % and both aligned fractions >= 90 %, single linkage; representative = highest CheckM2 completeness, lowest
contamination, longest). Genomes of different subjects are never merged: a pair is a subject's genome x that subject's
time points.
Estimate of what each pair will see (no mapping): skani dist of every representative against the WHOLE assembly of each
time point of its subject (run2/<s>/<s>.hifiasm.p_ctg.rename.fa as one reference): ANI and the fraction of the genome
that aligns say whether the population is in that assembly. A population below assembly depth is invisible to this
estimate and may still give reads, so the manifest keeps EVERY pair of the subject.

Writes under OUT (default /groups/banfield/projects/multienv/findel/infant_ts):
  samples_info.tsv   sample cohort subject time time_order time_unit assignment reads_fq reads_gz_gb pool n_genomes
  samples.tsv        sample fastq                      (scripts/curated_submit.sh reads it)
  all_genomes.list, skani_triangle.tsv
  clusters.tsv       cluster subject cohort genome_id sample time length completeness contamination representative
                     classification
  genomes.tsv        genome_id contig length fasta phylum classification cluster subject cohort n_time_points_assembled
                     n_members
  manifest.tsv       the 11 columns of the batch wrappers, category infant_ts, out_dir = OUT/bams/<gid>/<sample>
  skani_presence.tsv the raw skani dist rows (representative x assembly, same subject)
  pairs.tsv          one row per manifest pair: subject cluster genome_id species sample time assembled_here
                     own_depth skani_ani skani_af_genome expected pool
  estimate.txt       the counts printed to the screen
Usage: python bench/infant_ts_manifest.py [OUT]   (login node: skani with 12 threads, minutes; env finddel)
"""
import csv, os, re, subprocess, sys
from collections import defaultdict

ROOT = "/groups/banfield/projects/multienv/findel"
B = f"{ROOT}/batch"
RUN2 = "/home/shuaiw/borg/paper/run2"
OUT = sys.argv[1] if len(sys.argv) > 1 else f"{ROOT}/infant_ts"
SKANI = "/shared/software/bin/skani"
ANI, AF = 99.0, 90.0
PRESENT_AF = 50.0          # estimate only: >= half of the genome aligns to the time point's assembly
# bench/asthma_phenotype_data.py INFERRED: samples absent from datasets.tsv, child / visit by the sequencing movie of the
# child's other visit (asthma_6, asthma_16) or by elimination (asthma_17, unconfirmed)
INFERRED = {"asthma_6": ("208075159", "1Mo", "movie"), "asthma_16": ("210173216", "1Mo", "movie"),
            "asthma_17": ("211245247", "12Mo", "elimination")}


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def samples():
    out = {}
    for r in read_tsv(f"{ROOT}/public/datasets.tsv"):
        s, run = r["sample"], r["runs"]
        m = re.match(r"NANO_(\d+)_INF(\d+)_(\d+)G1", run)
        if s.startswith("infant_") and m:
            out[s] = dict(cohort="NICU", subject=f"INF{m.group(2)}", time=f"k{m.group(3)}", time_order=int(m.group(3)),
                          time_unit="index", assignment="datasets.tsv")
        m = re.match(r"TIPS_(\d+)_(1Mo|12Mo)_", run)
        if s.startswith("asthma_") and m:
            out[s] = dict(cohort="TIPS", subject=f"TIPS{m.group(1)}", time=m.group(2), time_order=int(m.group(2)[:-2]),
                          time_unit="month", assignment="datasets.tsv")
    for s, (child, visit, how) in INFERRED.items():
        out[s] = dict(cohort="TIPS", subject=f"TIPS{child}", time=visit, time_order=int(visit[:-2]), time_unit="month",
                      assignment=f"inferred_{how}")
    n = defaultdict(int)
    for v in out.values():
        n[v["subject"]] += 1
    return {s: v for s, v in out.items() if n[v["subject"]] >= 2}


def main():
    os.makedirs(f"{OUT}/genomes", exist_ok=True)
    sm = samples()
    for s, v in sm.items():
        v["reads_fq"] = f"{RUN2}/{s}/{s}.hifi.qc.HR.fq.gz"
        v["reads_gz_gb"] = round(os.path.getsize(v["reads_fq"]) / 1e9, 2)
        v["pool"] = "exists" if os.path.exists(f"{B}/pools/{s}/pool/pool.fa.mmi") else "missing"
    gen = [r for r in read_tsv(f"{B}/human/manifest.tsv") if r["sample"] in sm]
    qual = {}
    for s in {r["sample"] for r in gen}:
        for r in read_tsv(f"{RUN2}/{s}/checkM2/quality_report.tsv"):
            qual[r["Name"]] = (float(r["Completeness"]), float(r["Contamination"]))
    fa = {r["genome_id"]: f"{B}/human/genomes/{r['genome_id']}/{r['genome_id']}.fa" for r in gen}
    for g, f in fa.items():
        if not os.path.getsize(f):
            sys.exit(f"{f}: empty")
    lst, tri = f"{OUT}/all_genomes.list", f"{OUT}/skani_triangle.tsv"
    with open(lst, "w") as fh:
        fh.write("".join(f"{fa[r['genome_id']]}\n" for r in gen))
    subprocess.run([SKANI, "triangle", "-t", "12", "--sparse", "-l", lst, "-o", tri], check=True)

    subj = {r["genome_id"]: sm[r["sample"]]["subject"] for r in gen}
    parent = {g: g for g in subj}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    gid = lambda p: os.path.basename(p)[:-3]
    cross = 0                                   # pairs of DIFFERENT subjects that pass the rule (reported, never merged)
    for r in read_tsv(tri):
        if float(r["ANI"]) >= ANI and float(r["Align_fraction_ref"]) >= AF and float(r["Align_fraction_query"]) >= AF:
            a, b = gid(r["Ref_file"]), gid(r["Query_file"])
            if subj[a] != subj[b]:
                cross += 1
                continue
            a, b = find(a), find(b)
            if a != b:
                parent[a] = b
    members = defaultdict(list)
    for r in gen:
        members[find(r["genome_id"])].append(r)

    def key(r):
        c, k = qual.get(r["contig"], (0.0, 100.0))
        return (-c, k, -int(r["length"]))
    by_subject = defaultdict(list)
    for m in members.values():
        by_subject[subj[m[0]["genome_id"]]].append(m)
    reps = []                                   # (cluster id, representative row, members)
    with open(f"{OUT}/clusters.tsv", "w") as ct, open(f"{OUT}/genomes.tsv", "w") as gt:
        ct.write("cluster\tsubject\tcohort\tgenome_id\tsample\ttime\tlength\tcompleteness\tcontamination\trepresentative\t"
                 "classification\n")
        gt.write("genome_id\tcontig\tlength\tfasta\tphylum\tclassification\tcluster\tsubject\tcohort\t"
                 "n_time_points_assembled\tn_members\n")
        for sub in sorted(by_subject, key=lambda s: (s[:3] != "INF", s)):
            cl = sorted(by_subject[sub], key=lambda m: (-len({r["sample"] for r in m}), sorted(key(r) for r in m)[0]))
            for i, m in enumerate(cl, 1):
                cid, rep = f"{sub}.C{i:02d}", min(m, key=key)
                coh = sm[rep["sample"]]["cohort"]
                for r in sorted(m, key=lambda r: sm[r["sample"]]["time_order"]):
                    c, k = qual.get(r["contig"], (float("nan"), float("nan")))
                    ct.write(f"{cid}\t{sub}\t{coh}\t{r['genome_id']}\t{r['sample']}\t{sm[r['sample']]['time']}\t{r['length']}\t"
                             f"{c}\t{k}\t{'yes' if r is rep else 'no'}\t{r['classification']}\n")
                dst = f"{OUT}/genomes/{rep['genome_id']}.fasta"
                if not os.path.lexists(dst):
                    os.symlink(fa[rep["genome_id"]], dst)
                gt.write(f"{rep['genome_id']}\t{rep['contig']}\t{rep['length']}\t{dst}\t{rep['phylum']}\t"
                         f"{rep['classification']}\t{cid}\t{sub}\t{coh}\t{len({r['sample'] for r in m})}\t{len(m)}\n")
                reps.append((cid, rep, m))

    # samples and the manifest: sample-major (neighbouring array tasks read different fastq files)
    order = sorted(sm, key=lambda s: (sm[s]["cohort"], sm[s]["subject"], sm[s]["time_order"]))
    ngen = defaultdict(int)
    for r in gen:
        ngen[r["sample"]] += 1
    with open(f"{OUT}/samples_info.tsv", "w") as fh, open(f"{OUT}/samples.tsv", "w") as fs:
        cols = ["cohort", "subject", "time", "time_order", "time_unit", "assignment", "reads_fq", "reads_gz_gb", "pool"]
        fh.write("sample\t" + "\t".join(cols) + "\tn_genomes\n")
        fs.write("sample\tfastq\n")
        for s in order:
            fh.write(s + "\t" + "\t".join(str(sm[s][c]) for c in cols) + f"\t{ngen[s]}\n")
            fs.write(f"{s}\t{sm[s]['reads_fq']}\n")
    pairs = []
    with open(f"{OUT}/manifest.tsv", "w") as fh:
        fh.write("category\tsample\tgenome_id\tcontig\tlength\tphylum\tclassification\tdepth_est\tref_fa\treads_fq\tout_dir\n")
        for s in order:
            for cid, rep, m in reps:
                if subj[rep["genome_id"]] != sm[s]["subject"]:
                    continue
                g = rep["genome_id"]
                fh.write(f"infant_ts\t{s}\t{g}\t{rep['contig']}\t{rep['length']}\t{rep['phylum']}\t{rep['classification']}\t"
                         f"NA\t{OUT}/genomes/{g}.fasta\t{sm[s]['reads_fq']}\t{OUT}/bams/{g}/{s}\n")
                here = [r for r in m if r["sample"] == s]
                pairs.append(dict(subject=sm[s]["subject"], cohort=sm[s]["cohort"], cluster=cid, genome_id=g,
                                  species=rep["classification"].split(";")[-1][3:] or rep["classification"].split(";")[-2],
                                  sample=s, time=sm[s]["time"], assembled_here="yes" if here else "no",
                                  own_depth=";".join(r["depth_est"] for r in here), pool=sm[s]["pool"]))

    # presence estimate: representatives against the whole assembly of each time point
    ql, rl, pres = f"{OUT}/rep_genomes.list", f"{OUT}/assemblies.list", f"{OUT}/skani_presence.tsv"
    with open(ql, "w") as fh:
        fh.write("".join(f"{fa[rep['genome_id']]}\n" for _, rep, _ in reps))
    with open(rl, "w") as fh:
        fh.write("".join(f"{RUN2}/{s}/{s}.hifiasm.p_ctg.rename.fa\n" for s in order))
    subprocess.run([SKANI, "dist", "-t", "12", "--ql", ql, "--rl", rl, "-o", pres + ".all"], check=True)
    hit = {}
    with open(pres, "w") as fh:
        fh.write("genome_id\tsample\tani\taf_genome\taf_assembly\n")
        for r in read_tsv(pres + ".all"):
            g, s = gid(r["Query_file"]), os.path.basename(os.path.dirname(r["Ref_file"]))
            if sm[s]["subject"] == subj[g]:
                hit[g, s] = (float(r["ANI"]), float(r["Align_fraction_query"]))
                fh.write(f"{g}\t{s}\t{r['ANI']}\t{r['Align_fraction_query']}\t{r['Align_fraction_ref']}\n")
    os.remove(pres + ".all")
    for p in pairs:
        a = hit.get((p["genome_id"], p["sample"]))
        p["skani_ani"], p["skani_af_genome"] = (round(a[0], 2), round(a[1], 1)) if a else ("", "")
        p["expected"] = "assembled" if p["assembled_here"] == "yes" else \
            "in_assembly" if a and a[1] >= PRESENT_AF and a[0] >= 97 else \
            "related_in_assembly" if a else "not_in_assembly"
    cols = ["subject", "cohort", "cluster", "genome_id", "species", "sample", "time", "assembled_here", "own_depth",
            "skani_ani", "skani_af_genome", "expected", "pool"]
    with open(f"{OUT}/pairs.tsv", "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(pairs)

    lines = [f"genome x time point manifest of the infant cohorts: {OUT}/manifest.tsv",
             f"rule: skani ANI >= {ANI} and both aligned fractions >= {AF} inside one subject; {cross} genome pairs of "
             f"DIFFERENT subjects pass the same rule (not merged)"]
    for coh in ("NICU", "TIPS"):
        subs = sorted({v["subject"] for v in sm.values() if v["cohort"] == coh})
        ss = [s for s in order if sm[s]["cohort"] == coh]
        pp = [p for p in pairs if p["cohort"] == coh]
        rr = [x for x in reps if sm[x[1]["sample"]]["cohort"] == coh]
        lines.append(f"{coh}: {len(subs)} subjects, {len(ss)} samples, {sum(ngen[s] for s in ss)} genomes -> {len(rr)} "
                     f"clusters ({sum(len({r['sample'] for r in m}) > 1 for _, _, m in rr)} assembled at >= 2 time points), "
                     f"{len(pp)} pairs: " + ", ".join(f"{k} {sum(p['expected'] == k for p in pp)}" for k in
                                                      ("assembled", "in_assembly", "related_in_assembly", "not_in_assembly")))
        for sub in subs:
            sp = [p for p in pp if p["subject"] == sub]
            tp = " ".join(f"{sm[s]['time']}={s}({ngen[s]})" for s in ss if sm[s]["subject"] == sub)
            lines.append(f"  {sub}: clusters {len({p['cluster'] for p in sp})}, pairs {len(sp)}, informative "
                         f"(assembled or in_assembly) {sum(p['expected'] in ('assembled', 'in_assembly') for p in sp)}; {tp}")
    miss = [s for s in order if sm[s]["pool"] == "missing"]
    lines.append(f"pools: {len(order) - len(miss)} of {len(order)} samples have a pool under {B}/pools (POOLS={B}/pools); "
                 f"missing: {' '.join(miss) or 'none'}")
    lines.append(f"total: {len(reps)} genomes, {len(order)} samples, {len(pairs)} pairs")
    with open(f"{OUT}/estimate.txt", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
