#!/usr/bin/env python
"""Where does the unchanged caller lose evidence on Nanopore reads? One row per case of an ARM tree
(bench/ont_isolates/arm_tree.sh), every number taken from the stage's own output file (nothing approximated):

  pair, a, depth, status, tools_status, params (RUN_PARAMS.tsv: PLATFORM MI MI_ANALYSIS MAP_PRESET)
  reads_host / reads_rel, bases_host / bases_rel   reads.fq (records by the name prefix host_ / rel_; bases = sequence length)
  bam_reads_host / bam_reads_rel                   sim.bam, distinct primary-mapped read names by prefix = the reads that
                                                   survive the map cut (`finddel map --min-identity`; the BAM holds no unmapped read)
  bam_prim_records                                 primary records of sim.bam
  signals_rows                                     data rows of sim.signals.tsv (finddel signals)
  candidates                                       data rows of sim.big1k.tsv (finddel big-events)
  ext_rows, ext_status_<class>                     data rows of sim.extended.tsv and the first word of its `status` column
  walks_two_sided / walks_one_sided                lines `  extend <contig>:<a>-<b>: N rounds` / `  walk one-sided` of extend.log
                                                   (one line per walk that was started; `finddel extend` writes no summary count)
  walks_closed                                     lines `<contig>:<a>-<b>: bridged after N rounds` of extend.log (a walk that
                                                   closed). Closures without a walk (junction_consensus, crossing_read,
                                                   bridged_allele) appear only as ext_status_* and are NOT in walks_closed.
  refined_rows                                     data rows of sim.final.tsv (finddel refine)
  vcf_total, vcf_type_<SVTYPE>, vcf_filter_<FILTER>, vcf_tf_<SVTYPE>_<FILTER>   records of sim.finddel.vcf (INFO SVTYPE, FILTER)
  t_<stage>, rss_mb_<stage>                        stage_times.tsv (columns: stage, exit, wall s, max RSS KB from /usr/bin/time %e %M)

A missing file gives an empty cell, never a zero. Usage: baseline_counts.py <arm tree> [-o counts.tsv]
"""
from __future__ import annotations

import argparse
import gzip
import os
import re
import sys
from collections import Counter

import pandas as pd
import pysam

STAGES = ["map", "signals", "big-events", "extend", "refine", "vcf", "sniffles2", "sniffles2_besteffort", "cutesv", "svim"]


def role_of(name: str) -> str:
    return name.split("_", 1)[0]


def fq_counts(path: str) -> dict:
    reads, bases = Counter(), Counter()
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for i, ln in enumerate(fh):
            if i % 4 == 0:
                r = role_of(ln[1:].split()[0])
            elif i % 4 == 1:
                reads[r] += 1
                bases[r] += len(ln.rstrip("\n"))
    return {**{f"reads_{k}": v for k, v in reads.items()}, **{f"bases_{k}": v for k, v in bases.items()}}


def bam_counts(path: str) -> dict:
    names = {"host": set(), "rel": set()}
    n = 0
    with pysam.AlignmentFile(path, "rb") as af:
        for r in af.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            n += 1
            names.setdefault(role_of(r.query_name), set()).add(r.query_name)
    return {"bam_prim_records": n, **{f"bam_reads_{k}": len(v) for k, v in names.items()}}


def tsv_rows(path: str) -> int:
    with open(path) as fh:
        return max(sum(1 for _ in fh) - 1, 0)


def status_classes(path: str) -> dict:
    d = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, usecols=["status"])
    c = Counter(re.split(r"[ :]", s.strip())[0] or "empty" for s in d["status"])
    return {f"ext_status_{k}": v for k, v in c.items()}


def extend_walks(path: str) -> dict:
    two = one = closed = 0
    with open(path) as fh:
        for ln in fh:
            if re.match(r"^  extend \S+: \d+ rounds", ln):
                two += 1
            elif ln.startswith("  walk one-sided "):
                one += 1
            elif re.match(r"^\S+:\d+-\d+: bridged after \d+ rounds", ln):
                closed += 1
    return dict(walks_two_sided=two, walks_one_sided=one, walks_closed=closed)


def vcf_counts(path: str) -> dict:
    tot = 0
    ty, fl, tf = Counter(), Counter(), Counter()
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            m = re.search(r"(?:^|;)SVTYPE=([^;]+)", f[7])
            t = m.group(1) if m else "NA"
            tot += 1; ty[t] += 1; fl[f[6]] += 1; tf[(t, f[6])] += 1
    return {"vcf_total": tot, **{f"vcf_type_{k}": v for k, v in ty.items()}, **{f"vcf_filter_{k}": v for k, v in fl.items()},
            **{f"vcf_tf_{a}_{b}": v for (a, b), v in tf.items()}}


def stage_cols(path: str) -> dict:
    out = {}
    for ln in open(path):
        f = ln.rstrip("\n").split("\t")
        if len(f) == 4 and f[0] in STAGES:
            out[f"t_{f[0]}"] = float(f[2]); out[f"rss_mb_{f[0]}"] = round(int(f[3]) / 1024, 1)
            if f[1] != "0":
                out[f"exit_{f[0]}"] = int(f[1])
    return out


def count_case(cd: str) -> dict:
    row = {}
    def has(f):
        return os.path.exists(os.path.join(cd, f))
    for k, f in (("status", "STATUS"), ("tools_status", "TOOLS_STATUS")):
        row[k] = open(os.path.join(cd, f)).read().strip() if has(f) else ""
    if has("RUN_PARAMS.tsv"):
        row["params"] = " ".join(f"{a}={b}" for a, b in (ln.rstrip("\n").split("\t") for ln in open(os.path.join(cd, "RUN_PARAMS.tsv")))
                                 if a in ("PLATFORM", "MI", "MI_ANALYSIS", "MAP_PRESET"))
    if has("reads.fq"):
        row.update(fq_counts(os.path.join(cd, "reads.fq")))
    if has("sim.bam"):
        row.update(bam_counts(os.path.join(cd, "sim.bam")))
    if has("sim.signals.tsv"):
        row["signals_rows"] = tsv_rows(os.path.join(cd, "sim.signals.tsv"))
    if has("sim.big1k.tsv"):
        row["candidates"] = tsv_rows(os.path.join(cd, "sim.big1k.tsv"))
    if has("sim.extended.tsv"):
        row["ext_rows"] = tsv_rows(os.path.join(cd, "sim.extended.tsv"))
        row.update(status_classes(os.path.join(cd, "sim.extended.tsv")))
    if has("extend.log"):
        row.update(extend_walks(os.path.join(cd, "extend.log")))
    if has("sim.final.tsv"):
        row["refined_rows"] = tsv_rows(os.path.join(cd, "sim.final.tsv"))
    if has("sim.finddel.vcf"):
        row.update(vcf_counts(os.path.join(cd, "sim.finddel.vcf")))
    if has("stage_times.tsv"):
        row.update(stage_cols(os.path.join(cd, "stage_times.tsv")))
    return row


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("tree")
    ap.add_argument("-o")
    a = ap.parse_args()
    man = pd.read_csv(os.path.join(a.tree, "manifest.tsv"), sep="\t", dtype=str, keep_default_na=False)
    rows = []
    for _, m in man.iterrows():
        r = dict(pair=f"{m.host}__{m.rel}", species=m.species, a=m.af, depth=m.depth, case_dir=m.case_dir)
        r.update(count_case(m.case_dir))
        rows.append(r)
    d = pd.DataFrame(rows)
    head = ["pair", "species", "a", "depth", "status", "tools_status", "params"]
    rest = sorted(c for c in d.columns if c not in head + ["case_dir"])
    d = d[[c for c in head if c in d.columns] + rest + ["case_dir"]]
    out = a.o or os.path.join(a.tree, "baseline_counts.tsv")
    d.to_csv(out, sep="\t", index=False)
    print(f"{len(d)} cases -> {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
