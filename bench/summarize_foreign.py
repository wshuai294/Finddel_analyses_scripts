#!/usr/bin/env python
"""Census of the foreign-reads set (bench/run_foreign_case.sh): do other species' reads make false positives, does
assembling them remove those, and what does an alternative contig of the host cost?

Usage: summarize_foreign.py <outroot>   (foreign_s<seed>/regime_{A,B,C}/ with sim.finddel.vcf (sim.findel.vcf before the rename), sim.refined.tsv, sim.bam)

Per seed x regime: the host truth scored with bench/evaluate.py (TP / FN; every record TP / partial / imprecise /
mistyped / duplicate / FP), every printed record classified by the reads it carries (the row's read list: host
`sim`, `foreign<g>` IS-family genomes, `species<g>_d<div>`), so a record whose reads are species reads only is
`species_only` (a false positive of the single-contig reference, M28 / M38's class) and one mixing them is
`species_mixed`, both split by the species' divergence. Regimes B and C: the reads of every printed record whose
PRIMARY alignment sits on another contig of genome.fa, split host_alt vs species<g> - the gain (species reads
removed) and the loss (alt-contig reads removed) a whole-assembly placement competitor would have, measured, not
argued (shuai 2026-10-01: an alt contig cannot be told from another genome by placement). The alt price: truth
events carried by host_alt (on_alt = 1) found in B but lost or weakened in C.

Writes foreign_records.tsv (one row per printed record), foreign_truth.tsv (one row per truth event x regime),
foreign_summary.tsv (one row per seed x regime) and prints the summary."""
from __future__ import annotations

import collections
import csv
import os
import re
import sys

import pandas as pd
import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import evaluate as ev  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402

DROPPED = {"repeat", "mixed", "explained", "shared_segment", "partial_operations", "graph_unsupported", "graph_duplicate"}


def read_class(name: str) -> tuple[str, str]:
    """(class, divergence) of a read by its tag: host / foreign / species<div> / singleton / circle."""
    m = re.match(r"species\d+_d([0-9.]+)_", name)
    if m:
        return "species", m.group(1)
    for p in ("foreign", "cargoforeign", "dimerforeign", "relative"):
        if name.startswith(p):
            return "foreign", ""
    if name.startswith("sim"):
        return "host", ""
    return name.split("_")[0].rstrip("0123456789"), ""


def primaries_elsewhere(bam_path: str, host: str) -> dict:
    """read name -> contig of its primary alignment, for reads whose primary is NOT on the host contig."""
    out = {}
    with pysam.AlignmentFile(bam_path) as bam:
        for a in bam.fetch(until_eof=True):
            if a.is_unmapped or a.is_secondary or a.is_supplementary:
                continue
            if a.reference_name != host:
                out[a.query_name] = a.reference_name
    return out


def main():
    root = sys.argv[1]
    rec_rows, truth_rows, summary = [], [], []
    for case in sorted(d for d in os.listdir(root) if d.startswith("foreign_s") and os.path.isdir(os.path.join(root, d))):
        seed = case.split("_s")[-1]
        sim = os.path.join(root, case, "sim")
        truth = ev.read_truth(os.path.join(sim, "truth.tsv"))
        on_alt = {}
        for t in csv.DictReader(open(os.path.join(sim, "truth.tsv")), delimiter="\t"):
            on_alt[(t["contig"], int(t["start"]), int(t["end"]))] = t.get("on_alt", "0") == "1"
        host = open(os.path.join(sim, "contig.txt")).read().strip()
        for regime in ("A", "B", "C"):
            d = os.path.join(root, case, f"regime_{regime}")
            vcf = naming.find_vcf(os.path.join(d, "sim"))
            if not os.path.exists(vcf):
                print(f"{case} {regime}: no VCF", file=sys.stderr)
                continue
            calls = ev.read_vcf(vcf, "finddel")
            rows, status = ev.match_case(truth, calls, "finddel")
            calls = calls.reset_index(drop=True)
            st_of = {calls.at[i, "id"]: status[i] for i in range(len(calls))}
            for r in rows:
                truth_rows.append(dict(seed=seed, regime=regime, contig=r["contig"], start=r["start"], end=r["end"], type=r["type"],
                                       size=r["size"], truth_af=r["truth_af"], status=r["status"], call_id=r["call_id"],
                                       on_alt=int(on_alt.get((r["contig"], r["start"], r["end"]), False))))
            elsewhere = primaries_elsewhere(os.path.join(d, "sim.bam"), host) if regime in ("B", "C") else {}
            refined = pd.read_csv(os.path.join(d, "sim.refined.tsv"), sep="\t", dtype=str, keep_default_na=False)
            ids = {}
            for line in open(vcf):
                if line.startswith("#"):
                    continue
                f = line.split("\t")
                info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
                ids[(f[0], int(f[1]), info.get("SVTYPE", ""))] = (f[2], f[6])
            n_species_only = n_species_mixed = n_species_only_lowid = n_species_only_pass = 0
            by_div = collections.Counter()
            fp_species_only = 0
            n_alt_reads = n_species_reads = n_records_alt = n_records_species = 0
            for _, row in refined.iterrows():
                if row["refine_status"] in DROPPED or int(float(row["support"] or 0)) < 2 or row["type"] not in ev_types():
                    continue
                vt = ev_types()[row["type"]]
                pos = int(row["start"]) if vt in ("INS", "BND") else int(row["start"]) - 1
                vid, vfilter = ids.get((row["contig"], pos, vt), ("", ""))
                if not vid:
                    continue
                reads = [x for x in row["reads"].split(",") if x]
                classes = [read_class(x) for x in reads]
                n_sp = sum(c == "species" for c, _ in classes)
                divs = sorted({dv for c, dv in classes if c == "species"})
                kind = "species_only" if n_sp and n_sp == len(reads) else ("species_mixed" if n_sp else "")
                n_species_only += kind == "species_only"; n_species_mixed += kind == "species_mixed"
                if kind == "species_only":
                    n_species_only_lowid += "LOW_IDENTITY" in vfilter; n_species_only_pass += vfilter == "PASS"
                for dv in divs:
                    by_div[(kind, dv)] += 1
                stt = st_of.get(vid, "")
                if kind == "species_only" and stt in ("FP", "duplicate", "mistyped"):
                    fp_species_only += 1
                alt_reads = sum(1 for x in reads if elsewhere.get(x, "").startswith("host_alt"))
                sp_reads = sum(1 for x in reads if elsewhere.get(x, "").startswith("species"))
                n_alt_reads += alt_reads; n_species_reads += sp_reads
                n_records_alt += alt_reads > 0; n_records_species += sp_reads > 0
                rec_rows.append(dict(seed=seed, regime=regime, id=vid, filter=vfilter, type=row["type"], start=row["start"], end=row["end"], size=row["size"],
                                     support=row["support"], refine_status=row["refine_status"], eval_status=stt, n_reads_listed=len(reads),
                                     n_host=sum(c == "host" for c, _ in classes), n_foreign=sum(c == "foreign" for c, _ in classes),
                                     n_species=n_sp, species_div=",".join(divs), read_class=kind,
                                     primary_on_alt=alt_reads, primary_on_species=sp_reads,
                                     graph_status=row.get("graph_status", ""), graph_support=row.get("graph_support", "")))
            tp = sum(r["status"] == "TP" for r in rows); fn = sum(r["status"] == "FN" for r in rows)
            n_rec = len(calls); n_fp = sum(s == "FP" for s in status); n_dup = sum(s == "duplicate" for s in status)
            alt_ev = [r for r in rows if on_alt.get((r["contig"], r["start"], r["end"]), False)]
            summary.append(dict(seed=seed, regime=regime, truth=len(rows), TP=tp, FN=fn, records=n_rec, FP=n_fp, duplicate=n_dup,
                                recall=round(tp / max(len(rows), 1), 4), precision=round(tp / max(n_rec, 1), 4),
                                species_only=n_species_only, species_only_FP=fp_species_only, species_only_PASS=n_species_only_pass,
                                species_only_LOW_IDENTITY=n_species_only_lowid, species_mixed=n_species_mixed,
                                **{f"species_only_d{dv}": by_div[("species_only", dv)] for dv in sorted({k[1] for k in by_div})},
                                on_alt_events=len(alt_ev), on_alt_TP=sum(r["status"] == "TP" for r in alt_ev),
                                records_with_alt_primaries=n_records_alt, alt_primary_reads=n_alt_reads,
                                records_with_species_primaries=n_records_species, species_primary_reads=n_species_reads))
    pd.DataFrame(rec_rows).to_csv(os.path.join(root, "foreign_records.tsv"), sep="\t", index=False)
    pd.DataFrame(truth_rows).to_csv(os.path.join(root, "foreign_truth.tsv"), sep="\t", index=False)
    sm = pd.DataFrame(summary).fillna(0)
    sm.to_csv(os.path.join(root, "foreign_summary.tsv"), sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(sm.to_string(index=False))
    if len(sm):
        print("\nper regime (all seeds):")
        agg = sm.groupby("regime")[[c for c in sm.columns if c not in ("seed", "regime", "recall", "precision")]].sum()
        agg["recall"] = (agg["TP"] / agg["truth"]).round(4); agg["precision"] = (agg["TP"] / agg["records"]).round(4)
        print(agg.to_string())


def ev_types():
    from finddel.vcf_out import VCF_TYPES
    return VCF_TYPES


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    main()
