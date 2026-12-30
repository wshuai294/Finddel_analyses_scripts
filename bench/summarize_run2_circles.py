#!/usr/bin/env python3
"""Which run2 InDels are circular (bench/run_run2_circles.sh, finddel circle; 2026-09-25). Every record the circle test
touched, joined with the figure's event set and the annotation (results/run2/annot_fig_2026-09-25: events.tsv =
complete INS / DEL of 500 bp - 100 kb with AF < 1; sv_annotation.profile.habitat.tsv = class and habitat per event).
Writes <outroot>/run2_circle_records.tsv (every tested record: sample, contig, id, type, size, AF, support, the CIRC
fields, whether it is a figure event, class, habitat) and <outroot>/run2_circular_events.tsv (the CIRCULAR ones),
and prints the counts by status, type, class and habitat.
Usage: summarize_run2_circles.py <outroot> [annot_dir]"""
import collections
import csv
import glob
import os
import sys
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import strip_vcf_suffix, vcf_globs

ANNOT = "/groups/banfield/projects/multienv/findel/results/run2/annot_fig_2026-09-25"
HABITATS = "/home/shuaiw/borg/paper/run2/sample_count_summary.csv"
HABITAT_FIX = {"infant_13": "adult_gut"}  # as bench/plot_run2_indels.py: the mother's stool sample


def info_of(field):
    return dict(kv.split("=", 1) if "=" in kv else (kv, "1") for kv in field.split(";") if kv)


def main():
    root = sys.argv[1]
    annot = sys.argv[2] if len(sys.argv) > 2 else ANNOT
    fig = {(r["sample"], r["contig"], r["id"]): r for r in csv.DictReader(open(os.path.join(annot, "events.tsv")), delimiter="\t")}
    cls = {r["sv_id"]: r for r in csv.DictReader(open(os.path.join(annot, "sv_annotation.profile.habitat.tsv")), delimiter="\t")}
    hab = {r["sample"]: r["environment"] for r in csv.DictReader(open(HABITATS))}
    hab.update(HABITAT_FIX)
    rows = []
    for v in sorted([v for p in vcf_globs(os.path.join(root, "*", "vcf", "*")) for v in glob.glob(p)]):
        sample = v.split(os.sep)[-3]
        short = strip_vcf_suffix(os.path.basename(v))
        for line in open(v):
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            d = info_of(f[7])
            if "CIRC_STATUS" not in d:
                continue
            key = (sample, short, f[2])
            a = cls.get("|".join(key), {})
            size = abs(int(d.get("INSLEN") or d.get("SVLEN") or 0)) if d["SVTYPE"] in ("INS", "REP") else abs(int(d.get("SVLEN", 0)))
            rows.append(dict(sample=sample, contig=short, id=f[2], type=d["SVTYPE"], pos=f[1], end=d.get("END", f[1]), size=size,
                             af=d.get("AF", ""), support=d.get("SUPPORT", ""), filter=f[6], circ_status=d["CIRC_STATUS"],
                             circ_reads=d.get("CIRC_READS", ""), circ_other=d.get("CIRC_OTHER", ""), circ_linear=d.get("CIRC_LINEAR", ""), circular=int("CIRCULAR" in d),
                             figure_event=int(key in fig), sv_class=a.get("sv_class", ""), habitat=hab.get(sample, ""),
                             phylum=a.get("phylum", fig.get(key, {}).get("phylum_fig", "")), key_genes=a.get("key_genes", ""),
                             examples=d.get("CIRC_EXAMPLES", "")))
    cols = list(rows[0]) if rows else []
    for name, sel in (("run2_circle_records.tsv", rows), ("run2_circular_events.tsv", [r for r in rows if r["circular"]])):
        with open(os.path.join(root, name), "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in sorted(sel, key=lambda r: (-r["circular"], -int(r["circ_reads"] or 0), r["sample"], r["contig"])):
                fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    n_s = len({r["sample"] for r in rows})
    print(f"{len(rows)} records tested in {n_s} samples; status: " + ", ".join(f"{k} {v}" for k, v in collections.Counter(r["circ_status"] for r in rows).most_common()))
    figr = [r for r in rows if r["figure_event"]]
    print(f"figure events tested: {len(figr)} of {len(fig)}; circular {sum(r['circular'] for r in figr)}")
    for label, key in (("type", "type"), ("class (figure events)", "sv_class"), ("habitat (figure events)", "habitat"), ("habitat (every tested record)", "habitat")):
        c = collections.defaultdict(lambda: [0, 0])
        for r in (figr if "figure events" in label else rows):
            c[r[key] or "-"][0] += 1
            c[r[key] or "-"][1] += r["circular"]
        print(f"\nby {label}: tested / circular")
        for k, (n, m) in sorted(c.items(), key=lambda x: -x[1][1]):
            print(f"  {k}\t{n}\t{m}\t{m / n:.3f}")
    print("\nevery CIRCULAR record (most circle reads first):")
    for r in sorted((r for r in rows if r["circular"]), key=lambda r: -int(r["circ_reads"] or 0)):
        print(f"  {r['sample']} {r['contig']} {r['id']} {r['type']} {r['size']} bp AF {r['af']} support {r['support']} {r['filter']}"
              f"{' [figure]' if r['figure_event'] else ''}: "
              f"CIRC_READS {r['circ_reads']} other {r['circ_other']} linear {r['circ_linear'] or '-'} | {r['sv_class'] or '-'} | {r['habitat'] or '-'} | {r['key_genes'][:80]}")
    print(f"\nwrote {root}/run2_circle_records.tsv and run2_circular_events.tsv")


if __name__ == "__main__":
    main()
