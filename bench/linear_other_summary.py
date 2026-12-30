#!/usr/bin/env python
"""One table of every annotated record of the linear_other run (non-CPR / DPANN / Omnitrophota linear contigs >= 1 Mb).

  python bench/linear_other_summary.py <run dir> <out dir>

Reads <run>/linear_other*/<genome>/annot/{sv_annotation.tsv,sv_annotation.profile.tsv} (finddel annotate: records of
500 bp - 100 kb scope, see each annot/scope.txt) and the batch manifests batch/linear_other*/manifest.tsv. Writes
  records.tsv   one row per annotated record: genome, sample, habitat, phylum, class, size, AF, support, FILTER,
                complete (INS / DEL / REP, no LOWER_BOUND, 500 bp <= event < 100 kb = the release's rule), class, key genes
  genomes.tsv   one row per genome with a final VCF: length, phylum, records, complete records, annotated or not
The excluded samples (bench/release_complete_indels.EXCLUDED_SAMPLE_PREFIXES) are skipped.
"""
import csv
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from release_complete_indels import MAXBP, MINBP, excluded_sample, habitat  # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import vcf_globs

ROOT = "/groups/banfield/projects/multienv/findel"


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(run, out):
    os.makedirs(out, exist_ok=True)
    man = {}
    for mf in glob.glob(f"{ROOT}/batch/linear_other*/manifest.tsv"):
        for r in tsv(mf):
            man[(r["category"], r["genome_id"])] = r
    recs, gens = [], []
    for vcf in sorted([v for p in vcf_globs(f"{run}/linear_other*/*/*") for v in glob.glob(p)]):
        d = os.path.dirname(vcf)
        cat, g = os.path.basename(os.path.dirname(d)), os.path.basename(d)
        m = man[(cat, g)]
        if excluded_sample(m["sample"]):
            continue
        n_vcf = sum(1 for l in open(vcf) if not l.startswith("#"))
        cls = (m["classification"].split(";") + [""] * 7)[:7]
        base = dict(category=cat, sample=m["sample"], habitat=habitat(m["sample"]), genome_id=g, genome_length=m["length"],
                    phylum=m["phylum"], cls=cls[2], order=cls[3], family=cls[4], genus=cls[5])
        annotated = os.path.exists(f"{d}/annot/sv_annotation.tsv")
        n_rec = n_comp = 0
        if annotated:
            prof = {r["sv_id"]: r for r in tsv(f"{d}/annot/sv_annotation.profile.tsv")}
            for r in tsv(f"{d}/annot/sv_annotation.tsv"):
                p = prof.get(r["sv_id"], {})
                ev = max(abs(int(r["svlen"] or 0)), int(r["inslen"] or 0))
                comp = (r["svtype"] in ("INS", "DEL", "REP") and "LOWER_BOUND" not in r["filter"]
                        and r["lower_bound"] in ("0", "") and MINBP <= ev < MAXBP)
                n_rec += 1
                n_comp += comp
                recs.append(dict(base, record_uid=f"{g}|{r['sv_id']}", sv_id=r["sv_id"], svtype=r["svtype"], pos=r["pos"],
                                 end=r["end"], event_bp=ev, support=r["support"], af=r["af"], id_median=r["id_median"],
                                 filter=r["filter"], complete=int(comp), sv_class=r["sv_class"], confidence=r["confidence"],
                                 rule=r["rule"], mobility_edge=p.get("mobility_edge", ""), key_genes=p.get("key_genes", ""),
                                 gn_virus_score=r.get("gn_virus_score", ""), gn_plasmid_score=r.get("gn_plasmid_score", ""),
                                 gn_conjscan=r.get("gn_conjscan", ""), gn_taxonomy=r.get("gn_taxonomy", ""),
                                 profile=p.get("profile", "")))
        gens.append(dict(base, vcf_records=n_vcf, annotated=int(annotated), annotated_records=n_rec, complete_records=n_comp))
    for name, rows in (("records.tsv", recs), ("genomes.tsv", gens)):
        with open(f"{out}/{name}", "w", newline="") as fo:
            w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print(f"genomes with a VCF {len(gens):,} (annotated {sum(g['annotated'] for g in gens):,}), "
          f"{sum(int(g['genome_length']) for g in gens) / 1e6:,.0f} Mb; annotated records {len(recs):,}, "
          f"complete {sum(r['complete'] for r in recs):,} -> {out}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
