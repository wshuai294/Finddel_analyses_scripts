#!/usr/bin/env python
"""Record check of the resource measurement (shuai 2026-12-19): are the VCFs of the timed runs the records we publish?

  pairs  every case of the timed tree against the same case of the baseline tree (the benchmark figure's records):
         the non-header lines byte for byte; where they differ, the records are compared field by field and the INFO
         keys that differ are named
  real   every timed genome against its release VCF. The release was written by OLDER code (genomes.tsv column
         findel_code), so this is a description, not an identity test: records are matched on (contig, position,
         SVTYPE, SVLEN) and, of those, on FILTER

Writes <out>/verify_pairs.tsv and <out>/verify_real.tsv, prints the totals.
Usage: python bench/resources_verify.py --res <resources folder> --pair-tree <timed tree> --pair-base <baseline tree>
           --release <release folder> --out <resources folder>/verify
"""
import argparse
import csv
import os
from collections import Counter


def records(path):
    with open(path) as fh:
        return [ln.rstrip("\n").split("\t") for ln in fh if not ln.startswith("#")]


def info(field):
    return dict(x.split("=", 1) if "=" in x else (x, "") for x in field.split(";"))


def key(rec):
    i = info(rec[7])
    return rec[0], rec[1], i.get("SVTYPE", ""), i.get("SVLEN", "")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--res", required=True)
    ap.add_argument("--pair-tree", required=True)
    ap.add_argument("--pair-base", required=True)
    ap.add_argument("--release", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    rows = []
    with open(f"{a.pair_tree}/manifest.tsv") as fh:
        for m in csv.DictReader(fh, delimiter="\t"):
            case = os.path.relpath(m["case_dir"], a.pair_tree)
            new, old = (records(f"{root}/{case}/sim.finddel.vcf") for root in (a.pair_tree, a.pair_base))
            differing, keys = 0, set()
            if new != old:
                o = {r[2]: r for r in old}
                for r in new:
                    q = o.get(r[2])
                    if q == r:
                        continue
                    differing += 1
                    if q is None:
                        keys.add("record absent from the baseline")
                        continue
                    keys |= {f"column {i + 1}" for i in range(len(r)) if i != 7 and r[i] != q[i]}
                    ri, qi = info(r[7]), info(q[7])
                    keys |= {f"INFO/{k}" for k in set(ri) | set(qi) if ri.get(k) != qi.get(k)}
                keys |= {"record absent from the timed run"} if {r[2] for r in old} - {r[2] for r in new} else set()
            rows.append({"case": case, "records_timed": len(new), "records_baseline": len(old),
                         "identical": int(new == old), "records_differing": differing,
                         "fields_differing": ",".join(sorted(keys))})
    with open(f"{a.out}/verify_pairs.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    same = sum(r["identical"] for r in rows)
    print(f"pairs: {len(rows)} cases, {same} byte-identical to the baseline, {len(rows) - same} not")
    for r in rows:
        if not r["identical"]:
            print(f"  {r['case']}: {r['records_differing']} record(s), {r['fields_differing']}")

    rel = {}
    with open(f"{a.release}/genomes.tsv") as fh:
        for g in csv.DictReader(fh, delimiter="\t"):
            rel[g["genome_id"]] = g
    rows = []
    with open(f"{a.res}/select/manifest.tsv") as fh:
        for m in csv.DictReader(fh, delimiter="\t"):
            gid = m["genome_id"]
            vcf = f"{a.res}/run/{m['category']}/{gid}/{gid}.finddel.vcf"
            if not os.path.exists(vcf):
                rows.append({"genome_id": gid, "sample": m["sample"], "release_code": rel[gid]["findel_code"],
                             "records_timed": "NA", "records_release": "NA", "same_site": "NA",
                             "same_site_and_filter": "NA", "only_timed": "NA", "only_release": "NA"})
                continue
            new, old = records(vcf), records(f"{a.release}/{rel[gid]['vcf']}")
            # multisets: several records may share one key (the two ends of a BND pair, records without SVLEN)
            kn, ko = Counter(key(r) for r in new), Counter(key(r) for r in old)
            fn, fo = Counter(key(r) + (r[6],) for r in new), Counter(key(r) + (r[6],) for r in old)
            both = sum((kn & ko).values())
            rows.append({"genome_id": gid, "sample": m["sample"], "release_code": rel[gid]["findel_code"],
                         "records_timed": len(new), "records_release": len(old), "same_site": both,
                         "same_site_and_filter": sum((fn & fo).values()),
                         "only_timed": len(new) - both, "only_release": len(old) - both})
    with open(f"{a.out}/verify_real.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    done = [r for r in rows if r["records_timed"] != "NA"]
    tot = {k: sum(r[k] for r in done) for k in ("records_timed", "records_release", "same_site",
                                                "same_site_and_filter", "only_timed", "only_release")}
    print(f"real: {len(done)} / {len(rows)} genomes with a final VCF; release code "
          f"{sorted({r['release_code'] for r in rows})}")
    print(f"  records: timed {tot['records_timed']}, release {tot['records_release']}; same (contig, position, SVTYPE, "
          f"SVLEN) {tot['same_site']}, of which the same FILTER {tot['same_site_and_filter']}; only in the timed run "
          f"{tot['only_timed']}, only in the release {tot['only_release']}")


if __name__ == "__main__":
    main()
