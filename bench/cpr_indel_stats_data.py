#!/usr/bin/env python
"""Source data of the CPR InDel statistics slide (shuai 2026-11-11: "对 CPR 的 indel 做一个统计，去重后，长度分布，
类型分布等，放在同一个 figure 上，slides 用").

Input: the folder of bench/release_ie_context.py (host group CPR, >= 500 bp) + bench/release_ie_classify.py on a
release of bench/release_complete_indels.py: every complete INS / DEL / REP >= 500 bp of the CPR genomes, clustered
by sequence into non-redundant elements (identity >= 0.95, coverage >= 0.80 of both, greedy, representative = PASS
first, then the longest) and classed by the genes inside (LSR > tyrosine > small serine recombinase > transposase >
none) and by the empty site (tRNA 3' end). The genome dereplication (ANI >= 99 %) is read from
<loot release dir>/cpr_genome_clusters.tsv (bench/loot_release_stats.py).
Writes <figure dir>/cpr_indel_stats_source_data.csv (one row per record; is_representative = 1 marks the element's
representative, element-level panels use those rows) and cpr_indel_stats_meta.json.
usage (env finddel): python bench/cpr_indel_stats_data.py <release dir> <ie dir> <genome clusters tsv> <figure dir>
"""
import csv
import json
import os
import sys

REL, IE, GCL, FIG = sys.argv[1:5]
os.makedirs(FIG, exist_ok=True)
rel = {r["record_uid"]: r for r in csv.DictReader(open(f"{REL}/complete_indels_ge500bp.tsv"), delimiter="\t")}
rows = list(csv.DictReader(open(f"{IE}/records.tsv"), delimiter="\t"))
gcl = {r["genome_id"]: r["representative"] for r in csv.DictReader(open(GCL), delimiter="\t")}
members = {}
for r in rows:
    members.setdefault(r["cluster"], []).append(r)
out = []
for r in rows:
    x = rel[r["record_uid"]]
    m = members[r["cluster"]]
    out.append(dict(record_uid=r["record_uid"], genome_id=r["genome_id"], genome_cluster=gcl.get(r["genome_id"], ""), dataset=r["dataset"],
                    habitat=r["habitat"], tax_class=r["tax_class"], type=r["type"], length=r["length"], filter=r["filter"], af=x["af"],
                    support=x["support"], class_in_element=r["class_in_element"], tRNA_junction_class=r["tRNA_junction_class"], tRNA=r["tRNA"],
                    carrier=r["carrier"], element=r["cluster"], is_representative=r["is_representative"], element_records=len(m),
                    element_genomes=len({y["genome_id"] for y in m}), element_genome_clusters=len({gcl.get(y["genome_id"], y["genome_id"]) for y in m}),
                    element_types=";".join(sorted({y["type"] for y in m}))))
with open(f"{FIG}/cpr_indel_stats_source_data.csv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)
genomes = [r for r in csv.DictReader(open(f"{REL}/genomes.tsv"), delimiter="\t") if r["host_group"] == "CPR"]
meta = dict(cpr_genomes=len(genomes), cpr_genome_representatives=len(set(gcl.values())), genomes_with_records=len({r["genome_id"] for r in rows}),
            genome_clusters_with_records=len({gcl.get(r["genome_id"], r["genome_id"]) for r in rows}), records=len(rows), elements=len(members),
            genome_mb=round(sum(int(g["genome_length"]) for g in genomes) / 1e6, 1))
json.dump(meta, open(f"{FIG}/cpr_indel_stats_meta.json", "w"), indent=1)
print(meta)
