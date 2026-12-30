#!/usr/bin/env python
"""How many non-redundant ELEMENTS the linear CPR / DPANN contigs add to the circle release (shuai 2026-11-23: "how many
new elements (drep) do we get for CPR and DPANN from linear ones"; then "how about omni*": Omnitrophota added).

Records: the release rule (INS / DEL / REP, no LOWER_BOUND, event_bp = max(|SVLEN|, INSLEN) in [500, 100000)).
  linear  final VCFs of run 2026-11-21_55d7578 (category batch/linear), lineage from the manifest phylum (CPR_PHYLA /
          DPANN_PHYLA of bench/batch_select_genomes.py, p__Omnitrophota); sequences by
          bench/release_complete_indels.sequences (the release's own logic) on the contig FASTA.
  circle  every record of the release (all host groups), sequences from complete_indels_ge500bp.fna; group = host_group,
          except tax_phylum Omnitrophota (a "bacteria (other)" host group of the release) = Omnitrophota.
Element sequence = the bench/release_ie_context.py default: INS the inserted, DEL the removed, REP the longer side.
Clustering = bench/cpr_elements/cluster_elements.py unchanged (minimap2 asm20 all-vs-all, one-to-one hits, identity
>= 0.95 and >= 0.80 of BOTH sequences covered, single linkage; greedy PASS-first-then-longest as a comparison).
An element is new when its cluster holds no circle record; "new vs CPR / DPANN circles" also counts clusters whose
circle members all lie in other host groups.
usage (env finddel): python bench/linear_element_derep.py <out dir> [threads]
"""
import collections
import csv
import os
import subprocess
import sys

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from batch_select_genomes import CPR_PHYLA, DPANN_PHYLA          # noqa: E402
from release_complete_indels import EXCLUDED_SAMPLE_PREFIXES, sequences  # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf

F = "/groups/banfield/projects/multienv/findel"
REL = f"{F}/release/complete_indels_2026-11-20"
RUN = f"{F}/batch/runs/2026-11-21_55d7578/linear"
MAN = f"{F}/batch/linear/manifest.tsv"
OUT = sys.argv[1]
THREADS = sys.argv[2] if len(sys.argv) > 2 else "12"
LINEAGES = ("CPR", "DPANN", "Omnitrophota")
os.makedirs(f"{OUT}/work", exist_ok=True)


def info(f7):
    return dict((kv.split("=", 1) + [True])[:2] if "=" in kv else (kv, True) for kv in f7.split(";"))


def lineage(phylum):
    return ("CPR" if phylum in CPR_PHYLA else "DPANN" if phylum in DPANN_PHYLA else
            "Omnitrophota" if phylum == "p__Omnitrophota" else None)


seqs, meta = {}, {}
# circle records: the release table + FASTA
fna = pysam.FastaFile(f"{REL}/complete_indels_ge500bp.fna")
names = set(fna.references)
for r in csv.DictReader(open(f"{REL}/complete_indels_ge500bp.tsv"), delimiter="\t"):
    u = r["record_uid"]
    if r["type"] == "REP":
        cand = [n for n in (f"{u}|removed", f"{u}|inserted") if n in names]
    else:
        cand = [u] if u in names else []
    if not cand:
        continue
    s = max((fna.fetch(n) for n in cand), key=len)
    n = f"circle|{r['genome_id']}|{r['sample']}|{r['record_id']}"
    seqs[n] = s
    meta[n] = dict(source="circle", genome_id=r["genome_id"], sample=r["sample"], id=r["record_id"], filter=r["filter"],
                   group="Omnitrophota" if r["tax_phylum"] == "Omnitrophota" else r["host_group"], type=r["type"],
                   length=len(s))
# linear records
nlin = collections.Counter()
for m in csv.DictReader(open(MAN), delimiter="\t"):
    lin = lineage(m["phylum"])
    if lin is None or m["sample"].startswith(EXCLUDED_SAMPLE_PREFIXES):
        continue
    g = m["genome_id"]
    vcf = find_vcf(f"{RUN}/{g}/{g}")
    if not os.path.exists(vcf):
        nlin["no_vcf"] += 1
        continue
    fa = pysam.FastaFile(f"{F}/batch/linear/genomes/{g}/{g}.fa")
    for line in open(vcf):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        i = info(f[7])
        t = i.get("SVTYPE")
        if t not in ("INS", "DEL", "REP") or "LOWER_BOUND" in f[6]:
            continue
        eb = max(abs(int(i.get("SVLEN", 0))), int(i.get("INSLEN", 0) or 0))
        if not 500 <= eb < 100000:
            continue
        removed, inserted, _ = sequences(f, fa)
        s = {"INS": inserted, "DEL": removed}.get(t) or max((x for x in (removed, inserted) if x), key=len, default=None)
        nlin[f"{lin}_records"] += 1
        if not s:
            nlin[f"{lin}_no_sequence"] += 1
            continue
        n = f"linear|{g}|{m['sample']}|{f[2]}"
        seqs[n] = s
        meta[n] = dict(source="linear", genome_id=g, sample=m["sample"], id=f[2], filter=f[6], group=lin, type=t,
                       length=len(s))
print("linear:", dict(nlin))
with open(f"{OUT}/work/seq_primary.fna", "w") as fo:
    for n, s in seqs.items():
        fo.write(f">{n}\n{s}\n")
cols = ["source", "genome_id", "sample", "id", "filter", "group", "type", "length"]
with open(f"{OUT}/work/records_all.tsv", "w") as fo:
    fo.write("\t".join(cols) + "\n")
    for n in seqs:
        fo.write("\t".join(str(meta[n][c]) for c in cols) + "\n")
if not os.path.exists(f"{OUT}/work/clusters_single.tsv"):
    subprocess.run([sys.executable, f"{HERE}/cpr_elements/cluster_elements.py", OUT, THREADS], check=True)

# summary
out_rows = []
for mode in ("single", "greedy"):
    cl = {r["name"]: r["cluster"] for r in csv.DictReader(open(f"{OUT}/work/clusters_{mode}.tsv"), delimiter="\t")}
    mem = collections.defaultdict(list)
    for n, c in cl.items():
        mem[c].append(n)
    for lin in LINEAGES:
        lc = {cl[n] for n in seqs if meta[n]["source"] == "linear" and meta[n]["group"] == lin}
        circ_any = {c for c in lc if any(meta[x]["source"] == "circle" for x in mem[c])}
        circ_cd = {c for c in lc if any(meta[x]["source"] == "circle" and meta[x]["group"] == lin for x in mem[c])}
        new = lc - circ_any
        new_pass = {c for c in new if any(meta[x]["source"] == "linear" and meta[x]["filter"] == "PASS" for x in mem[c])}
        new_10k = {c for c in new if max(meta[x]["length"] for x in mem[c] if meta[x]["source"] == "linear") >= 10000}
        out_rows.append(dict(clustering=mode, lineage=lin,
                             linear_records=sum(1 for n in seqs if meta[n]["source"] == "linear" and meta[n]["group"] == lin),
                             linear_elements=len(lc), with_circle_record=len(circ_any),
                             with_same_lineage_circle_record=len(circ_cd), new_vs_release=len(new),
                             new_vs_same_lineage_circles=len(lc - circ_cd), new_with_pass=len(new_pass),
                             new_ge10kb=len(new_10k)))
    # circle-only reference numbers for the same lineages
    for lin in LINEAGES:
        cc = {cl[n] for n in seqs if meta[n]["source"] == "circle" and meta[n]["group"] == lin}
        out_rows.append(dict(clustering=mode, lineage=f"{lin} (release circles)",
                             linear_records="", linear_elements=len(cc), with_circle_record="",
                             with_same_lineage_circle_record="", new_vs_release="", new_vs_same_lineage_circles="",
                             new_with_pass="", new_ge10kb=""))
with open(f"{OUT}/summary.tsv", "w") as fo:
    w = csv.DictWriter(fo, fieldnames=list(out_rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(out_rows)
for r in out_rows:
    print("\t".join(str(v) for v in r.values()))
