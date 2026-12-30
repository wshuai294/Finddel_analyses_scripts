#!/usr/bin/env python
"""Prepare the habitat-wide CPR screen (shuai 2026-11-21: "对于CPR genome (circular or linear)，比对到同样生境的contig
(所有)，看看有没有identity 高于85%的block，检查这个block是否有LSR，最后总结成一张大表").

Every assembly of the project (the 132 source assemblies of release complete_indels_2026-11-20 plus the assembled
samples of public/datasets.tsv that are not in the release; asthma_* and pozobravo_* excluded) is put into a habitat
group. The CPR set of a group = every contig that GTDB-Tk (per contig) places in p__Patescibacteriota /
p__Patescibacteria, circular or linear, plus the CPR genomes of the release (which covers the assemblies that have no
per-contig GTDB table). The mapping step (scripts/run_cpr_habitat_screen_slurm.sh, one array task per assembly) aligns
ALL contigs of an assembly to the CPR set of its group.

Habitat group = the `environment` of public/datasets.tsv, with three merges of environments that are the same kind of
place: wastewater_sludge (sludge_madison, sludge_wwtp, sludge, a2o_wwtp, wastewater_bnr, wastewater_effluent,
wastewater_influent, anaerobic_digester), hot_spring (hot_spring, hot_spring_ynp, hot_spring_antarctic) and soil (soil,
soil_public, rice (RES)). The environment itself stays in every table, so "same environment" can be asked afterwards.

Writes into <out dir>:
  manifest.tsv      idx group environment sample assembly gtdb_tables n_contigs n_cpr_contigs cpr_bp   (one row per
                    assembly; the array task id = idx; rows of groups without any CPR contig have map = no)
  cpr_contigs.tsv   group environment sample contig name_in_index length circular gtdb release_genome_id source
  cpr/<group>.fa    the CPR set of the group, sequences named <sample>|<contig>
usage: python bench/cpr_habitat_screen_prepare.py <out dir>
"""
import collections
import csv
import glob
import os
import sys

import pysam

csv.field_size_limit(10 ** 9)
ROOT = "/groups/banfield/projects/multienv/findel"
REL = ROOT + "/release/complete_indels_2026-11-20"
RUN2 = "/home/shuaiw/borg/paper/run2"
CPR = ("p__Patescibacteriota", "p__Patescibacteria")
EXCLUDED = ("asthma_", "pozobravo_")
MERGE = {e: "wastewater_sludge" for e in ("sludge_madison", "sludge_wwtp", "sludge", "a2o_wwtp", "wastewater_bnr",
                                          "wastewater_effluent", "wastewater_influent", "anaerobic_digester")}
MERGE.update({e: "hot_spring" for e in ("hot_spring", "hot_spring_ynp", "hot_spring_antarctic")})
MERGE.update({e: "soil" for e in ("soil", "soil_public", "rice (RES)")})
SPECIAL_GTDB = {"susan": [ROOT + "/results/susan_nc/gtdb_out/gtdbtk.all.summary.tsv"],
                "susan2": [ROOT + "/results/susan2/gtdb_out/gtdbtk.all.summary.tsv"]}


def gtdb_tables(sample, assembly):
    if sample in SPECIAL_GTDB:
        return SPECIAL_GTDB[sample]
    t = []
    for d in (os.path.dirname(assembly) + "/GTDB", f"{RUN2}/{sample}/GTDB") + tuple(glob.glob(f"{ROOT}/public/*/{sample}/GTDB")):
        p = d + "/gtdbtk.all.summary.tsv"
        if os.path.exists(p):
            if p not in t:
                t.append(p)
        else:                                   # run2 soil_2 has only the two domain tables
            for q in (d + "/gtdbtk.bac120.summary.tsv", d + "/gtdbtk.ar53.summary.tsv"):
                if os.path.exists(q) and q not in t:
                    t.append(q)
    if assembly.startswith(ROOT + "/batch/rice/"):
        t.append(ROOT + "/batch/rice/qc/gtdb/gtdbtk.all.summary.tsv")
    return [p for p in t if os.path.exists(p)]


def main():
    out = sys.argv[1]
    os.makedirs(out + "/cpr", exist_ok=True)
    os.makedirs(out + "/paf", exist_ok=True)
    os.makedirs(out + "/logs", exist_ok=True)
    genomes = list(csv.DictReader(open(REL + "/genomes.tsv"), delimiter="\t"))
    env = {}
    for r in csv.DictReader(open(ROOT + "/public/datasets.tsv"), delimiter="\t"):
        if r["sample"]:
            env[r["sample"]] = (r["environment"], r["status"])
    # assemblies: release first, then the assembled samples outside it
    asm = collections.OrderedDict()                       # assembly -> sample
    for g in genomes:
        asm.setdefault(g["source_assembly"], g["sample"])
    known = {os.path.realpath(a) for a in asm}
    for s, (e, status) in env.items():
        if status == "rejected" or s.startswith(EXCLUDED):
            continue
        for c in [f"{RUN2}/{s}/{s}.hifiasm.p_ctg.rename.fa"] + glob.glob(f"{ROOT}/public/*/{s}/{s}.hifiasm.p_ctg.rename.fa"):
            if os.path.exists(c) and os.path.realpath(c) not in known:
                asm[c] = s
                known.add(os.path.realpath(c))
    rel_cpr = collections.defaultdict(dict)               # assembly -> contig -> release row (CPR genomes)
    for g in genomes:
        if g["tax_phylum"] in ("Patescibacteriota", "Patescibacteria"):
            rel_cpr[g["source_assembly"]][g["contig"]] = g
    rows, cpr_rows, fh = [], [], {}
    for idx, (a, s) in enumerate(asm.items(), 1):
        if s.startswith(EXCLUDED):
            continue
        e = env.get(s, ("NA", ""))[0]
        if e == "NA":
            e = next((g["habitat"] for g in genomes if g["sample"] == s), "NA")
        group = MERGE.get(e, e).replace(" ", "_").replace("(", "").replace(")", "")
        lens = {x.split("\t")[0]: int(x.split("\t")[1]) for x in open(a + ".fai")}
        tables = gtdb_tables(s, a)
        cls = {}
        for t in tables:
            for r in csv.DictReader(open(t), delimiter="\t"):
                if r["user_genome"] in lens:
                    cls[r["user_genome"]] = r["classification"]
        cpr = {c: ("gtdb", g) for c, g in cls.items() if any(p in g for p in CPR)}
        for c, g in rel_cpr.get(a, {}).items():
            cpr[c] = ("release" if c not in cpr else "gtdb+release", g["taxonomy"])
        fa = pysam.FastaFile(a)
        bp = 0
        for c, (src, tax) in sorted(cpr.items()):
            name = f"{s}|{c}"
            # one handle per group, opened once (2026-11-21: `fh.setdefault(group, open(.., "w"))` evaluated the open()
            # for every contig and truncated the file under the first handle: the targets were 99 % NUL bytes)
            if group not in fh:
                fh[group] = open(f"{out}/cpr/{group}.fa", "w")
            f = fh[group]
            f.write(f">{name}\n{fa.fetch(c)}\n")
            bp += lens[c]
            rg = rel_cpr.get(a, {}).get(c)
            cpr_rows.append([group, e, s, c, name, lens[c], "yes" if c.endswith("_C") else "no", tax,
                             rg["genome_id"] if rg else "", src])
        rows.append([idx, group, e, s, a, ",".join(tables), len(lens), len(cpr), bp])
        print(idx, group, s, len(lens), "contigs", len(cpr), "CPR", flush=True)
    for f in fh.values():
        f.close()
    with_cpr = {r[1] for r in rows if r[7] > 0}
    with open(out + "/manifest.tsv", "w") as f:
        f.write("idx\tgroup\tenvironment\tsample\tassembly\tgtdb_tables\tn_contigs\tn_cpr_contigs\tcpr_bp\tmap\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + ("\tyes\n" if r[1] in with_cpr else "\tno\n"))
    with open(out + "/cpr_contigs.tsv", "w") as f:
        f.write("group\tenvironment\tsample\tcontig\tname_in_index\tlength\tcircular\tgtdb\trelease_genome_id\tsource\n")
        for r in cpr_rows:
            f.write("\t".join(map(str, r)) + "\n")
    g = collections.Counter()
    b = collections.Counter()
    for r in cpr_rows:
        g[r[0]] += 1
        b[r[0]] += r[5]
    print(f"{len(rows)} assemblies, {len(cpr_rows)} CPR contigs in {len(g)} groups")
    for k in sorted(g, key=lambda x: -g[x]):
        print(f"  {k}: {g[k]} CPR contigs, {b[k] / 1e6:.1f} Mb, {sum(1 for r in rows if r[1] == k)} assemblies")


if __name__ == "__main__":
    main()
