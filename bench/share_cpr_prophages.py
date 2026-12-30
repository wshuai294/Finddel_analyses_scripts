#!/usr/bin/env python
"""A shareable folder of the CPR prophages found as InDels by Finddel, with their host genomes (shuai 2026-11-23: "make a
folder about the prophages and host genome, with readme on them, I will share to my friends").

Elements: every CPR record that `finddel annotate` classes `prophage` (release complete_indels_2026-11-20: 3 circular
genomes; the linear round 2026-11-21_55d7578: 1 linear contig) + the 36.9 kb tRNA-Ser element of susan_281_L / susan2_548_L
(partial phage module, annotate class defense_island; ladder/reports/linear_cpr_phage_like_2026-11-21.md), marked as such.
Per element folder: the host genome as assembled, the host genome in the other allele (DEL: prophage excised; INS:
prophage inserted), the prophage sequence, its bakta genes (GFF3 / GenBank / proteins / table, copied from the finddel
annotate folder, coordinates on the prophage sequence), the VCF record, CheckV (end_to_end, v1.5 database).
usage (env finddel; checkv, prodigal-gv, diamond, hmmsearch from /shared/software/bin): python bench/share_cpr_prophages.py <out dir>
"""
import csv
import os
import re
import shutil
import subprocess
import sys
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import annotation_prefix, find_vcf

F = "/groups/banfield/projects/multienv/findel"
OUT = sys.argv[1]
CHECKV_DB = f"{F}/db/checkv_v1.5/checkv-db-v1.5"
RUNS = {"circ05": f"{F}/batch/runs/2026-11-05_a2a5675/CPR", "circ13": f"{F}/batch/runs/2026-11-13_3323e5a/wastewater_bnr",
        "linear": f"{F}/batch/runs/2026-11-21_55d7578/linear"}
GEN = {"circ05": f"{F}/batch/CPR/genomes", "circ13": f"{F}/batch/wastewater_bnr/genomes", "linear": f"{F}/batch/linear/genomes"}
SITE = {"susan": "CoronaMine mine, boiler adit water filter 100 nm (in-house PacBio HiFi metagenome, unpublished)",
        "susan2": "CoronaMine mine, boiler adit water filter 2500 nm (in-house PacBio HiFi metagenome, unpublished)",
        "bnr_1": "biological nutrient removal wastewater plant, Virginia, USA (SRA SRR30545106, PRJNA1156690)",
        "bnr_2": "biological nutrient removal wastewater plant, Virginia, USA (SRA SRR30545107, PRJNA1156690)",
        "madison_211005b": "Madison WWTP activated sludge, 2021-10-05 sample B (SRA SRR26425194)"}
# (folder, genome, record, run key, status, note)
ELEMENTS = [
    ("01_susan2_934_C_DEL_37", "susan2_934_C", "findel_DEL_37", "circ05", "prophage (finddel annotate)", ""),
    ("02_bnr_1_613_C_DEL_1", "bnr_1_613_C", "findel_DEL_1", "circ13", "prophage (finddel annotate)", ""),
    ("03_bnr_2_164_C_INS_2", "bnr_2_164_C", "findel_INS_2", "circ13", "prophage (finddel annotate)", ""),
    ("04_madison_211005b_450_L_DEL_1", "madison_211005b_450_L", "findel_DEL_1", "linear", "prophage (finddel annotate)",
     "host is a linear contig (not a closed genome)"),
    ("05_susan_281_L_DEL_7", "susan_281_L", "findel_DEL_7", "linear", "phage-like element (not called prophage)",
     "host is a linear contig; the same 36,852 bp element (100 % identical, with identical 5 kb flanks) is DEL_17 of "
     "susan2_548_L; partial phage module (terminase, portal, capsid, scaffold, lysis, tail-like) with a large serine "
     "recombinase at the tRNA-Ser(CGA) 3' end; finddel annotate classes it defense_island (AbiE toxin-antitoxin cargo)"),
]
RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def fasta(p):
    s, n = {}, None
    for line in open(p):
        if line[0] == ">":
            n = line[1:].split()[0]
            s[n] = []
        else:
            s[n].append(line.strip())
    return {k: "".join(v) for k, v in s.items()}


def wrap(name, seq, desc=""):
    return f">{name}{' ' + desc if desc else ''}\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n"


def info(f7):
    return dict((kv.split("=", 1) + [True])[:2] if "=" in kv else (kv, True) for kv in f7.split(";"))


tax = {}
for r in csv.DictReader(open(f"{F}/release/complete_indels_2026-11-20/genomes.tsv"), delimiter="\t"):
    tax[r["genome_id"]] = (r["taxonomy"], r["sample"])
for r in csv.DictReader(open(f"{F}/batch/linear/manifest.tsv"), delimiter="\t"):
    tax[r["genome_id"]] = (r["classification"], r["sample"])
os.makedirs(OUT, exist_ok=True)
rows, pro_fa = [], []
for folder, g, rid, rk, status, note in ELEMENTS:
    d = f"{OUT}/{folder}"
    os.makedirs(d, exist_ok=True)
    run = f"{RUNS[rk]}/{g}"
    ann = f"{run}/annot"
    vcf = find_vcf(f"{run}/{g}")
    header, rec = [], None
    for line in open(vcf):
        if line.startswith("##"):
            header.append(line)
        elif line.startswith("#"):
            header.append(line)
        elif line.split("\t", 3)[2] == rid:
            rec = line
    assert rec, (g, rid)
    with open(f"{d}/record.vcf", "w") as fo:
        fo.write("".join(header) + rec)
    f = rec.rstrip("\n").split("\t")
    i = info(f[7])
    chrom, pos, typ = f[0], int(f[1]), i["SVTYPE"]
    end = int(i.get("END", pos))
    smap = {r["sv_id"]: r for r in csv.DictReader(open(f"{ann}/work/sv_seqs.map.tsv"), delimiter="\t")}
    fid = smap[rid]["fasta_id"]
    sv = fasta(f"{ann}/work/{annotation_prefix(ann + '/work')}.fna")[fid]
    genome = fasta(f"{GEN[rk]}/{g}/{g}.fa")
    assert list(genome) == [chrom], (g, list(genome))
    gs = genome[chrom]
    taxonomy, sample = tax[g]
    if typ == "DEL":
        assert gs[pos:end].upper() == sv.upper(), (g, rid, "removed segment != prophage sequence")
        where = f"{chrom}:{pos + 1}-{end} (1-based, inclusive), present in the assembled genome"
        other = gs[:pos] + gs[end:]
        other_name, other_desc = "host_genome_prophage_excised.fna", f"{chrom} with {pos + 1}-{end} removed (the empty-site allele)"
    else:
        where = f"inserted after {chrom}:{pos} (1-based); the assembled genome is the empty-site allele"
        other = gs[:pos] + sv + gs[pos:]
        other_name, other_desc = "host_genome_prophage_integrated.fna", f"{chrom} with the {len(sv)} bp prophage inserted after position {pos}"
    shutil.copy(f"{GEN[rk]}/{g}/{g}.fa", f"{d}/host_genome.fna")
    with open(f"{d}/{other_name}", "w") as fo:
        fo.write(wrap(chrom + ("_excised" if typ == "DEL" else "_integrated"), other, other_desc))
    pname = f"{g}|{rid}"
    with open(f"{d}/prophage.fna", "w") as fo:
        fo.write(wrap(pname, sv, f"{typ} {len(sv)} bp {where.split(' (')[0]}"))
    pro_fa.append(wrap(folder, sv))
    # bakta files of this sequence only
    b = f"{ann}/work/bakta/{annotation_prefix(ann + '/work')}"
    gff, keep, tags = [], False, set()
    for line in open(f"{b}.gff3"):
        if line.startswith("##FASTA"):
            break
        if line.startswith("##sequence-region"):
            if line.split()[1] == fid:
                gff.append(line)
            continue
        if line.startswith("#"):
            gff.append(line)
            continue
        c = line.split("\t")
        if c[0] == fid:
            gff.append(line)
            m = re.search(r"locus_tag=([^;\n]+)", c[8])
            if m:
                tags.add(m.group(1))
    with open(f"{d}/prophage_genes.gff3", "w") as fo:
        fo.write("".join(gff))
    gb = open(f"{b}.gbff").read().split("//\n")
    gbr = [x for x in gb if x.strip() and x.lstrip().split()[1] == fid]
    with open(f"{d}/prophage_genes.gbff", "w") as fo:
        fo.write("".join(x + "//\n" for x in gbr))
    faa = fasta(f"{b}.faa")
    prod = {}
    for line in open(f"{b}.faa"):
        if line[0] == ">":
            k, _, p = line[1:].rstrip("\n").partition(" ")
            prod[k] = p
    with open(f"{d}/prophage_proteins.faa", "w") as fo:
        for k in faa:
            if k in tags:
                fo.write(wrap(k, faa[k], prod.get(k, "")))
    with open(f"{ann}/sv_genes.tsv") as fh, open(f"{d}/prophage_genes.tsv", "w") as fo:
        hdr = fh.readline()
        fo.write(hdr)
        for line in fh:
            if line.split("\t", 2)[1] == fid:
                fo.write(line)
    prof = {r["sv_id"]: r for r in csv.DictReader(open(f"{ann}/sv_annotation.profile.tsv"), delimiter="\t")}[rid]
    rows.append(dict(folder=folder, status=status, host_genome=g, host_taxonomy_gtdb=taxonomy, sample=sample, sample_site=SITE[sample],
                     host_contig=chrom, host_length=len(gs), event=typ, prophage_bp=len(sv), location=where, vcf_filter=f[6],
                     allele_fraction=i.get("AF", ""), supporting_reads=i.get("SUPPORT", ""), read_identity_median=i.get("ID_MEDIAN", ""),
                     read_identity_min=i.get("ID_MIN", ""), findel_annotate_class=prof["sv_class"], findel_annotate_key_genes=prof["key_genes"],
                     note=note))
# CheckV on the prophage sequences
cv = f"{OUT}/checkv"
with open(f"{cv}_input.fna", "w") as fo:
    fo.write("".join(pro_fa))
if not os.path.exists(f"{cv}/quality_summary.tsv"):
    env = dict(os.environ, PATH=f"/shared/software/bin:{os.environ['PATH']}")
    subprocess.run(["checkv", "end_to_end", f"{cv}_input.fna", cv, "-d", CHECKV_DB, "-t", "8"], check=True, env=env,
                   stdout=subprocess.DEVNULL, stderr=open(f"{OUT}/checkv.log", "w"))
q = {r["contig_id"]: r for r in csv.DictReader(open(f"{cv}/quality_summary.tsv"), delimiter="\t")}
for r in rows:
    c = q[r["folder"]]
    r.update(checkv_quality=c["checkv_quality"], checkv_completeness=c["completeness"], checkv_viral_genes=c["viral_genes"],
             checkv_host_genes=c["host_genes"], checkv_method=c["completeness_method"])
    shutil.copy(f"{cv}/quality_summary.tsv", f"{OUT}/{r['folder']}/checkv_quality_summary_all.tsv")
os.remove(f"{cv}_input.fna")
with open(f"{OUT}/prophages.tsv", "w") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print("\t".join(str(r[k]) for k in ("folder", "host_genome", "event", "prophage_bp", "allele_fraction", "supporting_reads",
                                        "checkv_quality", "checkv_completeness", "findel_annotate_class")))
