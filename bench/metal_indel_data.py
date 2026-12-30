#!/usr/bin/env python
"""Metal resistance / transport genes on the complete InDels of the release, by habitat (shuai 2026-11-12).

Input: release/complete_indels_2026-11-11 (table, sequences, genomes.tsv); the curated Saccharibacteria Cu-ICE (catalogue element
CPRE0008, cpr_elements/2026-11-09/elements.fna) is added to the gene maps only (the curated run is not part of the release).

Steps (each skipped when its output exists in <fig dir>/work):
  1. pyrodigal -p meta on every InDel sequence (DEL = removed, INS = inserted, REP = both sides) and on the 95 CPR genomes.
  2. hmmsearch --cut_ga with the Pfam 36 profiles of METAL_PFAM on both protein sets.
  3. metal class of a protein from its domain set (rule in metal_class; strict: a class needs a metal-specific domain).
  4. gene maps: the CPR records <= 60 kb with >= 1 metal gene (identical elements of one organism in two samples drawn once) + the
     Cu-ICE; full Pfam 36 on their proteins for the labels.

Output in <fig dir>: metal_indels_source_data.csv (one row per record of the release, 13,786), metal_indels_genes.csv (genes of the
drawn records), metal_indels_cpr_genomes.csv (one row per CPR genome: metal genes per class, genome length).
usage: python bench/metal_indel_data.py <fig dir>     (env finddel; ~10 min, 8 threads)
"""
import collections
import csv
import os
import re
import subprocess
import sys

FIG = sys.argv[1]
W = f"{FIG}/work"
os.makedirs(W, exist_ok=True)
REL = "/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-11"
CAT_FNA = "/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09/elements.fna"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
METAL_PFAM = ["HMA", "E1-E2_ATPase", "Cation_ATPase_N", "Cation_ATPase_C", "Cation_ATPase", "MerT", "MerC", "MerB", "MerE", "Pyr_redox_dim", "Pyr_redox_2", "Cu-oxidase",
              "Cu-oxidase_2", "Cu-oxidase_3", "CopD", "CopC", "CopB", "CutC", "zf_CopZ", "CusF_Ec", "Cation_efflux", "ArsB", "ArsA_ATPase", "ArsC", "ArsD", "Chromate_transp",
              "NicO", "TerC", "TerD", "CutA1", "MerR-DNA-bind", "Copper-bind", "KdpC"]
CLASSES = ["Hg (MerA / MerT / MerC / MerB / MerE)", "Cu (multicopper oxidase, CopB / C / D, CusF, CopZ)", "heavy-metal P1B-type ATPase (E1-E2 + HMA)",
           "HMA metallochaperone", "cation diffusion facilitator (Zn / Co / Cd)", "As (ArsB / ArsD)", "Cr (chromate transporter ChrA)"]
HAB = [("mine", "mine"), ("soil", "soil"), ("rice field", "rice field"), ("cow", "cow rumen"), ("human gut", "human gut"), ("mouse", "mouse gut"), ("ocean", "ocean"),
       ("sugarcane", "sugarcane"), ("mock", "isolates / mock"), ("pure culture", "isolates / mock")]


def metal_class(d):
    """Class of one protein from its Pfam domain set d; '' = no metal gene. Not counted: P-type ATPases without an HMA domain (P2 / Kdp
    types carry Cation_ATPase_* or none; substrate open), MerR-family regulators, ArsA / ArsC (ParA-like and Spx-like families), TerC,
    plastocyanin-like Copper-bind, a single Cu-oxidase domain."""
    if d & {"MerT", "MerC", "MerB", "MerE"} or ("Pyr_redox_dim" in d and "HMA" in d):
        return CLASSES[0]
    if len(d & {"Cu-oxidase", "Cu-oxidase_2", "Cu-oxidase_3"}) >= 2 or d & {"CopB", "CopC", "CopD", "CusF_Ec", "zf_CopZ"}:
        return CLASSES[1]
    if "E1-E2_ATPase" in d and "HMA" in d:
        return CLASSES[2]
    if "HMA" in d:
        return CLASSES[3]
    if "Cation_efflux" in d:
        return CLASSES[4]
    if d & {"ArsB", "ArsD"}:
        return CLASSES[5]
    if "Chromate_transp" in d:
        return CLASSES[6]
    return ""


def sh(cmd):
    subprocess.run(cmd, shell=True, check=True)


def habitat(h):
    return next(v for k, v in HAB if h.startswith(k))


def genes(faa):
    g = {}
    for l in open(faa):
        if l[0] == ">":
            f = l[1:].split(" # ")
            g[f[0]] = (int(f[1]), int(f[2]), "+" if f[3] == "1" else "-")
    return g


def domains(domtbl):
    d = collections.defaultdict(list)                       # protein -> [(env start, name)]
    for l in open(domtbl):
        if l[0] != "#":
            f = l.split()
            d[f[0]].append((int(f[19]), f[3]))
    return d


def fasta(fn):
    name, seq = None, []
    for l in open(fn):
        if l[0] == ">":
            if name:
                yield name, "".join(seq)
            name, seq = l[1:].split()[0], []
        else:
            seq.append(l.strip())
    if name:
        yield name, "".join(seq)


# 1-2. genes and metal domains
if not os.path.exists(f"{W}/metal.hmm"):
    sh(f"for n in {' '.join(METAL_PFAM)}; do hmmfetch {PFAM} $n; done > {W}/metal.hmm")
G = list(csv.DictReader(open(f"{REL}/genomes.tsv"), delimiter="\t"))
CPRG = [g for g in G if g["host_group"] == "CPR"]
if not os.path.exists(f"{W}/cpr_genomes.faa"):
    with open(f"{W}/cpr_genomes.fna", "w") as o:
        for g in CPRG:
            for n, s in fasta(g["genome_fasta"]):
                o.write(f">{g['genome_id']}|{n}\n{s}\n")
    sh(f"pyrodigal -p meta -j 8 -i {W}/cpr_genomes.fna -a {W}/cpr_genomes.faa -o /dev/null")
if not os.path.exists(f"{W}/all_indels.faa"):
    sh(f"pyrodigal -p meta -j 8 -i {REL}/complete_indels_ge500bp.fna -a {W}/all_indels.faa -o /dev/null")
for a in ("all_indels", "cpr_genomes"):
    if not os.path.exists(f"{W}/{a}_metal.domtbl"):
        sh(f"hmmsearch --cut_ga --cpu 8 --noali --domtblout {W}/{a}_metal.domtbl {W}/metal.hmm {W}/{a}.faa > /dev/null")

# 3. one row per record
R = list(csv.DictReader(open(f"{REL}/complete_indels_ge500bp.tsv"), delimiter="\t"))
seqlen = collections.Counter()
SEQ = {}
for n, s in fasta(f"{REL}/complete_indels_ge500bp.fna"):
    uid = n.rsplit("|", 1)[0] if n.endswith(("|removed", "|inserted")) else n
    seqlen[uid] += len(s)
    SEQ[n] = s
PG = genes(f"{W}/all_indels.faa")
PD = domains(f"{W}/all_indels_metal.domtbl")
nprot = collections.Counter()
mg = collections.defaultdict(list)
for p in PG:
    sid = p.rsplit("_", 1)[0]
    uid = sid.rsplit("|", 1)[0] if sid.endswith(("|removed", "|inserted")) else sid
    nprot[uid] += 1
    c = metal_class({n for _, n in PD.get(p, [])})
    if c:
        mg[uid].append((c, p))
short = [c.split(" (")[0] for c in CLASSES]
with open(f"{FIG}/metal_indels_source_data.csv", "w", newline="") as o:
    w = csv.writer(o)
    w.writerow(["record_uid", "dataset", "habitat", "habitat_group", "sample", "genome_id", "host_group", "tax_phylum", "tax_class", "tax_genus", "type", "start", "end", "event_bp",
                "filter", "support", "af", "sequence_bp", "n_proteins", "n_metal_genes"] + [f"n_{s}" for s in short] + ["metal_genes"])
    for r in R:
        u = r["record_uid"]
        cc = collections.Counter(c for c, _ in mg[u])
        w.writerow([u, r["dataset"], r["habitat"], habitat(r["habitat"]), r["sample"], r["genome_id"], r["host_group"], r["tax_phylum"], r["tax_class"], r["tax_genus"], r["type"],
                    r["start"], r["end"], r["event_bp"], r["filter"], r["support"], r["af"], seqlen[u], nprot[u], len(mg[u])] + [cc[c] for c in CLASSES] +
                   ["; ".join(f"{p.rsplit('|', 1)[-1] if '|removed_' in p or '|inserted_' in p else p.rsplit('_', 1)[-1]}:{c.split(' (')[0]}" for c, p in mg[u])])

# CPR genome background
GG = genes(f"{W}/cpr_genomes.faa")
GD = domains(f"{W}/cpr_genomes_metal.domtbl")
gc = collections.defaultdict(collections.Counter)
for p in GG:
    c = metal_class({n for _, n in GD.get(p, [])})
    if c:
        gc[p.split("|")[0]][c] += 1
with open(f"{FIG}/metal_indels_cpr_genomes.csv", "w", newline="") as o:
    w = csv.writer(o)
    w.writerow(["genome_id", "habitat", "habitat_group", "tax_class", "tax_order", "genome_length", "n_metal_genes"] + [f"n_{s}" for s in short])
    for g in CPRG:
        w.writerow([g["genome_id"], g["habitat"], habitat(g["habitat"]), g["tax_class"], g["tax_order"], g["genome_length"], sum(gc[g["genome_id"]].values())] +
                   [gc[g["genome_id"]][c] for c in CLASSES])

# 4. gene maps of the CPR records with a metal gene (<= 60 kb), identical elements once, + the Cu-ICE
rec = {r["record_uid"]: r for r in R}
cand = [u for u in mg if rec[u]["host_group"] == "CPR" and seqlen[u] <= 60000 and mg[u]]
key = collections.defaultdict(list)                         # the same element of one organism in susan / susan2: same genus, same length (1 %), same metal genes
for u in sorted(cand, key=lambda u: -int(rec[u]["support"] or 0)):
    k = next((k for k in key if k[0] == rec[u]["tax_genus"] and k[2] == tuple(sorted(c for c, _ in mg[u])) and abs(k[1] - seqlen[u]) <= 0.01 * k[1]), None)
    key[k or (rec[u]["tax_genus"], seqlen[u], tuple(sorted(c for c, _ in mg[u])))].append(u)
drawn = {v[0]: v for v in key.values()}
with open(f"{W}/maps.fna", "w") as o:
    for n, s in SEQ.items():
        uid = n.rsplit("|", 1)[0] if n.endswith(("|removed", "|inserted")) else n
        if uid in drawn:
            o.write(f">{n}\n{s}\n")
    for n, s in fasta(CAT_FNA):
        if n.startswith("CPRE0008"):
            o.write(f">CPRE0008\n{s}\n")
sh(f"pyrodigal -p meta -j 8 -i {W}/maps.fna -a {W}/maps.faa -o /dev/null")
sh(f"hmmsearch --cut_ga --cpu 8 --noali --domtblout {W}/maps_pfam36.domtbl {PFAM} {W}/maps.faa > /dev/null")
MG = genes(f"{W}/maps.faa")
MD = domains(f"{W}/maps_pfam36.domtbl")
LSR = re.compile(r"\bRecombinase\b|Zn_ribbon_recom")


def category(d):
    c = metal_class(d)
    if c:
        return c
    if d & {"MerR", "MerR_1", "MerR-DNA-bind", "HTH_5", "HTH_20", "HTH_17"}:
        return "MerR / ArsR-type regulator"
    if "Resolvase" in d and any(LSR.search(x) for x in d):
        return "large serine recombinase (LSR)"
    if d & {"Resolvase", "Phage_integrase"} or any(x.startswith(("DDE_", "Y1_Tnp", "rve", "Transposase", "HTH_Tnp", "DEDD_Tnp", "OrfB_")) for x in d):
        return "other recombinase / transposase"
    if d & {"T4SS-DNA_transf", "TraG-D_C", "TrwB_AAD_bind", "CagE_TrbE_VirB", "AAA_10", "TrbC", "TrbL", "Replic_Relax", "VirB3", "VirB8"}:
        return "conjugation (T4SS / T4CP)"
    return "other gene (Pfam domain)" if d else "gene without Pfam domain"


with open(f"{FIG}/metal_indels_genes.csv", "w", newline="") as o:
    w = csv.writer(o)
    w.writerow(["track", "record_uid", "side", "habitat_group", "sample", "genome_id", "tax_class", "tax_order", "tax_genus", "type", "event_bp", "af", "support", "filter",
                "n_identical_records", "identical_records", "sequence_bp", "gene", "start", "end", "strand", "pfam", "category"])
    for p, (s, e, st) in MG.items():
        sid = p.rsplit("_", 1)[0]
        uid = sid.rsplit("|", 1)[0] if sid.endswith(("|removed", "|inserted")) else sid
        side = sid.rsplit("|", 1)[1] if sid.endswith(("|removed", "|inserted")) else ""
        dl = [n for _, n in sorted(MD.get(p, []))]
        dom = list(dict.fromkeys(dl))
        if uid == "CPRE0008":
            meta = ["rice field", "RES (23 samples)", "Sacchari_1/2/3/4/8", "Saccharimonadia", "Saccharimonadales", "", "REP", len(next(s_ for n, s_ in fasta(f"{W}/maps.fna") if n == "CPRE0008")),
                    "", "", "PASS", 47, "catalogue element CPRE0008 (curated Cu-ICE), 47 records"]
            slen = meta[7]
        else:
            r = rec[uid]
            meta = [habitat(r["habitat"]), r["sample"], r["genome_id"], r["tax_class"], r["tax_order"], r["tax_genus"], r["type"], r["event_bp"], r["af"], r["support"], r["filter"],
                    len(drawn[uid]), ";".join(drawn[uid])]
            slen = len(SEQ[sid])
        w.writerow([sid, uid, side] + meta + [slen, p, s, e, st, ";".join(dom), category(set(dom))])
print("records", len(R), "with >= 1 metal gene", sum(1 for u in mg if mg[u]), "| CPR records drawn", len(drawn), "(+ CPRE0008) of", len(cand), "CPR records <= 60 kb with a metal gene")
print("written:", f"{FIG}/metal_indels_source_data.csv", f"{FIG}/metal_indels_genes.csv", f"{FIG}/metal_indels_cpr_genomes.csv")
