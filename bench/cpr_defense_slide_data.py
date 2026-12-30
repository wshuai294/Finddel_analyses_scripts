#!/usr/bin/env python
"""Source data of the slide "defense systems on CPR InDels" (shuai 2026-11-12).

Input: the CPR records (host_group CPR, 1,595) of release/complete_indels_2026-11-11 and their sequences (REP = both sides).
Steps (skipped when the output exists in <fig dir>/work):
  1. sequences renamed c00001.. (PADLOC needs plain contig names; work/idmap.tsv), pyrodigal -p meta (faa + gff).
  2. padloc v2.0.0 --faa --gff (defence systems; PDC-* = unvalidated "phage defence candidate" systems of PADLOC).
  3. full Pfam 36 (--cut_ga) on the proteins of the records drawn (REPS below), for the mobility genes and the labels.
REPS = the representative records, chosen by hand from the PADLOC table: one per system family, PASS, the best supported record of
the family, hosts of several classes; the reason is the third field.

Output in <fig dir>: cpr_defense_slide_source_data.csv (one row per CPR record), cpr_defense_slide_systems.csv (one row per gene of
a PADLOC system), cpr_defense_slide_genes.csv (every gene of the drawn records).
usage: python bench/cpr_defense_slide_data.py <fig dir>      (env finddel; padloc ~5 min, 8 threads)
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
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
REPS = [("susan2_619_C|findel_INS_29_a1", "restriction-modification type II", "the most common system (REase + MTase alone on a small insertion), 55 reads"),
        ("susan2_1654_C|findel_INS_217_a2", "restriction-modification type I", "complete type I (R, M, S) on an LSR element"),
        ("susan2_619_C|findel_INS_36_a2", "CBASS type II + Vsr / MTase", "CBASS with the E2 gene, 14 reads"),
        ("susan2_1654_C|findel_INS_143_a1", "CBASS type I", "CBASS type I on a 16 kb insertion, 24 reads"),
        ("susan2_363_C|findel_INS_1", "Gabija", "GajA + GajB on an LSR element; the same element at two sites of two genomes"),
        ("susan2_1654_C|findel_INS_216_a1", "AVAST type II (Avs2)", "the only AVAST"),
        ("susan_3589_C|findel_REP_42", "AbiE in place of SoFic", "one defence gene replaced by another system, 30 reads"),
        ("susan_3706_C|findel_INS_112", "R-M + Vsr on a conjugative element", "defence cargo of an ICE-like element"),
        ("soil_1_5764_C|findel_REP_1", "PD-Lambda-5 + R-M type II, soil", "the soil example")]


def group(system):
    """Colour group of a PADLOC system name."""
    if system.startswith("RM_"):
        return "restriction-modification"
    if system in ("DMS_other", "VSPR"):
        return "other DNA-modification genes (DMS, Vsr)"
    if system.startswith("cbass"):
        return "CBASS"
    if system.startswith("PDC-"):
        return "PDC candidate (unvalidated)"
    return {"gabija": "Gabija", "AVAST_type_II": "AVAST", "AbiE": "AbiE", "SoFic": "SoFic", "PD-Lambda-5": "PD-Lambda-5"}.get(system, "other system")


def sh(c):
    subprocess.run(c, shell=True, check=True)


rec = [r for r in csv.DictReader(open(f"{REL}/complete_indels_ge500bp.tsv"), delimiter="\t") if r["host_group"] == "CPR"]
byuid = {r["record_uid"]: r for r in rec}
if not os.path.exists(f"{W}/cpr.faa"):
    n = 0
    keep = False
    with open(f"{W}/cpr.fna", "w") as o, open(f"{W}/idmap.tsv", "w") as m:
        for l in open(f"{REL}/complete_indels_ge500bp.fna"):
            if l[0] == ">":
                h = l[1:].split()[0]
                keep = (h.rsplit("|", 1)[0] if h.endswith(("|removed", "|inserted")) else h) in byuid
                if keep:
                    n += 1
                    m.write(f"c{n:05d}\t{h}\n")
                    o.write(f">c{n:05d}\n")
            elif keep:
                o.write(l)
    sh(f"pyrodigal -p meta -j 8 -i {W}/cpr.fna -a {W}/cpr.faa -f gff -o {W}/cpr.gff")
if not os.path.exists(f"{W}/padloc_out/cpr_padloc.csv"):
    os.makedirs(f"{W}/padloc_out", exist_ok=True)
    sh(f"padloc --faa {W}/cpr.faa --gff {W}/cpr.gff --outdir {W}/padloc_out --cpu 8")
idm = dict(l.split() for l in open(f"{W}/idmap.tsv"))
rid = {v: k for k, v in idm.items()}


def uid_side(seq):
    return (seq.rsplit("|", 1)[0], seq.rsplit("|", 1)[1]) if seq.endswith(("|removed", "|inserted")) else (seq, "")


PAD = list(csv.DictReader(open(f"{W}/padloc_out/cpr_padloc.csv")))
sysrec = collections.defaultdict(set)                       # record -> {(system, side)}
with open(f"{FIG}/cpr_defense_slide_systems.csv", "w", newline="") as o:
    w = csv.writer(o)
    w.writerow(["record_uid", "side", "system_number", "system", "system_group", "protein", "protein_name", "start", "end", "strand", "evalue", "hmm_coverage"])
    for p in PAD:
        u, side = uid_side(idm[p["seqid"]])
        sysrec[u].add((p["system"], side))
        w.writerow([u, side, p["system.number"], p["system"], group(p["system"]), p["target.name"], p["protein.name"], p["start"], p["end"], p["strand"], p["full.seq.E.value"],
                    p["hmm.coverage"]])
with open(f"{FIG}/cpr_defense_slide_source_data.csv", "w", newline="") as o:
    w = csv.writer(o)
    w.writerow(["record_uid", "habitat", "sample", "genome_id", "tax_class", "tax_order", "tax_genus", "type", "event_bp", "af", "support", "filter", "sv_class", "n_systems", "systems",
                "system_groups", "drawn"])
    for r in rec:
        s = sorted({x for x, _ in sysrec[r["record_uid"]]})
        w.writerow([r["record_uid"], r["habitat"], r["sample"], r["genome_id"], r["tax_class"], r["tax_order"], r["tax_genus"], r["type"], r["event_bp"], r["af"], r["support"],
                    r["filter"], r["sv_class"], len(s), ";".join(s), ";".join(sorted({group(x) for x in s})), int(r["record_uid"] in [x[0] for x in REPS])])

# genes of the drawn records
drawn = {u: (title, why) for u, title, why in REPS}
seqs = [c for c, h in idm.items() if uid_side(h)[0] in drawn]
prot, name = {}, None
for l in open(f"{W}/cpr.faa"):
    if l[0] == ">":
        f = l[1:].split(" # ")
        name = f[0] if f[0].rsplit("_", 1)[0] in seqs else None
        if name:
            prot[name] = [int(f[1]), int(f[2]), "+" if f[3] == "1" else "-", ""]
    elif name:
        prot[name][3] += l.strip().rstrip("*")
with open(f"{W}/drawn.faa", "w") as o:
    for k, v in prot.items():
        o.write(f">{k}\n{v[3]}\n")
if not os.path.exists(f"{W}/drawn_pfam36.domtbl"):
    sh(f"hmmsearch --cut_ga --cpu 8 --noali --domtblout {W}/drawn_pfam36.domtbl {PFAM} {W}/drawn.faa > /dev/null")
dom = collections.defaultdict(list)
for l in open(f"{W}/drawn_pfam36.domtbl"):
    if l[0] != "#":
        f = l.split()
        dom[f[0]].append((int(f[19]), f[3]))
padg = {p["target.name"]: p for p in PAD}
slen = {}
name = None
for l in open(f"{W}/cpr.fna"):
    if l[0] == ">":
        name = l[1:].strip()
        slen[name] = 0
    else:
        slen[name] += len(l.strip())
LSR = re.compile(r"^Recombinase$|Zn_ribbon_recom")
with open(f"{FIG}/cpr_defense_slide_genes.csv", "w", newline="") as o:
    w = csv.writer(o)
    w.writerow(["order", "record_uid", "side", "title", "why_chosen", "genome_id", "habitat", "tax_class", "tax_order", "type", "event_bp", "af", "support", "filter", "sequence_bp",
                "gene", "start", "end", "strand", "pfam", "padloc_system", "padloc_protein", "category", "label"])
    for k, v in prot.items():
        c = k.rsplit("_", 1)[0]
        u, side = uid_side(idm[c])
        r = byuid[u]
        d = list(dict.fromkeys(n for _, n in sorted(dom.get(k, []))))
        ds = set(d)
        p = padg.get(k)
        if p:
            cat, lab = group(p["system"]), p["protein.name"].replace("_", " ")
        elif "Resolvase" in ds and any(LSR.search(x) for x in ds):
            cat, lab = "large serine recombinase (LSR)", "LSR"
        elif ds & {"Resolvase", "Phage_integrase"} or any(x.startswith(("DDE_", "Y1_Tnp", "rve", "Transposase", "HTH_Tnp", "DEDD_Tnp", "OrfB_")) for x in ds):
            cat, lab = "other recombinase / transposase", ("Tnp (Y1)" if "Y1_Tnp" in ds else "Int (Tyr)" if "Phage_integrase" in ds else "Res" if "Resolvase" in ds else "Tnp")
        elif ds & {"T4SS-DNA_transf", "TraG-D_C", "TrwB_AAD_bind", "CagE_TrbE_VirB", "AAA_10", "TrbC", "TrbL", "Replic_Relax", "VirB3", "VirB8"}:
            cat, lab = "conjugation (T4SS / T4CP)", "T4SS"
        else:
            cat, lab = ("other gene (Pfam domain)" if d else "gene without Pfam domain"), ""
        w.writerow([[x[0] for x in REPS].index(u) + 1, u, side, drawn[u][0], drawn[u][1], r["genome_id"], r["habitat"], r["tax_class"], r["tax_order"], r["type"], r["event_bp"], r["af"],
                    r["support"], r["filter"], slen[c], k, v[0], v[1], v[2], ";".join(d), p["system"] if p else "", p["protein.name"] if p else "", cat, lab])
nrec = sum(1 for r in rec if sysrec[r["record_uid"]])
print(f"CPR records {len(rec)}, with >= 1 PADLOC system {nrec}; systems {len({(p['seqid'], p['system.number']) for p in PAD})}; drawn records {len(REPS)}")
print("written:", f"{FIG}/cpr_defense_slide_source_data.csv", "_systems.csv", "_genes.csv")
