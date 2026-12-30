#!/usr/bin/env python
"""Source data of the figure "functions carried by the complete InDels" (functions x habitat / host phylum / element class).

Input (all existing results, nothing recomputed except PADLOC):
  release/complete_indels_2026-11-11 (table + sequences); records used: FILTER PASS, host not a virus (the phage dataset has no
  host phylum).
  release/ie_sites_2026-11-11/records.tsv: the sequence cluster of every record side >= 1 kb = the dereplicated ELEMENT (the same
  element found in several samples or genomes is one observation); a side without a cluster is its own element.
  proteins of every InDel sequence (pyrodigal -p meta; bench/metal_indel_data.py: <metal fig dir>/work/all_indels.faa).
  KOfam hits of those proteins (bench/metabolism_indel_data.py: kofam_hits.tsv, adaptive thresholds; best-scoring KO per protein)
  and the KEGG hierarchy ko00001.keg.
  metal classes (Pfam 36 rule metal_class of bench/metal_indel_data.py, read from metal_indels_source_data.csv).

Step (skipped when its output exists in <fig dir>/work): sequences renamed c00001.. (PADLOC needs plain contig names), pyrodigal
-p meta (faa + gff; the gene numbering is asserted equal to all_indels.faa), padloc v2.0.0 on ALL records (the CPR subset was run
before by bench/cpr_defense_slide_data.py).

Category of a gene, first match wins:
  Antiviral defence   gene of a PADLOC system. Not shown as rows (kept in the table, shown = 0): DMS_other (lone DNA
                      methyltransferases, not a system) and PDC-* (unvalidated candidates).
  Metal resistance    metal_class (Hg, Cu, P1B ATPase, HMA chaperone, CDF, As, Cr).
  Nitrogen / Sulfur metabolism   KO in map 00910 / 00920.
  Carbon metabolism   KO in 00680 methane, 00720 / 00710 carbon fixation, or B 09101 Carbohydrate metabolism.
  Transport           KO in BRITE 02000 Transporters or B 09131 Membrane transport.
  Signalling          KO in 02020 / BRITE 02022 Two-component system, BRITE 01001 Protein kinases, 02030 Bacterial chemotaxis or
                      02024 Quorum sensing (B 09132 as a whole is not used: its eukaryotic maps pull in flagellin, CopA ...).
  Genome maintenance and expression   KO in A 09120 Genetic Information Processing, BRITE 03400 DNA repair and recombination or
                      03000 Transcription factors.
A KO of BRITE 02048 Prokaryotic defense system gets no KEGG category (lone cas genes and toxin-antitoxin genes are not a defence
system by PADLOC's rule and are not genome maintenance). Excluded before the KEGG rules: the mobility genes of the element itself (KO definition matching MOBILE) and the DNA
methyltransferases that KEGG files in metabolic maps (NOT_METAB, the list of bench/metabolism_indel_data.py).

Output in <fig dir>:
  indel_function_matrix_source_data.csv   one row per gene with a category
  indel_function_matrix_records.csv       one row per record side used (the denominators: element, habitat, phylum, class)
usage: python bench/indel_function_matrix_data.py <fig dir> [threads]     (env finddel; padloc on PATH)
"""
import collections
import csv
import os
import re
import subprocess
import sys

FIG = sys.argv[1]
CPU = int(sys.argv[2]) if len(sys.argv) > 2 else 8
W = f"{FIG}/work"
os.makedirs(W, exist_ok=True)
ROOT = "/groups/banfield/projects/multienv/findel"
REL = f"{ROOT}/release/complete_indels_2026-11-11"
IE = f"{ROOT}/release/ie_sites_2026-11-11/records.tsv"
FAA = f"{ROOT}/bench/figures/metal_indels/work/all_indels.faa"
METAL = f"{ROOT}/bench/figures/metal_indels/metal_indels_source_data.csv"
KO_DIR = f"{ROOT}/release/metabolism_indels_2026-11-12/work"
KO_LIST = "/shared/db/kegg/kofam/latest/metadata/ko_list"
csv.field_size_limit(10 ** 9)

NOT_METAB = {"K00558", "K17398", "K17399", "K00571", "K07319", "K00590", "K06223", "K13581"}
MOBILE = re.compile(r"transposase|integrase|recombinase|resolvase|invertase|excisionase|relaxase|conjuga|phage|terminase|capsid|portal protein|type IV secretion|VirB|VirD|Tra[A-Z] ", re.I)
HAB = [("mine", "mine"), ("soil", "soil"), ("rice field", "rice field"), ("cow", "cow rumen"), ("human gut", "human gut"), ("mouse", "mouse gut"), ("ocean", "ocean"),
       ("sugarcane", "sugarcane"), ("mock", "isolates / mock"), ("pure culture", "isolates / mock")]
ECLASS = {"IS_transposon": "IS / transposon", "integrative_element": "integrative element", "prophage": "prophage", "phage_satellite": "phage satellite",
          "ICE_conjugative": "ICE", "plasmid": "plasmid", "defense_island": "defense island", "other_accessory": "no mobility gene", "unclassified": "no mobility gene",
          "": "not annotated"}
METAL_LABEL = {"Hg": "Mercury resistance (MerA / MerT / MerC / MerB / MerE)", "Cu": "Copper resistance (multicopper oxidase, CopB / C / D, CusF, CopZ)",
               "heavy-metal P1B-type ATPase": "Heavy-metal P1B-type ATPase", "HMA metallochaperone": "HMA metallochaperone",
               "cation diffusion facilitator": "Cation diffusion facilitator (Zn / Co / Cd)", "As": "Arsenic resistance (ArsB / ArsD)", "Cr": "Chromate transporter ChrA"}


def sh(c):
    subprocess.run(c, shell=True, check=True)


def habitat(h):
    return next(v for k, v in HAB if h.startswith(k))


def split_seq(seq):
    """sequence id -> (record_uid, side)."""
    return (seq.rsplit("|", 1)[0], seq.rsplit("|", 1)[1]) if seq.endswith(("|removed", "|inserted")) else (seq, "")


def defence_label(system):
    """Row label of a PADLOC system name; '' = not shown as a row."""
    if system == "DMS_other" or system.startswith("PDC-"):
        return ""
    m = re.match(r"RM_type_(\w+)", system)
    if m:
        return f"Restriction-modification type {m.group(1)}"
    if system.startswith("cbass"):
        return "CBASS"
    if system.startswith("cas_") or system.startswith("CRISPR"):
        return "CRISPR-Cas"
    if system.startswith("AVAST"):
        return "AVAST"
    if system.startswith("septu"):
        return "Septu"
    if system.startswith("retron"):
        return "Retron"
    if system.startswith("druantia"):
        return "Druantia"
    if system.startswith("Abi"):
        return f"Abortive infection {system}"
    return {"gabija": "Gabija", "VSPR": "Vsr very-short-patch repair endonuclease", "wadjet": "Wadjet", "zorya": "Zorya", "thoeris": "Thoeris", "hachiman": "Hachiman",
            "lamassu": "Lamassu", "kiwa": "Kiwa", "shedu": "Shedu", "dnd": "Dnd", "DISARM": "DISARM", "BREX": "BREX"}.get(system, system.replace("_", " "))


def read_keg():
    """ko -> [(A, B, C)] for every placement in ko00001 (codes kept in front of the names)."""
    place = collections.defaultdict(list)
    a = b = c = ""
    for l in open(f"{KO_DIR}/ko/ko00001.keg"):
        if l.startswith("A"):
            a = l[1:].strip()
        elif l.startswith("B  "):
            b = l[3:].strip()
        elif l.startswith("C    "):
            c = l[5:].strip()
        elif l.startswith("D      "):
            place[l.split()[1]].append((a, b, c))
    return place


def kegg_category(pl):
    b = {x[1][:5] for x in pl}
    c = {x[2][:5] for x in pl}
    a = {x[0][:5] for x in pl}
    if "02048" in c:                                         # BRITE Prokaryotic defense system (lone cas genes, toxin-antitoxin): defence is PADLOC's call only
        return ""
    if "00910" in c:
        return "Nitrogen metabolism"
    if "00920" in c:
        return "Sulfur metabolism"
    if c & {"00680", "00720", "00710"} or "09101" in b:
        return "Carbon metabolism"
    if "02000" in c or "09131" in b:
        return "Transport"
    if c & {"02020", "02022", "01001", "02030", "02024"}:
        return "Signalling"
    if "09120" in a or c & {"03400", "03000"}:
        return "Genome maintenance and expression"
    return ""


# records used and their elements
R = {r["record_uid"]: r for r in csv.DictReader(open(f"{REL}/complete_indels_ge500bp.tsv"), delimiter="\t")}
USED = {u: r for u, r in R.items() if r["filter"] == "PASS" and r["host_group"] != "virus"}
IEREC = {(r["record_uid"], r["side"]): r for r in csv.DictReader(open(IE), delimiter="\t")}

# proteins (id -> start, end, strand) per sequence
PROT = {}
NP = collections.Counter()
for l in open(FAA):
    if l[0] == ">":
        f = l[1:].split(" # ")
        PROT[f[0]] = (int(f[1]), int(f[2]), "+" if f[3].strip() == "1" else "-")
        NP[f[0].rsplit("_", 1)[0]] += 1

# PADLOC on all sequences
if not os.path.exists(f"{W}/padloc_out/all_padloc.csv"):
    n = 0
    with open(f"{W}/all.fna", "w") as o, open(f"{W}/idmap.tsv", "w") as m:
        for l in open(f"{REL}/complete_indels_ge500bp.fna"):
            if l[0] == ">":
                n += 1
                m.write(f"c{n:05d}\t{l[1:].split()[0]}\n")
                o.write(f">c{n:05d}\n")
            else:
                o.write(l)
    sh(f"pyrodigal -p meta -j {CPU} -i {W}/all.fna -a {W}/all.faa -f gff -o {W}/all.gff")
    os.makedirs(f"{W}/padloc_out", exist_ok=True)
    sh(f"padloc --faa {W}/all.faa --gff {W}/all.gff --outdir {W}/padloc_out --cpu {CPU}")
IDM = dict(l.split() for l in open(f"{W}/idmap.tsv"))
n = 0
for l in open(f"{W}/all.faa"):                              # the renamed gene set is the gene set of all_indels.faa
    if l[0] == ">":
        f = l[1:].split(" # ")
        c, i = f[0].rsplit("_", 1)
        assert PROT[f"{IDM[c]}_{i}"][:2] == (int(f[1]), int(f[2])), f[0]
        n += 1
assert n == len(PROT), (n, len(PROT))

rows = {}                                                   # protein -> row (first category wins)


def add(p, source, acc, function, category, shown=1):
    if p in rows:
        return
    seq = p.rsplit("_", 1)[0]
    uid, side = split_seq(seq)
    if uid not in USED:
        return
    rows[p] = dict(protein=p, record_uid=uid, side=side, source=source, accession=acc, function=function, category=category, shown=shown)


for p in csv.DictReader(open(f"{W}/padloc_out/all_padloc.csv")):
    c, i = p["target.name"].rsplit("_", 1)
    lab = defence_label(p["system"])
    add(f"{IDM[c]}_{i}", "PADLOC", p["system"], lab or p["system"], "Antiviral defence", int(bool(lab)))
for r in csv.DictReader(open(METAL)):
    for x in filter(None, r["metal_genes"].split("; ")):
        g, cl = x.split(":", 1)
        p = f"{r['record_uid']}|{g}" if g.startswith(("removed_", "inserted_")) else f"{r['record_uid']}_{g}"
        assert p in PROT, p
        add(p, "Pfam 36", cl, METAL_LABEL[cl], "Metal resistance")
DEF = {r["knum"]: re.sub(r"\s*\[EC:[^\]]*\]", "", r["definition"]) for r in csv.DictReader(open(KO_LIST), delimiter="\t")}
PLACE = read_keg()
best = {}
for r in csv.DictReader(open(f"{KO_DIR}/kofam_hits.tsv"), delimiter="\t"):
    s = float(r["score"])
    if r["protein"] not in best or s > best[r["protein"]][1]:
        best[r["protein"]] = (r["ko"], s)
nmob = 0
for p, (ko, s) in best.items():
    if MOBILE.search(DEF[ko]):
        nmob += 1
        continue
    if ko in NOT_METAB:
        continue
    cat = kegg_category(PLACE.get(ko, []))
    if cat:
        add(p, "KOfam", ko, DEF[ko], cat)


def meta(uid, side):
    r = USED[uid]
    ie = IEREC.get((uid, side or ("removed" if r["type"] == "DEL" else "inserted")))
    ph = r["tax_phylum"].replace("Patescibacteria", "Patescibacteriota") if r["tax_phylum"] == "Patescibacteria" else r["tax_phylum"]
    return dict(element=ie["cluster"] if ie and ie["cluster"] else f"{uid}|{side}" if side else uid, dataset=r["dataset"], habitat=r["habitat"],
                habitat_group=habitat(r["habitat"]), sample=r["sample"], genome_id=r["genome_id"], host_group=r["host_group"], tax_phylum=ph, tax_class=r["tax_class"],
                tax_genus=r["tax_genus"], type=r["type"], event_bp=r["event_bp"], support=r["support"], af=r["af"], sv_class=r["sv_class"],
                element_class=ECLASS[r["sv_class"]], class_in_element=ie["class_in_element"] if ie else "", carrier=ie["carrier"] if ie else "")


GC = ["record_uid", "side", "element", "protein", "start", "end", "strand", "source", "accession", "function", "category", "shown", "dataset", "habitat", "habitat_group", "sample",
      "genome_id", "host_group", "tax_phylum", "tax_class", "tax_genus", "type", "event_bp", "support", "af", "sv_class", "element_class", "class_in_element", "carrier"]
with open(f"{FIG}/indel_function_matrix_source_data.csv", "w", newline="") as o:
    w = csv.DictWriter(o, GC)
    w.writeheader()
    for p in PROT:
        if p in rows:
            g = rows[p]
            w.writerow({**g, **meta(g["record_uid"], g["side"]), "start": PROT[p][0], "end": PROT[p][1], "strand": PROT[p][2]})
RC = ["record_uid", "side", "element", "n_proteins", "n_function_genes", "dataset", "habitat", "habitat_group", "sample", "genome_id", "host_group", "tax_phylum", "tax_class",
      "tax_genus", "type", "event_bp", "support", "af", "sv_class", "element_class", "class_in_element", "carrier"]
nf = collections.Counter((g["record_uid"], g["side"]) for g in rows.values())
nside = 0
with open(f"{FIG}/indel_function_matrix_records.csv", "w", newline="") as o:
    w = csv.DictWriter(o, RC)
    w.writeheader()
    for uid, r in USED.items():
        for side in (["removed", "inserted"] if r["type"] == "REP" else [""]):
            seq = f"{uid}|{side}" if side else uid
            if side and seq not in NP and (uid, side) not in IEREC:      # a REP side without sequence / genes
                continue
            w.writerow({"record_uid": uid, "side": side, "n_proteins": NP[seq], "n_function_genes": nf[(uid, side)], **meta(uid, side)})
            nside += 1
cc = collections.Counter(g["category"] for g in rows.values())
print(f"records used {len(USED)} of {len(R)} (PASS, host not a virus), sides written {nside}; proteins {len(PROT)}, with a KO {len(best)} (mobility KOs skipped {nmob})")
print("genes with a category:", len(rows), dict(cc))
print("written:", f"{FIG}/indel_function_matrix_source_data.csv", f"{FIG}/indel_function_matrix_records.csv")
