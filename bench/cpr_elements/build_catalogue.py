#!/usr/bin/env python
"""Step 1 of the CPR InDel element catalogue (2026-11-09).

Collects every Finddel record on a CPR genome from three sources
  batch       RUN/CPR/<genome>/<genome>.findel.vcf   (64 CPR genomes, batch run 2026-11-05_a2a5675)
  curated_xs  curated_cpr/runs/2026-11-06_50c1fe7_xs (6 curated Saccharibacteria genomes x 30 RES samples)
  curated_ms1 curated_cpr/runs/2026-11-07_ms1        (min support 1, genome x its source sample)
reads the element sequence from the VCF (INS: ALT, DEL: REF, REP: both) or, for symbolic records, from the reference
FASTA, joins the existing labels (no re-annotation) and writes, into OUT:
  work/records_all.tsv      every VCF record with its keys, sequences lengths, exclusion reasons and joined labels
  work/seq_primary.fna      one sequence per catalogue record (the longer side of a REP), the clustering input
  work/seq_all.fna          every sequence of the catalogue records (REP: both sides, suffix |removed / |inserted)
  excluded.tsv              records that are not in the catalogue, with the reason
Coordinates are Finddel's own (1-based closed; INS POS = base before; the VCF POS / END are kept as they are).
usage: python build_catalogue.py <out dir>      (env finddel; reads only)
"""
import csv
import glob
import os
import re
import sys
from collections import Counter, defaultdict

import pysam

sys.path.insert(0, "/home/shuaiw/Finddel/bench")
from summarize_batch import is_complete  # noqa: E402  (the repo's own definition of "complete")
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf, vcf_globs

F = "/groups/banfield/projects/multienv/findel"
RUN = f"{F}/batch/runs/2026-11-05_a2a5675"
CUR = f"{F}/curated_cpr/summary/2026-11-06_50c1fe7"
MS1 = f"{F}/curated_cpr/summary/2026-11-07_ms1"
SAT = f"{F}/satellites/2026-11-09"
OUT = sys.argv[1]
MIN_BP = 1000
LOOT_GA = 46.4

# CPR records >= 300 kb judged FALSE by the read-level audit (audit_giant/REPORT.md); the INV / TRA ones of that report
# are credible rearrangements, not InDels, and are excluded as INV / BND-type anyway.
AUDITED_FALSE = {("susan_1230_C", i) for i in ("findel_REP_8", "findel_DEL_66", "findel_REP_111", "findel_INS_248")} | \
    {("susan2_1654_C", i) for i in ("findel_DEL_8", "findel_DEL_9", "findel_REP_49")} | \
    {("susan_2678_C", "findel_REP_54")}


def tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def info(field, key):
    m = re.search(rf"(?:^|;){key}=([^;]+)", field)
    return m.group(1) if m else ""


def flag(field, key):
    return bool(re.search(rf"(?:^|;){key}(?:;|$)", field))


def read_vcf(path):
    out = []
    for line in open(path):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        out.append(f)
    return out


def sequences(f, fasta):
    """(removed, inserted, note) from a VCF line. Pad base stripped. None = no sequence available."""
    chrom, pos, typ = f[0], int(f[1]), info(f[7], "SVTYPE")
    ref, alt = f[3], f[4]
    end = int(info(f[7], "END") or pos)
    removed = inserted = None
    note = ""
    sym = alt.startswith("<") or alt in (".", "*")
    if typ == "INS":
        if not sym and len(alt) > 1:
            inserted = alt[1:] if alt[0] == ref[0] else alt
            if alt[0] != ref[0]:
                note = "alt_pad_mismatch"
        elif sym and fasta is not None and flag(f[7], "ALT_FROM_REFERENCE") and info(f[7], "SOURCE"):
            # dispersed duplication longer than a read: the inserted sequence is the reference SOURCE segment (1-based closed)
            m = re.match(r"(.+):(\d+)-(\d+):([+-])$", info(f[7], "SOURCE").split(",")[0])
            if m and m.group(1) in fasta.references:
                seg = fasta.fetch(m.group(1), int(m.group(2)) - 1, int(m.group(3))).upper()
                if m.group(4) == "-":
                    seg = seg[::-1].translate(str.maketrans("ACGTacgtN", "TGCAtgcaN"))
                inserted = seg
                note = "inserted_from_SOURCE_reference_segment"
    elif typ == "DEL":
        if len(ref) > 1:
            removed = ref[1:]
        elif fasta is not None and end > pos:
            removed = fasta.fetch(chrom, pos, end).upper()   # 0-based pos = 1-based POS + 1 .. END
            note = "removed_from_reference"
    elif typ == "REP":
        if len(ref) > 1:
            removed = ref[1:]
        elif fasta is not None and end > pos:
            removed = fasta.fetch(chrom, pos, end).upper()
            note = "removed_from_reference"
        if not sym and len(alt) > 1:
            inserted = alt[1:] if alt[0] == ref[0] else alt
    return removed, inserted, note


def split_tax(cls):
    d = {}
    for p in (cls or "").split(";"):
        if len(p) > 3 and p[1:3] == "__":
            d[p[0]] = p[3:]
    return d


def main():
    os.makedirs(f"{OUT}/work", exist_ok=True)
    recs = []

    # ------------------------------------------------------------------ batch
    man = {r["genome_id"]: r for r in tsv(f"{F}/batch/CPR/manifest.tsv")}
    summ = {(r["genome_id"], r["id"]): r for r in tsv(f"{RUN}/summary_events.tsv") if r["category"] == "CPR"}
    long_ann = {(r["genome_id"], r["id"]) for r in tsv(f"{RUN}/CPR_long_indels_annotated.tsv")}
    ie = {(r["genome_id"], r["id"]) for r in tsv(f"{RUN}/CPR_integrative_elements.tsv")}
    iec = {}
    for r in tsv(f"{RUN}/CPR_IE_protein_clusters/elements.tsv"):
        iec[(r["genome"], r["record"])] = r
    # LOOT: sv set = hit inside the record's sequence; genome set = genomic hit whose span lists the record
    loot_in, loot_gen = {}, {}
    for r in tsv(f"{CUR}/loot/batch_loot_context.tsv"):
        if r["above_GA"] != "1":
            continue
        if r["set"] == "sv":          # hit inside the record's sequence: contig column = genome#record
            g, i = r["contig"].split("#")
            loot_in[(g, i)] = max(loot_in.get((g, i), 0), float(r["score"]))
        elif r["set"] == "genome" and r["findel_records"]:   # genomic hit overlapping the record: id:TYPE:pos-end:FILTER
            for x in r["findel_records"].split(";"):
                loot_gen[(r["genome"], x.split(":")[0])] = float(r["score"])
    sat = {}
    for r in tsv(f"{SAT}/calls.tsv"):
        sat[(r["set"], r["genome_id"], r["sv_id"])] = r

    for gid, m in man.items():
        vcf = find_vcf(f"{RUN}/CPR/{gid}/{gid}")
        fa = pysam.FastaFile(m["ref_fa"])
        tax = split_tax(m["classification"])
        env = "soil" if m["sample"].startswith("soil") else m["sample"]
        for f in read_vcf(vcf):
            i = f[2]
            s = summ.get((gid, i))
            removed, inserted, note = sequences(f, fa)
            typ = info(f[7], "SVTYPE")
            r = dict(source="batch", sample=m["sample"], environment=env, genome_id=gid, contig=f[0], id=i, type=typ,
                     pos=int(f[1]), end=int(info(f[7], "END") or f[1]), filter=f[6], support=info(f[7], "SUPPORT"),
                     af=info(f[7], "AF"), id_median=info(f[7], "ID_MEDIAN"), closure=info(f[7], "CLOSURE"),
                     cross_sample="", classification=m["classification"], phylum=tax.get("p", ""),
                     tax_class=tax.get("c", ""), tax_order=tax.get("o", ""), tax_family=tax.get("f", ""),
                     tax_genus=tax.get("g", ""), host_group="", removed=removed, inserted=inserted, seqnote=note,
                     lower_bound=int(flag(f[7], "LOWER_BOUND")))
            if s is None:
                r["summary_row"] = 0
                r["complete"] = int(is_complete(dict(type=typ, filter=f[6], size=abs(int(info(f[7], "SVLEN") or 0)))))
                r["event_bp"] = max(abs(int(info(f[7], "SVLEN") or 0)), int(info(f[7], "INSLEN") or 0))
            else:
                r["summary_row"] = 1
                r["complete"] = int(s["complete"] == "True")
                r["event_bp"] = int(s["event_bp"])
                for k in ("sv_class", "confidence", "mobility_edge", "mobility_edge_gene", "mobility_edge_dist", "n_t4ss",
                          "n_relaxase", "has_orit", "n_integrase", "n_transposase", "n_cds", "key_genes"):
                    r[k] = s[k]
            k = (gid, i)
            r["label_level"] = "record" if r.get("sv_class") else ""
            r["batch_EG"] = iec[k]["element_group"] if k in iec else ""
            r["batch_host_lineage"] = iec[k]["host_lineage"] if k in iec else ""
            r["curated_element"] = ""
            r["integration_site"] = ""
            ab = []
            if k in long_ann:
                ab.append("batch_long_indels_annotated")
            if k in ie:
                ab.append("batch_integrative_elements")
            if k in iec:
                ab.append("batch_IE_protein_clusters")
            r["loot"] = ("in_element:%.1f" % loot_in[k]) if k in loot_in else (
                ("genome_overlap:%.1f" % loot_gen[k]) if k in loot_gen else "")
            if r["loot"]:
                ab.append("loot")
            sr = sat.get(("CPR", gid, i))
            if sr:
                r["satellite_verdict"] = sr["call"] + ("/" + sr["family"] if sr["family"] else "")
                ab.append("satellite_screen")
            else:
                r["satellite_verdict"] = ""
            r["annotated_by"] = ab
            r["audited_false"] = int(k in AUDITED_FALSE)
            recs.append(r)

    # --------------------------------------------------------------- curated
    gen = {r["genome_id"]: r for r in tsv(f"{F}/curated_cpr/genomes.tsv")}
    fas = {g: pysam.FastaFile(r["fasta"]) for g, r in gen.items()}

    ann_xs = {r["sv_id"]: r for r in tsv(f"{CUR}/annot_all_xs/sv_annotation.tsv")}
    mem_xs = {r["record"]: r for r in tsv(f"{CUR}/annot_all_xs/members.tsv")}
    proj = {(r["genome"], r["sample"], r["id"]): r for r in tsv(f"{CUR}/site_homology/records_projected.tsv")}
    ann_ms1 = {r["sv_id"]: r for r in tsv(f"{MS1}/annot_all_own/sv_annotation.tsv")}
    loot_cur = {}
    for line in open(f"{CUR}/loot/ctx.tbl"):
        if line[0] == "#":
            continue
        f = line.split()
        if float(f[14]) >= LOOT_GA:
            loot_cur[f[0].split("|")[1]] = float(f[14])
    ev_xs = {(r["genome_id"], r["sample"], r["id"]): r for r in tsv(f"{CUR}/events_xs.tsv")}

    def add_curated(source, vcf_glob, evmap):
        for vcf in sorted(v for p in vcf_globs(vcf_glob) for v in glob.glob(p)):
            parts = vcf.split("/")
            gid, smp = parts[-3], parts[-2]
            short = smp.replace("_MG_PACBIO", "")
            for f in read_vcf(vcf):
                i = f[2]
                typ = info(f[7], "SVTYPE")
                removed, inserted, note = sequences(f, fas[gid])
                svlen = abs(int(info(f[7], "SVLEN") or 0))
                inslen = int(info(f[7], "INSLEN") or 0)
                e = evmap.get((gid, smp, i)) if evmap else None
                comp = int(is_complete(dict(type=typ, filter=f[6], size=svlen)))
                if e is not None:
                    comp_t = int(e["complete"] == "True")
                else:
                    comp_t = comp
                sv_id = f"{gid}_{short}_{i}"
                r = dict(source=source, sample=smp, environment="RES", genome_id=gid, contig=f[0], id=i, type=typ,
                         pos=int(f[1]), end=int(info(f[7], "END") or f[1]), filter=f[6], support=info(f[7], "SUPPORT"),
                         af=info(f[7], "AF"), id_median=info(f[7], "ID_MEDIAN"), closure=info(f[7], "CLOSURE"),
                         cross_sample=(e["cross_sample"] if e else ""), classification="", phylum="p__Patescibacteria_Saccharibacteria",
                         tax_class="", tax_order="", tax_family="", tax_genus="", host_group=gid,
                         removed=removed, inserted=inserted, seqnote=note, lower_bound=int(flag(f[7], "LOWER_BOUND")),
                         summary_row=int(e is not None), complete=comp_t, complete_vcf=comp,
                         event_bp=max(svlen, inslen), sv_id=sv_id)
                a = (ann_xs if source == "curated_xs" else ann_ms1).get(sv_id)
                r["label_level"] = "record" if a else ""
                for k in ("sv_class", "confidence", "mobility_edge", "mobility_edge_gene", "mobility_edge_dist", "n_t4ss",
                          "n_relaxase", "has_orit", "n_integrase", "n_transposase", "n_cds"):
                    r[k] = a[k] if a else ""
                r["key_genes"] = a["top_products"] if a else ""
                ab = []
                r["batch_EG"] = r["batch_host_lineage"] = ""
                r["curated_element"] = r["integration_site"] = ""
                if source == "curated_xs":
                    if sv_id in mem_xs:
                        r["curated_element"] = mem_xs[sv_id]["element"]
                        ab.append("curated_elements")
                    p = proj.get((gid, short, i))
                    if p:
                        r["integration_site"] = p["element_site"] or p["trna_at_site"] or ""
                        r["site_id"] = p["site"]
                elif a:
                    ab.append("curated_ms1_annotation")
                r["loot"] = ("in_element:%.1f" % loot_cur[sv_id]) if sv_id in loot_cur else ""
                if r["loot"]:
                    ab.append("loot")
                sr = sat.get(("curated_xs", gid, sv_id)) if source == "curated_xs" else None
                if sr:
                    r["satellite_verdict"] = sr["call"] + ("/" + sr["family"] if sr["family"] else "")
                    ab.append("satellite_screen")
                else:
                    r["satellite_verdict"] = ""
                r["annotated_by"] = ab
                r["audited_false"] = 0
                recs.append(r)

    add_curated("curated_xs", f"{F}/curated_cpr/runs/2026-11-06_50c1fe7_xs/*/*/*", ev_xs)
    add_curated("curated_ms1", f"{F}/curated_cpr/runs/2026-11-07_ms1/*/*/*", None)

    # ---------------------------------------------------------- membership
    keep = []
    for r in recs:
        why = []
        if r["audited_false"]:
            why.append("audited_false_giant")
        if r["type"] not in ("INS", "DEL", "REP"):
            why.append("type_" + r["type"])
        if not r["complete"]:
            why.append("incomplete_LOWER_BOUND" if r["lower_bound"] else "incomplete_other")
        if r["event_bp"] < MIN_BP:
            why.append("lt_1kb")
        r["exclude"] = ";".join(why)
        r["flag_ge100kb"] = int(r["event_bp"] >= 100000)
        # sequence lengths and the primary sequence
        rm, ins = r["removed"], r["inserted"]
        lr, li = len(rm) if rm else 0, len(ins) if ins else 0
        r["removed_len"], r["inserted_len"] = lr, li
        if r["type"] == "REP":
            r["rep_longer"] = "removed" if lr >= li else "inserted"
            prim = rm if lr >= li else ins
        else:
            r["rep_longer"] = ""
            prim = ins if r["type"] == "INS" else rm
        r["primary"] = prim
        r["seq_len"] = len(prim) if prim else 0
        r["no_sequence"] = int(not prim)
        r["annotated_by"] = ";".join(r["annotated_by"]) or "none"

    cols = ["source", "sample", "environment", "genome_id", "host_group", "contig", "id", "type", "pos", "end", "event_bp",
            "complete", "lower_bound", "filter", "support", "af", "id_median", "closure", "cross_sample", "classification",
            "phylum", "tax_class", "tax_order", "tax_family", "tax_genus", "removed_len", "inserted_len", "rep_longer",
            "seq_len", "no_sequence", "seqnote", "flag_ge100kb", "summary_row", "exclude", "label_level", "sv_class", "confidence",
            "mobility_edge", "mobility_edge_gene", "mobility_edge_dist", "n_t4ss", "n_relaxase", "has_orit",
            "n_integrase", "n_transposase", "n_cds", "key_genes", "batch_EG", "batch_host_lineage", "curated_element",
            "integration_site", "loot", "satellite_verdict", "annotated_by"]
    with open(f"{OUT}/work/records_all.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in recs:
            w.writerow([r.get(c, "") for c in cols])

    # fasta
    npri = nall = 0
    with open(f"{OUT}/work/seq_primary.fna", "w") as fp, open(f"{OUT}/work/seq_all.fna", "w") as fa_:
        for r in recs:
            if r["exclude"]:
                continue
            name = f"{r['source']}|{r['genome_id']}|{r['sample']}|{r['id']}"
            if r["primary"]:
                fp.write(f">{name}\n{r['primary']}\n")
                npri += 1
            if r["type"] == "REP":
                for lab, s in (("removed", r["removed"]), ("inserted", r["inserted"])):
                    if s:
                        fa_.write(f">{name}|{lab}\n{s}\n")
                        nall += 1
            elif r["primary"]:
                fa_.write(f">{name}\n{r['primary']}\n")
                nall += 1

    # excluded.tsv
    with open(f"{OUT}/excluded.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        ec = ["source", "sample", "genome_id", "contig", "id", "type", "pos", "end", "event_bp", "complete", "filter",
              "support", "af", "reason"]
        w.writerow(ec)
        for r in recs:
            if r["exclude"]:
                w.writerow([r.get(c, "") if c != "reason" else r["exclude"] for c in ec])

    c = Counter((r["source"], bool(r["exclude"])) for r in recs)
    print("records", len(recs), dict(c))
    print("primary seqs", npri, "all seqs", nall)
    print("no_sequence catalogue rows", sum(1 for r in recs if not r["exclude"] and r["no_sequence"]))
    print("seqnote", Counter(r["seqnote"] for r in recs))


if __name__ == "__main__":
    main()
