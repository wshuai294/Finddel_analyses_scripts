#!/usr/bin/env python3
"""Jumbo phages in the small-genome lineages: every Finddel InDel >= 100 kb of CPR / DPANN / Omnitrophota,
with its sequence, ready for `finddel annotate`.

Why this script exists: the release table (bench/release_complete_indels.py) stops at 100 kb and the batch
annotation scope was 10 kb to 100 kb (`scripts/run_batch_annotate_slurm.sh`, maxlen=100000), so no record
above 100 kb carries any annotation. A jumbo phage (>= 200 kb) in a CPR / DPANN / Omnitrophota genome would
sit exactly there, unannotated, which is what this script makes testable.

The sequence of a record, by what the VCF holds (finddel/vcf_out.py):
  removed_segment  DEL / REP: the reference interval [POS+1, END] of the genome FASTA. Re-emitted as a DEL
                   record, so `finddel annotate` cuts it from --ref itself.
  insert_closed    INS / REP: the inserted sequence. Inline in ALT when the VCF kept it, else from
                   <genome>.ins.fa (header `contig:start-end TYPE ins_size=N`, start = POS for INS,
                   POS + 1 for REP). Re-emitted as an INS record with the sequence inline in ALT.
  insert_walk_R/L  a LOWER_BOUND insertion was never closed: its two assembled walks (INFO PARTIAL_R /
                   PARTIAL_L) from <genome>.extended.fa. The walks are NOT concatenated (that would create
                   a junction no read supports): one sequence per side, each its own INS record.

A LOWER_BOUND insertion's length is not a measurement: `finddel extend --max-len` (default 200 kb, two-sided)
and `--max-len-one-sided` (100 kb) are budgets, so an insert reported at ~100 kb or ~200 kb with
`max_len` / `max_rounds` in STATUS is a lower bound of unknown true size. Such a record is a jumbo candidate
by its genes, never by its reported length.

Usage:
  build    python bench/jumbo_phage_candidates.py build --out <dir> [--min-bp 100000]
  collect  python bench/jumbo_phage_candidates.py collect --out <dir>
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import annotation_prefix, find_vcf

ROOT = "/groups/banfield/projects/multienv/findel"
REL = os.path.join(ROOT, "release/complete_indels_2026-11-20")
LIN_MANIFEST = os.path.join(ROOT, "batch/linear/manifest.tsv")
LIN_RUN = os.path.join(ROOT, "batch/runs/2026-11-21_55d7578/linear")
TYPES = ("INS", "DEL", "REP")

# DPANN phyla as GTDB names them in our tables (host_group does this for the circles; the linear manifest
# carries the phylum only).
DPANN_PHYLA = {
    "Aenigmatarchaeota", "Nanobdellota", "Micrarchaeota", "Nanoarchaeota", "Iainarchaeota",
    "Altiarchaeota", "Nanohaloarchaeota", "Nanohalarchaeota", "Huberarchaeota", "Undinarchaeota", "Aenigmarchaeota",
    "Parvarchaeota", "Woesearchaeota", "B1Sed10-29", "EX4484-52", "SpSt-1190",
}

REC_COLS = [
    "record_uid", "lineage", "form", "dataset", "habitat", "sample", "genome_id", "contig",
    "genome_length", "tax_phylum", "tax_class", "taxonomy", "record_id", "type", "pos", "end",
    "event_bp", "removed_bp", "inserted_bp", "frac_of_contig", "filter", "lower_bound",
    "alt_from_reference", "source", "support", "support_l", "support_r", "spanning", "af",
    "id_median", "id_min", "hub", "svclass", "partial_r", "partial_l", "budget_hit",
    "genome_fasta", "run_dir", "vcf", "status",
]
SEQ_COLS = [
    "seq_id", "record_uid", "genome_id", "lineage", "form", "record_id", "type", "kind",
    "seq_len", "reported_bp", "length_is_lower_bound", "seq_from", "note",
]


# ----------------------------------------------------------------- VCF helpers
def parse_info(field: str) -> dict:
    out = {}
    for part in field.split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k] = v
        else:
            out[part] = True
    return out


def sizes(info: dict) -> tuple[int, int]:
    """removed_bp, inserted_bp of one record. SVLEN < 0 = reference bases removed; INSLEN = inserted."""
    svlen = int(info.get("SVLEN", 0) or 0)
    inslen = abs(int(info.get("INSLEN", 0) or 0))
    removed = -svlen if svlen < 0 else 0
    if svlen > 0 and not inslen:
        inslen = svlen
    return removed, inslen


def genomes_to_scan() -> list[dict]:
    """Every CPR / DPANN / Omnitrophota genome with a Finddel VCF: release circles + the linear round."""
    out = []
    with open(os.path.join(REL, "genomes.tsv")) as fh:
        for g in csv.DictReader(fh, delimiter="\t"):
            if g["host_group"] == "CPR":
                lineage = "CPR"
            elif g["host_group"] == "DPANN":
                lineage = "DPANN"
            elif g["tax_phylum"] == "Omnitrophota":
                lineage = "Omnitrophota"
            else:
                continue
            out.append({
                "lineage": lineage, "form": "circle", "dataset": g["dataset"], "habitat": g["habitat"],
                "sample": g["sample"], "genome_id": g["genome_id"], "contig": g["contig"],
                "genome_length": g["genome_length"], "tax_phylum": g["tax_phylum"],
                "tax_class": g["tax_class"], "taxonomy": g["taxonomy"],
                "genome_fasta": g["genome_fasta"],
                "run_dir": os.path.dirname(g["annotation_folder"]) if g["annotation_folder"] else "",
                "vcf": os.path.join(REL, g["vcf"]),
            })
    with open(LIN_MANIFEST) as fh:
        for g in csv.DictReader(fh, delimiter="\t"):
            phylum = g["phylum"].replace("p__", "")
            if phylum.startswith("Patescibacteri"):
                lineage = "CPR"
            elif phylum == "Omnitrophota":
                lineage = "Omnitrophota"
            elif phylum in DPANN_PHYLA:
                lineage = "DPANN"
            else:
                sys.stderr.write(f"[jumbo] linear contig of an unexpected phylum, skipped: {phylum}\n")
                continue
            gid = g["genome_id"]
            tax = g["classification"].split(";")
            out.append({
                "lineage": lineage, "form": "linear", "dataset": "linear", "habitat": "",
                "sample": g["sample"], "genome_id": gid, "contig": g["contig"],
                "genome_length": g["length"], "tax_phylum": phylum,
                "tax_class": tax[2].replace("c__", "") if len(tax) > 2 else "",
                "taxonomy": g["classification"],
                "genome_fasta": os.path.join(g["out_dir"], gid + ".fa"),
                "run_dir": os.path.join(LIN_RUN, gid),
                "vcf": find_vcf(os.path.join(LIN_RUN, gid, gid)),
            })
    return out


def scan_records(min_bp: int) -> list[dict]:
    rows, missing = [], 0
    for g in genomes_to_scan():
        if not os.path.exists(g["vcf"]):
            missing += 1
            continue
        for line in open(g["vcf"]):
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            info = parse_info(f[7])
            svtype = info.get("SVTYPE", "")
            if svtype not in TYPES:
                continue
            removed, inserted = sizes(info)
            if max(removed, inserted) < min_bp:
                continue
            status = info.get("STATUS", "")
            glen = int(g["genome_length"] or 0)
            src = info.get("SOURCE", "")
            rows.append({
                **{k: g[k] for k in ("lineage", "form", "dataset", "habitat", "sample", "genome_id",
                                     "contig", "genome_length", "tax_phylum", "tax_class", "taxonomy",
                                     "genome_fasta", "run_dir", "vcf")},
                "record_uid": f"{g['genome_id']}|{f[2]}",
                "record_id": f[2], "type": svtype, "pos": int(f[1]),
                "end": int(info.get("END", f[1])),
                "event_bp": max(removed, inserted), "removed_bp": removed, "inserted_bp": inserted,
                "frac_of_contig": round(max(removed, inserted) / glen, 3) if glen else "",
                "filter": f[6], "lower_bound": "yes" if "LOWER_BOUND" in info else "no",
                "alt_from_reference": "yes" if "ALT_FROM_REFERENCE" in info else "no",
                "source": src,
                "support": info.get("SUPPORT", ""), "support_l": info.get("SUPPORT_L", ""),
                "support_r": info.get("SUPPORT_R", ""), "spanning": info.get("SPANNING", ""),
                "af": info.get("AF", ""), "id_median": info.get("ID_MEDIAN", ""),
                "id_min": info.get("ID_MIN", ""), "hub": info.get("HUB", ""),
                "svclass": info.get("SVCLASS", ""),
                "partial_r": info.get("PARTIAL_R", ""), "partial_l": info.get("PARTIAL_L", ""),
                "budget_hit": "max_len" if "max_len" in status else ("max_rounds" if "max_rounds" in status else ""),
                "status": status,
                "_alt": f[4], "_ref": f[3],
            })
    if missing:
        sys.stderr.write(f"[jumbo] {missing} genomes without a VCF (not run / not finished)\n")
    rows.sort(key=lambda r: -r["event_bp"])
    return rows


# ------------------------------------------------------- sequences of a record
FA_HEAD = re.compile(r"^>(?P<contig>\S+):(?P<start>\d+)-(?P<end>\d+)\s+(?P<rest>.*)$")


def read_fasta_entries(path: str) -> list[tuple[str, str]]:
    """(header line without '>', sequence) of a FASTA, in file order."""
    if not os.path.exists(path):
        return []
    out, head, buf = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if head is not None:
                    out.append((head, "".join(buf)))
                head, buf = line[1:], []
            else:
                buf.append(line)
    if head is not None:
        out.append((head, "".join(buf)))
    return out


def reextend_fasta(out_dir: str) -> str:
    """FASTA of the candidate sites AFTER the re-extension (scripts/run_jumbo_reextend_slurm.sh).

    The walks grew: the question is whether the new sequence is phage or not, so the new walks go through the same
    geNomad screen as the first round. A site is found in the new extended.tsv by contig + position, and its walk
    pair by the sum rule (the pair whose two lengths add up to the row's ins_size), exactly as in `build`.
    """
    rex = os.path.join(out_dir, "reextend")
    rows = []
    with open(os.path.join(rex, "manifest.tsv")) as fh:
        man = list(csv.DictReader(fh, delimiter="\t"))
    recs = {}
    with open(os.path.join(out_dir, "records_ge100kb.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            recs[(r["genome_id"], r["record_id"])] = r
    index, out_fa = [], os.path.join(rex, "screen", screen_prefix(os.path.join(rex, "screen")) + ".fna")
    os.makedirs(os.path.dirname(out_fa), exist_ok=True)
    with open(out_fa, "w") as fh:
        for m in man:
            gid = m["genome_id"]
            ext_tsv = os.path.join(rex, gid, f"{gid}.extended.tsv")
            if not os.path.exists(ext_tsv):
                sys.stderr.write(f"[jumbo] re-extend: no extended.tsv for {gid}\n")
                continue
            for rid in m["record_ids"].split(","):
                old = recs.get((gid, rid))
                if old is None:
                    sys.stderr.write(f"[jumbo] re-extend: {gid} {rid} not in records_ge100kb.tsv\n")
                    continue
                pos = int(old["pos"])
                row = None
                with open(ext_tsv) as th:
                    for r in csv.DictReader(th, delimiter="\t"):
                        if r["contig"] != old["contig"]:
                            continue
                        if abs(int(r["start"] or 0) - pos) <= 2 and (r["ins_size"] or "0") != "0":
                            if row is None or int(r["ins_size"]) > int(row["ins_size"]):
                                row = r
                if row is None:
                    sys.stderr.write(f"[jumbo] re-extend: site {gid} {rid} (pos {pos}) not in the new table\n")
                    continue
                new_rec = dict(old)
                new_rec["inserted_bp"] = int(row["ins_size"])
                new_rec["run_dir"] = os.path.join(rex, gid)
                new_rec["pos"], new_rec["end"] = pos, pos
                new_rec["_alt"] = "<INS>"
                walks = find_partial_walks(new_rec)
                if not walks:
                    sys.stderr.write(f"[jumbo] re-extend: no walk pair summing to {row['ins_size']} for "
                                     f"{gid} {rid}\n")
                    continue
                for side, seq, src in walks:
                    sid = f"{gid}__{rid}__reext_walk_{side}"
                    fh.write(f">{sid}\n")
                    for i in range(0, len(seq), 80):
                        fh.write(seq[i:i + 80] + "\n")
                    index.append((sid, f"{gid}|{rid}", f"reext_walk_{side}", str(len(seq)),
                                  old["inserted_bp"], row["ins_size"], (row["status"] or "")[:120], src))
    with open(os.path.join(rex, "screen", "fasta_index.tsv"), "w") as fh:
        fh.write("seq_name\trecord_uid\tkind\tseq_len\told_inserted_bp\tnew_inserted_bp\tnew_status\tseq_from\n")
        for row in index:
            fh.write("\t".join(row) + "\n")
    bp = sum(int(r[3]) for r in index)
    sys.stderr.write(f"[jumbo] re-extend FASTA: {len(index)} walks, {bp/1e6:.2f} Mb -> {out_fa}\n")
    for sid, uid, kind, ln, old_bp, new_bp, status, _src in index:
        sys.stderr.write(f"         {uid:34} {kind:16} {ln:>8} bp (record {old_bp} -> {new_bp}) {status[:60]}\n")
    return out_fa


def reextend_screen(out_dir: str) -> None:
    """Did the re-extension add phage or non-phage sequence? geNomad on the new walks, old size beside new.

    The screen of the first round asked what each sequence IS. Here the question is narrower: a walk that grew from
    171 kb to 236 kb has 65 kb of new sequence, and the jumbo claim stands only if the PHAGE part grew with it. So
    the provirus bp geNomad delimits in the new walk is compared with the provirus bp of the old one.
    """
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from finddel import annotate as fan

    rex = os.path.join(out_dir, "reextend")
    g = fan.parse_genomad(os.path.join(rex, "screen", "genomad"), screen_prefix(os.path.join(rex, "screen")))
    if not g.ran:
        sys.exit(f"no geNomad output in {os.path.join(rex, 'screen', 'genomad')}")
    old = {}
    with open(os.path.join(out_dir, "screen_results.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if "walk" in r["kind"]:
                o = old.setdefault(r["record_uid"], {"bp": 0, "prov": 0, "hall": 0, "uscg": 0, "vir": 0.0})
                o["bp"] += int(r["seq_len"]); o["prov"] += int(r["provirus_bp"])
                o["hall"] += int(r["n_virus_hallmarks"]); o["uscg"] += int(r["n_uscg"])
                o["vir"] = max(o["vir"], float(r["virus_score"] or 0))
    rows, per_rec = [], {}
    with open(os.path.join(rex, "screen", "fasta_index.tsv")) as fh:
        for s in csv.DictReader(fh, delimiter="\t"):
            sid = s["seq_name"]
            chrom, plas, vir = g.scores.get(sid, (0.0, 0.0, 0.0))
            genes = g.genes.get(sid, [])
            prov = g.provirus.get(sid, [])
            prov_bp = sum(e - s0 + 1 for s0, e, _i in prov)
            row = {
                "seq_name": sid, "record_uid": s["record_uid"], "kind": s["kind"],
                "seq_len": int(s["seq_len"]), "old_inserted_bp": int(s["old_inserted_bp"]),
                "new_inserted_bp": int(s["new_inserted_bp"]), "new_status": s["new_status"],
                "n_genes": len(genes), "virus_score": vir, "chromosome_score": chrom, "plasmid_score": plas,
                "genomad_flag": g.flag.get(sid, ""),
                "genomad_taxonomy": g.summary.get(sid, {}).get("taxonomy", ""),
                "n_virus_hallmarks": sum(1 for ge in genes if ge.virus_hallmark),
                "n_uscg": sum(1 for ge in genes if ge.uscg),
                "provirus_n": len(prov), "provirus_bp": prov_bp,
            }
            rows.append(row)
            p = per_rec.setdefault(s["record_uid"], {"bp": 0, "prov": 0, "hall": 0, "uscg": 0, "vir": 0.0,
                                                     "old": int(s["old_inserted_bp"]),
                                                     "new": int(s["new_inserted_bp"]),
                                                     "status": s["new_status"]})
            p["bp"] += row["seq_len"]; p["prov"] += prov_bp; p["hall"] += row["n_virus_hallmarks"]
            p["uscg"] += row["n_uscg"]; p["vir"] = max(p["vir"], vir)
    cols = ["record_uid", "seq_name", "kind", "seq_len", "old_inserted_bp", "new_inserted_bp", "n_genes",
            "virus_score", "chromosome_score", "plasmid_score", "genomad_flag", "genomad_taxonomy",
            "n_virus_hallmarks", "n_uscg", "provirus_n", "provirus_bp", "new_status"]
    path = os.path.join(rex, "reextend_screen.tsv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in sorted(rows, key=lambda r: (-r["new_inserted_bp"], -r["seq_len"])):
            w.writerow(r)
    sys.stderr.write(f"[jumbo] re-extend screen: {len(rows)} walks of {len(per_rec)} records -> {path}\n")
    sys.stderr.write("         record                             insert bp old -> new   provirus bp old -> new   "
                     "hallmarks  uscg  virus_score  stop\n")
    for uid, p in sorted(per_rec.items(), key=lambda kv: -kv[1]["new"]):
        o = old.get(uid, {"prov": 0, "hall": 0, "uscg": 0, "vir": 0.0})
        stop = "no_growth" if "no_growth" in p["status"] else ("max_rounds" if "max_rounds" in p["status"]
                                                               else ("max_len" if "max_len" in p["status"] else "?"))
        sys.stderr.write(f"         {uid:34} {p['old']:>9} -> {p['new']:<9} {o['prov']:>9} -> {p['prov']:<9} "
                         f"{o['hall']:>3} -> {p['hall']:<3} {o['uscg']:>3} -> {p['uscg']:<3} "
                         f"{o['vir']:.2f} -> {p['vir']:.2f}  {stop}\n")
        grew = p["new"] - p["old"]
        grew_prov = p["prov"] - o["prov"]
        if grew > 0:
            sys.stderr.write(f"              of {grew} bp of new sequence, {grew_prov} bp is provirus "
                             f"({100.0 * grew_prov / grew:.0f} %)\n")


def seq_files(rec: dict) -> list[str]:
    """The run files that can hold an assembled sequence of this record, in order of preference.

    A closed insert sits in <gid>.ins.fa when a read or a junction consensus carried it and in
    <gid>.extended.fa when the iterative extension assembled it (`by=extension`); unclosed walks sit in
    either file as `*_PAIR PARTIAL side=R|L`. Both are searched, never guessed from one.
    """
    gid = rec["genome_id"]
    return [os.path.join(rec["run_dir"], gid + ext) for ext in (".ins.fa", ".extended.fa")]


def find_closed_insert(rec: dict) -> tuple[str, str] | tuple[None, None]:
    """The inserted sequence of a closed INS / REP: inline ALT, else the run's assembled-sequence files.

    For an insertion whose ALT is a copy of the reference (INFO ALT_FROM_REFERENCE, SOURCE = where it came
    from) the sequence may be in no file at all: it is then cut from the reference at SOURCE.
    """
    alt = rec["_alt"]
    if alt and not alt.startswith("<"):
        return alt[1:], "vcf_alt"          # ALT = anchor base + insert
    want_start = rec["pos"] if rec["type"] == "INS" else rec["pos"] + 1
    for path in seq_files(rec):
        for head, seq in read_fasta_entries(path):
            m = FA_HEAD.match(">" + head)
            if not m or m.group("contig") != rec["contig"]:
                continue
            if int(m.group("start")) != want_start or int(m.group("end")) != rec["end"]:
                continue
            rest = m.group("rest")
            if "PARTIAL" in rest:
                continue
            size = re.search(r"ins_size=(\d+)", rest)
            if size and int(size.group(1)) == rec["inserted_bp"] and len(seq) == rec["inserted_bp"]:
                return seq, os.path.basename(path)
    if rec["alt_from_reference"] == "yes" and rec["source"]:
        seq, note = cut_source_from_reference(rec)
        if seq:
            return seq, note
    return None, None


SOURCE_RE = re.compile(r"^(?P<contig>.+):(?P<start>\d+)-(?P<end>\d+):(?P<strand>[+-])$")


def cut_source_from_reference(rec: dict) -> tuple[str, str] | tuple[None, None]:
    """The inserted sequence of a dispersed duplication: the reference interval INFO SOURCE names.

    SOURCE is `contig:start-end:strand` (1-based closed, finddel/vcf_out.py). Only used for records that
    carry ALT_FROM_REFERENCE, where the insert IS a copy of the genome's own sequence.
    """
    import pysam

    m = SOURCE_RE.match(rec["source"].split(",")[0])
    if not m:
        return None, None
    try:
        fa = pysam.FastaFile(rec["genome_fasta"])
    except Exception:
        return None, None
    try:
        if m.group("contig") not in set(fa.references):
            return None, None
        seq = fa.fetch(m.group("contig"), int(m.group("start")) - 1, int(m.group("end")))
    finally:
        fa.close()
    if not seq:
        return None, None
    if m.group("strand") == "-":
        comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
        seq = seq.translate(comp)[::-1]
    return seq, f"reference_copy@{rec['source'].split(',')[0]}"


def find_partial_walks(rec: dict) -> list[tuple[str, str, str]]:
    """(side, sequence, source) of the two assembled walks of an unclosed insertion.

    A site carries one PARTIAL pair per seed read, each pair written by the same walk
    (`side=R len=.. rounds=K read=X` + `side=L len=.. rounds=K read=X`), and the record's INSLEN is the sum
    of ITS pair's two lengths (INFO PARTIAL_R / PARTIAL_L are seed lengths and do not identify the pair:
    two records of one site share them while their INSLEN differs). So the pair is found by its sum: walks
    of the same read and round count whose lengths add up to INSLEN. No pair adds up -> no sequence for this
    record, never the closest pair (annotating a 1 kb seed walk as a 150 kb insertion would be a fiction).
    """
    want_total = rec["inserted_bp"]
    want_start = rec["pos"] if rec["type"] == "INS" else rec["pos"] + 1
    groups: dict[tuple, dict] = {}
    for path in seq_files(rec):
        fname = os.path.basename(path)
        for head, seq in read_fasta_entries(path):
            m = FA_HEAD.match(">" + head)
            if not m or m.group("contig") != rec["contig"]:
                continue
            if int(m.group("start")) not in (rec["pos"], want_start):
                continue
            rest = m.group("rest")
            if "PARTIAL" not in rest:
                continue
            side = re.search(r"side=([RL])", rest)
            if not side:
                continue
            read = re.search(r"read=(\S+)", rest)
            rounds = re.search(r"rounds=(\d+)", rest)
            key = (fname, read.group(1) if read else "", rounds.group(1) if rounds else "")
            g = groups.setdefault(key, {"R": [], "L": []})
            cand = (seq, rest.split()[0])
            if cand not in g[side.group(1)]:     # a file can repeat the identical entry
                g[side.group(1)].append(cand)

    def row(key, side, seq, kind):
        fname, read, rounds = key
        return (side, seq, f"{fname}:{kind}:side={side}:len={len(seq)}:rounds={rounds}:read={read}")

    # one walk per side, but a key can hold several walks per side (one per allele / round): the pair whose
    # two lengths add up to INSLEN is this record's.
    for key, g in groups.items():
        for rseq, rkind in g["R"]:
            for lseq, lkind in g["L"]:
                if len(rseq) + len(lseq) == want_total:
                    return [row(key, "L", lseq, lkind), row(key, "R", rseq, rkind)]
    for key, g in groups.items():        # a one-sided record: a single walk IS the reported insert
        for side in ("R", "L"):
            others = g["L" if side == "R" else "R"]
            for seq, kind in g[side]:
                if len(seq) == want_total and not others:
                    return [row(key, side, seq, kind)]
    return []


# ------------------------------------------------------------------ build mode
def vcf_header(src_vcf: str) -> list[str]:
    head = []
    for line in open(src_vcf):
        if not line.startswith("#"):
            break
        head.append(line)
    return head


def build(out_dir: str, min_bp: int) -> None:
    import pysam

    os.makedirs(out_dir, exist_ok=True)
    recs = scan_records(min_bp)
    annot_in = os.path.join(out_dir, "annot_in")
    os.makedirs(annot_in, exist_ok=True)

    per_genome: dict[str, list[tuple[dict, str, str, str, int]]] = {}
    seq_rows, no_seq = [], []
    for rec in recs:
        items = []   # (kind, sequence, source, reported_bp, lower_bound_length)
        if rec["removed_bp"] >= min_bp:
            items.append(("removed_segment", None, "ref:" + os.path.basename(rec["genome_fasta"]),
                          rec["removed_bp"], False))
        if rec["inserted_bp"] >= min_bp:
            if rec["lower_bound"] == "yes":
                walks = find_partial_walks(rec)
                if walks:
                    for side, seq, src in walks:
                        items.append((f"insert_walk_{side}", seq, src, len(seq), True))
                else:
                    no_seq.append((rec["record_uid"], "unclosed insertion: no PARTIAL walk in extended.fa"))
            else:
                seq, src = find_closed_insert(rec)
                kind = "insert_dup_of_reference" if rec["alt_from_reference"] == "yes" else "insert_closed"
                if seq:
                    items.append((kind, seq, src, rec["inserted_bp"], False))
                else:
                    no_seq.append((rec["record_uid"], "closed insertion: sequence not found in ins.fa"))
        for kind, seq, src, reported, lb in items:
            suffix = {"removed_segment": "rm", "insert_closed": "ins", "insert_dup_of_reference": "insdup",
                      "insert_walk_R": "walkR", "insert_walk_L": "walkL"}[kind]
            seq_id = f"{rec['record_id']}__{suffix}"
            per_genome.setdefault(rec["genome_id"], []).append((rec, kind, seq, seq_id, len(seq) if seq else reported))
            seq_rows.append({
                "seq_id": seq_id, "record_uid": rec["record_uid"], "genome_id": rec["genome_id"],
                "lineage": rec["lineage"], "form": rec["form"], "record_id": rec["record_id"],
                "type": rec["type"], "kind": kind,
                "seq_len": len(seq) if seq else reported, "reported_bp": reported,
                "length_is_lower_bound": "yes" if lb else "no", "seq_from": src,
                "note": ("the walk budget stopped the assembly (%s): the insert is longer than this"
                         % rec["budget_hit"]) if lb and rec["budget_hit"] else "",
            })

    # one annotate input per genome: a VCF annotate can read (no symbolic ALT), ref = the genome FASTA
    manifest = []
    for gid, items in sorted(per_genome.items()):
        rec0 = items[0][0]
        gdir = os.path.join(annot_in, gid)
        os.makedirs(gdir, exist_ok=True)
        vcf_path = os.path.join(gdir, "cand.vcf")
        ref_fa = rec0["genome_fasta"]
        fa = pysam.FastaFile(ref_fa)
        lines = []
        for rec, kind, seq, seq_id, _ln in items:
            if kind == "removed_segment":
                anchor = fa.fetch(rec["contig"], rec["pos"] - 1, rec["pos"]) or "N"
                info = (f"SVTYPE=DEL;END={rec['end']};SVLEN=-{rec['removed_bp']};"
                        f"JUMBO_KIND={kind};JUMBO_RECORD={rec['record_id']}")
                lines.append([rec["contig"], str(rec["pos"]), seq_id, anchor, "<DEL>", ".",
                              "PASS", info])
            else:
                anchor = fa.fetch(rec["contig"], rec["pos"] - 1, rec["pos"]) or "N"
                info = (f"SVTYPE=INS;END={rec['pos']};SVLEN={len(seq)};INSLEN={len(seq)};"
                        f"JUMBO_KIND={kind};JUMBO_RECORD={rec['record_id']}")
                lines.append([rec["contig"], str(rec["pos"]), seq_id, anchor, anchor + seq, ".",
                              "PASS", info])
        fa.close()
        lines.sort(key=lambda f: (f[0], int(f[1])))
        with open(vcf_path, "w") as fh:
            for h in vcf_header(rec0["vcf"]):
                fh.write(h)
            fh.write('##INFO=<ID=JUMBO_KIND,Number=1,Type=String,Description="which sequence of the record this is">\n')
            fh.write('##INFO=<ID=JUMBO_RECORD,Number=1,Type=String,Description="the Finddel record this sequence belongs to">\n')
            for f in lines:
                fh.write("\t".join(f) + "\n")
        manifest.append({
            "genome_id": gid, "lineage": rec0["lineage"], "form": rec0["form"],
            "sample": rec0["sample"], "n_sequences": len(items),
            "total_bp": sum(i[4] for i in items),
            "vcf": vcf_path, "ref": ref_fa,
            "out_dir": os.path.join(out_dir, "annot", gid),
        })

    with open(os.path.join(out_dir, "records_ge100kb.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=REC_COLS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in recs:
            w.writerow(r)
    with open(os.path.join(out_dir, "sequences.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=SEQ_COLS, delimiter="\t")
        w.writeheader()
        for r in sorted(seq_rows, key=lambda r: -r["seq_len"]):
            w.writerow(r)
    mcols = ["genome_id", "lineage", "form", "sample", "n_sequences", "total_bp", "vcf", "ref", "out_dir"]
    with open(os.path.join(out_dir, "manifest.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=mcols, delimiter="\t")
        w.writeheader()
        for m in sorted(manifest, key=lambda m: -m["total_bp"]):
            w.writerow(m)
    with open(os.path.join(out_dir, "no_sequence.tsv"), "w") as fh:   # always rewritten: never a stale list
        fh.write("record_uid\treason\n")
        for uid, why in no_seq:
            fh.write(f"{uid}\t{why}\n")

    bp = sum(r["seq_len"] for r in seq_rows)
    kinds = {}
    for r in seq_rows:
        kinds[r["kind"]] = kinds.get(r["kind"], 0) + 1
    sys.stderr.write(f"[jumbo] records >= {min_bp} bp: {len(recs)}\n")
    sys.stderr.write(f"[jumbo] sequences to annotate: {len(seq_rows)} ({bp/1e6:.1f} Mb) in {len(manifest)} genomes\n")
    for k, n in sorted(kinds.items()):
        sys.stderr.write(f"         {k}: {n}\n")
    if no_seq:
        sys.stderr.write(f"[jumbo] {len(no_seq)} records without a sequence (no_sequence.tsv)\n")


# ---------------------------------------------------------------- collect mode
def collect(out_dir: str) -> None:
    """Join the annotate output of every genome onto sequences.tsv and apply the project's phage rules."""
    seqs = {}
    with open(os.path.join(out_dir, "sequences.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            seqs[(r["genome_id"], r["seq_id"])] = r
    recs = {}
    with open(os.path.join(out_dir, "records_ge100kb.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            recs[r["record_uid"]] = r

    keep = ["sv_class", "confidence", "rule", "notes", "n_cds", "n_phage_structural", "n_integrase",
            "n_transposase", "n_defense", "n_replication", "n_t4ss", "gn_virus_score", "gn_plasmid_score",
            "gn_chromosome_score", "gn_flag", "gn_n_virus_hallmarks", "gn_n_uscg", "gn_taxonomy",
            "gn_provirus_bp", "gn_provirus_coords", "coding_density", "gc", "seq_len", "n_trna",
            "mobility_edge", "mobility_edge_gene", "mobility_edge_dist", "gene_symbols", "top_products"]
    out_rows, done, missing = [], 0, []
    with open(os.path.join(out_dir, "manifest.tsv")) as fh:
        manifest = list(csv.DictReader(fh, delimiter="\t"))
    for m in manifest:
        tab = os.path.join(m["out_dir"], "sv_annotation.tsv")
        if not os.path.exists(tab):
            missing.append(m["genome_id"])
            continue
        done += 1
        with open(tab) as th:
            for a in csv.DictReader(th, delimiter="\t"):
                key = (m["genome_id"], a["sv_id"])
                s = seqs.get(key)
                if s is None:          # annotate splits a multi-part ALT into sv_id.1 / .2
                    s = seqs.get((m["genome_id"], a["sv_id"].rsplit(".", 1)[0]))
                if s is None:
                    sys.stderr.write(f"[jumbo] annotated sequence with no row in sequences.tsv: {key}\n")
                    continue
                rec = recs.get(s["record_uid"], {})
                row = {
                    "record_uid": s["record_uid"], "seq_id": a["sv_id"], "kind": s["kind"],
                    "lineage": s["lineage"], "form": s["form"], "genome_id": s["genome_id"],
                    "sample": rec.get("sample", ""), "tax_class": rec.get("tax_class", ""),
                    "record_id": s["record_id"], "type": s["type"],
                    "annotated_bp": a.get("seq_len", ""), "reported_bp": s["reported_bp"],
                    "length_is_lower_bound": s["length_is_lower_bound"],
                    "frac_of_contig": rec.get("frac_of_contig", ""), "filter": rec.get("filter", ""),
                    "support": rec.get("support", ""), "af": rec.get("af", ""),
                    "budget_hit": rec.get("budget_hit", ""),
                }
                for k in keep:
                    row["an_" + k] = a.get(k, "")
                # the project's own prophage rule (finddel/annotate.py R2): >= 3 virion genes including a
                # terminase, portal or major capsid. Recomputed here only to rank, never to overrule the class.
                nstruct = int(a.get("n_phage_structural") or 0)
                row["phage_tier"] = (
                    "prophage_class" if a.get("sv_class") == "prophage" else
                    "satellite_class" if a.get("sv_class") == "phage_satellite" else
                    "virion_genes" if nstruct >= 1 else
                    "genomad_virus_only" if a.get("gn_flag") == "virus" or (a.get("gn_provirus_bp") or "0") != "0" else
                    "no_phage_signal")
                out_rows.append(row)

    cols = (["record_uid", "seq_id", "kind", "lineage", "form", "genome_id", "sample", "tax_class",
             "record_id", "type", "annotated_bp", "reported_bp", "length_is_lower_bound",
             "frac_of_contig", "filter", "support", "af", "budget_hit", "phage_tier"]
            + ["an_" + k for k in keep])
    path = os.path.join(out_dir, "annotation_joined.tsv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        order = {"prophage_class": 0, "satellite_class": 1, "virion_genes": 2,
                 "genomad_virus_only": 3, "no_phage_signal": 4}
        for r in sorted(out_rows, key=lambda r: (order[r["phage_tier"]], -int(r["annotated_bp"] or 0))):
            w.writerow(r)
    sys.stderr.write(f"[jumbo] {done}/{len(manifest)} genomes annotated, {len(out_rows)} sequences -> {path}\n")
    if missing:
        sys.stderr.write(f"[jumbo] no annotation yet: {len(missing)} genomes ({', '.join(missing[:6])}"
                         f"{' ...' if len(missing) > 6 else ''})\n")
    tiers = {}
    for r in out_rows:
        tiers[r["phage_tier"]] = tiers.get(r["phage_tier"], 0) + 1
    for t, n in sorted(tiers.items(), key=lambda kv: -kv[1]):
        sys.stderr.write(f"         {t}: {n}\n")


# ------------------------------------------------------- fast screen: geNomad once, then markers
# bakta is what makes `finddel annotate` slow (a full genome annotation per sequence: tRNAscan, Infernal cmscan over
# Rfam, pilercr, and the UPS / IPS / PSC homology searches; 16 min for 100 kb, ~10 min on local disk), and the
# jumbo-phage question does not need it: geNomad's own genes carry the virus hallmarks, and the virion-marker HMM set
# runs on geNomad's proteins. So the screen is ONE geNomad run over all candidate sequences (its database load and
# mmseqs start-up are paid once, not once per genome) plus one pyhmmer search; bakta then runs only on the sequences
# the screen flags (shuai 2026-11-23: "为什么这么慢，只是对大于100kb的indel跑genomad").
# geNomad's prefix IS the input file stem; finddel/annotate.py parses this name. A screen folder started before the rename
# keeps its stem (naming.annotation_prefix), a new one gets the current name.
def screen_prefix(screen_dir: str) -> str:
    return annotation_prefix(screen_dir)
CORE_VIRION = ("terL", "portal", "capsid")   # the hallmarks the project's prophage rule needs (finddel/annotate.py R2)


def write_screen_fasta(out_dir: str) -> str:
    """One FASTA of every candidate sequence, ids `<genome_id>__<record_id>__<kind>` (unique, and no id is another
    id plus `_<digits>`, which geNomad's gene -> sequence mapping would break on)."""
    import pysam

    recs = {}
    with open(os.path.join(out_dir, "records_ge100kb.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            recs[r["record_uid"]] = r
    screen = os.path.join(out_dir, "screen")
    os.makedirs(screen, exist_ok=True)
    path = os.path.join(screen, screen_prefix(screen) + ".fna")
    index, n, bp = [], 0, 0
    fa_cache: dict = {}
    with open(path, "w") as fh, open(os.path.join(out_dir, "sequences.tsv")) as sh:
        for s in csv.DictReader(sh, delimiter="\t"):
            rec = recs[s["record_uid"]]
            sid = f"{s['genome_id']}__{s['record_id']}__{s['kind']}"
            if s["kind"] == "removed_segment":
                ref = rec["genome_fasta"]
                if ref not in fa_cache:
                    fa_cache[ref] = pysam.FastaFile(ref)
                seq = fa_cache[ref].fetch(rec["contig"], int(rec["pos"]), int(rec["end"]))
            else:
                seq = find_sequence_for_row(rec, s)
            if not seq:
                sys.stderr.write(f"[jumbo] screen: no sequence for {sid}\n")
                continue
            fh.write(f">{sid}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i + 80] + "\n")
            index.append((sid, s["record_uid"], s["kind"], str(len(seq))))
            n += 1
            bp += len(seq)
    for fa in fa_cache.values():
        fa.close()
    with open(os.path.join(screen, "fasta_index.tsv"), "w") as fh:
        fh.write("seq_name\trecord_uid\tkind\tseq_len\n")
        for row in index:
            fh.write("\t".join(row) + "\n")
    sys.stderr.write(f"[jumbo] screen FASTA: {n} sequences, {bp/1e6:.1f} Mb -> {path}\n")
    return path


def find_sequence_for_row(rec: dict, s: dict) -> str:
    """The assembled sequence behind one row of sequences.tsv (insert / walk rows)."""
    rec = dict(rec)
    rec.setdefault("_alt", "<INS>")
    rec["inserted_bp"] = int(rec["inserted_bp"])
    rec["pos"], rec["end"] = int(rec["pos"]), int(rec["end"])
    if s["kind"].startswith("insert_walk"):
        side = s["kind"][-1]
        for side_got, seq, _src in find_partial_walks(rec):
            if side_got == side:
                return seq
        return ""
    seq, _src = find_closed_insert(rec)
    return seq or ""


def screen(out_dir: str) -> None:
    """Join geNomad's tables and the virion-marker hits onto every candidate sequence."""
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from finddel import annotate as fan
    from finddel import satellite as fsat

    sdir = os.path.join(out_dir, "screen")
    gdir = os.path.join(sdir, "genomad")
    g = fan.parse_genomad(gdir, screen_prefix(sdir))
    if not g.ran:
        sys.exit(f"no geNomad output in {gdir} (run scripts/run_jumbo_genomad_slurm.sh first)")
    marker_hits = fsat.read_domtbl(os.path.join(sdir, "markers.domtbl"), fsat.load_marker_table())
    per_seq: dict = {}
    for prot, cats in marker_hits.items():
        per_seq.setdefault(prot.rsplit("_", 1)[0], {}).update({c: True for c in cats})

    recs = {}
    with open(os.path.join(out_dir, "records_ge100kb.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            recs[r["record_uid"]] = r
    rows = []
    with open(os.path.join(sdir, "fasta_index.tsv")) as fh:
        for s in csv.DictReader(fh, delimiter="\t"):
            sid, rec = s["seq_name"], recs[s["record_uid"]]
            chrom, plas, vir = g.scores.get(sid, (0.0, 0.0, 0.0))
            genes = g.genes.get(sid, [])
            hallmarks = [ge for ge in genes if ge.virus_hallmark]
            descs = " | ".join(sorted({ge.description for ge in hallmarks if ge.description})[:8])
            cats = per_seq.get(sid, {})
            prod_cats = set()
            for ge in genes:
                prod_cats |= fsat.product_categories(ge.description or "")
            core = sorted({c for c in CORE_VIRION if cats.get(c)} |
                          {c for c in CORE_VIRION if c in prod_cats} |
                          ({"capsid"} if any("capsid" in (ge.description or "").lower() for ge in genes) else set()))
            prov = g.provirus.get(sid, [])
            rows.append({
                "seq_name": sid, "record_uid": s["record_uid"], "kind": s["kind"],
                "seq_len": int(s["seq_len"]), "lineage": rec["lineage"], "form": rec["form"],
                "genome_id": rec["genome_id"], "sample": rec["sample"], "tax_class": rec["tax_class"],
                "type": rec["type"], "filter": rec["filter"], "support": rec["support"], "af": rec["af"],
                "frac_of_contig": rec["frac_of_contig"], "budget_hit": rec["budget_hit"],
                "n_genes": len(genes), "virus_score": vir, "plasmid_score": plas, "chromosome_score": chrom,
                "genomad_flag": g.flag.get(sid, ""),
                "genomad_taxonomy": g.summary.get(sid, {}).get("taxonomy", ""),
                "n_virus_hallmarks": len(hallmarks),
                "n_uscg": sum(1 for ge in genes if ge.uscg),
                "provirus_n": len(prov),
                "provirus_bp": sum(e - s0 + 1 for s0, e, _i in prov),
                "core_virion": ",".join(core),
                "marker_categories": ",".join(sorted(cats)),
                "hallmark_descriptions": descs,
            })
    # tiers: what the sequence IS by the evidence, size never a criterion on its own.
    # A core virion gene ALONE does not make a sequence phage: most of these sequences are hundreds of kb of host
    # genome (a huge deletion, or a repeat mispairing of mechanism M192-M194), and a host genome carries prophages,
    # so terminase / portal / capsid turn up inside them. What separates them is geNomad's own classifier
    # (virus_score 0.70 to 0.88 for the real phage insertions against 0.01 to 0.08 for the host chunks) and the
    # universal single-copy genes a host region carries and a phage does not (0 to 4 against 33 to 159). The tier
    # uses geNomad's call rather than a cut-off of mine; USCG density is reported beside it, not thresholded.
    # A provirus region is NOT the same claim: it says this sequence CONTAINS a prophage (the 337 kb host region
    # shared by six soil CPR genomes holds a 29.8 kb provirus at virus_score 0.03 and 10 USCG), while virus_score /
    # the virus summary say the sequence IS a virus. The two are separate tiers.
    def tier(r: dict) -> str:
        viral = r["virus_score"] >= 0.5 or r["genomad_flag"] == "virus"
        if viral and r["core_virion"]:
            return "A_phage_with_virion_gene"
        if viral:
            return "B_virus_call_no_virion_gene"
        if r["provirus_bp"]:
            return "C_contains_provirus_region"
        if r["core_virion"]:
            return "D_virion_gene_in_host_sequence"
        if r["n_virus_hallmarks"] >= 3:
            return "E_hallmarks_only"
        return "F_no_phage_signal"

    for r in rows:
        r["uscg_per_100kb"] = round(r["n_uscg"] / r["seq_len"] * 1e5, 2)
        r["hallmarks_per_100kb"] = round(r["n_virus_hallmarks"] / r["seq_len"] * 1e5, 2)
        r["tier"] = tier(r)
    cols = ["tier", "seq_name", "record_uid", "kind", "lineage", "form", "genome_id", "sample", "tax_class",
            "type", "seq_len", "frac_of_contig", "filter", "support", "af", "budget_hit", "n_genes",
            "core_virion", "n_virus_hallmarks", "hallmarks_per_100kb", "genomad_flag", "virus_score",
            "plasmid_score", "chromosome_score", "genomad_taxonomy", "n_uscg", "uscg_per_100kb",
            "provirus_n", "provirus_bp", "marker_categories", "hallmark_descriptions"]
    path = os.path.join(out_dir, "screen_results.tsv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in sorted(rows, key=lambda r: (r["tier"], -r["seq_len"])):
            w.writerow(r)
    counts: dict = {}
    for r in rows:
        counts[r["tier"]] = counts.get(r["tier"], 0) + 1
    sys.stderr.write(f"[jumbo] screen: {len(rows)} sequences -> {path}\n")
    for t, n in sorted(counts.items()):
        sys.stderr.write(f"         {t}: {n}\n")
    # the jumbo question, per RECORD: an unclosed insertion's walks are two pieces of ONE insertion, so the novel
    # sequence of a record is their sum (and a lower bound: the walk budget stopped it).
    hit_records = {r["record_uid"] for r in rows if r["tier"].startswith(("A_", "B_"))}
    per_rec: dict = {}
    for r in rows:                                  # every row of a hit record, so the size is the WHOLE event
        if r["record_uid"] not in hit_records:
            continue
        p = per_rec.setdefault(r["record_uid"], {"bp": 0, "hall": 0, "uscg": 0, "genes": 0, "core": set(),
                                                 "vir": 0.0, "lineage": r["lineage"], "lb": False, "prov": 0})
        p["bp"] += r["seq_len"]; p["hall"] += r["n_virus_hallmarks"]; p["uscg"] += r["n_uscg"]
        p["genes"] += r["n_genes"]; p["prov"] += r["provirus_bp"]
        p["core"] |= set(filter(None, r["core_virion"].split(",")))
        p["vir"] = max(p["vir"], r["virus_score"])
        p["lb"] = p["lb"] or r["length_is_lower_bound"] == "yes" if "length_is_lower_bound" in r else p["lb"]
        p["lb"] = p["lb"] or "walk" in r["kind"]
    sys.stderr.write(f"[jumbo] records geNomad calls a virus: {len(per_rec)} (novel sequence of the whole record; "
                     f"a jumbo phage is >= 200 kb)\n")
    for uid, p in sorted(per_rec.items(), key=lambda kv: -kv[1]["bp"]):
        lb = " >= (walk budget stopped it)" if p["lb"] else ""
        sys.stderr.write(f"         {uid:36} {p['lineage']:13} {p['bp']:>8} bp{lb} genes {p['genes']} "
                         f"hallmarks {p['hall']} uscg {p['uscg']} virus_score {p['vir']:.2f} "
                         f"provirus {p['prov']} bp [{','.join(sorted(p['core']))}]\n")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("build", "fasta", "screen", "reextend-fasta", "reextend-screen", "collect"))
    ap.add_argument("--out", required=True, help="output folder (data dir, not the repo)")
    ap.add_argument("--min-bp", type=int, default=100_000,
                    help="smallest removed / inserted size to take (default 100000: above the release table)")
    a = ap.parse_args()
    if a.mode == "build":
        build(a.out, a.min_bp)
    elif a.mode == "fasta":
        write_screen_fasta(a.out)
    elif a.mode == "screen":
        screen(a.out)
    elif a.mode == "reextend-fasta":
        reextend_fasta(a.out)
    elif a.mode == "reextend-screen":
        reextend_screen(a.out)
    else:
        collect(a.out)


if __name__ == "__main__":
    main()
