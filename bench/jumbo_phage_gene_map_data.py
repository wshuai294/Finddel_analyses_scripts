#!/usr/bin/env python3
"""Source data for the gene maps of the two read-supported phages of the jumbo-phage round (2026-11-23).

The two elements the audit called CREDIBLE with clean junction reads and no free circular form
(ladder/reports/jumbo_phage_screen_2026-11-23.md):
  ph1713  susan2_1713_L findel_INS_2, geNomad provirus 22,455-58,224 of walk_L = 35,770 bp,
          host Omnitrophota Gorgyraeia g__UBA6249
  ph1904  susan2_1904_L findel_INS_22, provirus 52,062-123,777 of walk_L = 71,716 bp, plus walk_R (15,293 bp),
          which geNomad calls a virus in its own right; host Omnitrophota Gorgyraeia g__JAPLLP01
Genes, strands and annotations are geNomad's (pyrodigal-gv + its marker set), read from the screen's own output;
the functional category of each gene is the project's own classifier (finddel/satellite.py product_categories plus
the head / tail / lysis / replication / defense groups this map needs), so the colours mean the same thing here as
in the annotation tables.

One row per GENE (the independent point of this figure). Usage (env finddel, pysam not needed):
  python bench/jumbo_phage_gene_map_data.py <out dir> [--jumbo-dir DIR]
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import annotation_prefix

ROOT = "/groups/banfield/projects/multienv/findel"

# element -> (geNomad sequence name, start, end) in 1-based closed coordinates of that sequence
ELEMENTS = [
    ("ph1713", "susan2_1713_L|findel_INS_2", "Omnitrophota Gorgyraeia g__UBA6249",
     [("susan2_1713_L__findel_INS_2__insert_walk_L", 22455, 58224, "provirus of walk_L")]),
    ("ph1904", "susan2_1904_L|findel_INS_22", "Omnitrophota Gorgyraeia g__JAPLLP01",
     [("susan2_1904_L__findel_INS_22__insert_walk_L", 52062, 123777, "provirus of walk_L"),
      ("susan2_1904_L__findel_INS_22__insert_walk_R", 1, 15293, "walk_R, a virus in its own right")]),
]

# The order matters: the first pattern that matches names the gene. Head and packaging first, because those are the
# genes the project's prophage rule is built on (finddel/annotate.py R2: >= 3 virion genes incl. terminase, portal
# or major capsid).
CATEGORIES = [
    ("head and packaging", re.compile(
        r"terminase|portal|major capsid|capsid|head-tail|head tail|head closure|head completion|"
        r"major head|head subunit|head to tail|prohead|scaffold", re.I)),
    ("tail", re.compile(r"\btail\b|tape measure|baseplate|tail tube|tail sheath|tail fib|endosialidase|"
                        r"tail assembly|tail component|minor tail", re.I)),
    ("lysis", re.compile(r"\bholin\b|endolysin|lysozyme|lysin|spanin", re.I)),
    ("integration", re.compile(r"\bintegrase\b|site-specific recombinase|tyrosine recombinase|serine recombinase|"
                               r"resolvase|excisionase|\bAlpA\b|transposase", re.I)),
    ("replication and nucleotide metabolism", re.compile(
        r"replisome|primase|polymerase|helicase|nuclease|ribonucleotide|thymidylate|kinase|ligase|"
        r"single-strand|ssDNA|DNA-binding protein.*replicat|RNA ligase|dUTP|deoxy", re.I)),
    ("defense and anti-defense", re.compile(
        r"restriction|methyltransferase|Mtase|anti-restriction|antitoxin|\btoxin\b|abortive infection|\bAbi|"
        r"HEPN|retron|CRISPR|Cas\d|DarB|OCR", re.I)),
    ("regulation", re.compile(r"repressor|antirepressor|\bcI\b|transcription|sigma factor|HTH|helix-turn-helix|"
                              r"anti-sigma|RNA polymerase", re.I)),
    ("packaging and structure, other phage", re.compile(r"phage|prophage|virion|Mu-like|lambda-like", re.I)),
]


def category(desc: str, marker: str, pfam: list = ()) -> str:
    text = " ".join(list(pfam) + [x for x in (desc, marker) if x and x != "NA"])
    if not text.strip():
        return "hypothetical"
    for name, rx in CATEGORIES:
        if rx.search(text):
            return name
    if "hypothetical" in text.lower() or text.strip() == "NA":
        return "hypothetical"
    return "other"


def read_domtbl(path: str) -> dict:
    """protein -> the Pfam 36 domains it carries, in order along the protein, repeats collapsed.

    hmmsearch --cut_ga against the full Pfam 36 (/shared/db/pfam/36/Pfam-A.hmm), as the project requires: the bakta
    subset lacks families this round needs (shuai 2026-11-06).
    """
    hits: dict = {}
    if not os.path.exists(path):
        return hits
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 23:
            continue
        prot, dom, start = f[0], f[3], int(f[17])
        hits.setdefault(prot, []).append((start, dom))
    out = {}
    for prot, doms in hits.items():
        seen, ordered = set(), []
        for _s, d in sorted(doms):
            if d not in seen:
                seen.add(d)
                ordered.append(d)
        out[prot] = ordered
    return out


# wording for a few Pfam families whose accession name says little on a figure
NICE = {
    "Terminase_1": "TerL, large terminase", "Terminase_3": "TerL, large terminase",
    "Terminase_6": "TerL, large terminase", "Terminase_GpA": "TerL, large terminase",
    "Phage_portal": "Phage portal", "Phage_portal_2": "Phage portal",
    "Phage_capsid": "Major capsid", "Major_capsid": "Major capsid", "Phage_Mu_F": "Head morphogenesis",
    "Phage_integrase": "Tyrosine integrase", "Recombinase": "Serine recombinase",
    "Resolvase": "Serine recombinase", "rve": "Transposase (rve)",
}


def gene_label(pfam: list, desc: str, aa: int) -> str:
    """The text on the map: the Pfam family (the reference figure's convention), else a short product name."""
    if pfam:
        head = NICE.get(pfam[0], pfam[0])
        if len(pfam) > 1 and pfam[1] not in head:
            head = f"{head} + {NICE.get(pfam[1], pfam[1])}"
        return f"{head} ({aa:,} aa)" if aa >= 300 else head
    d = (desc or "").strip()
    if not d or "hypothetical" in d.lower():
        return ""
    d = re.sub(r",? ?(family|protein|putative|domain-containing|N-terminal region)\b", "", d, flags=re.I)
    d = d.split(";")[0].strip().strip(",")
    return (d[:28] + "...") if len(d) > 31 else d


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", help="folder for the source data CSV")
    ap.add_argument("--jumbo-dir", default=os.path.join(ROOT, "jumbo_phage/2026-11-23"))
    ap.add_argument("--flank", type=int, default=3000,
                    help="bp of the walk drawn beside the element, where the walk has them (default 3000)")
    a = ap.parse_args()
    stem = annotation_prefix(os.path.join(a.jumbo_dir, "screen"))
    genes_tsv = os.path.join(a.jumbo_dir, f"screen/genomad/{stem}_annotate/{stem}_genes.tsv")
    if not os.path.exists(genes_tsv):
        sys.exit(f"no geNomad gene table at {genes_tsv}")
    rows = list(csv.DictReader(open(genes_tsv), delimiter="\t"))
    pfam = read_domtbl(os.path.join(a.out, "pfam36.domtbl"))
    import pysam
    with pysam.FastaFile(os.path.join(a.jumbo_dir, "screen", stem + ".fna")) as fa:
        walk_lengths = {n: fa.get_reference_length(n) for n in fa.references}
    by_seq: dict = {}
    for r in rows:
        by_seq.setdefault(r["gene"].rsplit("_", 1)[0], []).append(r)

    os.makedirs(a.out, exist_ok=True)
    out_rows, summary, flank_rows, flanks = [], [], [], {}
    for tag, record_uid, host, parts in ELEMENTS:
        offset, n_total = 0, 0
        for pi, (seq_name, s, e, part_note) in enumerate(parts):
            genes = [g for g in by_seq.get(seq_name, [])
                     if int(g["start"]) >= s and int(g["end"]) <= e]
            genes.sort(key=lambda g: int(g["start"]))
            # how much of the walk is left beside the element on each side: a side with almost nothing is where
            # the walk STOPPED, not a boundary of the element (geNomad's in_seq_edge)
            walk_len = walk_lengths.get(seq_name, e)   # the SEQUENCE length, not the last gene's end
            flanks[(tag, pi)] = {"left_avail": s - 1, "right_avail": max(0, walk_len - e),
                                 "seq_name": seq_name, "elem_start": s, "elem_end": e}
            if pi == 0 and a.flank:
                for g in by_seq.get(seq_name, []):
                    if int(g["end"]) < s and int(g["end"]) >= s - a.flank:
                        flank_rows.append((tag, record_uid, host, "left flank (walk)", g,
                                           int(g["start"]) - s + 1, int(g["end"]) - s + 1))
            if pi == len(parts) - 1 and a.flank:
                for g in by_seq.get(seq_name, []):
                    if int(g["start"]) > e and int(g["start"]) <= e + a.flank:
                        flank_rows.append((tag, record_uid, host, "right flank (walk)", g,
                                           int(g["start"]) - s + 1 + offset, int(g["end"]) - s + 1 + offset))
            for g in genes:
                desc = "" if g.get("annotation_description") in (None, "NA") else g["annotation_description"]
                marker = "" if g.get("marker") in (None, "NA") else g["marker"]
                out_rows.append({
                    "element": tag, "record_uid": record_uid, "host": host, "part": part_note,
                    "gene": g["gene"], "start_in_element": int(g["start"]) - s + 1 + offset,
                    "end_in_element": int(g["end"]) - s + 1 + offset,
                    "strand": g["strand"], "length_bp": int(g["end"]) - int(g["start"]) + 1,
                    "length_aa": (int(g["end"]) - int(g["start"]) + 1) // 3 - 1,
                    "category": category(desc, marker, pfam.get(g["gene"], [])),
                    "virus_hallmark": int(g.get("virus_hallmark") or 0),
                    "uscg": int(g.get("uscg") or 0),
                    "pfam_domains": ";".join(pfam.get(g["gene"], [])),
                    "label": gene_label(pfam.get(g["gene"], []), desc,
                                        (int(g["end"]) - int(g["start"]) + 1) // 3 - 1),
                    "marker": marker, "description": desc,
                    "taxname": "" if g.get("taxname") in (None, "NA") else g["taxname"],
                })
            n_total += len(genes)
            offset += e - s + 1
        summary.append((tag, record_uid, host, offset, n_total,
                        sum(1 for r in out_rows if r["element"] == tag and r["virus_hallmark"]),
                        sum(1 for r in out_rows if r["element"] == tag and r["uscg"])))

    for tag, record_uid, host, part, g, gs, ge in flank_rows:
        desc = "" if g.get("annotation_description") in (None, "NA") else g["annotation_description"]
        marker = "" if g.get("marker") in (None, "NA") else g["marker"]
        aa = (int(g["end"]) - int(g["start"]) + 1) // 3 - 1
        out_rows.append({
            "element": tag, "record_uid": record_uid, "host": host, "part": part, "gene": g["gene"],
            "start_in_element": gs, "end_in_element": ge, "strand": g["strand"],
            "length_bp": int(g["end"]) - int(g["start"]) + 1, "length_aa": aa,
            "category": "flank", "virus_hallmark": int(g.get("virus_hallmark") or 0),
            "uscg": int(g.get("uscg") or 0), "pfam_domains": ";".join(pfam.get(g["gene"], [])),
            "label": gene_label(pfam.get(g["gene"], []), desc, aa), "marker": marker,
            "description": desc, "taxname": "" if g.get("taxname") in (None, "NA") else g["taxname"],
        })

    # what each element boundary IS: geNomad's provirus boundary with walk sequence beyond it, or the walk's end
    bpath = os.path.join(a.out, "fig_jumbo_phage_gene_map_boundaries.csv")
    with open(bpath, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["element", "part_index", "seq_name", "element_start_in_walk", "element_end_in_walk",
                    "walk_bp_left_of_element", "walk_bp_right_of_element"])
        for (tag, pi), f in sorted(flanks.items()):
            w.writerow([tag, pi, f["seq_name"], f["elem_start"], f["elem_end"],
                        f["left_avail"], f["right_avail"]])
    print(f"boundaries: {bpath}")

    cols = ["element", "record_uid", "host", "part", "gene", "start_in_element", "end_in_element", "strand",
            "length_bp", "length_aa", "category", "virus_hallmark", "uscg", "pfam_domains", "label",
            "marker", "description", "taxname"]
    path = os.path.join(a.out, "fig_jumbo_phage_gene_map_source_data.csv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in out_rows:
            w.writerow(r)
    print(f"source data: {path} ({len(out_rows)} genes)")
    for tag, uid, host, bp, n, hall, uscg in summary:
        print(f"  {tag:7} {uid:30} {bp:>7} bp  {n:>3} genes  {hall:>2} virus hallmarks  {uscg} USCG  {host}")
    cats: dict = {}
    for r in out_rows:
        cats[(r["element"], r["category"])] = cats.get((r["element"], r["category"]), 0) + 1
    for (el, c), n in sorted(cats.items()):
        print(f"    {el:7} {c:38} {n}")


if __name__ == "__main__":
    main()
