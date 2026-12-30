"""Phage-satellite screen, step 4b: structure-aided markers for the curated Saccharibacteria elements (plan
2026-11-09). CPR proteins are mostly Pfam-silent, so the satellite hallmarks are also read at the fold level from the
existing structure-aided annotation of the 21 curated LSR elements (curated_cpr/summary/2026-11-06_50c1fe7/
struct_annot/protein_annotation.tsv: hhblits 3 x UniRef30, ESMFold + foldseek vs PDB / AlphaFold-SwissProt / BFVD,
bench/curated_cpr_struct_annot.py). Each annotated protein belongs to the element's REPRESENTATIVE record
(annot_all_xs/elements.tsv `representative` = a record id of the cross-sample arm), which is one element of our
elements.tsv; the structure proteins (pyrodigal ORFs) are mapped onto our bakta proteins of that element by
coordinate overlap (>= 50 % of the shorter), and the category is also written for every other member of the same
mmseqs cluster (identical element in other samples / references).
Categories (the vocabulary of call_satellites.py): terS, terL, portal, capsid, tail, holin, prirep, alpA, int_tyr /
int_ser, regulator; from the annotation text, the best informative hhblits hit (probability >= 90) and the foldseek
fold (query TM >= 0.5, the script's own bar). Output <root>/struct_markers.tsv: element, protein, category, evidence.
usage: python bench/satellite_screen/struct_markers.py [--root DIR]
"""
import argparse, collections, csv, os, re

ap = argparse.ArgumentParser()
ap.add_argument("--root", default="/groups/banfield/projects/multienv/findel/satellites/2026-11-09")
a = ap.parse_args()
S = a.root
C = "/groups/banfield/projects/multienv/findel/curated_cpr/summary/2026-11-06_50c1fe7"

RX = [
    (re.compile(r"terminase,? small|small subunit.*terminase|terminase small subunit|\bTerS\b|gp1 with|Terminase_2|Terminase_4", re.I), "terS"),
    (re.compile(r"terminase,? large|large subunit.*terminase|large terminase|\bTerL\b", re.I), "terL"),
    (re.compile(r"portal protein|\bportal\b", re.I), "portal"),
    (re.compile(r"major capsid|capsid protein|\bcapsid\b|HK97", re.I), "capsid"),
    (re.compile(r"tail (?:tube|sheath|fiber|fibre|tape|protein|assembly)|tape measure|baseplate", re.I), "tail"),
    (re.compile(r"\bholin\b", re.I), "holin"),
    (re.compile(r"DNA primase|primase|Prim-Pol|PriCT|zf-CHC2|D5_N|replication initiat", re.I), "prirep"),
    (re.compile(r"\bAlpA\b|excisionase|\bXis\b", re.I), "alpA"),
    (re.compile(r"large serine recombinase|serine recombinase|resolvase|Recombinase", re.I), "int_ser"),
    (re.compile(r"tyrosine recombinase|phage integrase|site-specific integrase|Phage_integrase", re.I), "int_tyr"),
]


def cats_of(row):
    out = {}
    texts = [("annotation", row["annotation"] or ""), ("hhblits", row["hhblits_best"] or ""),
             ("pfam/bakta", (row["pfam"] or "") + " " + (row["bakta_product"] or ""))]
    for db in ("foldseek_pdb", "foldseek_swissprot"):
        t = row.get(db) or ""
        m = re.search(r"TM ([0-9.]+)", t)
        if m and float(m.group(1)) >= 0.5:
            texts.append((db, t))
    hh = row["hhblits_best"] or ""
    m = re.search(r"\| ([0-9.]+) %", hh)
    if m and float(m.group(1)) < 90:
        texts = [t for t in texts if t[0] != "hhblits"]
    named = (row["annotation"] or "") + " " + (row["pfam"] or "") + " " + (row["bakta_product"] or "")
    for src, t in texts:
        for rx, cat in RX:
            if rx.search(t) and cat not in out:
                # a fold-only hit on a protein that already carries a named HTH / recombinase domain is the shared
                # HTH fold, not a terminase: the small terminase's DNA-binding domain is an HTH too
                if src.startswith("foldseek") and cat in ("terS", "regulator") and re.search(r"HTH|helix-turn-helix|Resolvase|Recombinase|integrase", named, re.I):
                    continue
                out[cat] = f"{src}: {t[:80]}"
    if "int_ser" in out and "int_tyr" in out:
        del out["int_tyr"]
    return out


def main():
    rep = {r["element"]: r["representative"] for r in csv.DictReader(open(f"{C}/annot_all_xs/elements.tsv"), delimiter="\t")}
    mine = list(csv.DictReader(open(f"{S}/elements/elements.tsv"), delimiter="\t"))
    by_sv = {r["sv_id"]: r for r in mine if r["set"] == "curated_xs"}
    clusters = collections.defaultdict(list)
    for r in mine:
        clusters[r["cluster"]].append(r)
    prots = collections.defaultdict(list)
    for r in csv.DictReader(open(f"{S}/elements/proteins.tsv"), delimiter="\t"):
        prots[r["element"]].append(r)
    out, n_struct = [], 0
    for row in csv.DictReader(open(f"{C}/struct_annot/protein_annotation.tsv"), delimiter="\t"):
        cats = cats_of(row)
        if not cats:
            continue
        sv = rep.get(row["element"])
        el = by_sv.get(sv)
        if el is None:
            continue
        b, e = int(row["begin"]), int(row["end"])
        # our protein with the best overlap in the representative record
        best, bo = None, 0
        for p in prots[el["element"]]:
            ps, pe = int(p["start"]), int(p["end"])
            ov = min(e, pe) - max(b, ps) + 1
            if ov > bo:
                best, bo = p, ov
        if best is None or bo < 0.5 * min(e - b + 1, int(best["end"]) - int(best["start"]) + 1):
            continue
        n_struct += 1
        rank = best["rank"]
        for cat, ev in cats.items():
            # the same rank in every cluster member (identical elements share the gene order)
            for m in clusters[el["cluster"]]:
                target = next((p for p in prots[m["element"]] if p["rank"] == rank), None)
                if target and (m["element"] == el["element"] or m["set"].startswith("curated")):
                    out.append((m["element"], target["protein"], cat, f"{row['id']} {ev}"))
    with open(f"{S}/struct_markers.tsv", "w") as fh:
        fh.write("element\tprotein\tcategory\tevidence\n")
        for r in sorted(set(out)):
            fh.write("\t".join(r) + "\n")
    cnt = collections.Counter(r[2] for r in set(out))
    print(f"{n_struct} structure-annotated proteins mapped; categories over cluster members: {dict(cnt)}")


if __name__ == "__main__":
    main()
