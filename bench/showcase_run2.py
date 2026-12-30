"""Showcase of the run2 batch: per annotation class (plasmid, prophage, ICE, integrative element, IS, defense island, ...)
the longest InDel that is both read-solid and annotation-solid (shuai, 2026-09-23: "对于每种类型，plasmid prophage ice 等，
找出最长而且可靠的indel，注释它们的基因，做出图"). Same procedure as the susan showcase
(results/susan_nc/audit/2026-09-22_showcase/README.md):

  select   per sample, over the contigs that already have a final VCF: complete INS / DEL / REP (not LOWER_BOUND, DEL <
           100 kb), FILTER PASS, SUPPORT >= 5, SPANNING >= 3, size >= 1 kb -> <out>/<sample>/candidates.vcf (IDs rewritten
           to <contig>__<id>, because finddel annotate keys by ID and IDs repeat across contigs) + candidates.tsv
  pick     after `finddel annotate` on candidates.vcf: per class the N longest with annotation confidence high (medium for
           defense_island / other_accessory, which never reach high) -> <out>/<sample>/records.tsv for
           bench/audit_records.py and <out>/picked.tsv over all samples
  table    after the audits: the longest RELIABLE per class -> <out>/showcase_table.tsv (+ runner-ups and their verdicts)

usage: showcase_run2.py select --root ROOT --out OUT [samples...]
       showcase_run2.py pick   --out OUT [--per-class 3]
       showcase_run2.py table  --out OUT
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from audit_records import event_size, load_vcf  # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import vcf_globs

ROOT = "/groups/banfield/projects/multienv/findel/results/run2"
MEDIUM_OK = ("defense_island", "other_accessory")


def candidate(r) -> bool:
    if r["svtype"] not in ("INS", "DEL", "REP") or r["lower_bound"] or r["alt"].startswith("<"):
        return False
    if r["svtype"] == "DEL" and r["end"] - r["pos"] + 1 >= 100000:
        return False
    if r["filter"] != "PASS" or r["support"] < 5 or int(r["info"].get("SPANNING", 0) or 0) < 3:
        return False
    return event_size(r) >= 1000


def select(root: str, out: str, samples: list[str]):
    samples = samples or sorted(s for s in os.listdir(root) if os.path.isdir(os.path.join(root, s, "phylum")))
    for s in samples:
        vcfs = sorted([v for p in vcf_globs(os.path.join(root, s, "phylum", "*", "*")) for v in glob.glob(p)])
        header, body, rows = [], [], []
        for v in vcfs:
            short = os.path.basename(os.path.dirname(v))
            if not header:                                     # every per-contig VCF carries the whole assembly's header
                header = [l for l in open(v) if l.startswith("#")]
            keep = {r["id"] for r in load_vcf(v) if candidate(r)}
            for line in open(v):
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if f[2] in keep:
                    f[2] = f"{short}__{f[2]}"
                    body.append("\t".join(f) + "\n")
            for r in load_vcf(v):
                if r["id"] in keep:
                    rows.append(dict(sample=s, contig=short, id=r["id"], uid=f"{short}__{r['id']}", svtype=r["svtype"],
                                     pos=r["pos"], end=r["end"], size=event_size(r), support=r["support"],
                                     spanning=r["info"].get("SPANNING", ""), af=r["info"].get("AF", ""),
                                     closure=r["info"].get("CLOSURE", "")))
        d = os.path.join(out, s)
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "candidates.vcf"), "w") as fh:
            fh.writelines(header)
            fh.writelines(body)
        write_tsv(os.path.join(d, "candidates.tsv"), rows)
        print(f"{s}: {len(vcfs)} contigs with a VCF, {len(rows)} candidates, {sum(r['size'] for r in rows) / 1e6:.2f} Mb")


def write_tsv(path, rows, fields=None):
    fields = fields or (list(rows[0].keys()) if rows else ["sample"])
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader(); w.writerows(rows)


def read_tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t")) if os.path.exists(path) else []


def pick(out: str, per_class: int):
    allrows = []
    for d in sorted(glob.glob(os.path.join(out, "*", "candidates.tsv"))):
        s = os.path.basename(os.path.dirname(d))
        cand = {r["uid"]: r for r in read_tsv(d)}
        prof = read_tsv(os.path.join(os.path.dirname(d), "annot", "sv_annotation.profile.tsv"))
        for p in prof:
            c = cand.get(p["sv_id"])
            if c is None:
                continue
            allrows.append(dict(c, sv_class=p.get("sv_class", ""), confidence=p.get("confidence", ""),
                                mobility_edge=p.get("mobility_edge", ""), key_genes=p.get("key_genes", ""),
                                notes=p.get("notes", "")[:300]))
        print(f"{s}: {len(cand)} candidates, {len(prof)} annotated")
    ok = [r for r in allrows if r["confidence"] == "high" or (r["sv_class"] in MEDIUM_OK and r["confidence"] == "medium")]
    picked = []
    for cls in sorted({r["sv_class"] for r in ok}):
        if cls in ("", "unclassified"):
            continue
        rs = sorted((r for r in ok if r["sv_class"] == cls), key=lambda r: -int(r["size"]))[:per_class]
        for rank, r in enumerate(rs, 1):
            picked.append(dict(r, class_rank=rank))
    write_tsv(os.path.join(out, "annotated_candidates.tsv"), allrows)
    write_tsv(os.path.join(out, "picked.tsv"), picked)
    for s in sorted({r["sample"] for r in picked}):
        write_tsv(os.path.join(out, s, "records.tsv"), [r for r in picked if r["sample"] == s],
                  ["contig", "id", "sv_class", "class_rank", "size"])
    by = {}
    for r in allrows:
        by[(r["sv_class"], r["confidence"])] = by.get((r["sv_class"], r["confidence"]), 0) + 1
    print("annotated candidates by class / confidence:", dict(sorted(by.items())))
    for r in picked:
        print(f"  {r['sv_class']:22s} #{r['class_rank']} {r['sample']} {r['contig']} {r['id']} {r['svtype']} "
              f"{int(r['size']):>7d} bp  reads {r['support']} AF {r['af']} conf {r['confidence']}  {r['key_genes'][:70]}")


def table(out: str):
    picked = read_tsv(os.path.join(out, "picked.tsv"))
    audits = {}
    for a in glob.glob(os.path.join(out, "*", "audit", "audit.tsv")):
        s = a.split(os.sep)[-3]
        for r in read_tsv(a):
            audits[(s, r["contig"], r["id"])] = r
    rows = []
    for p in picked:
        a = audits.get((p["sample"], p["contig"], p["id"]), {})
        rows.append(dict(p, verdict=a.get("verdict", "NOT_AUDITED"), flags=a.get("flags", ""),
                         junction_n995=a.get("junction_n995", ""), alt_full=a.get("alt_full", ""),
                         alt_id_median=a.get("alt_id_median", ""), af_indep=a.get("af_indep", "")))
    best = []
    for cls in sorted({r["sv_class"] for r in rows}):
        rs = sorted((r for r in rows if r["sv_class"] == cls), key=lambda r: -int(r["size"]))
        good = [r for r in rs if r["verdict"] == "RELIABLE"] or [r for r in rs if r["verdict"] == "CREDIBLE"]
        for r in rs:
            r["pick"] = "yes" if good and r is good[0] else ""
        best += rs
    write_tsv(os.path.join(out, "showcase_table.tsv"), best)
    for r in best:
        print(f"{'*' if r['pick'] else ' '} {r['sv_class']:22s} {r['sample']:18s} {r['contig']:8s} {r['id']:18s} "
              f"{r['svtype']} {int(r['size']):>7d} bp  {r['verdict']:12s} {r['flags'][:60]}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["select", "pick", "table"])
    ap.add_argument("samples", nargs="*")
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--out", default=os.path.join(ROOT, "showcase"))
    ap.add_argument("--per-class", type=int, default=3)
    a = ap.parse_intermixed_args()
    if a.step == "select":
        select(a.root, a.out, a.samples)
    elif a.step == "pick":
        pick(a.out, a.per_class)
    else:
        table(a.out)


if __name__ == "__main__":
    main()
