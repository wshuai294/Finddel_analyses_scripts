#!/usr/bin/env python
"""One table over every genome that went through bench/crispr_prophage_reads.py: does the array gain spacers at the
leader end, and do the new spacers match a polymorphic prophage of the same genome?

Per genome x array with a leader side (--dirs: one or more output folders of crispr_prophage_reads.py):

  leader_reads            reads holding the leader flank
  reads_new               reads whose first spacer(s) from the leader are absent from the assembly
  new_spacers             distinct new leader spacers
  new_vs_own_prophage     of those, matching (<= 2 edits) a polymorphic viral record (>= 5 kb) of the same genome
  reads_new_vs_prophage   reads with a new leader spacer against such a record
  prophage, f_occupied    the record most of those reads match, its fraction of cells (attL / attR against attB)
  sum_new                 f(reads with a new leader spacer against it) + f(occupied)
  flank_new / flank_ref   median identity over 2 kb of flank outside the array, reads with new leader spacers against
                          the others (the same clone or a relative)
  call                    "yes": >= 3 reads and >= 2 distinct new leader spacers against an own polymorphic prophage, and the
                          new-spacer reads are the clone (flank identity >= 0.998 or within 0.001 of the others);
                          "weak": >= 2 reads with one; "relative": the new-spacer reads are a relative; "no" otherwise

Usage: python bench/crispr_prophage_scan_summary.py --screen DIR --dirs DIR/reads_all DIR/reads --out scan_summary.tsv
"""
import argparse
import collections
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from crispr_prophage_screen import tsv_rows, write_tsv  # noqa: E402


def parse_order(order):
    out = []
    for tok in order.split():
        m = re.match(r"([an]\d+)(?:\[(.*)\])?$", tok)
        if m:
            out.append((m.group(1), [t for t in (m.group(2) or "").split(";") if t]))
    return out


def median(v):
    return round(sorted(v)[len(v) // 2], 5) if v else ""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--screen", required=True)
    ap.add_argument("--dirs", nargs="+", required=True, help="later folders win when a genome is in several")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ginfo = {g["genome"]: g for g in tsv_rows(f"{a.screen}/genomes.tsv")}
    where = {}
    for d in a.dirs:
        for g in sorted(os.listdir(d)):
            if os.path.exists(f"{d}/{g}/array_reads.tsv") and g in ginfo:
                where[g] = f"{d}/{g}"
    rows = []
    for g, gdir in sorted(where.items()):
        ori = {o["array"]: o for o in tsv_rows(f"{gdir}/arrays_oriented.tsv")}
        reads = list(tsv_rows(f"{gdir}/array_reads.tsv"))
        pro = {p["record"]: p for p in tsv_rows(f"{gdir}/prophage_states.tsv")}
        tax = ginfo[g]["taxonomy"].split(";")
        name = next((t[3:] for t in reversed(tax) if len(t) > 3), "")
        for arr, o in ori.items():
            if not o["leader"]:
                continue
            rs = [r for r in reads if r["array"] == arr and r["side"] == o["leader"]]
            new, per_rec, n_new, n_vs = {}, collections.Counter(), 0, 0
            for r in rs:
                toks = parse_order(r["order"])[:int(r["n_new_leader"])]
                n_new += bool(toks)
                recs = set()
                for lab, t in toks:
                    p = [x[2:] for x in t if x.startswith("P:")]
                    new[lab] = new.get(lab, False) or bool(p)
                    recs.update(p)
                n_vs += bool(recs)
                for x in recs:
                    per_rec[x] += 1
            idn = [float(r["flank2k_identity"]) for r in rs if r.get("flank2k_identity") and int(r["n_new_leader"]) > 0]
            idr = [float(r["flank2k_identity"]) for r in rs if r.get("flank2k_identity") and int(r["n_new_leader"]) == 0]
            top = per_rec.most_common(1)[0][0] if per_rec else ""
            occ = pro.get(top, {}).get("f_occupied", "")
            k_vs = sum(new.values())
            fn, fr = median(idn), median(idr)
            clone = fn == "" or fn >= 0.998 or (fr != "" and fn >= fr - 0.001)
            if n_vs >= 3 and k_vs >= 2:
                call = "yes" if clone else "relative"
            elif n_vs >= 2:
                call = "weak" if clone else "relative"
            else:
                call = "no"
            rows.append(dict(genome=g, category=ginfo[g]["category"], sample=ginfo[g]["sample"], taxon=name,
                             array=arr.split("|")[1], leader=o["leader"], leader_basis=o["basis"],
                             cas_pfam=o["cas_pfam"], n_repeats=o["n_repeats"], leader_reads=len(rs), reads_new=n_new,
                             new_spacers=len(new), new_vs_own_prophage=k_vs, reads_new_vs_prophage=n_vs,
                             prophage=top, prophage_kb=round(int(pro[top]["seq_len"]) / 1000, 1) if top in pro else "",
                             f_occupied=occ, sum_new=round(per_rec[top] / len(rs) + float(occ), 3) if occ not in ("", "nan") and rs else "",
                             flank_new=fn, flank_ref=fr, viral_records=len(pro), call=call))
    fields = list(rows[0].keys())
    write_tsv(a.out, rows, fields)
    by = collections.defaultdict(list)
    for r in rows:
        by[r["genome"]].append(r)
    best = {"yes": 3, "relative": 2, "weak": 1, "no": 0}
    gcall = {g: max((r["call"] for r in rs), key=best.get) for g, rs in by.items()}
    print(f"{len(where)} genomes read, {len(by)} with an oriented array; genomes by best call: "
          f"{dict(collections.Counter(gcall.values()))}")
    print(f"genomes with reads carrying new leader spacers (>= 3 reads): "
          f"{sum(1 for rs in by.values() if any(r['reads_new'] >= 3 for r in rs))}")
    for r in sorted(rows, key=lambda r: (-best[r["call"]], -r["reads_new_vs_prophage"])):
        if r["call"] != "no":
            print(f"  {r['call']:8s} {r['genome']:26s} {r['array']:3s} {r['taxon'][:30]:30s} reads {r['leader_reads']:4d} "
                  f"new {r['reads_new']:4d} new spacers {r['new_spacers']:3d} vs own prophage {r['new_vs_own_prophage']:3d} "
                  f"({r['reads_new_vs_prophage']} reads) {r['prophage']} {r['prophage_kb']} kb occ {r['f_occupied']} "
                  f"sum {r['sum_new']} flank {r['flank_new']} / {r['flank_ref']}")


if __name__ == "__main__":
    csv.field_size_limit(1 << 30)
    main()
