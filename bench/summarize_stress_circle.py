#!/usr/bin/env python3
"""The circle set (bench/run_stress_cpr.sh CIRCLES=1; simulate_is_family.py --prophages / --circle-only / --is-circles /
--tandem-controls, 2026-09-25): elements that are also free circles, read by reads that wrap around the circle
(`circle<k>_<n>`). Read element by element and record by record:
  (1) the circle test: every truth event of the case (the circle set's elements AND the 70 base events, which never
      circulate) against the CIRCULAR flag of the Finddel record the evaluator matched to it, with CIRC_READS /
      CIRC_OTHER / CIRC_STATUS; by class (prophage_ins, prophage_del, tandem_control, IS, ordinary) and circle copy
      number. A flag on a record of a non-circulating event, or on a record matched to no event, is a false circle.
  (2) the calls at a circle's junction (evaluator status circle_junction), per caller, and the circle-only sites.
  (3) circle reads in Finddel's rows: every row the VCF writes (refine_status not repeat / mixed / shared_segment /
      graph_unsupported / graph_duplicate, support >= min support) that holds a circle read, and every extension walk that CHOSE a
      circle read (extended.recruited.tsv chosen = 1), with the matched insertion's size ratio: a walk that reaches
      the element's end can follow a circle read back into its start instead of into the host flank.
  (4) recall / precision of the indel calls by class (the evaluator's tables), every caller.
Writes <outroot>/stress_circle_elements.tsv (one row per truth event x Finddel record) and prints the tables.
Usage: summarize_stress_circle.py <outroot> [run=stress_cpr] [min_support=2]"""
import collections
import csv
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402

DROPPED = {"repeat", "mixed", "explained", "shared_segment", "partial_operations", "graph_unsupported", "graph_duplicate"}
CIRC_KEYS = ("CIRCULAR", "CIRC_READS", "CIRC_OTHER", "CIRC_LINEAR", "CIRC_STATUS", "CIRC_CONTIG")


def read_vcf(path):
    """{record id: dict(pos, end, type, filter, CIRC fields)}; `has_circ` = the VCF carries the CIRC header."""
    recs, has_circ = {}, False
    if not os.path.exists(path):
        return recs, has_circ
    for line in open(path):
        if line.startswith("##INFO=<ID=CIRC_STATUS"):
            has_circ = True
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = {}
        for kv in f[7].split(";"):
            k, _, v = kv.partition("=")
            info[k] = v if _ else "1"
        recs[f[2]] = dict(pos=int(f[1]), end=int(info.get("END", f[1])), type=info.get("SVTYPE", ""), filter=f[6],
                          **{k: info.get(k, "") for k in CIRC_KEYS})
    return recs, has_circ


def element_classes(case_dir):
    """{(type, start, end): class} from truth.tsv + layout.tsv (the analysed fragment is the whole host: fragments 1)."""
    kinds = {}
    for r in csv.DictReader(open(os.path.join(case_dir, "layout.tsv")), delimiter="\t"):
        if r["arrangement"] in ("pins", "pdel", "conly", "tandem"):
            kinds[(int(r["start"]), int(r["end"]))] = r["arrangement"]
    name = {"pins": "prophage_ins", "pdel": "prophage_del", "conly": "circle_only", "tandem": "tandem_control"}
    out = {}
    for r in csv.DictReader(open(os.path.join(case_dir, "truth.tsv")), delimiter="\t"):
        key = (r["type"], int(r["start"]), int(r["end"]))
        k = kinds.get((int(r["start"]), int(r["end"])))
        cls = name[k] if k else ("IS" if r["family"].startswith("IS_") else "ordinary")
        # the run2 false-circle structures (simulate_is_family.py --foreign-dimers / --partial-copy / --dup-events /
        # --related-circles, 2026-09-26): truth column `arch`
        arch = r.get("arch") or "base"
        if arch in ("foreign_dimer", "partial_copy"):
            cls = f"{cls}+{arch}"
        elif arch != "base":
            cls = arch
        out[key] = dict(cls=cls,
                        circle=float(r.get("circle") or 0), att=int(r.get("att") or 0), size=int(r["size"]),
                        singleton=r.get("singleton", "0") == "1")
    return out


def main():
    root = sys.argv[1]
    run = sys.argv[2] if len(sys.argv) > 2 else "stress_cpr"
    min_sup = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    matches = naming.normalize_rows(list(csv.DictReader(open(os.path.join(root, f"{run}_matches.tsv")), delimiter="\t")))
    calls = naming.normalize_rows(list(csv.DictReader(open(os.path.join(root, f"{run}_calls.tsv")), delimiter="\t")))
    cases = sorted({m["case"] for m in matches})
    rows, any_circ = [], False
    census_rows, census_walks = [], []
    for case in cases:
        d = os.path.join(root, case)
        cls = element_classes(d)
        recs, has_circ = read_vcf(naming.find_vcf(os.path.join(d, "sim")))
        any_circ |= has_circ
        matched_ids = set()
        for m in matches:
            if m["case"] != case or m["caller"] != "Finddel":
                continue
            key = (m["type"], int(m["start"]), int(m["end"]))
            c = cls.get(key, dict(cls="?", circle=0.0, att=0, size=int(m["size"]), singleton=False))
            rec = recs.get(m["call_id"], {}) if m["call_id"] else {}
            matched_ids.add(m["call_id"])
            rows.append(dict(case=case, cls=c["cls"], type=m["type"], start=m["start"], end=m["end"], size=m["size"], circle=c["circle"],
                             att=c["att"], status=m["status"], call_id=m["call_id"], call_type=m["call_type"], size_ratio=m["size_ratio"],
                             **{k: rec.get(k, "") for k in CIRC_KEYS}))
        # records matched to no truth event (FP / duplicate / mistyped / circle_junction) carry a flag too
        for rid, rec in recs.items():
            if rid in matched_ids or rec["CIRCULAR"] != "1":
                continue
            st = next((c["status"] for c in calls if c["case"] == case and c["caller"] == "Finddel" and c["id"] == rid), "not_scored")
            rows.append(dict(case=case, cls="unmatched_record", type=rec["type"], start=rec["pos"], end=rec["end"], size="", circle=0.0,
                             att=0, status=st, call_id=rid, call_type=rec["type"], size_ratio="", **{k: rec.get(k, "") for k in CIRC_KEYS}))
        # (3) circle reads in the reported rows and in the extension walks
        ref_p = os.path.join(d, "sim.refined.tsv")
        if os.path.exists(ref_p):
            for r in csv.DictReader(open(ref_p), delimiter="\t"):
                if r.get("refine_status") in DROPPED or int(float(r["support"] or 0)) < min_sup or r.get("edge", "0") not in ("0", "0.0", ""):
                    continue
                reads = [x for x in (r["reads"] or "").split(",") if x]
                nc = sum(x.startswith("circle") for x in reads)
                if nc:
                    census_rows.append((case, r["type"], r["start"], r["end"], r["support"], nc, len(reads), r.get("refine_status", "")))
        rec_p = os.path.join(d, "sim.extended.recruited.tsv")
        if os.path.exists(rec_p):
            walks = collections.Counter()
            for r in csv.DictReader(open(rec_p), delimiter="\t"):
                if r["chosen"] == "1" and r["read"].startswith("circle"):
                    walks[(r["site"], r["allele"], r["side"])] += 1
            for (site, allele, side), n in sorted(walks.items()):
                census_walks.append((case, site, allele, side, n))
    out = os.path.join(root, "stress_circle_elements.tsv")
    cols = ["case", "cls", "type", "start", "end", "size", "circle", "att", "status", "call_id", "call_type", "size_ratio", *CIRC_KEYS]
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    # (1) the circle test
    print("(1) circle test, Finddel records matched to truth events (flag = CIRCULAR; reads = CIRC_READS)")
    if not any_circ:
        print("    the VCFs carry no CIRC fields (code before the circle test): nothing to score")
    else:
        tab = collections.defaultdict(lambda: collections.Counter())
        for r in rows:
            if r["cls"] == "unmatched_record":
                continue
            circ = "circulating" if float(r["circle"]) > 0 else "not_circulating"
            grp = (r["cls"], r["type"], f"cn={float(r['circle']):g}")
            if not r["call_id"]:
                tab[grp]["no_record"] += 1
            elif r["CIRC_STATUS"] == "":
                tab[grp]["not_tested"] += 1
            else:
                tab[grp]["flag" if r["CIRCULAR"] == "1" else r["CIRC_STATUS"]] += 1
            tab[("ALL", circ, "")]["flag" if r["CIRCULAR"] == "1" else ("no_record" if not r["call_id"] else (r["CIRC_STATUS"] or "not_tested"))] += 1
        keys = ["flag", "below_support", "none", "reference_junction", "not_tested", "no_record"]
        print("    " + "\t".join(["class", "type", "cn"] + keys))
        for grp in sorted(tab):
            print("    " + "\t".join(list(grp) + [str(tab[grp][k]) for k in keys]))
        print("    circulating elements, one line each:")
        for r in rows:
            if float(r["circle"]) > 0:
                print(f"      {r['case']} {r['cls']} {r['type']} {r['start']}-{r['end']} size {r['size']} cn {float(r['circle']):g}: "
                      f"{r['status']} {r['call_id'] or '-'} {r['call_type'] or ''} ratio {r['size_ratio'] or '-'} "
                      f"CIRC_READS={r['CIRC_READS'] or '-'} CIRC_OTHER={r['CIRC_OTHER'] or '-'} "
                      f"CIRC_LINEAR={r['CIRC_LINEAR'] or '-'} status={r['CIRC_STATUS'] or '-'}")
        arch_rows = [r for r in rows if "+" in r["cls"] or r["cls"] in ("tandem_duplication", "related_circle")]
        if arch_rows:
            print("    the run2 false-circle structures, one line each (expected: no flag unless the element circulates;"
                  " a related-circle insertion never larger than its element):")
            for r in arch_rows:
                print(f"      {r['case']} {r['cls']} {r['type']} {r['start']}-{r['end']} size {r['size']} cn {float(r['circle']):g}: "
                      f"{r['status']} {r['call_id'] or '-'} {r['call_type'] or ''} ratio {r['size_ratio'] or '-'} "
                      f"flag={'Y' if r['CIRCULAR'] == '1' else '-'} CIRC_READS={r['CIRC_READS'] or '-'} CIRC_OTHER={r['CIRC_OTHER'] or '-'} "
                      f"CIRC_LINEAR={r['CIRC_LINEAR'] or '-'} status={r['CIRC_STATUS'] or '-'}")
        false = [r for r in rows if r["CIRCULAR"] == "1" and float(r["circle"]) == 0]
        print(f"    false circles (CIRCULAR on a record of a non-circulating event or of no event): {len(false)}")
        for r in false:
            print(f"      {r['case']} {r['cls']} {r['type']} {r['start']}-{r['end']} {r['call_id']} ({r['status']}) CIRC_READS={r['CIRC_READS']} "
                  f"CIRC_OTHER={r['CIRC_OTHER']}")
    # (2) calls at circle junctions
    print("\n(2) calls at a circulating element's junction (evaluator status circle_junction), per caller:")
    cj = collections.Counter((c["caller"], c["type"]) for c in calls if c["status"] == "circle_junction")
    for (caller, t), n in sorted(cj.items()):
        print(f"    {caller}\t{t}\t{n}")
    if not cj:
        print("    none")
    # (3) circle reads in Finddel's rows and walks
    print(f"\n(3) reported Finddel rows holding circle reads: {len(census_rows)}")
    for case, t, s, e, sup, nc, nr, rs in census_rows:
        print(f"    {case} {t} {s}-{e} support {sup}: {nc} of {nr} listed reads are circle reads (refine {rs or '-'})")
    print(f"    extension walks that chose circle reads: {len(census_walks)}")
    for case, site, allele, side, n in census_walks:
        print(f"    {case} {site} allele {allele or '-'} side {side}: {n} circle reads chosen")
    # (4) indel recall / precision by class
    print("\n(4) indel calls by class (evaluator statuses), every caller:")
    by = collections.defaultdict(collections.Counter)
    cls_of = {}
    for case in cases:
        for key, c in element_classes(os.path.join(root, case)).items():
            cls_of[(case, *key)] = c["cls"]
    for m in matches:
        k = (m["caller"], cls_of.get((m["case"], m["type"], int(m["start"]), int(m["end"])), "?"))
        by[k][m["status"]] += 1
    print("    caller\tclass\tn\tTP\tpartial\timprecise\tmistyped\tFN\trecall")
    for (caller, c), cnt in sorted(by.items()):
        n = sum(cnt.values())
        print(f"    {caller}\t{c}\t{n}\t{cnt['TP']}\t{cnt['partial']}\t{cnt['imprecise']}\t{cnt['mistyped']}\t{cnt['FN']}\t{cnt['TP'] / n:.3f}")
    st = collections.defaultdict(collections.Counter)
    for c in calls:
        st[c["caller"]][c["status"]] += 1
    print("    caller\tTP\tFP\timprecise\tmistyped\tduplicate\tcircle_junction\tprecision_strict")
    for caller, cnt in sorted(st.items()):
        den = cnt["TP"] + cnt["FP"] + cnt["imprecise"] + cnt["mistyped"] + cnt["duplicate"]
        print(f"    {caller}\t{cnt['TP']}\t{cnt['FP']}\t{cnt['imprecise']}\t{cnt['mistyped']}\t{cnt['duplicate']}\t{cnt['circle_junction']}\t"
              f"{cnt['TP'] / den if den else float('nan'):.3f}")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
