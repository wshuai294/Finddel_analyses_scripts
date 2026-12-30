#!/usr/bin/env python3
"""The prophage set (bench/run_stress_cpr.sh PROPHAGE=1; simulate_is_family.py --prophages --prophage-kind ins
--att-list --circle-cn, 2026-10-04): prophage-like insertions whose att core length x circle copy number is a full
cross. Two mechanisms are scored cell by cell (FP_CATALOG M55: an att core >= ~30 bp hides the L junction's carriers;
M56: the free circle's reads trip the high-copy brake):
  (1) per caller, the evaluator's status of every prophage insertion in an att x cn table (TP / total; Finddel's
      LOWER_BOUND records are `partial`);
  (2) per Finddel record matched to a prophage insertion: FILTER, closure, size ratio, ALT identity to the truth's
      inserted sequence (best of the sequence as written and its rotation by the core: "O body" vs "body O" is one
      haplotype), the extension's carrier depth R/L and stop (extend.log / extended.tsv) at the site.
Writes <outroot>/<run>_prophage_events.tsv (one row per prophage insertion x caller: the source data of the
tables) and prints the tables.
Usage: summarize_stress_prophage.py <outroot> [run=stress_cpr]"""
import collections
import csv
import os
import re
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402

csv.field_size_limit(sys.maxsize)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def prophage_insertions(case_dir):
    """{start: dict(att, cn, size, seq, af)} of the prophage insertions (layout arrangement `pins`)."""
    pins = set()
    for r in csv.DictReader(open(os.path.join(case_dir, "layout.tsv")), delimiter="\t"):
        if r["arrangement"] == "pins":
            pins.add(int(r["start"]))
    out = {}
    for r in csv.DictReader(open(os.path.join(case_dir, "truth.tsv")), delimiter="\t"):
        if r["type"] == "INS" and int(r["start"]) in pins:
            out[int(r["start"])] = dict(att=int(r.get("att") or 0), cn=float(r.get("circle") or 0), size=int(r["size"]),
                                        seq=r["seq"].upper(), af=float(r["af"]))
    return out


def finddel_records(vcf):
    """{id: dict(pos, filter, info, alt)}"""
    recs = {}
    if not os.path.exists(vcf):
        return recs
    for line in open(vcf):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = {}
        for kv in f[7].split(";"):
            k, _, v = kv.partition("=")
            info[k] = v if _ else "1"
        recs[f[2]] = dict(pos=int(f[1]), filter=f[6], info=info, ref=f[3], alt=f[4])
    return recs


def alt_identity(alt_ins, truth, att):
    """1 - edits / max length between the record's inserted bases and the truth's, best of the truth as written and
    rotated by the core."""
    if not alt_ins or alt_ins.startswith("<"):
        return ""
    import edlib
    best = 0.0
    for t in {truth, truth[att:] + truth[:att]}:
        d = edlib.align(alt_ins, t, mode="NW", task="distance")["editDistance"]
        best = max(best, 1 - d / max(len(alt_ins), len(t)))
    return round(best, 4)


def extend_sites(arm_dir):
    """[(start, end, status, carrier R, carrier L)] of the rows the extension saw (extended.tsv + extend.log)."""
    depth = {}
    lp = os.path.join(arm_dir, "extend.log")
    if os.path.exists(lp):
        for line in open(lp):
            m = re.search(r"extend \S+:(\d+)-(\d+): .*carrier depth R/L (\S+)/(\S+?),", line)
            if m:
                depth[(int(m.group(1)), int(m.group(2)))] = (m.group(3), m.group(4))
    rows = []
    tp = os.path.join(arm_dir, "sim.extended.tsv")
    if os.path.exists(tp):
        for r in csv.DictReader(open(tp), delimiter="\t"):
            try:
                s, e = int(float(r["start"])), int(float(r["end"]))
            except (ValueError, KeyError):
                continue
            d = depth.get((s, e), ("", ""))
            rows.append((s, e, r.get("type", ""), r.get("status", ""), d[0], d[1]))
    return rows


def stop_class(status):
    s = status or ""
    if s.startswith("bridged"):
        return "bridged"
    if "brake-stopped" in s or "shared_sequence" in s:
        return "brake"
    if "self_copy" in s or "copy of itself" in s:
        return "self_copy"
    if "re-enters" in s or "landed" in s:
        return "landed"
    if "no_growth" in s or "no growth" in s:
        return "no_growth"
    return s.split(";")[0][:40]


def main():
    root = sys.argv[1]
    run = sys.argv[2] if len(sys.argv) > 2 else "stress_cpr"
    matches = naming.normalize_rows(list(csv.DictReader(open(os.path.join(root, f"{run}_matches.tsv")), delimiter="\t")))
    man = list(csv.DictReader(open(os.path.join(root, "manifest.tsv")), delimiter="\t"))
    case_dir = {os.path.basename(m["case_dir"].rstrip("/")): m["case_dir"] for m in man}
    out_rows = []
    for case, d in sorted(case_dir.items()):
        pro = prophage_insertions(d)
        recs = finddel_records(naming.find_vcf(os.path.join(d, "sim")))
        ext = extend_sites(d)
        for m in matches:
            if m["case"] != case or m["type"] != "INS" or int(m["start"]) not in pro:
                continue
            t = pro[int(m["start"])]
            row = dict(case=case, caller=m["caller"], start=int(m["start"]), att=t["att"], cn=t["cn"], af=t["af"],
                       size=t["size"], status=m["status"], call_id=m.get("call_id", ""), call_size=m.get("call_size", ""),
                       size_ratio=m.get("size_ratio", ""), filter="", closure="", alt_identity="", ext_status="",
                       ext_stop="", carrier_r="", carrier_l="")
            if m["caller"] == "Finddel":
                r = recs.get(m.get("call_id", ""))
                if r:
                    row["filter"] = r["filter"]; row["closure"] = r["info"].get("CLOSURE", "")
                    alt = r["alt"].split(",")[0]
                    if not alt.startswith("<") and alt[:1].upper() == r["ref"][:1].upper() and len(r["ref"]) == 1:
                        row["alt_identity"] = alt_identity(alt[1:].upper(), t["seq"], t["att"])
                # the extension row at the site: the one whose interval lies within the core + 300 bp of the truth
                near = [x for x in ext if x[2] in ("INS_PAIR", "INS", "REP_PAIR", "REP")
                        and abs(x[0] - row["start"]) <= t["att"] + 300]
                if near:
                    x = min(near, key=lambda x: abs(x[0] - row["start"]))
                    row["ext_status"] = x[3][:300]; row["ext_stop"] = stop_class(x[3])
                    row["carrier_r"], row["carrier_l"] = x[4], x[5]
            out_rows.append(row)
    cols = list(out_rows[0].keys()) if out_rows else []
    op = os.path.join(root, f"{run}_prophage_events.tsv")
    with open(op, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(out_rows)
    atts = sorted({r["att"] for r in out_rows}); cns = sorted({r["cn"] for r in out_rows})
    for caller in sorted({r["caller"] for r in out_rows}, key=lambda c: (c != "Finddel", c)):
        rs = [r for r in out_rows if r["caller"] == caller]
        tp = sum(r["status"] == "TP" for r in rs)
        print(f"\n== {caller}: prophage insertions TP {tp} / {len(rs)}  (cell = TP/total; Finddel: +p = LOWER_BOUND / partial)")
        print("att\\cn " + "".join(f"{c:>10}" for c in cns) + f"{'all':>10}")
        for a_ in atts:
            line = f"{a_:>6} "
            for c in cns + ["all"]:
                cell = [r for r in rs if r["att"] == a_ and (c == "all" or r["cn"] == c)]
                n_tp = sum(r["status"] == "TP" for r in cell); n_p = sum(r["status"] == "partial" for r in cell)
                s = f"{n_tp}/{len(cell)}" + (f"+{n_p}p" if caller == "Finddel" and n_p else "")
                line += f"{s:>10}"
            print(line)
        line = f"{'all':>6} "
        for c in cns:
            cell = [r for r in rs if r["cn"] == c]
            line += f"{sum(r['status'] == 'TP' for r in cell)}/{len(cell)}".rjust(10)
        print(line)
    fr = [r for r in out_rows if r["caller"] == "Finddel"]
    if fr:
        print("\n== Finddel: extension stop by att (bridged / brake / landed / other)")
        for a_ in atts:
            c = collections.Counter(r["ext_stop"] or "none" for r in fr if r["att"] == a_)
            print(f"  att {a_:>3}: " + ", ".join(f"{k} {v}" for k, v in c.most_common()))
        print("\n== Finddel: extension stop by circle cn")
        for c_ in cns:
            c = collections.Counter(r["ext_stop"] or "none" for r in fr if r["cn"] == c_)
            print(f"  cn {c_:>4}: " + ", ".join(f"{k} {v}" for k, v in c.most_common()))
        ids = [r["alt_identity"] for r in fr if r["status"] == "TP" and r["alt_identity"] != ""]
        if ids:
            ids = sorted(ids)
            print(f"\n== Finddel TP ALT identity to truth: n {len(ids)}, min {ids[0]}, median {ids[len(ids) // 2]}")
        print("\n== Finddel per event (case start att cn status filter closure size_ratio alt_id carrier R/L stop)")
        for r in sorted(fr, key=lambda r: (r["att"], r["cn"], r["case"])):
            print(f"  {r['case'][-2:]} {r['start']:>8} att {r['att']:>3} cn {r['cn']:>4} {r['status']:>9} {r['filter'] or '-':>12} "
                  f"{r['closure'] or '-':>13} {r['size_ratio'] or '-':>6} {r['alt_identity'] or '-':>6} "
                  f"{r['carrier_r'] or '-'}/{r['carrier_l'] or '-'} {r['ext_stop'] or '-'}")
    print(f"\nwrote {op}")


if __name__ == "__main__":
    main()
