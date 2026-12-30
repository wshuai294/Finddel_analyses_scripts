#!/usr/bin/env python
"""Are the records of one compound haplotype linked? (M78, 2026-10-03)

Truth rows with a `hap` column (bench/simulate_is_family.py --compound-relatives) name the relative strain whose
haplotype the deletion belongs to. The VCF's INFO HAP (finddel refine, link_compound_haplotypes) names the group a
record was linked into. For every truth haplotype with >= 2 members: how many members have a matching record
(type, position within --tol, size within 10 %), whether the matched records share ONE HAP id, and whether that id
holds a record outside the haplotype (a wrong link). Also every VCF HAP group with no truth haplotype behind it.

Usage: hap_link_report.py <case_dir>... [--vcf sim.finddel.vcf] [--tol 50]
"""
import argparse
import sys
from pathlib import Path
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402


def load_truth(path):
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if "hap" not in header:
            return rows
        for line in fh:
            f = line.rstrip("\n").split("\t")
            d = dict(zip(header, f))
            if d.get("hap", ".") not in (".", ""):
                rows.append(dict(hap=d["hap"], type=d["type"], start=int(d["start"]), end=int(d["end"]), size=int(d["size"])))
    return rows


def load_vcf(path):
    recs = []
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in f[7].split(";"))
        if "LOWER_BOUND" in f[6]:
            continue
        recs.append(dict(id=f[2], pos=int(f[1]), end=int(info.get("END", f[1])), type=info.get("SVTYPE"),
                         svlen=abs(int(info.get("SVLEN", 0) or 0)), hap=info.get("HAP", ""), filt=f[6]))
    return recs


def match(t, recs, tol):
    for r in recs:
        if r["type"] != ("DEL" if t["type"] == "DEL" else r["type"]):
            continue
        if t["type"] == "DEL" and r["type"] == "DEL" and abs(r["pos"] - t["start"]) <= tol and abs(r["end"] - t["end"]) <= tol:
            return r
        if t["type"] == "INS" and r["type"] == "INS" and abs(r["pos"] - t["start"]) <= tol and abs(r["svlen"] - t["size"]) <= max(10, 0.1 * t["size"]):
            return r
    return None


def report(case, vcf_name, tol):
    truth = load_truth(Path(case) / "truth.tsv")
    recs = load_vcf(Path(naming.resolve_vcf(str(Path(case) / vcf_name))))
    by_hap = {}
    for t in truth:
        by_hap.setdefault(t["hap"], []).append(t)
    out = []
    truth_ids = set()
    for hap, members in sorted(by_hap.items()):
        hits = [match(t, recs, tol) for t in members]
        found = [h for h in hits if h is not None]
        ids = {h["hap"] for h in found if h["hap"]}
        truth_ids |= ids
        outside = [r for r in recs if r["hap"] and r["hap"] in ids and r not in found]
        if len(found) >= 2:
            status = "linked" if len(ids) == 1 and not outside and all(h["hap"] for h in found) else \
                     ("partly_linked" if ids else "unlinked")
        else:
            status = "one_record" if len(found) == 1 else "no_record"
        out.append(dict(case=Path(case).name, hap=hap, members=len(members), found=len(found), hap_ids=",".join(sorted(ids)) or ".",
                        outside=len(outside), status=status))
    stray = sorted({r["hap"] for r in recs if r["hap"] and r["hap"] not in truth_ids})
    return out, stray, len(by_hap)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cases", nargs="+")
    ap.add_argument("--vcf", default="sim.finddel.vcf", help="a case from before the rename holds sim.findel.vcf: either spelling is found")
    ap.add_argument("--tol", type=int, default=50)
    a = ap.parse_args(argv)
    rows, strays = [], {}
    for c in a.cases:
        r, stray, n = report(c, a.vcf, a.tol)
        rows += r
        strays[Path(c).name] = stray
    print("case\thap\tmembers\tfound\thap_ids\toutside\tstatus")
    for r in rows:
        print("\t".join(str(r[k]) for k in ("case", "hap", "members", "found", "hap_ids", "outside", "status")))
    tot = {}
    for r in rows:
        tot[r["status"]] = tot.get(r["status"], 0) + 1
    print("# haplotypes " + ", ".join(f"{k} {v}" for k, v in sorted(tot.items())), file=sys.stderr)
    for c, s in strays.items():
        print(f"# {c}: VCF HAP groups with no truth haplotype behind them: {len(s)}" + (" (" + ",".join(s) + ")" if s else ""), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
