"""Compare SV caller VCFs (sniffles2, cuteSV, SVIM) with Finddel candidates on one dataset.

All output coordinates 0-based (VCF POS is converted at import). Prints every caller call >= min_size
and, for each Finddel candidate, which callers found something of the same type within `tol` bp.
Usage: python bench/compare_calls.py --finddel candidates.tsv --vcf sniffles=a.vcf --vcf cutesv=b.vcf --vcf svim=c.vcf [--min-size 1000] [--tol 1000]
"""
import argparse
import gzip
import re

import pandas as pd


def read_vcf(path, min_size, min_qual=0):
    rows = []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            chrom, pos1, vid, ref, alt, qual, flt, info = f[:8]
            inf = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in info.split(";"))
            svtype = inf.get("SVTYPE", "")
            if not svtype:
                svtype = "DEL" if len(ref) > len(alt) else "INS"
            svlen = inf.get("SVLEN")
            if svlen is None:
                svlen = len(alt) - len(ref)
            svlen = abs(int(str(svlen).split(",")[0]))
            end = int(inf.get("END", int(pos1) + (svlen if svtype == "DEL" else 0)))
            if svlen < min_size and svtype not in ("BND", "TRA"):
                continue
            q = float(qual) if qual not in (".", "") else float("nan")
            if q == q and q < min_qual:
                continue
            support = inf.get("SUPPORT") or inf.get("RE") or inf.get("SUPPORT_READS") or ""
            af = inf.get("AF") or inf.get("VAF") or ""
            rows.append(dict(contig=chrom, start=int(pos1) - 1, end=end - 1 if svtype == "DEL" else int(pos1) - 1,
                             type=svtype, size=svlen, qual=q, filter=flt, support=support, af=af, id=vid))
    return pd.DataFrame(rows, columns=["contig", "start", "end", "type", "size", "qual", "filter", "support", "af", "id"])


def same_type(findel_type, caller_type):
    if "DEL" in findel_type:
        return caller_type == "DEL"
    if "INS" in findel_type or "CLIP" in findel_type:
        return caller_type in ("INS", "BND", "DUP")
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--finddel", required=True, help="Finddel candidate TSV (big-events output)")
    ap.add_argument("--vcf", action="append", default=[], help="name=path")
    ap.add_argument("--min-size", type=int, default=1000)
    ap.add_argument("--tol", type=int, default=1000)
    ap.add_argument("--min-support", type=int, default=2)
    a = ap.parse_args()

    fd = pd.read_csv(a.finddel, sep="\t")
    fd = fd[(fd.edge == 0) & (fd.support >= a.min_support)].sort_values("start")
    calls = {}
    for spec in a.vcf:
        name, path = spec.split("=", 1)
        calls[name] = read_vcf(path, a.min_size)
        print(f"\n== {name}: {len(calls[name])} calls >= {a.min_size} bp (0-based)")
        if len(calls[name]):
            print(calls[name][["contig", "start", "end", "type", "size", "qual", "filter", "support", "af"]].to_string(index=False))

    print(f"\n== Finddel candidates (non-edge, support >= {a.min_support}) vs callers (match: same class within {a.tol} bp)")
    out = []
    for r in fd.itertuples():
        row = dict(start=int(r.start), end=int(r.end), type=r.type, size=int(r["size"]) if hasattr(r, "size") and not isinstance(r.size, int) else int(r.size), support=int(r.support))
        for name, df in calls.items():
            hit = df[(df.contig == r.contig) & ((df.start - r.start).abs() <= a.tol) & df.type.apply(lambda t: same_type(r.type, t))]
            row[name] = ",".join(f"{t}:{s}" for t, s in zip(hit.type, hit["size"])) if len(hit) else "-"
        out.append(row)
    print(pd.DataFrame(out).to_string(index=False))
    print("\n== caller calls with no Finddel candidate within tol")
    for name, df in calls.items():
        for c in df.itertuples():
            near = fd[(fd.contig == c.contig) & ((fd.start - c.start).abs() <= a.tol)]
            if not len(near):
                print(f"  {name}: {c.contig} {c.start}-{c.end} {c.type} {c.size} qual={c.qual} support={c.support}")


if __name__ == "__main__":
    main()
