#!/usr/bin/env python
"""Classify every sequence-resolved record of ANY VCF with Finddel's tandem-repeat class (finddel/tandem.tandem_classes,
the function behind INFO TR_CLASS): Finddel's own VCFs, a competitor's, or a truth set (GIAB HG002 REF/ALT).

A record is (POS, REF, ALT) after its shared first base: reference bases POS+1 .. POS+len(REF)-1 replaced by
ALT[1:]. Symbolic / breakend records are `untested`. The ALT's per-base accuracy is the record's INFO ID_MEDIAN
when present (Finddel), else 1.0 (an assembled truth). One output row per record; `--info` carries INFO keys
through (e.g. REPTYPE for GIAB).

    python bench/tr_class_vcf.py --vcf x.vcf.gz --ref ref.fa --out x.trclass.tsv [--bed tier1.bed] [--info REPTYPE]
"""
import argparse
import gzip
import sys
from collections import defaultdict

import pysam

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.dirname(__import__("os").path.abspath(__file__))))
from finddel.tandem import tandem_classes  # noqa: E402
from finddel.vcf_out import MAX_SEQ  # noqa: E402


def _open(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def _bed(path):
    if not path:
        return None
    from intervaltree import IntervalTree
    t = defaultdict(IntervalTree)
    for ln in _open(path):
        if ln.startswith(("#", "track")) or not ln.strip():
            continue
        f = ln.split("\t")
        t[f[0]].addi(int(f[1]), int(f[2]))
    return t


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True, nargs="+")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--bed", help="keep records whose whole REF span lies in these regions (GIAB Tier1)")
    ap.add_argument("--contigs", nargs="*", help="only these contigs")
    ap.add_argument("--min-size", type=int, default=50)
    ap.add_argument("--pass-only", action="store_true")
    ap.add_argument("--info", nargs="*", default=[], help="INFO keys to carry into the table")
    a = ap.parse_args(argv)
    fa = pysam.FastaFile(a.ref)
    refs = set(fa.references)
    bed = _bed(a.bed)
    keep = set(a.contigs) if a.contigs else None
    recs = []                     # (vcf, chrom, pos, id, svtype, svlen, filter, info dict, event or None)
    for vcf in a.vcf:
        for ln in _open(vcf):
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            c, pos, rid, ref, alts, filt = f[0], int(f[1]), f[2], f[3], f[4], f[6]
            if keep is not None and c not in keep or c not in refs:
                continue
            if a.pass_only and filt not in ("PASS", "."):
                continue
            info = dict(kv.split("=", 1) if "=" in kv else (kv, "1") for kv in f[7].split(";"))
            alt = alts.split(",")[0]
            ev = None
            if not alt.startswith("<") and "[" not in alt and "]" not in alt and "." not in alt:
                if ref[0] == alt[0]:
                    ev = (pos, len(ref) - 1, alt[1:])
                else:                                   # no shared anchor: the base before POS anchors it
                    ev = (pos - 1, len(ref), alt)
                if max(ev[1], len(ev[2])) < a.min_size:
                    continue
                if max(ev[1], len(ev[2])) > MAX_SEQ:      # finddel vcf writes these symbolic: untested there too
                    ev = None
            elif "SVLEN" in info:
                try:
                    if abs(int(info["SVLEN"].split(",")[0])) < a.min_size:
                        continue
                except ValueError:
                    pass
            if bed is not None:
                end = pos + len(ref) - 1
                if not any(iv.begin <= pos - 1 and end <= iv.end for iv in bed[c].overlap(pos - 1, end)):
                    continue
            sid = float(info["ID_MEDIAN"]) if "ID_MEDIAN" in info else 1.0
            recs.append((vcf, c, pos, rid, info.get("SVTYPE", ""), info.get("SVLEN", ""), filt, info,
                         None if ev is None else ev + (sid,)))
    res = [None] * len(recs)
    by_c = defaultdict(list)
    for k, r in enumerate(recs):
        if r[8] is not None:
            by_c[r[1]].append(k)
    for c, ks in by_c.items():
        seq = fa.fetch(c)
        for k, cl in zip(ks, tandem_classes(seq, [recs[k][8] for k in ks])):
            res[k] = cl
        print(f"[tr_class_vcf] {c}: {len(ks)} record(s)", file=sys.stderr)
    cols = ["vcf", "chrom", "pos", "id", "svtype", "svlen", "filter", "del_len", "ins_len", "tr_class", "kind",
            "unit", "array_start", "array_end", "copy_change", "identity", "frac"] + a.info
    with open(a.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        for r, cl in zip(recs, res):
            ev = r[8]
            row = [r[0], r[1], r[2], r[3], r[4], r[5], r[6],
                   "" if ev is None else ev[1], "" if ev is None else len(ev[2])]
            if ev is None:
                row += ["untested"] + [""] * 7
            elif cl is None:
                row += ["none"] + [""] * 7
            else:
                row += [cl.cls, cl.kind, cl.unit, cl.start, cl.end, cl.delta,
                        "" if cl.identity is None else round(cl.identity, 4), "" if cl.frac is None else cl.frac]
            row += [r[7].get(k, "") for k in a.info]
            out.write("\t".join(map(str, row)) + "\n")
    print(f"[tr_class_vcf] {len(recs)} record(s) -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
