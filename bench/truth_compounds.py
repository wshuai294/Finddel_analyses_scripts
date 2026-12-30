#!/usr/bin/env python
"""Compound-haplotype hypotheses of the curated truth set (results/mac_truth_v1), after the first audit.

A read carries every operation of its haplotype. When the candidate union describes a haplotype of several nearby
operations only operation by operation, each single-operation haplotype is carried by no read and the audit calls it
FALSE (`no_read`), whoever reported it: susan 2832_L 22389 (DEL 146 bp + INS 282 bp 40 bp apart, 19 reads, written
as a DEL and an INS by sniffles2 / cuteSV / SVIM and as one REP with the insert at the wrong end by Finddel), 1119_L
166173 (three deletions 957 / 1,074 / 403 bp of the same 3 reads). The rubric is frozen; the candidate set was
incomplete. This step adds the compound: within one site, hypotheses whose intervals are disjoint (gap <= --max-gap)
and that share >= --min-shared read names (INFO READS: the caller-free scan and Finddel write them) are linked; each
connected group becomes a copy of its members with a shared INFO HAP, which bench/audit_records.py tests as one
haplotype (build_haps siblings). The single-operation hypotheses stay; bench/build_truth.py lets the alleles compete.

Writes per contig cand/<c>/compound.vcf, compound_records.tsv, compound_map.tsv (id site type pos end size callers
members). Usage: truth_compounds.py --root results/mac_truth_v1 --contigs done_v1.tsv
"""
import argparse
import collections
import os

import pandas as pd


def parse_info(s):
    d = {}
    for it in s.split(";"):
        if "=" in it:
            k, v = it.split("=", 1)
            d[k] = v
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--root", required=True)
    ap.add_argument("--contigs", required=True)
    ap.add_argument("--min-shared", type=int, default=2)
    ap.add_argument("--max-gap", type=int, default=1000)
    a = ap.parse_args()
    n_groups = 0
    for c in pd.read_csv(a.contigs, sep="\t", dtype=str).contig:
        cd = os.path.join(a.root, "cand", c)
        recs, header = {}, []
        for line in open(os.path.join(cd, "neutral.vcf")):
            if line.startswith("#"):
                header.append(line)
                continue
            f = line.rstrip("\n").split("\t")
            info = parse_info(f[7])
            recs[f[2]] = dict(f=f, info=info, pos=int(f[1]), end=int(info.get("END", f[1])),
                              reads=set(x for x in info.get("READS", "").split("|") if x))
        cmap = pd.read_csv(os.path.join(cd, "caller_map.tsv"), sep="\t", dtype=str).set_index("id")
        sites = pd.read_csv(os.path.join(cd, "sites.tsv"), sep="\t", dtype=str, keep_default_na=False)
        vcf_rows, rec_rows, map_rows = [], [], []
        for _, s in sites.iterrows():
            ids = [x.split(":")[0] for x in s.hypotheses.split(",") if x]
            ids = [i for i in ids if len(recs[i]["reads"]) >= a.min_shared]
            parent = {i: i for i in ids}

            def find(i):
                while parent[i] != i:
                    i = parent[i]
                return i
            for x in range(len(ids)):
                for y in range(x + 1, len(ids)):
                    p, q = recs[ids[x]], recs[ids[y]]
                    lo, hi = (p, q) if p["pos"] <= q["pos"] else (q, p)
                    gap = hi["pos"] - lo["end"]
                    if 0 <= gap <= a.max_gap and len(p["reads"] & q["reads"]) >= a.min_shared:
                        parent[find(ids[x])] = find(ids[y])
            groups = collections.defaultdict(list)
            for i in ids:
                groups[find(i)].append(i)
            k = 0
            for g in groups.values():
                if len(g) < 2:
                    continue
                g = sorted(g, key=lambda i: recs[i]["pos"])
                # a member overlapping an earlier one is another allele of the same stretch, not part of this haplotype
                keep = [g[0]]
                for i in g[1:]:
                    if recs[i]["pos"] > recs[keep[-1]]["end"]:
                        keep.append(i)
                if len(keep) < 2:
                    continue
                k += 1
                n_groups += 1
                hap = f"C{s.site}_{k}"
                for m, i in enumerate(keep, 1):
                    cid = f"{s.site}_c{k}{'abcdefghij'[m - 1]}"
                    f = list(recs[i]["f"])
                    f[2] = cid
                    info = ";".join(x for x in f[7].split(";") if not x.startswith("HAP="))
                    f[7] = info + f";HAP={hap}"
                    vcf_rows.append("\t".join(f))
                    rec_rows.append(f"{c}\t{cid}\t{os.path.abspath(os.path.join(cd, 'compound.vcf'))}")
                    r = cmap.loc[i]
                    map_rows.append(f"{cid}\t{s.site}\t{r.type}\t{r.pos}\t{r.end}\t{r['size']}\t{r.callers}\t{','.join(keep)}")
        with open(os.path.join(cd, "compound.vcf"), "w") as fh:
            fh.write("".join(header) + "".join(r + "\n" for r in sorted(vcf_rows, key=lambda r: int(r.split("\t")[1]))))
        with open(os.path.join(cd, "compound_records.tsv"), "w") as fh:
            fh.write("contig\tid\tvcf\n" + "".join(r + "\n" for r in rec_rows))
        with open(os.path.join(cd, "compound_map.tsv"), "w") as fh:
            fh.write("id\tsite\ttype\tpos\tend\tsize\tcallers\tmembers\n" + "".join(r + "\n" for r in map_rows))
        if map_rows:
            print(f"{c}: {len(map_rows)} compound members ({', '.join(r.split(chr(9))[0] + '=' + r.split(chr(9))[7] for r in map_rows)})")
    print(f"{n_groups} compound groups")


if __name__ == "__main__":
    main()
