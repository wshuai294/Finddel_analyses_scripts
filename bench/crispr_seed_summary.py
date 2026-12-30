#!/usr/bin/env python
"""One row per sample and run of `finddel crispr`: where the spacers were found, new and old apart.

Usage: bench/crispr_seed_summary.py ROOT TAG [TAG ...] [-o summary.tsv]
  ROOT/<sample>/<tag>/<sample>.{spacers,elements,sites,run}.tsv (scripts/crispr_sample_submit.sh's layout).
A spacer's place is its seed status: `contig` (an exact copy outside arrays on a contig of the assembly), `record`
(inside the inserted sequence of an InDel record), `element` (on an element walked from the raw reads), `low_depth`
(on reads, fewer than min support across the seed), `short_reads` (only on reads too short to start a walk),
`none` (no copy outside arrays anywhere), `low_complexity` (not searched).
"""
import argparse
import csv
import glob
import os

PLACE = {"in_reference": "contig", "in_record": "record", "element": "element", "low_depth": "low_depth",
         "not_walked": "short_reads", "no_reads": "none", "low_complexity": "low_complexity", "too_short": "none"}
ORDER = ["contig", "record", "element", "low_depth", "short_reads", "none", "low_complexity"]


def rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def place(status):
    for part in reversed(status.split(";")):
        if part in PLACE:
            return PLACE[part]
    return "none"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root"); ap.add_argument("tags", nargs="+"); ap.add_argument("-o", "--out")
    a = ap.parse_args()
    out = []
    for tag in a.tags:
        for sp in sorted(glob.glob(f"{a.root}/*/{tag}/*.spacers.tsv")):
            pre = sp[:-len(".spacers.tsv")]
            sample = os.path.basename(pre)
            if not os.path.exists(pre + ".run.tsv"):
                continue
            spacers, els, sites = rows(sp), rows(pre + ".elements.tsv"), rows(pre + ".sites.tsv")
            run = {r["key"]: r["value"] for r in rows(pre + ".run.tsv")}
            arrays = rows(pre + ".arrays.tsv")
            row = dict(sample=sample, tag=tag, genomes=len({x["genome"] for x in arrays}),
                       clean_arrays=sum(1 for x in arrays if x["status"] == "clean"),
                       tandem_repeat_arrays=sum(1 for x in arrays if x["status"] == "tandem_repeat"))
            for kind, flag in (("new", "1"), ("old", "0")):
                sub = [x for x in spacers if x["new"] == flag]
                n = len(sub)
                counts = {k: 0 for k in ORDER}
                for x in sub:
                    counts[place(x["status"])] += 1
                found = counts["contig"] + counts["record"] + counts["element"]
                row[f"{kind}_spacers"] = n
                row[f"{kind}_placed"] = found
                row[f"{kind}_placed_pct"] = round(100 * found / n, 1) if n else ""
                for k in ORDER:
                    row[f"{kind}_{k}"] = counts[k]
            row.update(elements=len(els), circular=sum(1 for e in els if e["topology"] == "circular"),
                       circular_proven=sum(1 for e in els if e["topology"] == "circular" and e["circ_status"] == "circular"),
                       # what the assembly holds of the elements already (elements.tsv asm_* columns; blank for a
                       # run older than the columns): a seed no contig holds does not make the element new
                       elements_no_contig=sum(1 for e in els if e["asm_cover"] in ("0", "0.0")) if els and "asm_cover" in els[0] else "",
                       circular_proven_no_contig=sum(1 for e in els if e["topology"] == "circular" and e["circ_status"] == "circular"
                                                     and e["asm_cover"] in ("0", "0.0")) if els and "asm_cover" in els[0] else "",
                       prophage_class=sum(1 for e in els if e.get("class") == "prophage"),
                       element_kb=round(sum(int(e["length"]) for e in els) / 1000, 1),
                       elements_with_caveat=sum(1 for e in els if e.get("caveat")),
                       integrated_forms=sum(1 for e in els if e["boundary"] == "circle+junctions"),
                       sites=len(sites), sites_contig=sum(1 for x in sites if x["boundary"] == "contig"),
                       sites_contig_fragment=sum(1 for x in sites if x["boundary"] == "contig_fragment"),
                       sites_record=sum(1 for x in sites if x["boundary"] == "record"),
                       sites_unresolved=sum(1 for x in sites if x["boundary"] == "unresolved"),
                       walks=run.get("walks", ""), seconds=run.get("seconds_total", ""), end_trim=run.get("end_trim", ""))
            out.append(row)
    if not out:
        raise SystemExit("no finished run under " + a.root)
    cols = list(out[0])
    lines = ["\t".join(cols)] + ["\t".join(str(r.get(c, "")) for c in cols) for r in out]
    text = "\n".join(lines) + "\n"
    if a.out:
        with open(a.out, "w") as fh:
            fh.write(text)
    print(text, end="")


if __name__ == "__main__":
    main()
