#!/usr/bin/env python
"""The baseline `finddel crispr` is compared with: which new spacers of a sample have a target on a contig of the
sample's assembly when the contigs are searched alone, at the standard the elements are searched at (<= 2 edits
over the whole spacer, either strand, copies inside CRISPR arrays vetoed by the run's own veto)?

The run itself calls a spacer `in_reference` on an exact copy only (seeds are searched exactly), so "not on a
contig" in its tables includes spacers one or two mismatches away from a contig. This script closes that gap for a
comparison: blastn-short of every new spacer against the assembly, edits = mismatches + gap bases + unaligned
spacer ends.

Usage: bench/crispr_spacer_contig_baseline.py ROOT TAG [TAG ...] --out-dir DIR [--threads N] [--samples a,b]
  ROOT/<sample>/<tag>/<sample>.{spacers,arrays}.tsv (the first tag with a finished run per sample).
Writes DIR/<sample>.spacer_contig.tsv: spacer, status (the run's), place (the run's), contig_edits (0 / 1 / 2 or
empty = no copy outside arrays within 2 edits; `low_complexity` = not searched), contig, pos.
"""
import argparse
import collections
import functools
import glob
import os
import subprocess
import sys
import types

import pysam

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from crispr_seed_summary import place, rows          # noqa: E402
from finddel.crispr import protospacer_veto           # noqa: E402
from finddel.seedwalk import low_complexity           # noqa: E402

BLAST = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
MAX_EDITS = 2


def assembly_of(sample):
    if sample == "susan":
        return "/home/shuaiw/methylation/curation/data/susan/CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_scaffold.fa"
    hits = (glob.glob(f"/groups/banfield/projects/multienv/findel/public/*/{sample}/{sample}.hifiasm.p_ctg.rename.fa")
            + glob.glob(f"/home/shuaiw/borg/paper/run2/{sample}/{sample}.hifiasm.p_ctg.rename.fa"))
    return hits[0] if hits else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root")
    ap.add_argument("tags", nargs="+")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 4)))
    ap.add_argument("--samples", default="")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    want = set(a.samples.split(",")) if a.samples else None
    for d in sorted(glob.glob(f"{a.root}/*/")):
        sample = os.path.basename(d.rstrip("/"))
        tag = next((t for t in a.tags if os.path.exists(f"{d}{t}/{sample}.run.tsv")), None)
        asm = assembly_of(sample)
        if tag is None or asm is None or (want and sample not in want):
            continue
        pre = f"{d}{tag}/{sample}"
        new = [x for x in rows(pre + ".spacers.tsv") if x["new"] == "1"]
        seq = {x["spacer"]: x["seq"].upper() for x in new}
        searched = {k: v for k, v in seq.items() if not low_complexity(v)}
        arrays = [types.SimpleNamespace(repeat=r["repeat"].upper(), contig=r["contig"], start=int(r["start"]), end=int(r["end"]))
                  for r in rows(pre + ".arrays.tsv")]
        keep = protospacer_veto(arrays)
        work = f"{a.out_dir}/{sample}"
        with open(work + ".query.fa", "w") as fh:
            for i, (k, v) in enumerate(searched.items()):
                fh.write(f">q{i}\n{v}\n")
        names = list(searched)
        if not os.path.exists(work + ".db.nsq") and not glob.glob(work + ".db.*.nsq"):
            subprocess.run([f"{BLAST}/makeblastdb", "-in", asm, "-dbtype", "nucl", "-out", work + ".db"], check=True,
                           stdout=subprocess.DEVNULL)
        subprocess.run([f"{BLAST}/blastn", "-task", "blastn-short", "-word_size", "8", "-dust", "no", "-evalue", "1000",
                        "-max_target_seqs", "5000", "-num_threads", str(a.threads), "-query", work + ".query.fa", "-db", work + ".db",
                        "-outfmt", "6 qseqid stitle mismatch gaps qstart qend sstart send qlen", "-out", work + ".blast.tsv"],
                       check=True)
        fa = pysam.FastaFile(asm)
        contig = functools.lru_cache(maxsize=64)(lambda c: fa.fetch(c).upper())
        best = {}
        n_hits = n_array = 0
        for ln in open(work + ".blast.tsv"):
            q, title, mm, gaps, qs, qe, ss, se, ql = ln.rstrip("\n").split("\t")
            mm, gaps, qs, qe, ss, se, ql = map(int, (mm, gaps, qs, qe, ss, se, ql))
            edits = mm + gaps + (qs - 1) + (ql - qe)
            if edits > MAX_EDITS:
                continue
            name = names[int(q[1:])]
            if name in best and best[name][0] <= edits:
                continue
            ctg = title.split()[0]
            lead, trail = (qs - 1, ql - qe) if ss <= se else (ql - qe, qs - 1)
            lo, hi = min(ss, se) - 1 - lead, max(ss, se) + trail
            n_hits += 1
            if not keep(ctg, contig(ctg), max(lo, 0), hi, name):
                n_array += 1
                continue
            best[name] = (edits, ctg, lo + 1)
        out = work + ".spacer_contig.tsv"
        c = collections.Counter()
        with open(out, "w") as fh:
            fh.write("spacer\tstatus\tplace\tcontig_edits\tcontig\tpos\n")
            for x in new:
                k = x["spacer"]
                p = place(x["status"])
                b = best.get(k)
                ed = "low_complexity" if k not in searched else ("" if b is None else b[0])
                fh.write(f"{k}\t{x['status']}\t{p}\t{ed}\t{b[1] if b else ''}\t{b[2] if b else ''}\n")
                c[(p, "on_contig" if b else "no_contig")] += 1
        print(f"{sample} ({tag}): {len(new)} new spacers, {len(best)} with a copy on a contig within {MAX_EDITS} edits "
              f"({n_array} of {n_hits} candidate copies in arrays); run's place x baseline: "
              + ", ".join(f"{p}/{b} {n}" for (p, b), n in sorted(c.items())), flush=True)


if __name__ == "__main__":
    main()
