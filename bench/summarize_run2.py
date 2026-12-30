"""What did Finddel find across the run2 metagenomes? Summary tables of the batch of scripts/run2_submit.sh.

Walks <root>/<sample>/phylum/<short>/ (one directory per contig, the contract of bench/run_contig.sh and
scripts/run_run2_contig_slurm.sh), reads every <short>.findel.vcf with bench/summarize_circular.read_vcf, joins
the contig's length / phylum / circularity from <root>/<sample>/contigs_meta.tsv (bench/select_run2_contigs.py)
and the depth it was run at from depth.tsv, and applies the "complete element" definition of
results/megap/summarize_megap.py: not BND, no LOWER_BOUND filter, not a DEL >= 100 kb. Annotation classes are
joined from annot/sv_annotation.profile.tsv when present (scripts/run_annotate_circular_slurm.sh).

Writes, under <root>/ (or --out prefix):
  summary_events.tsv       one row per VCF record (sample, contig, phylum, id, pos, type, size, filter, support, af, closure, ...)
  summary_per_contig.tsv   one row per contig: length, depth, phylum, records by type, complete, complete >= 10 kb, lower bounds, per Mb
  summary_per_sample.tsv   one row per sample: contigs planned / with a VCF, records, complete, complete >= 10 kb, Mb, per Mb
  summary_per_phylum.tsv   one row per phylum over all samples: the same, plus the number of samples
and prints the per-sample and per-phylum digests. Walks thousands of directories: run it through
scripts/run_summarize_run2_slurm.sh.

usage: summarize_run2.py <root> [-o out_prefix]
"""
from __future__ import annotations

import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from summarize_circular import TYPES, read_vcf  # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf


def is_complete(e: dict) -> bool:
    if e["type"] == "BND" or "LOWER_BOUND" in e["filter"]:
        return False
    if e["type"] == "DEL" and e["size"] >= 100000:
        return False
    return True


def event_size(e: dict) -> int:
    return max(e["size"], e["ins_size"])


def summarize(root: str, out: str):
    events, contigs, planned = [], [], []
    # samples stopped on purpose (shuai, 2026-09-24); a stopped sample's finished contigs are still summarised
    stop_path = os.path.join(root, "stopped.tsv")
    stopped = set(pd.read_csv(stop_path, sep="\t")["sample"]) if os.path.exists(stop_path) else set()
    for sample in sorted(os.listdir(root)):
        meta_path = os.path.join(root, sample, "contigs_meta.tsv")
        if not os.path.exists(meta_path):
            continue
        meta = pd.read_csv(meta_path, sep="\t", dtype={"short": str, "contig": str})
        meta_by_short = {r.short: r for r in meta.itertuples(index=False)}
        planned.append(dict(sample=sample, stopped=sample in stopped, contigs_planned=len(meta),
                            mb_planned=meta.length.sum() / 1e6))
        pdir = os.path.join(root, sample, "phylum")
        if not os.path.isdir(pdir):
            continue
        for short in sorted(os.listdir(pdir)):
            d = os.path.join(pdir, short)
            vcf = find_vcf(os.path.join(d, short))
            if not (os.path.isdir(d) and os.path.exists(vcf)):
                continue
            m = meta_by_short.get(short)
            ev = read_vcf(vcf, short)
            prof = os.path.join(d, "annot", "sv_annotation.profile.tsv")
            if os.path.exists(prof):
                p = pd.read_csv(prof, sep="\t", dtype=str)
                by_id = {r.sv_id: r for _, r in p.iterrows()} if "sv_id" in p.columns else {}
                for e in ev:
                    r = by_id.get(e["id"])
                    if r is not None:
                        for k in ("sv_class", "confidence", "mobility_edge", "key_genes"):
                            e[k] = r.get(k, "")
            for e in ev:
                e["sample"] = sample
                e["phylum"] = m.phylum if m is not None else ""
                e["complete"] = is_complete(e)
                e["event_bp"] = event_size(e)
            events += ev
            row = dict(sample=sample, contig=short, full_name=m.contig if m is not None else f"{sample}_{short}",
                       length=int(m.length) if m is not None else 0, circular=bool(m.circular) if m is not None else short.endswith("_C"),
                       phylum=m.phylum if m is not None else "", classification=m.classification if m is not None else "")
            dp = os.path.join(d, "depth.tsv")
            if os.path.exists(dp):
                t = pd.read_csv(dp, sep="\t")
                for c in ("depth_full", "depth_used", "subsampled"):
                    if c in t.columns:
                        row[c] = t.iloc[0][c]
            row["records"] = len(ev)
            for t_ in TYPES:
                row[t_] = sum(1 for e in ev if e["type"] == t_)
            comp = [e for e in ev if e["complete"]]
            row["complete"] = len(comp)
            row["complete_ge10kb"] = sum(1 for e in comp if event_size(e) >= 10000)
            row["complete_bp"] = sum(event_size(e) for e in comp)
            row["lower_bound"] = sum(1 for e in ev if "LOWER_BOUND" in e["filter"])
            row["largest_complete_bp"] = max((event_size(e) for e in comp), default=0)
            row["complete_per_mb"] = round(len(comp) / (row["length"] / 1e6), 2) if row["length"] else ""
            afs = pd.to_numeric(pd.Series([e["af"] for e in ev]), errors="coerce").dropna()
            row["af_median"] = round(afs.median(), 3) if len(afs) else ""
            contigs.append(row)

    ev_df = pd.DataFrame(events)
    ct_df = pd.DataFrame(contigs)
    ev_cols = ["sample", "contig", "phylum", "id", "pos", "type", "size", "ins_size", "event_bp", "complete", "filter",
               "support", "af", "spanning", "closure", "array", "partner", "sv_class", "confidence", "mobility_edge", "key_genes"]
    if len(ev_df):
        ev_df = ev_df.reindex(columns=[c for c in ev_cols if c in ev_df.columns])
    ev_df.to_csv(f"{out}_events.tsv", sep="\t", index=False)
    ct_df.to_csv(f"{out}_per_contig.tsv", sep="\t", index=False)
    print(f"wrote {out}_per_contig.tsv ({len(ct_df)} contigs) and {out}_events.tsv ({len(ev_df)} records)")
    if not len(ct_df):
        return

    def agg(g: pd.DataFrame) -> pd.Series:
        mb = g.length.sum() / 1e6
        return pd.Series(dict(contigs_with_vcf=len(g), circular=int(g.circular.sum()), mb=round(mb, 1),
                              records=int(g.records.sum()), complete=int(g.complete.sum()),
                              complete_ge10kb=int(g.complete_ge10kb.sum()), lower_bound=int(g.lower_bound.sum()),
                              BND=int(g.BND.sum()), complete_per_mb=round(g.complete.sum() / mb, 2) if mb else 0,
                              complete_per_mb_median=round(pd.to_numeric(g.complete_per_mb, errors="coerce").median(), 2),
                              largest_complete_bp=int(g.largest_complete_bp.max())))

    per_sample = ct_df.groupby("sample").apply(agg).reset_index()
    per_sample = pd.DataFrame(planned).merge(per_sample, on="sample", how="left")
    per_sample.to_csv(f"{out}_per_sample.tsv", sep="\t", index=False)
    per_phylum = ct_df.groupby("phylum").apply(agg).reset_index()
    per_phylum["samples"] = ct_df.groupby("phylum")["sample"].nunique().values
    per_phylum = per_phylum.sort_values("complete", ascending=False)
    per_phylum.to_csv(f"{out}_per_phylum.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
    print(f"\ncontigs planned {int(per_sample.contigs_planned.sum())}, with a VCF {len(ct_df)}, records {int(ct_df.records.sum())}, "
          f"complete {int(ct_df.complete.sum())} (>= 10 kb {int(ct_df.complete_ge10kb.sum())}), lower bounds {int(ct_df.lower_bound.sum())}, "
          f"BND {int(ct_df.BND.sum())}")
    print("records by type:", {t_: int(ct_df[t_].sum()) for t_ in TYPES})
    print("\nper sample:"); print(per_sample.to_string(index=False))
    print("\nper phylum:"); print(per_phylum.to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root")
    ap.add_argument("-o", "--out", default=None, help="output prefix (default <root>/summary)")
    a = ap.parse_args()
    summarize(a.root, a.out or os.path.join(a.root, "summary"))


if __name__ == "__main__":
    main()
