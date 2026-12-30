"""What did Finddel find on the batch dataset? Summary tables of one versioned run of scripts/batch_submit.sh.

Walks <run>/<category>/<genome_id>/<genome_id>.finddel.vcf, or .findel.vcf in a run from before the rename (the contract of scripts/run_batch_finddel_slurm.sh and
bench/run_contig.sh), joins each genome's sample / contig / length / phylum / classification from
batch/<category>/manifest.tsv (bench/batch_select_genomes.py) and the depth it was run at from depth.tsv, and applies
the "complete element" definition of bench/summarize_run2.py (results/megap/summarize_megap.py): not BND, no
LOWER_BOUND filter, not a DEL >= 100 kb. read_vcf is the one of the attic's bench/summarize_circular.py
(backup/repo_attic_2026-10-14), kept here so the script is self-contained.

Writes, under <run>/ (or --out prefix):
  summary_events.tsv        one row per VCF record (category, sample, genome_id, phylum, id, pos, type, size, filter, support, af, ...)
  summary_per_genome.tsv    one row per genome with a VCF: length, depth, phylum, records by type, complete, complete >= 10 kb, lower bounds, per Mb
  summary_per_category.tsv  one row per category: genomes planned / with a VCF, records, complete, complete >= 10 kb, Mb, per Mb
  summary_per_phylum.tsv    one row per phylum: the same, plus the number of samples and the category
When <genome_id>/annot/ exists (scripts/run_batch_annotate_slurm.sh), every record carries its class, confidence,
mobility_edge (an integrase / transposase / recombinase at a terminus), T4SS and CONJscan gene counts, relaxase, oriT,
and every genome / category counts its long complete InDels (INS / DEL / REP >= 10 kb): annotated, mobility gene at an
end, T4SS inside.
and prints the per-category and per-phylum digests.

usage: summarize_batch.py <run dir> [--batch <batch root>] [--annot <folder>] [-o out_prefix]
"""
from __future__ import annotations

import argparse
import os
import re
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402

TYPES = ["DEL", "INS", "REP", "INV", "DUP", "BND"]
MANIFEST_DTYPES = {"genome_id": str, "contig": str, "sample": str}


def info(field: str, key: str) -> str:
    m = re.search(rf"(?:^|;){key}=([^;]+)", field)
    return m.group(1) if m else ""


def read_vcf(path: str, genome_id: str) -> list[dict]:
    rows = []
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 8:
            continue
        svlen = info(f[7], "SVLEN")
        inslen = info(f[7], "INSLEN")
        try:
            size = abs(int(svlen)) if svlen else 0
        except ValueError:
            size = 0
        rows.append(dict(genome_id=genome_id, id=f[2], pos=int(f[1]), type=info(f[7], "SVTYPE") or "NA", size=size,
                         ins_size=int(inslen) if inslen.isdigit() else 0, filter=f[6],
                         support=info(f[7], "SUPPORT"), af=info(f[7], "AF"), spanning=info(f[7], "SPANNING"),
                         closure=info(f[7], "CLOSURE"), id_median=info(f[7], "ID_MEDIAN"),
                         array=info(f[7], "ARRAY"), partner=info(f[7], "PARTNER")))
    return rows


def is_complete(e: dict) -> bool:
    if e["type"] == "BND" or "LOWER_BOUND" in e["filter"]:
        return False
    if e["type"] == "DEL" and e["size"] >= 100000:
        return False
    return True


def event_size(e: dict) -> int:
    return max(e["size"], e["ins_size"])


def summarize(run: str, batch: str, out: str, annot: str = "annot"):
    events, genomes, planned = [], [], []
    for cat in sorted(os.listdir(run)):
        man_path = os.path.join(batch, cat, "manifest.tsv")
        cdir = os.path.join(run, cat)
        if not (os.path.isdir(cdir) and os.path.exists(man_path)):
            continue
        man = pd.read_csv(man_path, sep="\t", dtype=MANIFEST_DTYPES)
        by_gid = {r.genome_id: r for r in man.itertuples(index=False)}
        planned.append(dict(category=cat, genomes_planned=len(man), samples_planned=man["sample"].nunique(),
                            mb_planned=round(man.length.sum() / 1e6, 1)))
        for gid in sorted(os.listdir(cdir)):
            d = os.path.join(cdir, gid)
            vcf = naming.find_vcf(os.path.join(d, gid))   # either spelling: runs from before the rename hold .findel.vcf
            if not (os.path.isdir(d) and os.path.exists(vcf)):
                continue
            m = by_gid.get(gid)
            ev = read_vcf(vcf, gid)
            # annotation (scripts/run_batch_annotate_slurm.sh -> finddel annotate): class, mobility gene at an end, T4SS
            prof = os.path.join(d, annot, "sv_annotation.profile.tsv")
            full = os.path.join(d, annot, "sv_annotation.tsv")
            if os.path.exists(prof) and os.path.exists(full):
                pt = pd.read_csv(prof, sep="\t", dtype=str).fillna("")
                ft = pd.read_csv(full, sep="\t", dtype=str).fillna("")
                by_id = {naming.normalize_id(r["sv_id"]): r for _, r in pt.iterrows()}   # annotation tables of old runs hold the old ids
                fby_id = {naming.normalize_id(r["sv_id"]): r for _, r in ft.iterrows()}
                for e in ev:
                    k = naming.normalize_id(e["id"])   # the lookup key only: the id written to the tables is the VCF's own
                    r, f = by_id.get(k), fby_id.get(k)
                    e["annotated"] = r is not None
                    if r is not None:
                        for k in ("sv_class", "confidence", "mobility_edge", "key_genes"):
                            e[k] = r.get(k, "")
                    if f is not None:
                        for k in ("n_t4ss", "n_relaxase", "n_integrase", "n_transposase", "gn_conjscan_genes", "n_cds",
                                  "mobility_edge_gene", "mobility_edge_dist", "has_orit"):
                            e[k] = f.get(k, "")
            for e in ev:
                e["category"] = cat
                e["sample"] = m.sample if m is not None else ""
                e["phylum"] = m.phylum if m is not None else ""
                e["complete"] = is_complete(e)
                e["event_bp"] = event_size(e)
            events += ev
            row = dict(category=cat, sample=m.sample if m is not None else "", genome_id=gid,
                       contig=m.contig if m is not None else gid, length=int(m.length) if m is not None else 0,
                       phylum=m.phylum if m is not None else "", classification=m.classification if m is not None else "")
            dp = os.path.join(d, "depth.tsv")
            if os.path.exists(dp):
                t = pd.read_csv(dp, sep="\t")
                for c in ("depth_full", "depth_used", "subsampled"):
                    if c in t.columns:
                        row[c] = t.iloc[0][c]
            row["records"] = len(ev)
            row["pass"] = sum(1 for e in ev if e["filter"] == "PASS")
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
            # long complete InDels (INS / DEL / REP >= 10 kb): annotated, with a mobility gene at an end, with a T4SS
            long_ = [e for e in comp if event_size(e) >= 10000 and e["type"] in ("INS", "DEL", "REP")]
            row["long_indels"] = len(long_)
            row["long_annotated"] = sum(1 for e in long_ if e.get("annotated"))
            row["long_mobility_edge"] = sum(1 for e in long_ if e.get("mobility_edge", "") not in ("", "nan"))
            row["long_t4ss"] = sum(1 for e in long_ if str(e.get("n_t4ss", "0")).isdigit() and int(e.get("n_t4ss", "0")) > 0)
            genomes.append(row)

    ev_df = pd.DataFrame(events)
    g_df = pd.DataFrame(genomes)
    ev_cols = ["category", "sample", "genome_id", "phylum", "id", "pos", "type", "size", "ins_size", "event_bp", "complete",
               "filter", "support", "af", "id_median", "spanning", "closure", "array", "partner", "annotated", "sv_class",
               "confidence", "mobility_edge", "mobility_edge_gene", "mobility_edge_dist", "n_t4ss", "gn_conjscan_genes",
               "n_relaxase", "has_orit", "n_integrase", "n_transposase", "n_cds", "key_genes"]
    if len(ev_df):
        ev_df = ev_df.reindex(columns=[c for c in ev_cols if c in ev_df.columns])
    ev_df.to_csv(f"{out}_events.tsv", sep="\t", index=False)
    g_df.to_csv(f"{out}_per_genome.tsv", sep="\t", index=False)
    print(f"wrote {out}_per_genome.tsv ({len(g_df)} genomes) and {out}_events.tsv ({len(ev_df)} records)")
    if not len(g_df):
        return

    def agg(g: pd.DataFrame) -> pd.Series:
        mb = g.length.sum() / 1e6
        return pd.Series(dict(genomes_with_vcf=len(g), samples=g["sample"].nunique(), mb=round(mb, 1),
                              records=int(g.records.sum()), pass_=int(g["pass"].sum()), complete=int(g.complete.sum()),
                              complete_ge10kb=int(g.complete_ge10kb.sum()), lower_bound=int(g.lower_bound.sum()),
                              **{t_: int(g[t_].sum()) for t_ in TYPES},
                              complete_per_mb=round(g.complete.sum() / mb, 2) if mb else 0,
                              complete_per_mb_median=round(pd.to_numeric(g.complete_per_mb, errors="coerce").median(), 2),
                              genomes_with_complete=int((g.complete > 0).sum()),
                              long_indels=int(g.long_indels.sum()), long_annotated=int(g.long_annotated.sum()),
                              long_mobility_edge=int(g.long_mobility_edge.sum()), long_t4ss=int(g.long_t4ss.sum()),
                              largest_complete_bp=int(g.largest_complete_bp.max())))

    per_cat = g_df.groupby("category").apply(agg).reset_index()
    per_cat = pd.DataFrame(planned).merge(per_cat, on="category", how="left").fillna(0)
    for c in per_cat.columns:
        if c not in ("category", "mb_planned", "mb", "complete_per_mb", "complete_per_mb_median"):
            per_cat[c] = per_cat[c].astype(int)
    per_cat.to_csv(f"{out}_per_category.tsv", sep="\t", index=False)
    per_phy = g_df.groupby(["category", "phylum"]).apply(agg).reset_index().sort_values(["category", "complete"], ascending=[True, False])
    per_phy.to_csv(f"{out}_per_phylum.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
    print(f"\ngenomes planned {int(per_cat.genomes_planned.sum())}, with a VCF {len(g_df)}, records {int(g_df.records.sum())} "
          f"(PASS {int(g_df['pass'].sum())}), complete {int(g_df.complete.sum())} (>= 10 kb {int(g_df.complete_ge10kb.sum())}), "
          f"lower bounds {int(g_df.lower_bound.sum())}, BND {int(g_df.BND.sum())}")
    print("\nper category:"); print(per_cat.to_string(index=False))
    print("\nper phylum:"); print(per_phy.to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", help="batch/runs/<tag>")
    ap.add_argument("--batch", default="/groups/banfield/projects/multienv/findel/batch", help="batch root with <category>/manifest.tsv")
    ap.add_argument("--annot", default="annot", help="annotation folder in <genome_id>/ (annot_ge1kb: the human >= 1 kb pass)")
    ap.add_argument("-o", "--out", default=None, help="output prefix (default <run>/summary, <run>/summary_<annot> for another --annot)")
    a = ap.parse_args()
    run = a.run.rstrip("/")
    default = os.path.join(run, "summary" if a.annot == "annot" else f"summary_{a.annot}")
    summarize(run, a.batch, a.out or default, a.annot)


if __name__ == "__main__":
    main()
