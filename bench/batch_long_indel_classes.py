"""Element classes of the long complete InDels of batch runs: the per-record table and the class-count table.

Reads <run>/summary_events.tsv of bench/summarize_batch.py (one row per VCF record, joined to the finddel annotate
class of scripts/run_batch_annotate_slurm.sh) and keeps the long InDels with the definition of summarize_batch.py:
complete (not BND, no LOWER_BOUND, not a DEL >= 100 kb), type INS / DEL / REP, event_bp = max(|SVLEN|, INSLEN) >=
--min-bp, annotated (records with a symbolic <INS> / <REP> ALT carry no sequence and have no class).

Writes, per category and size cut:
  <out>/<category>_long_indels_annotated.tsv        (cut 10 kb; the other cuts get _ge<k>kb in the name)
  <out>/summary_long_indel_classes.tsv              one column per (category, cut): genomes analysed (genomes with
                                                    such elements), then the record count of every element class
"genomes analysed" = genomes with a final VCF (summary_per_genome.tsv); "with such elements" = genomes with >= 1
annotated long record. ICE_conjugative and plasmid share one row, as in the 2026-11-05 table.

event_bp is summarize_batch's event size max(|SVLEN|, INSLEN), the value the cut is applied to; mobility_edge is the
annotate string (terminus and distance); key_genes is top_products of <genome_id>/annot/sv_annotation.tsv (bakta
products, a hypothetical protein named by its Pfam domains). Reproduces the class counts of
batch/runs/2026-11-05_a2a5675/summary_long_indel_classes.tsv exactly from that run's annotations (2026-11-07); its
hand-made per-record tables mix conventions (REP event_bp = INSLEN, CPR key_genes = the profile's).
A cut below the annotation's minlen (scope.txt; 10 kb in the 2026-11-05 run) undercounts: give it only to a run
annotated that low.

usage: batch_long_indel_classes.py --run <run>:<category>[:<label>[:<min_bp>,...[:<annot folder>]]] ... -o <dir>
       (min_bp default 10000; several cuts give one column each, "<label> >= <k> kb")
"""
from __future__ import annotations

import argparse
import os

import pandas as pd

ROWS = [("ICE or plasmid (conjugative)", ("ICE_conjugative", "plasmid")), ("phage satellite", ("phage_satellite",)),
        ("prophage", ("prophage",)),
        ("integrative element", ("integrative_element",)), ("IS transposon", ("IS_transposon",)),
        ("defense island", ("defense_island",)), ("other accessory", ("other_accessory",)),
        ("unclassified", ("unclassified",))]
COLS = ["genome_id", "id", "type", "pos", "event_bp", "filter", "support", "af", "sv_class", "confidence",
        "mobility_edge", "mobility_edge_gene", "mobility_edge_dist", "n_t4ss", "gn_conjscan_genes", "n_relaxase",
        "has_orit", "n_integrase", "n_transposase", "n_cds", "key_genes"]


def long_records(ev: pd.DataFrame, min_bp: int) -> pd.DataFrame:
    complete = ev["complete"].astype(str) == "True"
    annotated = ev.get("annotated", pd.Series(False, index=ev.index)).astype(str) == "True"
    keep = complete & annotated & ev["type"].isin(["INS", "DEL", "REP"]) & (ev["event_bp"] >= min_bp)
    return ev[keep]


_FULL: dict = {}


def top_products(run: str, cat: str, gid: str, sv_id: str, annot: str = "annot") -> str:
    path = os.path.join(run, cat, gid, annot, "sv_annotation.tsv")
    if path not in _FULL:
        t = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        _FULL[path] = dict(zip(t["sv_id"], t["top_products"]))
    return _FULL[path][sv_id]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", nargs="+", required=True, help="<run dir>:<category>[:<column label>[:<min_bp>,...[:<annot folder>]]]")
    ap.add_argument("-o", "--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    table = {}
    for spec in a.run:
        parts = spec.split(":")
        run, cat = parts[0], parts[1]
        label = parts[2] if len(parts) > 2 and parts[2] else cat
        cuts = [int(x) for x in parts[3].split(",")] if len(parts) > 3 and parts[3] else [10000]
        annot = parts[4] if len(parts) > 4 and parts[4] else "annot"
        prefix = os.path.join(run, "summary" if annot == "annot" else f"summary_{annot}")   # summarize_batch.py --annot
        ev = pd.read_csv(prefix + "_events.tsv", sep="\t", dtype=str, keep_default_na=False)
        ev["event_bp"] = ev["event_bp"].astype(int)
        ev = ev[ev["category"] == cat]
        g = pd.read_csv(prefix + "_per_genome.tsv", sep="\t", dtype={"genome_id": str})
        n_genomes = int((g["category"] == cat).sum())
        for min_bp in cuts:
            lr = long_records(ev, min_bp).copy()
            # key_genes = top_products of the full annotation table (bakta products, a hypothetical protein named by
            # its Pfam domains); the profile's key_genes column drops the Pfam-named hypotheticals
            lr["key_genes"] = [top_products(run, cat, r.genome_id, r.id, annot) for r in lr.itertuples()]
            name = f"{cat}_long_indels_annotated.tsv" if min_bp == 10000 else f"{cat}_indels_ge{min_bp // 1000}kb_annotated.tsv"
            lr.reindex(columns=COLS).to_csv(os.path.join(a.out, name), sep="\t", index=False)
            col = label if len(cuts) == 1 else f"{label} >= {min_bp // 1000} kb"
            vals = {"genomes analysed (with such elements)": f"{n_genomes} ({lr['genome_id'].nunique()})"}
            for row, classes in ROWS:
                vals[row] = int(lr["sv_class"].isin(classes).sum())
            other = set(lr["sv_class"].dropna()) - {c for _, cs in ROWS for c in cs}
            if other:
                raise SystemExit(f"{cat}: sv_class not in the table rows: {sorted(other)}")
            table[col] = vals
            print(f"{cat} >= {min_bp} bp: {len(lr)} records of {lr['genome_id'].nunique()} genomes -> {name}")
    t = pd.DataFrame(table)
    t.index.name = "element class"
    path = os.path.join(a.out, "summary_long_indel_classes.tsv")
    t.to_csv(path, sep="\t")
    print(t.to_string())
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
