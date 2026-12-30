#!/usr/bin/env python
"""Source data of the figure "new spacers with a located target, without and with Finddel"
(bench/plot_crispr_seed_extend.py): one row per new spacer of every sample.

Usage: bench/crispr_seed_extend_figure_data.py BASELINE_DIR [--fig-dir DIR]
  BASELINE_DIR/<sample>.spacer_contig.tsv, written by bench/crispr_spacer_contig_baseline.py (the run's place of
  each new spacer and its copy on a contig of the sample's assembly within 2 edits, arrays vetoed).
Writes --fig-dir/crispr_seed_extend_source_data.csv: sample, spacer, place (the run's: contig / record / element /
  low_depth / short_reads / none / low_complexity), contig_edits (0 / 1 / 2, empty = no copy on a contig), and
  `target`: assembly (a copy on a contig within 2 edits: what a search of the contigs alone finds; also the few
  spacers whose reads the run placed in the assembly), finddel_record
  (no such copy; inside the inserted sequence of an InDel record), finddel_element (no such copy; on an element
  assembled from the raw reads), none.
"""
import argparse
import csv
import glob
import os


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("baseline_dir")
    ap.add_argument("--fig-dir", default="/groups/banfield/projects/multienv/findel/bench/figures/crispr_seed_extend")
    a = ap.parse_args()
    os.makedirs(a.fig_dir, exist_ok=True)
    out = []
    for path in sorted(glob.glob(f"{a.baseline_dir}/*.spacer_contig.tsv")):
        sample = os.path.basename(path)[:-len(".spacer_contig.tsv")]
        for r in csv.DictReader(open(path), delimiter="\t"):
            on_contig = r["contig_edits"] in ("0", "1", "2")
            # place == contig without a copy within 2 edits: the run placed the spacer's READS in the assembly (the
            # copy there differs by more); the target is in the assembly, so it is not counted for Finddel
            target = ("assembly" if on_contig or r["place"] == "contig"
                      else {"record": "finddel_record", "element": "finddel_element"}.get(r["place"], "none"))
            out.append(dict(sample=sample, spacer=r["spacer"], place=r["place"], contig_edits=r["contig_edits"], target=target))
    path = f"{a.fig_dir}/crispr_seed_extend_source_data.csv"
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(path, len(out), "rows")


if __name__ == "__main__":
    main()
