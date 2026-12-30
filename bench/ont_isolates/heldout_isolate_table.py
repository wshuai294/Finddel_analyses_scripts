#!/usr/bin/env python3
"""The table of the Nanopore isolates behind the held-out pairs (supplementary table of fig_benchmark_ont).

One row per isolate of the held-out pairs that ran: accessions (study, BioSample, Nanopore run, public assembly),
the species, the self-screen result (own INS / DEL / REP >= 500 bp at allele fraction 1.0 on the frozen code), the
number of pairs it enters and how many of them are clean (= in the figure), the study's publication.

    python bench/ont_isolates/heldout_isolate_table.py \
        --isolates /groups/banfield/projects/multienv/findel/ont_isolates/isolates_public.tsv \
        --pairs    <R>/pairs_heldout_run.tsv [<R>/pairs_heldout_run_<tag>.tsv ..] \
        --clean    <R>/eval_heldout_<commit>/self/pairs_heldout_clean.tsv \
        --screen   <R>/eval_heldout_<commit>/self/self_screen.tsv \
        --out      bench/figures/paper_final_v2/fig_benchmark_ont/isolates_heldout.tsv
"""
import argparse
import csv
from collections import Counter

# Publications of the three studies (lit-scout 2026-12-14: Crossref / the Oxford repository record; PRJNA1132578 has
# no publication, its BioProject title and submitter stand in).
CITATION = {
    "PRJEB93885": "Nagy D, et al. (NEKSUS Consortium). Nanopore long-read only genome assembly of clinical "
                  "Enterobacterales isolates is complete and accurate. Microb Genom. 2026;12(2):001631. "
                  "doi:10.1099/mgen.0.001631",
    "PRJNA1134122": "Biggel M, Cernela N, Horlbog JA, Stephan R. Oxford Nanopore's 2024 sequencing technology for "
                    "Listeria monocytogenes outbreak detection and source attribution: progress and clone-specific "
                    "challenges. J Clin Microbiol. 2024;62(11):e01083-24. doi:10.1128/jcm.01083-24",
    "PRJNA1132578": "no publication found (BioProject 'Whole genome sequencing of Salmonella enterica isolates from "
                    "fecal samples of humans with asymptomatic carriage', University of Zurich)",
}


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--isolates", required=True)
    ap.add_argument("--pairs", required=True, nargs="+", help="the pairs that ran, every selection")
    ap.add_argument("--clean", required=True)
    ap.add_argument("--screen", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    iso = {r["isolate"]: r for r in rows(a.isolates)}
    screen = {r["isolate"]: r for r in rows(a.screen)}
    n_pairs, n_clean = Counter(), Counter()
    for r in (r for p in a.pairs for r in rows(p)):
        n_pairs[r["host"]] += 1
        n_pairs[r["rel"]] += 1
    for r in rows(a.clean):
        n_clean[r["host"]] += 1
        n_clean[r["rel"]] += 1
    cols = ["isolate", "species", "study", "biosample", "nanopore_runs", "assembly", "assembly_level", "n_contigs",
            "chromosome_length", "own_records_ge500bp", "self_screen", "heldout_pairs", "clean_pairs_in_figure",
            "publication"]
    out = []
    for name in sorted(n_pairs, key=lambda x: (iso[x]["species"], x)):
        r, s = iso[name], screen[name]
        out.append({"isolate": name, "species": r["species"], "study": r["study"], "biosample": r["biosample"],
                    "nanopore_runs": r["ont_runs"], "assembly": r["assembly"], "assembly_level": r["level"],
                    "n_contigs": r["n_contigs"], "chromosome_length": r["chrom_len"],
                    "own_records_ge500bp": s["n_headline"],
                    "self_screen": "clean" if s["clean_headline"] == "True" else "own records",
                    "heldout_pairs": n_pairs[name], "clean_pairs_in_figure": n_clean[name],
                    "publication": CITATION[r["study"]]})
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    in_fig = sum(1 for r in out if r["clean_pairs_in_figure"])
    print(f"{len(out)} isolates of {sum(n_pairs.values()) // 2} held-out pairs; {in_fig} isolates in the "
          f"{sum(n_clean.values()) // 2} clean pairs -> {a.out}")


if __name__ == "__main__":
    main()
