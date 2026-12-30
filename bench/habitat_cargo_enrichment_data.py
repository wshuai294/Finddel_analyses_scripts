#!/usr/bin/env python
"""Habitat-specific cargo of the complete InDels: every cargo function against every habitat (shuai 2026-11-20).

Question: which gene functions on the InDel elements are specific to one habitat (mine: mercury, infant gut: antibiotic
resistance, and what else). Only the genes ON the InDels are compared, habitat against habitat; no genome background.

Unit = a non-redundant element of Figure 2 (release/element_cargo_2026-11-18/element_cargo_elements.tsv, 5,928).
Features: every gene symbol of element_cargo_genes.tsv (AMRFinderPlus, VFDB, PADLOC system, KOfam KO) within its category,
every category as a whole, every KEGG pathway of element_amg_2026-11-18/element_amg_genes.tsv.
Scan: a feature with >= 4 elements is tested in every habitat that holds >= 3 of them, Fisher exact, one-sided
(more elements with the feature in the habitat than in all other habitats together), BH over all tests of the scan.

Two units, every test done on both (shuai 2026-11-20: "这些是否drep过？有些habitat可能带有更多的genome"):
  element         the non-redundant element (identical elements of several records count once); the GENOMES are not
                  dereplicated here, one strain with many elements or in many samples counts many times
  strain cluster  the 1,035 dereplicated genomes of Figure 2 (skani, single linkage, ANI >= 99 %, aligned fraction >= 70 %;
                  fig2_indel_landscape/source_data/genome_clusters.csv). A cluster has the feature when >= 1 element of its
                  genomes has it; denominator = ALL strain clusters of the habitat (with or without an InDel); a cluster
                  belongs to the habitat of its representative (3 rice clusters span rice field and rhizosphere).
                  Columns with the suffix _cl.

Output in <fig dir>:
  habitat_cargo_enrichment_scan.csv         every test of the scan (feature, habitat, counts, odds ratio, p, q, genomes, samples)
  habitat_cargo_enrichment_source_data.csv  one row per element: habitat, genome, strain cluster, sample and a 0 / 1 column per DRAWN function
  habitat_cargo_enrichment_source_data_strain_clusters.csv  one row per strain cluster (1,035): habitat, genomes, elements, the same 0 / 1 columns
  habitat_cargo_enrichment_cells.csv        one row per drawn function x habitat column (counts, odds ratio, p; q of the scan)
usage: python bench/habitat_cargo_enrichment_data.py <fig dir>     (env sv_bench; seconds)
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

FIG = sys.argv[1]
os.makedirs(FIG, exist_ok=True)
P = f"{FIG}/habitat_cargo_enrichment"
REL = "/groups/banfield/projects/multienv/findel/release"
GCL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures/paper_final/fig2_indel_landscape/source_data/genome_clusters.csv")
MIN_HABITAT = 50  # a habitat with fewer elements goes to the pooled column of the figure (the scan tests it on its own)

# drawn rows: key, label, (kind, category or column, symbol or pathway)
DRAWN = [
    ("flp_pilus_cpaf", "Flp pilus assembly ATPase CpaF (K02283)", ("symbol", "secretion", "K02283")),
    ("defence_any", "antiviral defence system (any, PADLOC)", ("category", "antiviral_defence", None)),
    ("rm_type_iig", "restriction-modification type IIG", ("symbol", "antiviral_defence", "RM_type_IIG")),
    ("mera", "mercury(II) reductase merA", ("symbol", "metal_resistance", "merA")),
    ("antibiotic_resistance", "antibiotic resistance (any, AMRFinderPlus)", ("category", "antibiotic_resistance", None)),
    ("galactose", "galactose metabolism (KEGG 00052)", ("pathway", None, "00052 Galactose metabolism")),
    ("glycan", "other glycan degradation (KEGG 00511)", ("pathway", None, "00511 Other glycan degradation")),
    ("vird4", "T4SS coupling protein VirD4 (K03205)", ("symbol", "secretion", "K03205")),
]


def main():
    el = pd.read_csv(f"{REL}/element_cargo_2026-11-18/element_cargo_elements.tsv", sep="\t")
    genes = pd.read_csv(f"{REL}/element_cargo_2026-11-18/element_cargo_genes.tsv", sep="\t")
    amg = pd.read_csv(f"{REL}/element_amg_2026-11-18/element_amg_genes.tsv", sep="\t")
    rel = pd.read_csv(f"{REL}/complete_indels_2026-11-16/complete_indels_ge500bp.tsv", sep="\t", low_memory=False,
                      usecols=["record_uid", "sample", "genome_id"]).drop_duplicates("record_uid")
    el = el.merge(rel, on="record_uid", how="left")
    assert el["sample"].notna().all() and el["genome_id"].notna().all(), "an element's record is not in the release table"
    gc = pd.read_csv(GCL)
    el = el.merge(gc[["genome_id", "cluster"]].rename(columns={"cluster": "strain_cluster"}), on="genome_id", how="left")
    assert el["strain_cluster"].notna().all(), "an element's genome is not in genome_clusters.csv"
    assert (el["habitat"] == el["genome_id"].map(gc.set_index("genome_id")["habitat"])).all(), "habitat names differ"
    cl_hab = gc[gc["is_representative"] == 1].set_index("cluster")["habitat"]  # habitat of a strain cluster
    assert len(cl_hab) == gc["cluster"].nunique()
    n_cl = cl_hab.value_counts()
    total_cl = len(cl_hab)
    el = el.set_index("element")
    hab = el["habitat"]
    n_hab = hab.value_counts()
    total = len(el)

    def cluster_test(els, in_col, n_col):
        """Strain clusters with >= 1 of the elements, inside the column's clusters against all other clusters."""
        pos = set(el.loc[sorted(els), "strain_cluster"])
        k = sum(1 for c in pos if in_col(c))
        ko = len(pos) - k
        odds, p = fisher_exact([[k, n_col - k], [ko, total_cl - n_col - ko]], alternative="greater")
        l2 = np.log2(((k + 0.5) * (total_cl - n_col - ko + 0.5)) / ((n_col - k + 0.5) * (ko + 0.5)))
        return dict(clusters_with=k, clusters_habitat=n_col, pct_cl=100 * k / n_col, clusters_with_other=ko,
                    clusters_other=total_cl - n_col, odds_ratio_cl=odds, log2_odds_haldane_cl=l2, p_cl=p)

    feats = {}  # (kind, category, symbol) -> (name, set of elements)
    for (cat, sym), sub in genes.groupby(["category", "symbol"]):
        feats[("symbol", cat, sym)] = (str(sub["name"].iloc[0]), set(sub["element"]))
    for cat, sub in genes.groupby("category"):
        feats[("category", cat, None)] = ("", set(sub["element"]))
    pw = amg.assign(pathway=amg["kegg_pathways"].astype(str).str.split(r";\s*")).explode("pathway")
    for path, sub in pw[pw["pathway"] != "nan"].groupby("pathway"):
        feats[("pathway", None, path)] = ("", set(sub["element"]))
    for key, (name, els) in feats.items():
        assert els <= set(el.index), key

    def test(els, h):
        k = sum(1 for e in els if hab[e] == h)
        table = [[k, n_hab[h] - k], [len(els) - k, total - n_hab[h] - (len(els) - k)]]
        return k, table, fisher_exact(table, alternative="greater")

    rows = []
    for (kind, cat, sym), (name, els) in feats.items():
        if len(els) < 4:
            continue
        for h, k in hab[sorted(els)].value_counts().items():
            if k < 3:
                continue
            _, t, (odds, p) = test(els, h)
            inh = [e for e in els if hab[e] == h]
            rows.append(dict(kind=kind, category=cat or "", symbol=sym or "", name=name, habitat=h, elements_with=k,
                             elements_habitat=n_hab[h], elements_with_other=t[1][0], elements_other=total - n_hab[h],
                             odds_ratio=odds, p=p, genomes=el.loc[inh, "genome_id"].nunique(),
                             samples=el.loc[inh, "sample"].nunique(),
                             **cluster_test(els, lambda c, h=h: cl_hab[c] == h, n_cl[h])))
    scan = pd.DataFrame(rows)
    m = len(scan)

    def bh(p):
        order = np.argsort(p.values)
        q = p.values[order] * m / np.arange(1, m + 1)
        out = np.empty(m)
        out[order] = np.minimum(np.minimum.accumulate(q[::-1])[::-1], 1)
        return out

    scan["q_bh"] = bh(scan["p"])
    scan["q_bh_cl"] = bh(scan["p_cl"])
    scan = scan.sort_values("p").reset_index(drop=True)
    scan.to_csv(f"{P}_scan.csv", index=False)

    # per-element source data of the drawn rows
    src = el[["record_uid", "habitat", "host_group", "tax_phylum", "tax_genus", "sample", "genome_id", "strain_cluster", "element_bp", "sv_class"]].copy()
    big = n_hab[n_hab >= MIN_HABITAT].index
    src["habitat_column"] = [h if h in big else "other habitats" for h in src["habitat"]]
    for key, label, fk in DRAWN:
        src[key] = [int(e in feats[fk][1]) for e in src.index]
    src.to_csv(f"{P}_source_data.csv")
    # per strain cluster: all 1,035, with or without an element
    cl = pd.DataFrame({"habitat": cl_hab})
    cl.index.name = "strain_cluster"
    cl["habitat_column"] = [h if h in big else "other habitats" for h in cl["habitat"]]
    cl["genomes"] = gc.groupby("cluster")["genome_id"].nunique().reindex(cl.index)
    cl["samples"] = gc.groupby("cluster")["sample"].nunique().reindex(cl.index)
    cl["elements"] = src.groupby("strain_cluster").size().reindex(cl.index).fillna(0).astype(int)
    for key, label, fk in DRAWN:
        cl[key] = src.groupby("strain_cluster")[key].max().reindex(cl.index).fillna(0).astype(int)
    cl.to_csv(f"{P}_source_data_strain_clusters.csv")

    # cells of the figure: every drawn function x every habitat column
    qmap = {(r.kind, r.category, r.symbol, r.habitat): (r.q_bh, r.q_bh_cl) for r in scan.itertuples()}
    ncol = src["habitat_column"].value_counts()
    cells = []
    for key, label, fk in DRAWN:
        x = src[key] == 1
        for col in list(big) + ["other habitats"]:
            h = src["habitat_column"] == col
            k, kh = int((x & h).sum()), int(h.sum())
            ko, no = int((x & ~h).sum()), int((~h).sum())
            odds, p = fisher_exact([[k, kh - k], [ko, no - ko]], alternative="greater")
            cells.append(dict(function=key, label=label, habitat_column=col, elements_with=k, elements_habitat=kh,
                              pct=100 * k / kh, elements_with_other=ko, elements_other=no, odds_ratio=odds,
                              log2_odds_haldane=np.log2(((k + 0.5) * (no - ko + 0.5)) / ((kh - k + 0.5) * (ko + 0.5))),
                              p=p, q_bh_scan=qmap.get((fk[0], fk[1] or "", fk[2] or "", col), (np.nan, np.nan))[0],
                              genomes=src.loc[x & h, "genome_id"].nunique(), samples=src.loc[x & h, "sample"].nunique(),
                              **cluster_test(feats[fk][1], lambda c, col=col: cl.at[c, "habitat_column"] == col,
                                             int((cl["habitat_column"] == col).sum())),
                              q_bh_scan_cl=qmap.get((fk[0], fk[1] or "", fk[2] or "", col), (np.nan, np.nan))[1]))
    cells = pd.DataFrame(cells)
    cells.to_csv(f"{P}_cells.csv", index=False)

    print(f"scan: {m} tests, q < 0.05 in {(scan.q_bh < 0.05).sum()} by element, {(scan.q_bh_cl < 0.05).sum()} by strain cluster, "
          f"{((scan.q_bh < 0.05) & (scan.q_bh_cl < 0.05)).sum()} by both -> {P}_scan.csv")
    print(f"source data: {len(src)} elements, {len(ncol)} habitat columns -> {P}_source_data.csv")
    sig = cells[(cells.q_bh_scan < 0.05) | (cells.q_bh_scan_cl < 0.05)]
    pd.set_option("display.width", 300)
    print(sig[["function", "habitat_column", "elements_with", "elements_habitat", "elements_with_other", "odds_ratio", "p", "q_bh_scan",
               "clusters_with", "clusters_habitat", "clusters_with_other", "clusters_other", "odds_ratio_cl", "p_cl", "q_bh_scan_cl"]].to_string(index=False))


if __name__ == "__main__":
    main()
