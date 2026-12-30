#!/usr/bin/env python
"""Figure 2b with the DPANN phyla as ONE level (shuai 2026-12-09: "拟合一个 DPANN 合并的模型，给出估计值和区间").

The model of panel b (bench/indel_landscape_all_indels.py --min-genes 3: response "indels with a recombinase and >= 3
genes", NB2 regression with the offset log(Mb), depth form by AIC, lineage estimates = events per Mb at 30x of D+P and of
D+H+P, 95 % interval from 1,000 cluster-bootstrap refits that resample metagenomes) estimates the three DPANN phyla
separately. Here the SAME function (`fit` of that script: same genomes, counts, depth-form choice, bootstrap seed) is run on
the same model set with the lineage factor changed in one place only:

  none     no change (the check: must reproduce model_estimates_ge3genes.tsv)
  phyla    the DPANN phyla that are their own level in the figure (Aenigmatarchaeota, Nanobdellota, Nanohalarchaeota) form
           the level "DPANN (3 phyla)"; the DPANN genomes of phyla with < 6 genomes stay in "other"
  all      every DPANN genome (host_group == DPANN), also those of the pooled level "other", forms the level "DPANN (all)"

Every other lineage keeps its own level, so the estimates of the other lineages are refitted too (they move little: the
depth term is shared). Output: <fig-dir>/model_estimates_ge<N>genes_dpann_<pool>.tsv and model_fit_..., the columns of
model_estimates_ge<N>genes.tsv.

Usage (env methy: statsmodels; ~10 min at 4 threads each):
  OMP_NUM_THREADS=4 /home/shuaiw/miniconda3/envs/methy/bin/python bench/indel_landscape_dpann_pooled.py --fig-dir <figure folder> --pool phyla
"""
import argparse, os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import indel_landscape_data as ld  # noqa: E402
import indel_landscape_all_indels as la  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--fig-dir", required=True, help="the folder bench/indel_landscape_data.py wrote")
ap.add_argument("--pool", choices=("none", "phyla", "all"), required=True)
ap.add_argument("--min-genes", type=int, default=3)
ap.add_argument("--boot", type=int, default=ld.N_BOOT)
a = ap.parse_args()

tag = f"_ge{a.min_genes}genes"
name = f"indels with a recombinase and >= {a.min_genes} genes"
# the model set of main_min_genes (bench/indel_landscape_all_indels.py), read from the per-genome table that run wrote
g = pd.read_csv(f"{a.fig_dir}/genome_counts{tag}.csv", dtype={"sample": str})
g["n_ge"] = g[f"n_recombinase_ge{a.min_genes}genes"]
g["ph"] = g.phylum_model
if a.pool == "phyla":
    m = g.host_group.eq("DPANN") & g.phylum_model.ne("other"); level = "DPANN (3 phyla)"
    assert g[m].phylum_model.nunique() == 3, sorted(g[m].phylum_model.unique())
elif a.pool == "all":
    m = g.host_group.eq("DPANN"); level = "DPANN (all)"
if a.pool != "none":
    print(f"pooled into '{level}':", g[m & g.is_representative.eq(1)].phylum_model.value_counts().to_dict(), flush=True)
    g.loc[m, "ph"] = level
s = g[g.is_representative == 1].reset_index(drop=True)
s["mb"] = s.genome_length / 1e6
s["lmb"], s["ld"] = np.log(s.mb), np.log(s.depth_used)
rows, fit_rows = la.fit((name, "n_ge", s, a.boot))
est = pd.DataFrame(rows)
est["genomes_all"] = [int((g.ph == lv).sum()) for lv in est.level]
out = f"{a.fig_dir}/model_estimates{tag}_dpann_{a.pool}.tsv"
est.to_csv(out, sep="\t", index=False)
pd.DataFrame(fit_rows).to_csv(f"{a.fig_dir}/model_fit{tag}_dpann_{a.pool}.tsv", sep="\t", index=False)
if a.pool == "none":                       # the check: the unpooled run is the table of the figure
    ref = pd.read_csv(f"{a.fig_dir}/model_estimates{tag}.tsv", sep="\t")
    k = ["model", "level"]; c = ["genomes", "events", "est_per_mb", "ci_lo", "ci_hi"]
    x = est.merge(ref, on=k, suffixes=("", "_ref"))
    assert len(x) == len(ref) == len(est)
    d = max(float((x[v] - x[v + "_ref"]).abs().max()) for v in c)
    print(f"check against model_estimates{tag}.tsv: {len(x)} rows, largest absolute difference {d:g}")
show = est[est.level.str.startswith("DPANN") | est.host_group.eq("DPANN")]
print(show[["model", "level", "genomes", "samples", "events", "est_per_mb", "ci_lo", "ci_hi", "boot_missing", "depth_form"]].to_string(index=False))
print("written:", out)
