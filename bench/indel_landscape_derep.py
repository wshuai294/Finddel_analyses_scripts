#!/home/shuaiw/miniconda3/envs/methy/bin/python
"""Figure 2: one genome per strain cluster (shuai 2026-11-18: "maybe a high indel density cpr are detected multiple
times, increase the mean density, as there is no dereplication"; then "replace it": the models of panels c and e are
fitted on one genome per cluster, the fit on all genomes is the supplement).

The survey counts every circular genome of every metagenome, so one population sampled in several metagenomes (time
series) enters several times. Two steps, with bench/indel_landscape_data.py between them:
  cluster   the survey genomes of the release (set == survey, depth >= 5x: the genomes of Figure 2) are clustered by
            ANI: skani triangle --medium on the genome FASTAs, single linkage at ANI >= --ani and aligned fraction >=
            --af of both genomes (default 99 % / 70 %, shuai 2026-11-18: near-identical genomes of one population;
            95 % / 50 % = species gave the same picture). Representative = the genome with the highest read depth.
            Writes genome_clusters.csv, the input of bench/indel_landscape_data.py --clusters.
  compare   the model of panel c (depth + group) on one genome per cluster (= Figure 2c, asserted) and on all genomes,
            95 % interval of the cluster bootstrap of Figure 2 on each set. Reads indel_landscape_source_data.csv and
            model_fit.tsv written by bench/indel_landscape_data.py --clusters; writes fig2_supp7_derep_estimates.csv
            (drawn by bench/plot_fig2_supp_robustness.py).
usage (env methy): python bench/indel_landscape_derep.py cluster|compare [--fig-dir DIR] [--ani 99] [--af 70] [--boot 1000]
"""
import argparse
import os
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from indel_landscape_data import FORMS, NB, boot_indices, level_designs, level_estimates  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()
ap.add_argument("step", choices=["cluster", "compare"])
ap.add_argument("--fig-dir", default=f"{F}/bench/figures/indel_landscape_2026-11-16")
ap.add_argument("--release", default=f"{F}/release/complete_indels_2026-11-16")
ap.add_argument("--paper-copy", default=f"{HERE}/figures/paper_final/fig2_indel_landscape")
ap.add_argument("--ani", type=float, default=99)
ap.add_argument("--af", type=float, default=70)
ap.add_argument("--boot", type=int, default=1000)
ap.add_argument("--threads", type=int, default=12)
a = ap.parse_args()
D, W = a.fig_dir, f"{a.fig_dir}/derep"
os.makedirs(W, exist_ok=True)


def copy(name):
    if a.paper_copy and os.path.isdir(a.paper_copy):
        shutil.copy(f"{D}/{name}", f"{a.paper_copy}/source_data/")


if a.step == "cluster":
    pg = pd.read_csv(f"{a.release}/stats/per_genome.tsv", sep="\t", dtype={"sample": str, "genome_id": str})
    s = pg[(pg.set == "survey") & pg.in_stats].reset_index(drop=True)
    fa = pd.read_csv(f"{a.release}/genomes.tsv", sep="\t", dtype=str).set_index("genome_id").genome_fasta
    paths = list(s.genome_id.map(fa))
    done = os.path.exists(f"{W}/skani_all.tsv") and os.path.exists(f"{W}/fasta.list") and open(f"{W}/fasta.list").read().split() == paths
    if not done:
        open(f"{W}/fasta.list", "w").write("\n".join(paths) + "\n")
        subprocess.run(["/shared/software/bin/skani", "triangle", "-l", f"{W}/fasta.list", "-t", str(a.threads), "-E", "--medium", "-o",
                        f"{W}/skani_all.tsv.tmp"], check=True)
        os.rename(f"{W}/skani_all.tsv.tmp", f"{W}/skani_all.tsv")
    k = pd.read_csv(f"{W}/skani_all.tsv", sep="\t")
    k["a"], k["b"] = [k[c].map(lambda p: os.path.basename(p)[:-3]) for c in ("Ref_file", "Query_file")]
    assert set(k.a) | set(k.b) <= set(s.genome_id)
    k = k[(k.ANI >= a.ani) & (k.Align_fraction_ref >= a.af) & (k.Align_fraction_query >= a.af)]
    parent = {g: g for g in s.genome_id}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for x, y in zip(k.a, k.b):
        parent[find(x)] = find(y)
    s["cluster"] = s.genome_id.map(find)
    s["cluster_size"] = s.cluster.map(s.cluster.value_counts())
    rep = s.sort_values(["depth_used", "genome_id"], ascending=[False, True]).drop_duplicates("cluster").set_index("cluster").genome_id
    s["representative"] = s.cluster.map(rep)
    s["cluster"] = s.representative                    # a cluster is named by its representative
    s["is_representative"] = (s.genome_id == s.representative).astype(int)
    s["min_ani"], s["min_aligned_fraction"] = a.ani, a.af
    x2 = s[s.cluster_size > 1]
    print(f"ANI >= {a.ani:g} %, aligned fraction >= {a.af:g} %: {len(s)} genomes -> {s.cluster.nunique()} clusters; {len(x2)} genomes in "
          f"{x2.cluster.nunique()} clusters of >= 2; largest {s.cluster_size.max()}; clusters spanning two phyla: "
          f"{int((s.groupby('cluster').phylum.nunique() > 1).sum())}; spanning two habitats: {int((s.groupby('cluster').habitat.nunique() > 1).sum())}; "
          f"spanning two samples: {int((s.groupby('cluster')['sample'].nunique() > 1).sum())}")
    s[["genome_id", "sample", "habitat", "host_group", "phylum", "depth_used", "cluster", "cluster_size", "is_representative", "min_ani",
       "min_aligned_fraction"]].to_csv(f"{D}/genome_clusters.csv", index=False)
    copy("genome_clusters.csv")
    print("table:", f"{D}/genome_clusters.csv")
    sys.exit(0)

# ------------------------------------------------------------------------------------------------- compare
s = pd.read_csv(f"{D}/indel_landscape_source_data.csv", low_memory=False, dtype={"sample": str})
assert "is_representative" in s, "run bench/indel_landscape_data.py --clusters first"
fit = pd.read_csv(f"{D}/model_fit.tsv", sep="\t")
term = FORMS[fit[(fit.table == "depth_form") & (fit.model == "D+H+P")].sort_values("aic").term.iloc[0]]
s["mb"] = s.genome_length / 1e6
s["lmb"], s["ld"], s["ph"] = np.log(s.mb), np.log(s.depth_used), s.phylum_model


def estimates(df, tag):
    df = df.reset_index(drop=True)
    m = NB(f"{term} + C(ph)", df)
    des = level_designs(m, df, "ph")
    pt = level_estimates(m, des)
    rng, boot = np.random.default_rng(1), []
    for _ in range(a.boot):
        boot.append(level_estimates(m, des, m.refit(boot_indices(df, rng))))
    b = pd.DataFrame(boot)
    return pd.DataFrame([dict(set=tag, group=g, genomes=int((df.ph == g).sum()), indels=int(df.n_indel[df.ph == g].sum()),
                              est_per_mb=round(pt[g], 3), ci_lo=round(np.nanpercentile(b[g], 2.5), 3), ci_hi=round(np.nanpercentile(b[g], 97.5), 3),
                              host_group=df.host_group[df.ph == g].mode().iloc[0]) for g in sorted(df.ph.unique()) if g != "other"])


est = pd.concat([estimates(s[s.is_representative == 1], "one genome per cluster"), estimates(s, "all genomes")])
cl = pd.read_csv(f"{D}/genome_clusters.csv")
est["min_ani"], est["min_aligned_fraction"] = cl.min_ani.iloc[0], cl.min_aligned_fraction.iloc[0]
est.to_csv(f"{D}/fig2_supp7_derep_estimates.csv", index=False)
R, A = [est[est.set == t].set_index("group") for t in ("one genome per cluster", "all genomes")]
main = pd.read_csv(f"{D}/model_estimates.tsv", sep="\t")
main = main[(main.response == "InDels with a mobility gene") & (main.model == "D+P") & (main.level != "other")].set_index("level").est_per_mb
assert np.allclose(main.reindex(R.index).values, R.est_per_mb.values, atol=2e-3), "the fit on the representatives is not Figure 2c"
order = list(R.sort_values("est_per_mb", ascending=False).index)
t = pd.DataFrame(dict(clusters=R.genomes, genomes=A.genomes, derep=R.est_per_mb, lo=R.ci_lo, hi=R.ci_hi, all=A.est_per_mb)).reindex(order)
t["ratio_all_to_derep"] = (t["all"] / t.derep).round(2)
print(t.to_string())
print("rank order: Spearman rho between the two sets =", round(float(t["all"].corr(t.derep, method="spearman")), 3))
copy("fig2_supp7_derep_estimates.csv")
print("table:", f"{D}/fig2_supp7_derep_estimates.csv")
