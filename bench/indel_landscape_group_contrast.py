#!/usr/bin/env python
"""P values for the lineage panel of Figure 2 (shuai 2026-12-04: "b 图是否可以加上 p value"): CPR against other bacteria.

The lineage panel shows the events per Mb at 30x of every lineage (the model depth + lineage of
bench/indel_landscape_data.py / bench/indel_landscape_all_indels.py) with a bootstrap interval, and no test of the
statement it is drawn for: CPR genomes hold more of these indels than other bacteria. Here the lineage factor of the
same model is replaced by the host group and every group is tested against a reference level (column `reference`). Same response, model set (one genome per strain cluster, the levels without any event left out), offset
log(Mb), depth form and NB2 dispersion fit as the panel's model.

Three groupings, each without and with the habitat (D+G = the panel's model D+P with groups, D+H+G = its
habitat-adjusted form):
  host_group        CPR, DPANN, archaea (other) against bacteria (other)
  cpr_classes       the same with every CPR class of the panel as its own level (CPR genomes of the classes merged
                    into "other" by --min-genomes = "CPR (other lineages)"; a class until 2026-12-18, since then a ggKbase broad group)
  pooled_reference  CPR and DPANN against all other genomes, bacteria and archaea in one reference level (the
                    statement of the figure legend: "more frequent in CPR and DPANN than in other bacteria and archaea")
Per level against the reference: the rate ratio exp(coefficient); its 95 % interval from the cluster bootstrap of the
figure (indel_landscape_data.boot_indices: samples within a habitat); three P values:
  p_cluster_robust  Wald test with the sandwich covariance clustered by metagenome (genomes of one sample are not
                    independent: the unit of the figure's intervals). THE P VALUE OF THE FIGURE.
  p_wald            Wald test of the ML fit (genomes independent), for comparison
  p_bootstrap       2 x the smaller tail of the bootstrap coefficients at 0; its floor is 1 / --boot
and per model the likelihood-ratio test of the whole group factor (lr_chi2, lr_df, lr_p; the same on every row).

Output: <fig-dir>/group_contrast[_ge<N>genes].tsv. Nothing else of the folder is written.

Usage (env methy: statsmodels), ~4 min:
  OMP_NUM_THREADS=4 /home/shuaiw/miniconda3/envs/methy/bin/python bench/indel_landscape_group_contrast.py --fig-dir <figure folder> --min-genes 3
  ... --fig-dir <figure folder> --any-gene-content     the indels with >= 3 genes, recombinase or not (group_contrast_indels_ge3genes.tsv)
"""
import argparse, os, sys, warnings
import numpy as np
import pandas as pd
import statsmodels.api as sm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import indel_landscape_data as ld  # noqa: E402

REF_BACTERIA, REF_POOLED = "bacteria (other)", "other bacteria and archaea"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fig-dir", required=True, help="the folder bench/indel_landscape_data.py wrote")
    ap.add_argument("--min-genes", type=int, default=0,
                    help="N > 0: the response of bench/indel_landscape_all_indels.py --min-genes N (indels with a recombinase "
                         "and >= N genes); 0: the indels with a recombinase of the main figure")
    ap.add_argument("--any-gene-content", action="store_true",
                    help="the response 'indels with >= 3 genes' of bench/indel_landscape_all_indels.py (default run: every "
                         "complete indel with at least three genes, with or without a recombinase; the lineage forest plot "
                         "bench/plot_fig0_indels_ge3genes_by_lineage.py). Writes group_contrast_indels_ge3genes.tsv")
    ap.add_argument("--boot", type=int, default=2000)
    a = ap.parse_args()
    D = a.fig_dir
    if a.any_gene_content:
        assert not a.min_genes, "--any-gene-content is its own response (>= 3 genes), not combined with --min-genes"
        tag, col, name = "_indels_ge3genes", "n_genes3", "indels with >= 3 genes"
        g = pd.read_csv(f"{D}/all_indels_genome_counts.csv", dtype={"sample": str})
        e = pd.read_csv(f"{D}/model_estimates_all_indels.tsv", sep="\t")
        forms = set(e[e.response == name].depth_form)
        assert len(forms) == 1, forms
        form = forms.pop()
    elif a.min_genes:
        tag, col = f"_ge{a.min_genes}genes", f"n_recombinase_ge{a.min_genes}genes"
        name = f"indels with a recombinase and >= {a.min_genes} genes"
        g = pd.read_csv(f"{D}/genome_counts{tag}.csv", dtype={"sample": str})
        forms = set(pd.read_csv(f"{D}/model_estimates{tag}.tsv", sep="\t").depth_form)
        assert len(forms) == 1, forms
        form = forms.pop()
    else:
        tag, col, name = "", "n_recombinase", "indels with a recombinase"
        g = pd.read_csv(f"{D}/indel_landscape_source_data.csv", dtype={"sample": str})
        g = g[g.set == "survey"].reset_index(drop=True)
        f = pd.read_csv(f"{D}/model_fit.tsv", sep="\t")
        f = f[(f.table == "depth_form") & (f.model == "recombinase D+H+P")]
        form = f.term.iloc[int(np.argmin(f.aic.values))]
    s = g[g.is_representative == 1].reset_index(drop=True)
    s["ph"], s["mb"] = s.phylum_model, s.genome_length / 1e6
    s["lmb"], s["ld"] = np.log(s.mb), np.log(s.depth_used)
    # the panel's model set: the habitats and lineages without any event of the response are not in the fit
    zero = {f: sorted(z[z == 0].index) for f in ("habitat", "ph") for z in [s.groupby(f)[col].sum()]}
    sr = s[~s.habitat.isin(zero["habitat"]) & ~s.ph.isin(zero["ph"])].reset_index(drop=True)
    assert set(sr.host_group) == {"CPR", "DPANN", REF_BACTERIA, "archaea (other)"}, set(sr.host_group)
    sr["host_group_level"] = sr.host_group
    sr["cpr_classes_level"] = np.where(sr.host_group == "CPR", sr.ph.replace("other", "CPR (other lineages)"), sr.host_group)
    sr["pooled_reference_level"] = np.where(sr.host_group.isin(["CPR", "DPANN"]), sr.host_group, REF_POOLED)
    term = ld.FORMS[form]
    print(f"{name}: {len(sr):,} genomes of {sr['sample'].nunique()} samples, {int(sr[col].sum()):,} events; depth form {form}; "
          f"levels left out {zero}", flush=True)
    rng = np.random.default_rng(3)
    idxs = [ld.boot_indices(sr, rng) for _ in range(a.boot)]
    cluster = pd.factorize(sr["sample"])[0]
    rows = []
    for grouping, REF in (("host_group", REF_BACTERIA), ("cpr_classes", REF_BACTERIA), ("pooled_reference", REF_POOLED)):
        fac = f"{grouping}_level"
        for mname, adj in (("D+G", ""), ("D+H+G", " + C(habitat)")):
            m = ld.NB(f"{term}{adj} + C({fac}, Treatment(reference='{REF}'))", sr, y=col)
            st, dfree, lrp = ld.lr_test(m, ld.NB(f"{term}{adj}", sr, y=col))
            # The Wald tests need a fit at the ML dispersion. A spline depth term with the intercept has one column too
            # many (NB.icpt_redundant); on that design the IRLS of statsmodels does not converge (the weighted least
            # squares of every step is rank deficient, see NB.refit), so the redundant intercept is left out here as
            # in NB.refit: the same model, the same rates, the group coefficients unchanged.
            X = m.X.loc[:, ~m.icpt] if m.icpt_redundant else m.X
            glm = sm.GLM(m.y, X, family=sm.families.NegativeBinomial(alpha=m.alpha), offset=m.off)
            naive = glm.fit(maxiter=200)
            assert naive.converged, f"{mname} {grouping}: the GLM at the fitted dispersion did not converge"
            # (the same fit as the ML one, compared on the log rate of every genome; the BFGS fit stops within ~0.01)
            assert np.allclose(X.values @ naive.params.values, m.X.values @ m.beta, atol=0.02), "the GLM at the fitted dispersion is not the ML fit"
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                rob = glm.fit(cov_type="cluster", cov_kwds={"groups": cluster})
            B = np.array([m.refit(i) for i in idxs])
            for j, c in enumerate(m.X.columns):
                if not c.startswith(f"C({fac}"):
                    continue
                lv = c.split("[T.")[1][:-1]
                x, b = sr[sr[fac] == lv], B[:, j]
                b = b[~np.isnan(b)]                       # (-inf = no event of the level in the resample: a ratio of 0)
                lo, hi = np.exp(np.percentile(b, [2.5, 97.5]))
                rows.append(dict(response=name, model=mname, grouping=grouping, level=lv, reference=REF, genomes=len(x),
                                 samples=x["sample"].nunique(), events=int(x[col].sum()),
                                 genomes_reference=int((sr[fac] == REF).sum()),
                                 rate_ratio=round(float(np.exp(m.beta[j])), 3), ci_lo=round(float(lo), 3), ci_hi=round(float(hi), 3),
                                 p_cluster_robust=float(rob.pvalues[c]), p_wald=float(naive.pvalues[c]),
                                 p_bootstrap=float(max(2 * min((b <= 0).mean(), (b >= 0).mean()), 1 / len(b))),
                                 n_boot=len(b), clusters=int(cluster.max()) + 1, depth_form=form, alpha=round(m.alpha, 3),
                                 lr_chi2=round(st, 2), lr_df=dfree, lr_p=lrp))
    out = pd.DataFrame(rows)
    out.to_csv(f"{D}/group_contrast{tag}.tsv", sep="\t", index=False)
    print(out[["model", "grouping", "level", "genomes", "events", "rate_ratio", "ci_lo", "ci_hi", "p_cluster_robust", "p_wald",
               "p_bootstrap"]].to_string(index=False))
    print("written:", f"{D}/group_contrast{tag}.tsv")


if __name__ == "__main__":
    main()
