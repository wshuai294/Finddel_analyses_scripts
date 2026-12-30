#!/usr/bin/env python
"""Depth-adjusted density of ALL complete indels per lineage, with or without a mobility gene (shuai 2026-11-25: "does
CPR has more indels (no matter if carry recombinase)", "account for the depth and make the plot like panel b").

The landscape figure (bench/indel_landscape_data.py) models only the indels with a mobility gene and those with a
recombinase. Here the same models are fitted to two more responses, read from the tables that script wrote:

  all indels               every event of events_before_filter.csv (complete, >= 500 bp, any gene content)
  indels with >= 3 genes   the events with at least three genes inside (n_genes_in >= 3)

An event = an INS or a DEL side, as in the landscape figure (a REP record is an insertion and a deletion). Model set =
the genomes with is_representative = 1 of indel_landscape_source_data.csv (one per strain cluster), lineages =
phylum_model (CPR classes, phyla, "other"). Per response: NB2 regression with the offset log(Mb); the depth term is the
form with the lowest AIC of the joint model depth + habitat + lineage; the lineage estimates are the events per Mb at
30x of D+P (depth + lineage, the model of panel c of the landscape figure) and of D+H+P (depth + habitat + lineage);
95 % interval from the cluster bootstrap of indel_landscape_data.boot_indices (samples within a habitat). A level
without any event of the response is not in the fit and gets the estimate 0 without an interval.

Output: <fig-dir>/model_estimates_all_indels.tsv (the columns of model_estimates.tsv), model_fit_all_indels.tsv,
all_indels_genome_counts.csv (the two counts of every survey genome).

--min-genes N (shuai 2026-11-27, the showcase Figure 2 restricted to elements with >= N genes; default 0 = the behaviour
above, nothing of it changes): instead of the two responses above, ONE response, "indels with a recombinase and >= N
genes" = per genome the counted events of panel_b_events.csv whose mobility gene is a recombinase (LSR, tyrosine, small
serine; exactly the events of n_recombinase in bench/indel_landscape_data.py) with n_genes_in >= N. Same model set, models,
depth-form choice by AIC, tests and bootstrap (--boot, default 1000). It writes only new files with the suffix
_ge<N>genes: model_estimates_ge<N>genes.tsv, model_fit_ge<N>genes.tsv, genome_counts_ge<N>genes.csv (every survey genome:
its events with a recombinase, and those with >= N genes); the files of the default run are not touched.

Usage (env methy: statsmodels):
  OMP_NUM_THREADS=4 /home/shuaiw/miniconda3/envs/methy/bin/python bench/indel_landscape_all_indels.py --fig-dir <figure folder>
  OMP_NUM_THREADS=8 /home/shuaiw/miniconda3/envs/methy/bin/python bench/indel_landscape_all_indels.py --fig-dir <figure folder> --min-genes 3
"""
import argparse, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import indel_landscape_data as ld  # noqa: E402

RESPONSES = {"all indels": "n_all", "indels with >= 3 genes": "n_genes3"}
PLAN = [("D+P", "ph"), ("D+H+P", "ph")]


def fit(arg):
    name, col, s, n_boot = arg
    zero = {f: sorted(z[z == 0].index) for f in ("habitat", "ph") for z in [s.groupby(f)[col].sum()]}
    sr = s[~s.habitat.isin(zero["habitat"]) & ~s.ph.isin(zero["ph"])].reset_index(drop=True)
    joint, fit_rows = {}, []
    for form, term in ld.FORMS.items():
        try:
            joint[form] = ld.NB(f"{term} + C(habitat) + C(ph)", sr, y=col)
        except AssertionError as e:                 # a form that does not converge is not a candidate
            print(name, form, e, flush=True)
            continue
        m = joint[form]
        fit_rows.append(dict(response=name, table="depth_form", model="D+H+P", term=form, aic=round(m.aic, 1),
                             llf=round(m.llf, 2), k=m.k, alpha=round(m.alpha, 3)))
    form = min(joint, key=lambda f: joint[f].aic)
    term = ld.FORMS[form]
    models = {"D": ld.NB(term, sr, y=col), "D+H": ld.NB(f"{term} + C(habitat)", sr, y=col),
              "D+P": ld.NB(f"{term} + C(ph)", sr, y=col), "D+H+P": joint[form]}
    fit_rows.append(dict(response=name, table="model", model="D+H+P", term=form))
    for test, full, red in (("lineage | depth", "D+P", "D"), ("lineage | depth + habitat", "D+H+P", "D+H")):
        st, dfree, pv = ld.lr_test(models[full], models[red])
        fit_rows.append(dict(response=name, table="lr_test", model=f"{full} vs {red}", term=test, lr_chi2=round(st, 2),
                             df=dfree, p=pv))
    des = {k: ld.level_designs(models[k[0]], sr, k[1]) for k in PLAN}
    point = {k: ld.level_estimates(models[k[0]], des[k]) for k in PLAN}
    boot = {k: [] for k in PLAN}
    rng = np.random.default_rng(3)
    for _ in range(n_boot):
        idx = ld.boot_indices(sr, rng)
        for k in PLAN:
            boot[k].append(ld.level_estimates(models[k[0]], des[k], models[k[0]].refit(idx)))
    rows = []
    for (mname, factor), pt in point.items():
        b = pd.DataFrame(boot[(mname, factor)])
        for lv, v in pt.items():
            x = sr[sr.ph == lv]
            lo, hi = np.nanpercentile(b[lv], [2.5, 97.5])
            rows.append(dict(response=name, model=mname, factor="phylum", level=lv, genomes=len(x),
                             samples=x["sample"].nunique(), events=int(x[col].sum()),
                             median_depth=round(x.depth_used.median(), 1),
                             raw_pooled_per_mb=round(x[col].sum() / x.mb.sum(), 3), est_per_mb=round(v, 3),
                             ci_lo=round(lo, 3), ci_hi=round(hi, 3), ci_unit="samples",
                             boot_missing=int(b[lv].isna().sum()), host_group=x.host_group.mode().iloc[0],
                             genomes_with_event=int((x[col] > 0).sum()), depth_form=form))
        for lv in zero["ph"]:
            x = s[s.ph == lv]
            rows.append(dict(response=name, model=mname, factor="phylum", level=lv, genomes=len(x),
                             samples=x["sample"].nunique(), events=0, median_depth=round(x.depth_used.median(), 1),
                             raw_pooled_per_mb=0.0, est_per_mb=0.0, ci_lo=np.nan, ci_hi=np.nan,
                             ci_unit="none (no event: not estimable)", boot_missing=n_boot,
                             host_group=x.host_group.mode().iloc[0], genomes_with_event=0, depth_form=form))
    print(f"{name}: depth form {form}; levels without an event {zero}; {int(s[col].sum()):,} events in {len(s):,} genomes", flush=True)
    return rows, fit_rows


def main_min_genes(a):
    """--min-genes N: the response 'indels with a recombinase and >= N genes' (events of panel_b_events.csv = the counted
    events; the recombinase ones are those of n_recombinase in indel_landscape_data.py)."""
    tag = f"_ge{a.min_genes}genes"
    name = f"indels with a recombinase and >= {a.min_genes} genes"
    g = pd.read_csv(f"{a.fig_dir}/indel_landscape_source_data.csv", dtype={"sample": str})
    g = g[g.set == "survey"].reset_index(drop=True)
    ev = pd.read_csv(f"{a.fig_dir}/panel_b_events.csv", dtype={"sample": str}, low_memory=False)
    ev = ev[(ev.set == "survey") & ev.mobility_gene.isin(ld.RECOMBINASES)]
    assert set(ev.genome_id) <= set(g.genome_id)
    g["n_recombinase"] = g.genome_id.map(ev.groupby("genome_id").size()).fillna(0).astype(int)
    if "n_recombinase" in pd.read_csv(f"{a.fig_dir}/indel_landscape_source_data.csv", nrows=1):
        old = pd.read_csv(f"{a.fig_dir}/indel_landscape_source_data.csv", dtype={"sample": str})
        old = old[old.set == "survey"].reset_index(drop=True)
        assert (old.n_recombinase.values == g.n_recombinase.values).all(), "the recombinase count differs from the landscape table"
    g["n_ge"] = g.genome_id.map(ev[ev.n_genes_in >= a.min_genes].groupby("genome_id").size()).fillna(0).astype(int)
    g[["genome_id", "sample", "habitat", "host_group", "phylum_model", "genome_length", "depth_used", "is_representative",
       "n_recombinase", "n_ge"]].rename(columns={"n_ge": f"n_recombinase_ge{a.min_genes}genes"}).to_csv(
        f"{a.fig_dir}/genome_counts{tag}.csv", index=False)
    s = g[g.is_representative == 1].reset_index(drop=True)
    s["ph"], s["mb"] = s.phylum_model, s.genome_length / 1e6
    s["lmb"], s["ld"] = np.log(s.mb), np.log(s.depth_used)
    rows, fit_rows = fit((name, "n_ge", s, a.boot))
    est = pd.DataFrame(rows)
    est["genomes_all"] = [int((g.phylum_model == lv).sum()) for lv in est.level]
    est.to_csv(f"{a.fig_dir}/model_estimates{tag}.tsv", sep="\t", index=False)
    pd.DataFrame(fit_rows).to_csv(f"{a.fig_dir}/model_fit{tag}.tsv", sep="\t", index=False)
    print(f"all survey genomes: {int(g.n_ge.sum()):,} events in {int((g.n_ge > 0).sum()):,} genomes "
          f"(model set: {int(s.n_ge.sum()):,} events in {int((s.n_ge > 0).sum()):,} of {len(s):,} genomes)")
    print("written:", f"{a.fig_dir}/model_estimates{tag}.tsv", f"{a.fig_dir}/model_fit{tag}.tsv", f"{a.fig_dir}/genome_counts{tag}.csv")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fig-dir", required=True, help="the folder bench/indel_landscape_data.py wrote")
    ap.add_argument("--boot", type=int, default=ld.N_BOOT)
    ap.add_argument("--min-genes", type=int, default=0,
                    help="N > 0: the single response 'indels with a recombinase and >= N genes' (see the docstring); new files _ge<N>genes only")
    a = ap.parse_args()
    if a.min_genes > 0:
        return main_min_genes(a)
    g = pd.read_csv(f"{a.fig_dir}/indel_landscape_source_data.csv", dtype={"sample": str})
    g = g[g.set == "survey"].reset_index(drop=True)
    ev = pd.read_csv(f"{a.fig_dir}/events_before_filter.csv", dtype={"sample": str}, low_memory=False)
    ev = ev[ev.set == "survey"]
    assert ev.event_bp.min() >= 500 and set(ev.genome_id) <= set(g.genome_id)
    g["n_all"] = g.genome_id.map(ev.groupby("genome_id").size()).fillna(0).astype(int)
    g["n_genes3"] = g.genome_id.map(ev[ev.n_genes_in >= 3].groupby("genome_id").size()).fillna(0).astype(int)
    assert (g.n_all == g.n_sides_before_filter).all(), "the events table and the genome table differ"
    g[["genome_id", "sample", "habitat", "host_group", "phylum_model", "genome_length", "depth_used", "is_representative",
       "n_all", "n_genes3"]].to_csv(f"{a.fig_dir}/all_indels_genome_counts.csv", index=False)
    s = g[g.is_representative == 1].reset_index(drop=True)
    s["ph"], s["mb"] = s.phylum_model, s.genome_length / 1e6
    s["lmb"], s["ld"] = np.log(s.mb), np.log(s.depth_used)
    with ProcessPoolExecutor(len(RESPONSES)) as ex:
        res = list(ex.map(fit, [(n, c, s, a.boot) for n, c in RESPONSES.items()]))
    est = pd.DataFrame([r for rows, _ in res for r in rows])
    est["genomes_all"] = [int((g.phylum_model == lv).sum()) for lv in est.level]
    est.to_csv(f"{a.fig_dir}/model_estimates_all_indels.tsv", sep="\t", index=False)
    pd.DataFrame([r for _, rows in res for r in rows]).to_csv(f"{a.fig_dir}/model_fit_all_indels.tsv", sep="\t", index=False)
    print("written:", f"{a.fig_dir}/model_estimates_all_indels.tsv")


if __name__ == "__main__":
    sys.exit(main())
