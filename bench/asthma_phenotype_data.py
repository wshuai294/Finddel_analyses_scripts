#!/usr/bin/env python
"""Long InDels of the TIPS infant-gut cohort (run2 samples asthma_1..20) against eczema and age (1 vs 12 months).

Only existing Finddel results are read (batch run 2026-11-05_a2a5675: every circular genome against the reads of its OWN
sample); nothing is mapped or called here. The cohort has no asthma case (asthma_84 = 0 for all ten children, all in the
control arm); the disease phenotype is eczema_12 (eczema diagnosed before 12 months), five children with and five without.

Input
  public/tips_phenotype.csv            the cohort manifest (one row per child x visit; Sample ID = child, Visit Day)
  public/datasets.tsv                  run2 sample -> original file name TIPS_<child>_<1Mo|12Mo>
  batch/runs/<run>/summary_per_genome.tsv, summary_events.tsv
  release/complete_indels_2026-11-11/complete_indels_ge500bp.tsv   the complete INS / DEL / REP >= 500 bp (headline records)
  release/ie_sites_2026-11-11/records.tsv                          sequence clusters = the same element in several genomes
  bench/figures/indel_function_matrix/indel_function_matrix_source_data.csv   functional category of the genes carried

Unit of observation. A child is the unit for eczema, a sample for age; genomes of one sample are not independent. Per
genome the number of complete INS / DEL / REP is modelled on depth and genome length over ALL human-gut genomes of the run
(log1p(count) ~ log10(depth used) + log10(length), ordinary least squares): what is detected depends on depth, so the
residual, not the raw count, is compared. A sample's value is the mean residual of its genomes.
Tests (exact, no distributional assumption):
  age      Mann-Whitney over samples (1 Mo vs 12 Mo), and the sign-flip test over the children with genomes at both visits;
  eczema   label permutation over the CHILDREN (all 252 splits of ten into five and five), statistic = sum over the two
           visits of (mean of the eczema samples - mean of the others); Mann-Whitney inside each visit as a description.
Benjamini-Hochberg over the metrics of one comparison.

Output in <out dir>: samples.csv, genomes.csv (the source data: one row per sample / genome), tests.csv, genus.csv,
classes.csv, functions.csv, shared_elements.csv
usage: python bench/asthma_phenotype_data.py <out dir>      (env sv_bench)
"""
import itertools
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
ROOT = "/groups/banfield/projects/multienv/findel"
RUN = f"{ROOT}/batch/runs/2026-11-05_a2a5675"
REL = f"{ROOT}/release/complete_indels_2026-11-11/complete_indels_ge500bp.tsv"
IE = f"{ROOT}/release/ie_sites_2026-11-11/records.tsv"
FUN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures/indel_function_matrix/indel_function_matrix_source_data.csv")
# Samples absent from datasets.tsv. The sequencing movie of the first read names the child for asthma_6 and asthma_16 (the
# movie of that child's other visit); asthma_17 is what is left (its movie is NOT the one of the child's 1 Mo sample), so
# its row is by elimination only. None of the three has a genome in the batch run: they enter no comparison.
INFERRED = {"asthma_6": ("208075159", "1Mo", "movie"), "asthma_16": ("210173216", "1Mo", "movie"),
            "asthma_17": ("211245247", "12Mo", "elimination")}
HEAD = ["INS", "DEL", "REP"]


def bh(p):
    p = np.asarray(p, float)
    q = np.full(len(p), np.nan)
    ok = np.where(~np.isnan(p))[0]
    if len(ok):
        o = ok[np.argsort(p[ok])]
        v = p[o] * len(o) / np.arange(1, len(o) + 1)
        q[o] = np.minimum(1, np.minimum.accumulate(v[::-1])[::-1])
    return q


# ---------------------------------------------------------------- samples
ph = pd.read_csv(f"{ROOT}/public/tips_phenotype.csv", dtype=str)
ph["subject"] = ph["Sample ID"]
ph["timepoint"] = ph["Visit Day"].map({"1 Month": "1Mo", "12 Month": "12Mo"})
assert ph.timepoint.notna().all() and len(ph) == 20 and ph.groupby("subject").timepoint.nunique().eq(2).all()
assert ph.asthma_84.eq("0").all() and ph.Group.eq("0").all(), "the cohort was read as having no asthma case"
ds = pd.read_csv(f"{ROOT}/public/datasets.tsv", sep="\t", dtype=str)
rows = []
for s, r in zip(ds["sample"], ds["runs"]):
    m = re.match(r"TIPS_(\d+)_(1Mo|12Mo)_", str(r))
    if str(s).startswith("asthma_") and m:
        rows.append((s, m.group(1), m.group(2), "datasets.tsv"))
rows += [(s, *v) for s, v in INFERRED.items()]
sm = pd.DataFrame(rows, columns=["sample", "subject", "timepoint", "mapping"])
assert len(sm) == 20 and not sm.duplicated(["subject", "timepoint"]).any()
cov = ["eczema_12", "asthma_84", "child_sex", "c_section", "gestational_age_weeks", "bf_duration", "pet_exposure", "solid_food",
       "MOM_eczema diagnosis_21", "DAD_eczema diagnosis_13"]
sm = sm.merge(ph[["subject", "timepoint"] + cov], on=["subject", "timepoint"], how="left", validate="1:1")
assert sm.eczema_12.notna().all()
sm["eczema"] = sm.eczema_12.astype(int)
sm["c_section"] = sm.c_section.map({"1": "no", "2": "yes"})

# ---------------------------------------------------------------- genomes
g = pd.read_csv(f"{RUN}/summary_per_genome.tsv", sep="\t")
g = g[g.category == "human"].copy()
ev = pd.read_csv(f"{RUN}/summary_events.tsv", sep="\t", low_memory=False)
ev = ev[(ev.category == "human") & ev.complete.astype(bool)]
assert (ev.groupby("genome_id").size().reindex(g.genome_id).fillna(0).values == g.complete.values).all()
rel = pd.read_csv(REL, sep="\t", low_memory=False)
rel = rel[rel.dataset == "human"]
h = ev[ev.type.isin(HEAD)]
g = g.set_index("genome_id")
g["n_all"] = h.groupby("genome_id").size().reindex(g.index).fillna(0)                       # complete INS/DEL/REP, any size
g["n500"] = rel.groupby("genome_id").size().reindex(g.index).fillna(0)                      # the release records
g["n10k"] = rel[rel.event_bp >= 10000].groupby("genome_id").size().reindex(g.index).fillna(0)
g["bp500"] = rel.groupby("genome_id").event_bp.sum().reindex(g.index).fillna(0)
for t in HEAD:
    g[f"n500_{t}"] = rel[rel.type == t].groupby("genome_id").size().reindex(g.index).fillna(0)
g["af_median500"] = rel.groupby("genome_id").af.median().reindex(g.index)
g["genus"] = g.classification.str.extract(r"g__([^;]*)")[0].replace("", np.nan)
g["species"] = g.classification.str.extract(r"s__([^;]*)")[0].replace("", np.nan)
g = g.reset_index()
METRICS = ["n500", "n10k", "n_all", "bp500", "n500_INS", "n500_DEL", "n500_REP"]
X = np.column_stack([np.ones(len(g)), np.log10(g.depth_used.clip(lower=1)), np.log10(g.length)])
coef = {}
for m in METRICS:
    y = np.log1p(g[m].values.astype(float))
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    g[f"res_{m}"] = y - X @ b
    g[f"{m}_per_mb"] = g[m] / g.length * 1e6
    coef[m] = b
a = g[g["sample"].str.startswith("asthma_")].merge(sm[["sample", "subject", "timepoint", "eczema"]], on="sample", validate="m:1")
keep = ["sample", "subject", "timepoint", "eczema", "genome_id", "length", "phylum", "genus", "species", "depth_full", "depth_used",
        "records", "complete"] + METRICS + ["af_median500"] + [f"{m}_per_mb" for m in METRICS] + [f"res_{m}" for m in METRICS]
a[keep].sort_values(["subject", "timepoint", "genome_id"]).to_csv(f"{OUT}/genomes.csv", index=False)

# element class and function per sample (records per Mb of the sample's genomes)
ra = rel[rel["sample"].isin(a["sample"])].copy()
ie = pd.read_csv(IE, sep="\t", low_memory=False)
ie = ie[ie.genome_id.astype(str).str.startswith("asthma_")].copy()
ie["sample"] = ie.genome_id.str.extract(r"^(asthma_\d+)")[0]
fun = pd.read_csv(FUN, low_memory=False)
fun = fun[(fun.dataset == "human") & fun["sample"].astype(str).str.startswith("asthma_") & (fun.shown == 1)]
mb = a.groupby("sample").length.sum() / 1e6
agg = a.groupby("sample").agg(genomes=("genome_id", "size"), genera=("genus", "nunique"), depth_median=("depth_used", "median"),
                              **{m: (m, "sum") for m in METRICS}, **{f"res_{m}": (f"res_{m}", "mean") for m in METRICS})
agg["mb"] = mb
for m in METRICS:
    agg[f"{m}_per_mb"] = agg[m] / agg.mb
CLS = ["IS_transposon", "prophage", "integrative_element", "ICE_conjugative", "other_accessory"]
for c in CLS:
    agg[f"class_{c}_per_mb"] = ra[ra.sv_class == c].groupby("sample").size().reindex(agg.index).fillna(0) / agg.mb
REC = ["DDE_IS_transposase", "tyrosine_recombinase", "LSR"]
one = ie.drop_duplicates("record_uid")
for c in REC:
    agg[f"rec_{c}_per_mb"] = one[one.class_in_element == c].groupby("sample").size().reindex(agg.index).fillna(0) / agg.mb
FCAT = ["Transport", "Carbon metabolism", "Genome maintenance and expression", "Signalling", "Antiviral defence"]
for c in FCAT:
    agg[f"fun_{c}_per_mb"] = fun[fun.category == c].groupby("sample").size().reindex(agg.index).fillna(0) / agg.mb
samples = sm.merge(agg.reset_index(), on="sample", how="left")
samples["genomes"] = samples.genomes.fillna(0).astype(int)
samples.sort_values(["eczema", "subject", "timepoint"]).to_csv(f"{OUT}/samples.csv", index=False)
S = samples[samples.genomes > 0].copy()

# ---------------------------------------------------------------- tests
TESTED = [f"res_{m}" for m in METRICS] + [f"{m}_per_mb" for m in ("n500", "n10k", "bp500")] + \
         [c for c in S.columns if c.startswith(("class_", "rec_", "fun_"))] + ["genomes", "depth_median"]
subj = sorted(S.subject.unique())
ecz = S.drop_duplicates("subject").set_index("subject").eczema
n_case = int(ecz.sum())


def strat_stat(v, cases):
    t = 0.0
    for tp in ("1Mo", "12Mo"):
        x = v[(S.timepoint == tp)]
        c = S.subject[x.index].isin(cases)
        if c.any() and (~c).any():
            t += x[c].mean() - x[~c].mean()
    return t


out = []
for m in TESTED:
    v = S[m].astype(float)
    # age
    x1, x12 = v[S.timepoint == "1Mo"], v[S.timepoint == "12Mo"]
    p_age = stats.mannwhitneyu(x1, x12, alternative="two-sided", method="exact").pvalue if x1.nunique() + x12.nunique() > 2 else np.nan
    w = S.pivot(index="subject", columns="timepoint", values=m).dropna()
    d = (w["12Mo"] - w["1Mo"]).values.astype(float)
    flips = [abs(np.dot(s, d)) for s in itertools.product((1, -1), repeat=len(d))]
    p_pair = float(np.mean(np.array(flips) >= abs(d.sum()) - 1e-12))
    # eczema: permutation of the children
    obs = strat_stat(v, set(ecz.index[ecz == 1]))
    perm = [strat_stat(v, set(c)) for c in itertools.combinations(subj, n_case)]
    p_ecz = float(np.mean(np.abs(perm) >= abs(obs) - 1e-12))
    row = dict(metric=m, median_1Mo=x1.median(), median_12Mo=x12.median(), n_1Mo=len(x1), n_12Mo=len(x12), p_age_mwu=p_age,
               pairs=len(d), pairs_up_at_12Mo=int((d > 0).sum()), median_pair_diff=float(np.median(d)), p_age_paired_signflip=p_pair,
               eczema_stat=obs, p_eczema_child_perm=p_ecz)
    for tp in ("1Mo", "12Mo"):
        c, k = v[(S.timepoint == tp) & (S.eczema == 1)], v[(S.timepoint == tp) & (S.eczema == 0)]
        row.update({f"median_eczema_{tp}": c.median(), f"median_control_{tp}": k.median(), f"n_eczema_{tp}": len(c), f"n_control_{tp}": len(k),
                    f"p_eczema_mwu_{tp}": stats.mannwhitneyu(c, k, alternative="two-sided", method="exact").pvalue
                    if len(c) and len(k) and c.nunique() + k.nunique() > 2 else np.nan})
    out.append(row)
T = pd.DataFrame(out)
T["q_age_mwu"] = bh(T.p_age_mwu)
T["q_eczema_child_perm"] = bh(T.p_eczema_child_perm)
T.to_csv(f"{OUT}/tests.csv", index=False)

# ---------------------------------------------------------------- genus: the same genus in both groups
rows = []
for gen, d in a.dropna(subset=["genus"]).groupby("genus"):
    r = dict(genus=gen, genomes=len(d), samples=d["sample"].nunique(), children=d.subject.nunique())
    for lab, k in (("1Mo", d.timepoint == "1Mo"), ("12Mo", d.timepoint == "12Mo"), ("eczema", d.eczema == 1), ("control", d.eczema == 0)):
        r[f"genomes_{lab}"] = int(k.sum())
        r[f"n500_per_mb_{lab}"] = round(d[k].n500.sum() / d[k].length.sum() * 1e6, 2) if k.any() else np.nan
        r[f"res_n500_{lab}"] = round(d[k].res_n500.mean(), 3) if k.any() else np.nan
    rows.append(r)
pd.DataFrame(rows).sort_values("genomes", ascending=False).to_csv(f"{OUT}/genus.csv", index=False)

# ---------------------------------------------------------------- classes and functions, pooled per group (description)
ra = ra.merge(sm[["sample", "subject", "timepoint", "eczema"]], on="sample")
grp = a.groupby(["timepoint", "eczema"]).agg(samples=("sample", "nunique"), genomes=("genome_id", "size"), mb=("length", lambda x: x.sum() / 1e6))
c1 = ra.assign(sv_class=ra.sv_class.fillna("not annotated (< 1 kb)")).groupby(["timepoint", "eczema", "sv_class"]).size().rename("records").reset_index()
c1 = c1.merge(grp.reset_index(), on=["timepoint", "eczema"])
c1["records_per_mb"] = (c1.records / c1.mb).round(3)
c1.to_csv(f"{OUT}/classes.csv", index=False)
f1 = fun.merge(sm[["sample", "timepoint", "eczema"]], on="sample")
f1 = f1.groupby(["timepoint", "eczema", "category"]).agg(genes=("protein", "size"), elements=("element", "nunique"), samples_with=("sample", "nunique")).reset_index()
f1 = f1.merge(grp.reset_index(), on=["timepoint", "eczema"])
f1["genes_per_mb"] = (f1.genes / f1.mb).round(3)
f1.to_csv(f"{OUT}/functions.csv", index=False)

# ---------------------------------------------------------------- the same element (sequence cluster) in several samples
ie = ie.merge(sm[["sample", "subject", "timepoint", "eczema"]], on="sample")
rows = []
for cl, d in ie.groupby("cluster"):
    if d["sample"].nunique() < 2:
        continue
    per = d.drop_duplicates("sample")
    rows.append(dict(cluster=cl, samples=d["sample"].nunique(), children=d.subject.nunique(),
                     same_child_both_visits=bool((d.groupby("subject").timepoint.nunique() == 2).any()),
                     eczema_children=per[per.eczema == 1].subject.nunique(), control_children=per[per.eczema == 0].subject.nunique(),
                     visits=",".join(sorted(per.timepoint.unique())), length_median=int(d["length"].median()),
                     class_in_element=d.class_in_element.mode().iat[0], genera=",".join(sorted(set(d.tax_genus.dropna().astype(str)))),
                     where=";".join(f"{s}({u}/{t}/{'E' if e else 'C'})" for s, u, t, e in per[["sample", "subject", "timepoint", "eczema"]].values),
                     records=";".join(d.record_uid.unique())))
pd.DataFrame(rows).sort_values(["same_child_both_visits", "children"], ascending=False).to_csv(f"{OUT}/shared_elements.csv", index=False)

# ---------------------------------------------------------------- screen
pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 200)
print("samples (20), genomes with a Finddel result per sample:")
print(samples.sort_values(["eczema", "subject", "timepoint"])[["sample", "subject", "timepoint", "eczema", "mapping", "c_section", "bf_duration",
                                                                 "genomes", "genera", "mb", "depth_median", "n500", "n10k", "n500_per_mb", "res_n500"]].round(2).to_string(index=False))
print("\ndepth model (intercept, log10 depth, log10 length):", {m: np.round(b, 2).tolist() for m, b in coef.items() if m in ("n500", "n10k")})
print("\ntests:")
print(T[["metric", "median_1Mo", "median_12Mo", "p_age_mwu", "q_age_mwu", "pairs", "pairs_up_at_12Mo", "p_age_paired_signflip", "median_eczema_1Mo",
         "median_control_1Mo", "median_eczema_12Mo", "median_control_12Mo", "p_eczema_child_perm", "q_eczema_child_perm"]].round(3).to_string(index=False))
print("\nshared elements:", len(rows), "clusters in >= 2 samples;", sum(r["same_child_both_visits"] for r in rows), "in one child at both visits")
