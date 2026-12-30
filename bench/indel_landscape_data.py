#!/usr/bin/env python
"""Source data of the combined figure "indel landscape of the circular complete genomes" (bench/plot_indel_landscape.py).

shuai 2026-11-13: one combined figure, a = metagenomes and circular complete genomes per habitat, b = indel length by
mobility class, c = indel density across phyla, d = indel density vs genome length, e = indel density across
habitats; "the indel density comparison should address the depth factor", decided as a REGRESSION ON DEPTH.

What an indel is here (shuai 2026-11-13: "we remove the indels with no mobility gene inside. A rep is not a event, we
should separate it as a ins and a del")
  - a REP record is two events: an insertion (its inserted side) and a deletion (its removed side), each counted when
    that side is >= 500 bp; INS / DEL records are one event. Size = the length of that side.
  - only the events with a mobility gene inside are counted (a serine / tyrosine recombinase or a DDE / IS transposase
    among the genes >= 50 % inside that side; bench/indel_mobility_gene_data.py --rep-sides both). The events without
    one are written to events_before_filter.csv and appear in no panel, count or model.
  n_indel, n_INS, n_DEL, indel_per_mb of the source data are these counts, not the columns of per_genome.tsv.

Inputs (nothing is recomputed from VCFs; depth >= 5x and AF < 1 are the rules of bench/release_stats.py)
  <release>/stats/per_genome.tsv          one row per genome: set, habitat, phylum, host group, length, depth, counts
  <release>/complete_indels_ge500bp.tsv   the events (size, type, class)
  <mobility>/mobility_gene.tsv            mobility gene inside every event, non-redundant elements (indel_mobility_gene_data.py)
  <data>/public/datasets.tsv              the sample table (bench/dataset_table.py); own_reads_stats.tsv for the Gb

Depth regression (survey set = prokaryote genomes of the metagenomes, depth >= 5x, events with AF < 1)
  negative binomial (NB2), events per genome, offset log(genome Mb), depth term on log(depth_used); the form of the
  depth term (linear / quadratic / natural cubic spline with 3 or 4 df) is the one with the lowest AIC of the joint
  model, and observed vs predicted events per depth stratum are written for every form (depth_diagnostics.tsv).
    D+H    depth + habitat            the habitat estimates (panel e)
    D+P    depth + phylum             the phylum estimates (panel c; phyla with < MIN_GENOMES genomes pooled as "other")
  With --clusters (the paper figure since 2026-11-18) every model is fitted on one genome per strain cluster, see main().
    D+H+P  depth + habitat + phylum   the depth curve of the per-genome adjustment, and each factor given the other
    D+H+P + log(genome length)        the length coefficient (panel d)
  Per genome: adj_per_mb = observed per Mb x mu(reference depth) / mu(own depth), D+H+P curve (a genome without an event
  stays 0). Per group: the model's events per Mb at the reference depth, 95 % interval from a cluster bootstrap that
  resamples SAMPLES within a habitat (genomes of one metagenome are not independent); a habitat with < 3 samples
  resamples its genomes instead and is flagged (ci_unit = genomes). The bootstrap refits the mean model with the
  dispersion of the full fit.
Depth is also abundance: the regression removes the detection effect together with any real link between abundance
and strain variation.

Writes into --out: indel_landscape_source_data.csv (one row per genome: panels c, d, e), panel_a_samples.csv,
panel_a_habitats.csv, panel_b_events.csv (the counted events), events_before_filter.csv (every INS / DEL side, with
and without a mobility gene), model_estimates.tsv, model_fit.tsv, depth_curve.csv, depth_diagnostics.tsv,
sensitivity.tsv, LANDSCAPE.md.
Usage (env methy: statsmodels; sv_bench and finddel have none):
  /home/shuaiw/miniconda3/envs/methy/bin/python bench/indel_landscape_data.py --release <release folder> --out <figure folder>
"""
import argparse, os, sys, warnings
import numpy as np
import pandas as pd
import patsy
import statsmodels.api as sm
from scipy.stats import chi2, spearmanr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cpr_names

F = "/groups/banfield/projects/multienv/findel"
MIN_GENOMES = 6           # phyla (CPR classes) modelled and shown on their own; --min-genomes. 10 until 2026-11-20 (as the
                          # figures of release_stats.py); shuai 2026-11-20: "lower the cutoff to five genomes in the main
                          # figure" (Omnitrophota, 6 genomes in the model, was pooled into "other"), then "把阈值改回6": at
                          # 5 the three groups of exactly 5 genomes came in, Micrarchaeota on top of panel c with 5 events
                          # in small genomes at low depth and an interval of 0 to 28 indels per Mb
REF_DEPTH = 30.0          # near the median depth of the survey genomes (26.7x)
N_BOOT = 1000
DEPTH_BINS = [5, 10, 20, 50, 100, np.inf]
DEPTH_LABELS = ["5-10x", "10-20x", "20-50x", "50-100x", ">=100x"]
FORMS = {"linear": "ld", "quadratic": "ld + I(ld ** 2)", "spline3": "cr(ld, df=3)", "spline4": "cr(ld, df=4)"}
# the sample table's environment -> the release's habitat label, for the two controls that are no habitat
CONTROLS = ("mock", "isolate")
# Every GTDB suffix phylum goes to its base name: Bacillota_A / _C / _I ... -> Bacillota, Desulfobacterota_B / _E,
# Myxococcota_A, Bacteroidota_A ... Until 2026-11-25 only the first two names were merged (shuai 2026-11-17), so that
# Myxococcota_A, which reached MIN_GENOMES in release 2026-11-24, stood in the figure with its suffix while the three
# Myxococcota genomes were pooled in "other" (shuai 2026-11-25: "这个suffix怎么没去掉").
PHYLUM_MERGE = r"^(.+)_[A-Z]{1,2}$"
# The release mixes two GTDB releases for the soil genomes (as for the CPR classes below): six soil genomes carry the older
# phylum name Nanoarchaeota, and three strain clusters (ANI >= 99 %) hold genomes of both names (found 2026-11-18 by the
# dereplication). One phylum, the current name.
PHYLUM_RENAME = {"Nanoarchaeota": "Nanobdellota"}
# shuai 2026-11-13: "only count 8 real metagenomes": four soil sample names of the release are the SAME read sets as
# four others, assembled a second time (metaMDBG, ggkbase; the source of CPR / DPANN genomes). Their genomes stay,
# under the metagenome they come from; panel_a() asserts that the read files are identical.
SAMPLE_MERGE = {"soil_115": "soil_s1_2", "soil_60": "soil_s3_1", "soil_80": "soil_s4_1", "soil_90": "soil_s3_2"}


def md(df, index=False):
    """A DataFrame as a Markdown table (pandas.to_markdown needs tabulate, which the env lacks)."""
    if index:
        df = df.reset_index()
    def cell(v):
        if isinstance(v, float):
            return "" if np.isnan(v) else (f"{v:.3g}" if abs(v) < 1e-3 and v != 0 else f"{v:,.3f}".rstrip("0").rstrip("."))
        return str(v)
    rows = ["| " + " | ".join(map(str, df.columns)) + " |", "|" + "---|" * len(df.columns)]
    rows += ["| " + " | ".join(cell(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(rows)


# --------------------------------------------------------------------------------------------- the models
class NB:
    """NB2 regression of `y` on a patsy right-hand side with an offset; ML dispersion, GLM refits for the bootstrap."""

    def __init__(self, rhs, df, y="n_indel"):
        self.rhs, self.df = rhs, df
        self.X = patsy.dmatrix(rhs, df, return_type="dataframe")
        self.info = self.X.design_info
        self.y, self.off = df[y].values.astype(float), df.lmb.values
        # A spline depth term (patsy cr) is a basis that sums to 1: with the intercept the design has one column too
        # many. The ML fit below does not mind; the IRLS refits of the bootstrap do (see refit).
        Xv, icpt = self.X.values, np.array([c == "Intercept" for c in self.X.columns])
        rk = np.linalg.matrix_rank(Xv)
        self.icpt_redundant = bool(icpt.any() and rk < Xv.shape[1] and np.linalg.matrix_rank(Xv[:, ~icpt]) == rk)
        self.icpt = icpt
        g0 = sm.GLM(self.y, self.X, family=sm.families.NegativeBinomial(alpha=1.0), offset=self.off).fit()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m = sm.NegativeBinomial(self.y, self.X, offset=self.off).fit(
                start_params=np.r_[g0.params.values, 1.0], method="bfgs", maxiter=5000, disp=0)
        assert m.mle_retvals["converged"], f"NB fit of '{rhs}' did not converge"
        self.m, self.alpha, self.beta = m, float(m.params.iloc[-1]), m.params.values[:-1]
        self.llf, self.k, self.aic = float(m.llf), len(m.params), float(m.aic)

    def design(self, new):
        return np.asarray(patsy.build_design_matrices([self.info], new)[0])

    def rate(self, X, beta=None):
        """exp(X beta) = events per Mb (offset 0); NaN for a row that uses a term the (bootstrap) beta does not have,
        0 for a row of a level without any event in the resample (beta = -inf, see refit)."""
        beta = self.beta if beta is None else beta
        gone, none = np.isnan(beta), np.isneginf(beta)
        r = np.exp(X @ np.where(gone | none, 0.0, beta))
        if none.any():
            r[(X[:, none] != 0).any(1)] = 0.0
        if gone.any():
            r[(X[:, gone] != 0).any(1)] = np.nan
        return r

    def per_mb(self, new, beta=None):
        """Predicted events per Mb (offset 0) of the rows of `new`."""
        return self.rate(self.design(new), beta)

    def refit(self, idx):
        """Mean parameters on the rows idx (bootstrap), dispersion fixed; NaN for a term absent from the resample.
        A level (a 0 / 1 column) whose genomes hold no event in the resample has no finite coefficient: the fit runs it
        to minus infinity and the weights of the IRLS step become NaN (release 2026-11-16, the recombinase response:
        habitats with a handful of events). Its estimate in this resample is 0 events per Mb: the coefficient is set to
        -inf and its genomes, which say nothing about the other terms at a rate of 0, are left out of the fit."""
        X, y = self.X.values[idx], self.y[idx]
        live = np.abs(X).sum(0) > 0
        level = live & ((X == 0) | (X == 1)).all(0) & ~(X == 1).all(0)
        none = level & (X.T @ y == 0)
        rows = ~(X[:, none] != 0).any(1)
        fit = live & ~none
        # The redundant intercept of a spline model is left out of the refit (its coefficient is 0: the same model,
        # the same rates). With it the weighted least squares of every IRLS step is rank deficient, the deviance
        # wanders instead of converging (200 iterations each time, the cost of the recombinase bootstrap on release
        # 2026-11-16) and one resample in 3,000 stepped to NaN weights.
        if self.icpt_redundant:
            fit = fit & ~self.icpt
        # Terms that the resample cannot tell apart are aliased: their columns are linearly dependent, so only a sum of
        # their coefficients is estimable. Case of release 2026-11-24: Nanohalarchaeota lives only in the hypersaline
        # habitat, whose genomes are resampled one by one (< 3 samples); a resample that draws none of the 5 hypersaline
        # Halobacteriota genomes has the habitat column equal to the lineage column (about 1 resample in 800). The IRLS
        # on such a design wanders as with the redundant intercept, and stepped to NaN weights once. The dependent
        # columns are found from the null space, enough of them are left out to make the fit of full rank (the rates of
        # every genome in the resample stay the same), and all of them get NaN: a level estimate that needs one of
        # them alone is missing in this resample (rate: NaN), like a term that is absent from it.
        Xf = X[rows][:, fit]
        sv, vt = np.linalg.svd(Xf, full_matrices=False)[1:]
        null = sv <= sv.max() * max(Xf.shape) * np.finfo(float).eps
        alias, keep = np.zeros(Xf.shape[1], bool), np.ones(Xf.shape[1], bool)
        if null.any():
            alias = (np.abs(vt[null]) > 1e-8).any(0)
            rank = int((~null).sum())
            for j in np.flatnonzero(alias):
                if keep.sum() == rank:
                    break
                keep[j] = False
                if np.linalg.matrix_rank(Xf[:, keep]) < rank:      # this column carried something of its own
                    keep[j] = True
            assert keep.sum() == rank, "aliased columns left in the bootstrap design"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = sm.GLM(y[rows], Xf[:, keep], family=sm.families.NegativeBinomial(alpha=self.alpha),
                       offset=self.off[idx][rows]).fit(maxiter=200)
        b = np.full(X.shape[1], np.nan)
        fi = np.flatnonzero(fit)
        b[fi[keep]] = r.params
        b[fi[alias]] = np.nan
        b[none] = -np.inf
        if self.icpt_redundant:
            b[self.icpt] = 0.0
        return b


def lr_test(full, reduced):
    stat, dfree = 2 * (full.llf - reduced.llf), full.k - reduced.k
    return stat, dfree, float(chi2.sf(stat, dfree))


def level_designs(model, df, factor):
    """Design rows that give the events per Mb at REF_DEPTH of every level of `factor`: the level's own row when the
    model has no other factor, else all genomes with the level set for every one of them (their other factor kept)."""
    out = {}
    others = [f for f in ("habitat", "ph") if f != factor and f"C({f})" in model.rhs]
    for lv in sorted(df[factor].unique()):
        new = df[["ld", "lmb", "habitat", "ph"]].copy() if others else df[["ld", "lmb", "habitat", "ph"]].iloc[:1].copy()
        new["ld"], new[factor] = np.log(REF_DEPTH), lv
        out[lv] = model.design(new)
    return out


def level_estimates(model, designs, beta=None):
    """Mean events per Mb over each level's design rows (rows whose other factor is absent from a resample are left
    out; a level absent from the resample is NaN)."""
    out = {}
    for lv, X in designs.items():
        r = model.rate(X, beta)
        out[lv] = float(np.nanmean(r)) if np.isfinite(r).any() else np.nan
    return out


def boot_indices(df, rng):
    """One cluster-bootstrap resample: within a habitat, samples with replacement (genomes when < 3 samples)."""
    idx = []
    for _, x in df.groupby("habitat"):
        by = x.groupby("sample").indices                      # positions inside x
        pos = np.flatnonzero(df.habitat.values == x.habitat.iloc[0])
        if len(by) >= 3:
            names = list(by)
            for s in rng.choice(len(names), len(names)):
                idx.append(pos[by[names[s]]])
        else:
            idx.append(rng.choice(pos, len(pos)))
    return np.concatenate(idx)


# ------------------------------------------------------------------------------------------------ panels
RECOMBINASES = ("LSR", "tyrosine_recombinase", "small_serine_recombinase")   # not the transposase-only elements
MOBILE = RECOMBINASES + ("DDE_IS_transposase",)       # an event is counted when one of these genes is inside it
RESPONSE = "indels with a mobility gene"              # the label of the main response in model_estimates.tsv


def panel_a(pg, t, out, events):
    d = pd.read_csv(f"{F}/public/datasets.tsv", sep="\t", dtype=str).fillna("")
    # the samples of the release: ours, and the public samples with a genome in it (release 2026-11-16; the status of
    # a public row says how far its sample is, not whether it is in the release)
    # 2026-11-24: ours as well only with a genome in the release. The table lists every sample of the batch dataset,
    # and the linear rounds (categories linear / linear_other, not released) brought soil_100 / soil_110 = second
    # assemblies of the read sets of soil_s4_2 / soil_s1_1 that hold no released genome
    in_rel = set(pg["sample"]) | set(SAMPLE_MERGE)
    d = d[d["sample"].isin(in_rel) & (((d.source == "own") & (d.status == "in dataset")) | (d.source == "public"))].copy()
    reads = d.set_index("sample").path
    assert all(reads[k] == reads[v] for k, v in SAMPLE_MERGE.items()), "SAMPLE_MERGE: the read files differ"
    d = d[~d["sample"].isin(SAMPLE_MERGE)]
    assert not d.path.duplicated().any(), f"read files shared by several samples: {d[d.path.duplicated(False)]['sample'].tolist()}"
    hab = pg.groupby("sample").habitat.agg(lambda x: x.mode().iloc[0])
    assert set(pg["sample"]) == set(d["sample"]), "release samples and the rows of datasets.tsv differ"
    d["habitat"] = d["sample"].map(hab)
    gb = {}
    stats = f"{F}/public/own_reads_stats.tsv"
    if os.path.exists(stats):
        st = pd.read_csv(stats, sep="\t")
        gb = dict(zip(st.file, st.sum_len / 1e9))
    # ours: the seqkit sum of the reads file; public: the table's own Gb (ENA base count of the runs)
    d["Gb"] = [gb.get(p, np.nan) if src == "own" else (float(g) if g else np.nan)
               for p, src, g in zip(d.path, d.source, d.Gb)]
    prok = pg[pg.set.isin(["survey", "mock", "isolate"])]
    cnt = pd.DataFrame({
        "prokaryote_genomes": prok.groupby("sample").size(),
        "prokaryote_genomes_ge5x": prok[prok.in_stats].groupby("sample").size(),
        "phage_genomes": pg[pg.set == "phage"].groupby("sample").size(),
        "indels_prokaryote": events[events.set != "phage"].groupby("sample").size(),     # with a mobility gene, REP split
        # shuai 2026-11-13: "show the indels with recombinases": a serine or tyrosine recombinase gene inside the indel
        "indels_recombinase": events[(events.set != "phage") & events.mobility_gene.isin(RECOMBINASES)].groupby("sample").size(),
        "elements_recombinase": events[(events.set != "phage") & events.mobility_gene.isin(RECOMBINASES)
                                       & (events.element_rep == 1)].groupby("sample").size(),
        "indels_phage": events[events.set == "phage"].groupby("sample").size()})
    s = d[["habitat", "sample", "environment", "instrument", "Gb", "contigs", "circular"]].merge(
        cnt, left_on="sample", right_index=True, how="left").fillna({c: 0 for c in cnt.columns})
    for c in cnt.columns:
        s[c] = s[c].astype(int)
    s["role"] = np.where(s.habitat.isin(CONTROLS), "control", "habitat")
    s = s.sort_values(["role", "habitat", "sample"], ascending=[False, True, True])
    s.to_csv(f"{out}/panel_a_samples.csv", index=False)
    h = s.groupby(["role", "habitat"]).agg(metagenomes=("sample", "size"), Gb=("Gb", lambda x: x.sum(min_count=1)),
                                           samples_with_Gb=("Gb", "count"),
                                           **{c: (c, "sum") for c in cnt.columns}).reset_index()
    h = h.sort_values(["role", "prokaryote_genomes"], ascending=[False, False])
    h.to_csv(f"{out}/panel_a_habitats.csv", index=False)
    return s, h


def panel_b(pg, t, out, mobility):
    """One row per event = one INS / DEL side of a record (a REP gives up to two: its inserted and its removed side, each
    >= 500 bp): size, the mobility gene inside (bench/indel_mobility_gene_data.py --rep-sides both: class_in_element),
    the sequence cluster = non-redundant element. Returns the COUNTED events, those with a mobility gene inside
    (panel_b_events.csv); every event is in events_before_filter.csv. element_rep marks one counted event per element
    WITHIN the record's set, PASS first, then the longest, the rule of cluster_elements.py. sv_class is the finddel
    annotate class of the RECORD (annotate reads the inserted side of a REP)."""
    ev = t[t.af < 1].merge(pg[["genome_id", "set", "in_stats"]], on="genome_id")
    ev = ev[ev.in_stats]
    ev["habitat"] = ev.genome_id.map(pg.set_index("genome_id").habitat)
    ev["sv_class"] = ev.sv_class.fillna("").replace("", "not annotated")
    mg = pd.read_csv(mobility, sep="\t").rename(columns={"length": "element_bp", "class_in_element": "mobility_gene",
                                                         "cluster": "element"})
    assert not mg.duplicated(["record_uid", "side"]).any()
    want = (ev.type.eq("INS") | (ev.type.eq("REP") & (ev.inserted_bp >= 500))).sum() + (
        ev.type.eq("DEL") | (ev.type.eq("REP") & (ev.removed_bp >= 500))).sum()
    rec = set(ev.record_uid)
    ev = ev.rename(columns={"type": "record_type", "event_bp": "record_bp"}).merge(
        mg[["record_uid", "side", "element_bp", "mobility_gene", "n_genes_in", "element"]], on="record_uid", how="inner")
    assert len(ev) == want and set(ev.record_uid) == rec, "the mobility table is not this release with --rep-sides both"
    side_bp = np.where(ev.side == "inserted", ev.inserted_bp, ev.removed_bp)
    assert (ev.element_bp == side_bp).all(), "side length differs from the release table"
    ev["type"] = np.where(ev.side == "inserted", "INS", "DEL")
    ev["event_bp"] = ev.element_bp
    ev["counted"] = ev.mobility_gene.isin(MOBILE).astype(int)
    assert set(ev.mobility_gene) <= set(MOBILE) | {"none"}
    ev = ev.reset_index(drop=True)
    cnt = ev[ev.counted == 1]
    order = cnt.assign(p=cnt["filter"].ne("PASS")).sort_values(["set", "element", "p", "element_bp"],
                                                               ascending=[True, True, True, False])
    ev["element_rep"] = 0
    ev.loc[order.drop_duplicates(["set", "element"]).index, "element_rep"] = 1
    cols = ["record_uid", "side", "set", "dataset", "habitat", "sample", "genome_id", "host_group", "record_type", "type",
            "event_bp", "filter", "af", "sv_class", "confidence", "annotated", "element_bp", "mobility_gene",
            "n_genes_in", "element", "element_rep", "counted"]
    ev[cols].to_csv(f"{out}/events_before_filter.csv", index=False)
    ev[ev.counted == 1][cols].to_csv(f"{out}/panel_b_events.csv", index=False)
    return ev[cols]


# -------------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--release", required=True)
    ap.add_argument("--out", default=f"{F}/bench/figures/indel_landscape")
    ap.add_argument("--boot", type=int, default=N_BOOT)
    ap.add_argument("--mobility", default=f"{F}/release/indel_mobility_gene_2026-11-13_sides/mobility_gene.tsv",
                    help="mobility_gene.tsv of bench/indel_mobility_gene_data.py --rep-sides both on the same release")
    ap.add_argument("--clusters", default="",
                    help="genome_clusters.csv of bench/indel_landscape_derep.py cluster: every model is fitted on ONE genome "
                         "per strain cluster (is_representative == 1; shuai 2026-11-18). Without it: on all genomes")
    ap.add_argument("--phylum-merge", default=PHYLUM_MERGE,
                    help="regex of the suffix phyla that go to their base name (group 1). The run of 2026-11-24 "
                         "(habitat layout, supplements 1, 2, 5, 7, 9) merged only "
                         "'^(Bacillota|Desulfobacterota)_[A-Z]+$' and is kept in that form")
    ap.add_argument("--cpr-r232", default=f"{F}/cpr_genome_tree/2026-11-11/gtdbtk_classify/gtdbtk.bac120.summary.tsv",
                    help="GTDB-Tk r232 summary of the CPR genomes whose release taxonomy carries older class names")
    ap.add_argument("--cpr-groups", default=cpr_names.RELEASE_TABLE,
                    help="genome_id, ggkbase_broad_group, ggkbase_subgroup of every CPR genome: a CPR genome enters the models by its "
                         "ggKbase broad group (shuai 2026-12-18; read through bench/cpr_names.py). '' = by its GTDB r232 class, the figure until "
                         "that day")
    ap.add_argument("--min-genomes", type=int, default=MIN_GENOMES,
                    help="a phylum (CPR class) is a level of the models when it has at least this many genomes IN THE MODEL; "
                         "the others are pooled as 'other' (10 = the figure until 2026-11-19)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    pg = pd.read_csv(f"{a.release}/stats/per_genome.tsv", sep="\t", dtype={"sample": str, "genome_id": str})
    pg["sample"] = pg["sample"].replace(SAMPLE_MERGE)
    t = pd.read_csv(f"{a.release}/complete_indels_ge500bp.tsv", sep="\t", dtype={"sample": str, "genome_id": str},
                    low_memory=False)
    t["sample"] = t["sample"].replace(SAMPLE_MERGE)
    events_all = panel_b(pg, t, a.out, a.mobility)
    events = events_all[events_all.counted == 1].reset_index(drop=True)
    samples, habs = panel_a(pg, t, a.out, events)

    s = pg[(pg.set == "survey") & pg.in_stats].copy().reset_index(drop=True)
    sa = events_all[events_all.set == "survey"]
    assert sa.groupby("genome_id").record_uid.nunique().reindex(s.genome_id, fill_value=0).eq(
        s.n_indel.values).all(), "records per genome differ from per_genome.tsv"
    # the counts of this figure replace the release's: REP split into INS + DEL, only events with a mobility gene
    s = s.rename(columns={"n_indel": "n_records_release"}).drop(
        columns=["n_INS", "n_DEL", "n_REP", "n_ins_del", "n_indel_pass", "indel_per_mb", "ins_del_per_mb", "indel_per_mb_pass"])
    se = events[events.set == "survey"]
    per = lambda x: s.genome_id.map(x.groupby("genome_id").size()).fillna(0).astype(int)
    s["n_sides_before_filter"] = per(sa)
    s["n_INS"], s["n_DEL"], s["n_indel"] = per(se[se.type == "INS"]), per(se[se.type == "DEL"]), per(se)
    s["n_indel_pass"] = per(se[se["filter"] == "PASS"])
    s["indel_per_mb"] = s.n_indel / (s.genome_length / 1e6)
    s["indel_per_mb_pass"] = s.n_indel_pass / (s.genome_length / 1e6)
    for f in ("habitat", "phylum"):
        z = s.groupby(f).n_indel.sum()
        print(f"{f} levels without a counted event: {list(z[z == 0].index)}")
    s["mb"] = s.genome_length / 1e6
    s["lmb"], s["ld"] = np.log(s.mb), np.log(s.depth_used)
    # shuai 2026-11-17: "merge bacillota_* to bacillota. and the Desu.._* same": the GTDB suffix phyla of these two names are
    # one level of the model and one row of panels c / d (column phylum keeps the GTDB name, phylum_model the merged one)
    pm = s.phylum.replace(PHYLUM_RENAME).str.replace(a.phylum_merge, r"\1", regex=True)
    print("phyla merged for the model:", s[pm != s.phylum].groupby(["phylum"]).size().to_dict())
    # shuai 2026-11-17: "put it in panel c": the CPR genomes enter the model by class, the other genomes by phylum (the
    # phylum holds classes that differ; toy bench/plot_fig2c_cpr_classes_toy.py). Class = GTDB r232: the release mixes two
    # GTDB releases for the soil genomes (Paceibacteria, ABY1 are older names), a genome of the r232 classification of
    # cpr_genome_tree takes its class there. A class with < MIN_GENOMES genomes is pooled into "other" like a small phylum.
    r232 = pd.read_csv(a.cpr_r232, sep="\t", dtype=str).set_index("user_genome").classification.str.extract(r"c__([^;]*)")[0]
    is_cpr = s.host_group.eq("CPR")
    cls = s.genome_id.map(r232).fillna(s.tax_class)
    assert is_cpr.sum() and cls[is_cpr].notna().all() and not cls[is_cpr].isin(["Paceibacteria", "ABY1", ""]).any()
    s["cpr_class"] = np.where(is_cpr, cls, "")
    print("CPR genomes by class (r232):", s.cpr_class[is_cpr].value_counts().to_dict(),
          "| renamed:", s[is_cpr & (s.cpr_class != s.tax_class)].groupby(["tax_class", "cpr_class"]).size().to_dict())
    # shuai 2026-12-18 ("全都换成ggkbase name", then "cpr lineage name use the broad group name"): the CPR lineage of the
    # paper is the ggKbase broad group, not the GTDB class. The two do not nest (bench/cpr_names.py: the class
    # Gracilibacteria = 3 groups, Parcubacteria = most of two classes), so the level of the model is the group and the
    # genome counts of a row are the group's. cpr_class stays in the table as the GTDB class of the genome and cpr_subgroup
    # as the lineage within Parcubacteria (not a level of any model). Same rule as before for a small level: < MIN_GENOMES
    # model genomes -> "other".
    if a.cpr_groups:
        assert os.path.samefile(a.cpr_groups, cpr_names.RELEASE_TABLE), "another table than the one bench/cpr_names.py reads"
        s["cpr_group"] = [cpr_names.group(g) if c else "" for g, c in zip(s.genome_id, is_cpr)]   # KeyError: a CPR genome without a group
        s["cpr_subgroup"] = [cpr_names.subgroup(g) if c else "" for g, c in zip(s.genome_id, is_cpr)]
        print("CPR genomes by ggKbase broad group:", s.cpr_group[is_cpr].value_counts().to_dict())
        print("GTDB class x ggKbase group:", s[is_cpr].groupby(["cpr_class", "cpr_group"]).size().to_dict())
    else:
        s["cpr_group"] = s["cpr_subgroup"] = ""
    pm = pm.where(~is_cpr, s.cpr_group if a.cpr_groups else s.cpr_class)
    # shuai 2026-11-18 ("replace it"): the models are fitted on one genome per strain cluster. A population sampled in
    # several metagenomes (time series) is several genomes of the survey, and the claims of panels c and e are about
    # lineages and habitats: their unit is the strain. The cluster table is made by bench/indel_landscape_derep.py
    # (skani, single linkage, representative = the deepest genome). From here on `s` is the model set (the
    # representatives) and `allg` every survey genome; the events and elements of panels a, b, d are those of all genomes.
    if a.clusters:
        cl = pd.read_csv(a.clusters, dtype={"genome_id": str}).set_index("genome_id")
        assert set(cl.index) == set(s.genome_id), "--clusters was made on another genome set"
        for c in ("cluster", "cluster_size", "is_representative"):
            s[c] = s.genome_id.map(cl[c])
    else:
        s["cluster"], s["cluster_size"], s["is_representative"] = s.genome_id, 1, 1
    is_rep = s.is_representative.eq(1)
    assert is_rep.sum() == s.cluster.nunique()
    print(f"model set: {int(is_rep.sum()):,} representatives of {len(s):,} genomes; clusters with two model groups: "
          f"{int((pm.groupby(s.cluster).nunique() > 1).sum())}")
    n = pm[is_rep].value_counts()                 # a group needs MIN_GENOMES genomes IN THE MODEL
    s["ph"] = np.where(pm.isin(n[n >= a.min_genomes].index) & pm.ne("unassigned"), pm, "other")
    if a.cpr_groups:    # the groups with a row here are the ones Figure 3 c and Figure 4 supplement 1 b colour
        own = sorted(set(s.ph[is_cpr]) - {"other"})
        assert own == sorted(cpr_names.SHOWN), f"CPR groups with >= {a.min_genomes} model genomes {own} != bench/cpr_names.py SHOWN"
    s["depth_bin"] = pd.cut(s.depth_used, DEPTH_BINS, right=False, labels=DEPTH_LABELS).astype(str)
    rcount = events[(events.set == "survey") & events.mobility_gene.isin(RECOMBINASES)].groupby("genome_id").size()
    s["n_recombinase"] = s.genome_id.map(rcount).fillna(0).astype(int)
    allg, s = s, s[is_rep].reset_index(drop=True)
    for f in ("habitat", "ph"):
        z = s.groupby(f).n_indel.sum()
        print(f"{f} levels of the model set without a counted event: {list(z[z == 0].index)}")

    # ---- the form of the depth term: joint model, AIC + observed vs predicted per depth stratum
    fit_rows, diag_rows, joint = [], [], {}
    for form, term in FORMS.items():
        m = joint[form] = NB(f"{term} + C(habitat) + C(ph)", s)
        fit_rows.append(dict(table="depth_form", model="D+H+P", term=form, aic=round(m.aic, 1), llf=round(m.llf, 2),
                             k=m.k, alpha=round(m.alpha, 3)))
        mu = (m.per_mb(s) * s.mb).values
        pearson = (s.n_indel.values - mu) / np.sqrt(mu + m.alpha * mu ** 2)
        p_event = 1 - (1 + m.alpha * mu) ** (-1 / m.alpha)             # NB2: P(at least one event)
        for b in DEPTH_LABELS:
            k = (s.depth_bin == b).values
            top = np.sort(s.n_indel.values[k])[::-1][:5].sum()
            diag_rows.append(dict(check="observed_vs_predicted", depth_form=form, group=b, genomes=int(k.sum()),
                                  observed=int(s.n_indel[k].sum()), predicted=round(float(mu[k].sum()), 1),
                                  ratio=round(float(mu[k].sum() / s.n_indel[k].sum()), 3),
                                  events_of_top5_genomes=int(top),
                                  mean_pearson_residual=round(float(pearson[k].mean()), 3),
                                  pct_with_event_observed=round(100 * float((s.n_indel.values[k] > 0).mean()), 1),
                                  pct_with_event_predicted=round(100 * float(p_event[k].mean()), 1)))
    form = min(joint, key=lambda f: joint[f].aic)             # (the forms of the all-indel joint model)
    term = FORMS[form]
    J = joint[form]
    models = {"D": NB(term, s), "D+H": NB(f"{term} + C(habitat)", s), "D+P": NB(f"{term} + C(ph)", s), "D+H+P": J,
              "H+P": NB("C(habitat) + C(ph)", s), "D+H+P+L": NB(f"{term} + C(habitat) + C(ph) + lmb", s),
              "D+L": NB(f"{term} + lmb", s)}
    for k, m in models.items():
        fit_rows.append(dict(table="model", model=k, term=form, aic=round(m.aic, 1), llf=round(m.llf, 2), k=m.k,
                             alpha=round(m.alpha, 3)))
    for name, full, red in (("habitat | depth", "D+H", "D"), ("phylum | depth", "D+P", "D"),
                            ("habitat | depth + phylum", "D+H+P", "D+P"), ("phylum | depth + habitat", "D+H+P", "D+H"),
                            ("depth | habitat + phylum", "D+H+P", "H+P"),
                            ("genome length | depth + habitat + phylum", "D+H+P+L", "D+H+P"),
                            ("genome length | depth", "D+L", "D")):
        st, dfree, p = lr_test(models[full], models[red])
        fit_rows.append(dict(table="lr_test", model=f"{full} vs {red}", term=name, lr_chi2=round(st, 2), df=dfree, p=p))

    # ---- per genome: the adjustment to the reference depth (joint depth curve)
    for df in (s, allg):          # (the genomes outside the model set get the curve of the model too)
        ref = df[["ld", "lmb", "habitat", "ph"]].copy()
        ref["ld"] = np.log(REF_DEPTH)
        df["depth_factor"] = J.per_mb(ref) / J.per_mb(df)
        df["adj_per_mb"] = df.indel_per_mb * df.depth_factor
        df["adj_per_mb_pass"] = df.indel_per_mb_pass * df.depth_factor
        df["expected_n"] = J.per_mb(df) * df.mb
    grid = pd.DataFrame(dict(depth=np.exp(np.linspace(np.log(5), np.log(s.depth_used.max()), 120))))
    base = pd.concat([s[["lmb", "habitat", "ph"]].iloc[:1]] * len(grid), ignore_index=True)
    base["ld"] = np.log(grid.depth)
    Xc, Xc_ref = J.design(base), J.design(base.assign(ld=np.log(REF_DEPTH)))
    curve = grid.assign(relative_to_ref=J.rate(Xc) / J.rate(Xc_ref))

    # ---- bootstrap: group estimates, the length coefficient, the depth curve
    rng = np.random.default_rng(1)
    plan = [("D+H", "habitat"), ("D+P", "ph"), ("D+H+P", "habitat"), ("D+H+P", "ph")]
    designs = {k: level_designs(models[k[0]], s, k[1]) for k in plan}
    point = {k: level_estimates(models[k[0]], designs[k]) for k in plan}
    L, DL = models["D+H+P+L"], models["D+L"]
    il, idl = list(L.X.columns).index("lmb"), list(DL.X.columns).index("lmb")
    boot = {k: [] for k in plan}
    bl, bdl, bcurve = [], [], []
    for _ in range(a.boot):
        idx = boot_indices(s, rng)
        beta = {m: models[m].refit(idx) for m in ("D+H", "D+P", "D+H+P")}
        for k in plan:
            boot[k].append(level_estimates(models[k[0]], designs[k], beta[k[0]]))
        bl.append(L.refit(idx)[il]); bdl.append(DL.refit(idx)[idl])
        bj = np.nan_to_num(beta["D+H+P"], neginf=0.0)   # the depth columns are never absent; the ratio drops the rest
        bcurve.append(J.rate(Xc, bj) / J.rate(Xc_ref, bj))
    curve["ci_lo"], curve["ci_hi"] = np.percentile(bcurve, [2.5, 97.5], axis=0)
    curve.round(4).to_csv(f"{a.out}/depth_curve.csv", index=False)

    est = []
    for (mname, factor), pt in point.items():
        b = pd.DataFrame(boot[(mname, factor)])
        for lv, v in pt.items():
            x = s[s[factor] == lv]
            nsamp = x["sample"].nunique()
            unit = "samples" if factor == "ph" or nsamp >= 3 else "genomes"      # see boot_indices
            lo, hi = np.nanpercentile(b[lv], [2.5, 97.5])
            est.append(dict(model=mname, factor="phylum" if factor == "ph" else "habitat", level=lv, genomes=len(x),
                            samples=nsamp, events=int(x.n_indel.sum()), median_depth=round(x.depth_used.median(), 1),
                            raw_median_per_mb=round(x.indel_per_mb.median(), 3),
                            raw_pooled_per_mb=round(x.n_indel.sum() / x.mb.sum(), 3),
                            adj_median_per_mb=round(x.adj_per_mb.median(), 3),
                            est_per_mb=round(v, 3), ci_lo=round(lo, 3), ci_hi=round(hi, 3), ci_unit=unit,
                            boot_missing=int(b[lv].isna().sum()),
                            host_group=x.host_group.mode().iloc[0] if factor == "ph" else ""))
    est = pd.DataFrame(est)
    est.insert(0, "response", RESPONSE)
    est["genomes_with_event"] = [int((s.loc[s["ph" if f == "phylum" else "habitat"] == lv, "n_indel"] > 0).sum())
                                 for f, lv in zip(est.factor, est.level)]

    # ---- the same for the indels with a recombinase inside (shuai 2026-11-13: "in c, d, only show the recombinase
    # indel number. If a genome has enough depth but no indel, it should also go into the figure"): every genome of the
    # survey set (depth >= 5x) is in the fit with its count, 0 included; depth form chosen again for this response
    # A level without any indel with a recombinase has no finite estimate (its coefficient runs to minus infinity):
    # the model is fitted on the genomes of the other levels (sr) and the level is a row of the table with its 0 events,
    # est_per_mb 0 and no interval (release 2026-11-16: coral, 8 genomes).
    zero = {f: sorted(z[z == 0].index) for f in ("habitat", "ph") for z in [s.groupby(f).n_recombinase.sum()]}
    print("levels without any indel with a recombinase (not in the recombinase model):", zero)
    sr = s[~s.habitat.isin(zero["habitat"]) & ~s.ph.isin(zero["ph"])].reset_index(drop=True)
    for f in ("habitat", "ph"):
        z = sr.groupby(f).n_recombinase.sum()
        assert (z > 0).all(), f"{f} levels without any indel with a recombinase (not estimable): {list(z[z == 0].index)}"
    rjoint = {f: NB(f"{t} + C(habitat) + C(ph)", sr, y="n_recombinase") for f, t in FORMS.items()}
    for f, m in rjoint.items():
        fit_rows.append(dict(table="depth_form", model="recombinase D+H+P", term=f, aic=round(m.aic, 1),
                             llf=round(m.llf, 2), k=m.k, alpha=round(m.alpha, 3)))
    rform = min(rjoint, key=lambda f: rjoint[f].aic)
    rterm = FORMS[rform]
    rmodels = {"D": NB(rterm, sr, y="n_recombinase"), "D+H": NB(f"{rterm} + C(habitat)", sr, y="n_recombinase"),
               "D+P": NB(f"{rterm} + C(ph)", sr, y="n_recombinase"), "D+H+P": rjoint[rform]}
    for name, full, red in (("habitat | depth", "D+H", "D"), ("phylum | depth", "D+P", "D"),
                            ("habitat | depth + phylum", "D+H+P", "D+P"), ("phylum | depth + habitat", "D+H+P", "D+H")):
        st, dfree, pv = lr_test(rmodels[full], rmodels[red])
        fit_rows.append(dict(table="lr_test", model=f"recombinase {full} vs {red}", term=name, lr_chi2=round(st, 2),
                             df=dfree, p=pv))
    rdes = {k: level_designs(rmodels[k[0]], sr, k[1]) for k in plan}
    rpoint = {k: level_estimates(rmodels[k[0]], rdes[k]) for k in plan}
    rboot = {k: [] for k in plan}
    rng2 = np.random.default_rng(2)
    for _ in range(a.boot):
        idx = boot_indices(sr, rng2)
        beta = {m: rmodels[m].refit(idx) for m in ("D+H", "D+P", "D+H+P")}
        for k in plan:
            rboot[k].append(level_estimates(rmodels[k[0]], rdes[k], beta[k[0]]))
    rest = []
    for (mname, factor), pt in rpoint.items():
        b = pd.DataFrame(rboot[(mname, factor)])
        for lv, v in pt.items():
            x = sr[sr[factor] == lv]
            nsamp = x["sample"].nunique()
            lo, hi = np.nanpercentile(b[lv], [2.5, 97.5])
            rest.append(dict(response="indels with a recombinase", model=mname,
                             factor="phylum" if factor == "ph" else "habitat", level=lv, genomes=len(x), samples=nsamp,
                             events=int(x.n_recombinase.sum()), median_depth=round(x.depth_used.median(), 1),
                             raw_median_per_mb=round((x.n_recombinase / x.mb).median(), 3),
                             raw_pooled_per_mb=round(x.n_recombinase.sum() / x.mb.sum(), 3),
                             est_per_mb=round(v, 3), ci_lo=round(lo, 3), ci_hi=round(hi, 3),
                             ci_unit="samples" if factor == "ph" or nsamp >= 3 else "genomes",
                             boot_missing=int(b[lv].isna().sum()),
                             host_group=x.host_group.mode().iloc[0] if factor == "ph" else "",
                             genomes_with_event=int((x.n_recombinase > 0).sum())))
    for factor, levels in zero.items():
        for lv in levels:
            x = s[s[factor] == lv]
            for mname in [m for m, f in plan if f == factor]:
                rest.append(dict(response="indels with a recombinase", model=mname,
                                 factor="phylum" if factor == "ph" else "habitat", level=lv, genomes=len(x),
                                 samples=x["sample"].nunique(), events=0, median_depth=round(x.depth_used.median(), 1),
                                 raw_median_per_mb=0.0, raw_pooled_per_mb=0.0, est_per_mb=0.0, ci_lo=np.nan,
                                 ci_hi=np.nan, ci_unit="none (no event: not estimable)", boot_missing=a.boot,
                                 host_group=x.host_group.mode().iloc[0] if factor == "ph" else "",
                                 genomes_with_event=0))
    est = pd.concat([est, pd.DataFrame(rest)], ignore_index=True)
    # genomes = the genomes of the level in the model (one per strain cluster with --clusters), genomes_all = in the survey
    est["genomes_all"] = [int((allg["ph" if f == "phylum" else "habitat"] == lv).sum()) for f, lv in zip(est.factor, est.level)]
    est.to_csv(f"{a.out}/model_estimates.tsv", sep="\t", index=False)
    ea, er = est[est.response == RESPONSE], est[est.response != RESPONSE]

    for name, m, bb, i in (("D+H+P+L", L, bl, il), ("D+L", DL, bdl, idl)):
        lo, hi = np.nanpercentile(bb, [2.5, 97.5])
        fit_rows.append(dict(table="length_coef", model=name, term="log(genome Mb)", coef=round(float(m.beta[i]), 3),
                             se_wald=round(float(m.m.bse.iloc[i]), 3), ci_lo=round(lo, 3), ci_hi=round(hi, 3)))
    for label, col in (("raw", "indel_per_mb"), ("depth-adjusted", "adj_per_mb")):
        for grp, x in [("all", s)] + [(k, x) for k, x in s.groupby("host_group")]:
            r, p = spearmanr(x.genome_length, x[col])
            fit_rows.append(dict(table="spearman_length", model=label, term=grp, genomes=len(x), rho=round(r, 3), p=p))
    pd.DataFrame(fit_rows).to_csv(f"{a.out}/model_fit.tsv", sep="\t", index=False)

    # ---- diagnostics: what is left of the depth trend
    for label, col in (("raw", "indel_per_mb"), ("depth-adjusted", "adj_per_mb")):
        for by, grp in [("all", [("survey", s)]), ("habitat", s.groupby("habitat")), ("host_group", s.groupby("host_group"))]:
            for k, x in grp:
                if len(x) >= 10:
                    z = x[x.n_indel > 0]
                    diag_rows.append(dict(check=f"spearman_depth_{label}", depth_form=form, group=f"{by}: {k}",
                                          genomes=len(x), rho=round(spearmanr(x.depth_used, x[col])[0], 3),
                                          rho_genomes_with_event=round(spearmanr(z.depth_used, z[col])[0], 3)
                                          if len(z) >= 10 else np.nan))
    for b in DEPTH_LABELS:        # the habitats inside one depth stratum (no model): does the model's order hold?
        x = s[s.depth_bin == b]
        for k, y in x.groupby("habitat"):
            if len(y) >= 5:
                diag_rows.append(dict(check="stratum_pooled_per_mb", depth_form="none", group=f"{b} | {k}",
                                      genomes=len(y), observed=int(y.n_indel.sum()),
                                      pooled_per_mb=round(y.n_indel.sum() / y.mb.sum(), 3),
                                      median_per_mb=round(y.indel_per_mb.median(), 3)))
    diag = pd.DataFrame(diag_rows)
    diag.to_csv(f"{a.out}/depth_diagnostics.tsv", sep="\t", index=False)

    # ---- sensitivity of the group estimates
    sens = []
    variants = {"main": (s, "n_indel"), "PASS only": (s, "n_indel_pass"),
                "depth >= 10x": (s[s.depth_used >= 10], "n_indel"), "depth >= 20x": (s[s.depth_used >= 20], "n_indel"),
                "depth < 290x (not capped)": (s[s.depth_used < 290], "n_indel")}
    for vname, (x, y) in variants.items():
        x = x.reset_index(drop=True)
        for mname, factor in (("D+H", "habitat"), ("D+P", "ph")):
            keep = x[factor].map(x[factor].value_counts()) >= 3          # a level needs a few genomes to be estimable
            xx = x[keep].reset_index(drop=True)
            # a level without any event in this variant has no finite coefficient (the rule of the recombinase model
            # above): it is left out of the fit and is a row with est_per_mb 0. Release 2026-11-24: the first variant
            # with such a level (the GLM start of NB stepped to NaN weights)
            z = xx.groupby(factor)[y].sum()
            none = sorted(z[z == 0].index)
            if none:
                print(f"sensitivity '{vname}' {mname}: levels without an event (est 0, not in the fit): {none}")
            for lv in none:
                sens.append(dict(variant=vname, model=mname, factor="phylum" if factor == "ph" else "habitat", level=lv,
                                 genomes=int((xx[factor] == lv).sum()), est_per_mb=0.0))
            xx = xx[~xx[factor].isin(none)].reset_index(drop=True)
            m = NB(f"{term} + C({factor})", xx, y=y)
            for lv, v in level_estimates(m, level_designs(m, xx, factor)).items():
                sens.append(dict(variant=vname, model=mname, factor="phylum" if factor == "ph" else "habitat", level=lv,
                                 genomes=int((xx[factor] == lv).sum()), est_per_mb=round(v, 3)))
    sens = pd.DataFrame(sens)
    sens.to_csv(f"{a.out}/sensitivity.tsv", sep="\t", index=False)

    cols = ["set", "dataset", "habitat", "sample", "genome_id", "host_group", "phylum", "cpr_class", "cpr_group", "cpr_subgroup", "ph", "genome_length",
            "depth_used", "depth_bin", "n_records_release", "n_sides_before_filter", "n_INS", "n_DEL", "n_indel",
            "n_indel_pass", "n_recombinase", "indel_per_mb",
            "indel_per_mb_pass", "expected_n", "depth_factor", "adj_per_mb", "adj_per_mb_pass", "cluster", "cluster_size",
            "is_representative"]
    allg[cols].rename(columns={"ph": "phylum_model"}).round(5).to_csv(f"{a.out}/indel_landscape_source_data.csv", index=False)

    # ---- the numbers, in words
    doc = [f"# Indel landscape figure: numbers\n",
          f"Built by `bench/indel_landscape_data.py` from `{a.release}`. Survey set: {len(allg):,} circular complete "
          f"prokaryote genomes of {allg['sample'].nunique()} metagenomes (depth >= 5x); median depth {allg.depth_used.median():.1f}x.\n",
          f"**Model set.** Every model below is fitted on {len(s):,} genomes, one per strain cluster"
          + (f" (`{a.clusters}`: " + ", ".join(f"{c} {cl[c].iloc[0]:g}" for c in ("min_ani", "min_aligned_fraction") if c in cl)
             + "; the deepest genome of a cluster)" if a.clusters else " (no --clusters: every genome is its own cluster)")
          + f"; {int(s.n_indel.sum()):,} of the {int(allg.n_indel.sum()):,} indels are theirs. Panels a, b and d count the "
          f"events and elements of all genomes. `genomes` in the tables = genomes in the model, `genomes_all` = in the survey.\n",
          f"**What is counted.** {int(allg.n_records_release.sum()):,} complete records (500 bp to 100 kb, AF < 1: "
          + ", ".join(f"{n:,} {k}" for k, n in sa.drop_duplicates("record_uid").record_type.value_counts().items())
          + f"). A REP is an insertion and a deletion (each side >= 500 bp), which gives {len(sa):,} events "
          f"({(sa.type == 'INS').sum():,} INS, {(sa.type == 'DEL').sum():,} DEL). {len(se):,} of them carry a mobility "
          f"gene inside ({int(allg.n_INS.sum()):,} INS, {int(allg.n_DEL.sum()):,} DEL) and are the indels of every panel and "
          f"model; the {len(sa) - len(se):,} without one are left out. {int((allg.n_indel > 0).sum()):,} of {len(allg):,} "
          f"genomes have at least one; median {allg.indel_per_mb.median():.2f}, mean {allg.indel_per_mb.mean():.2f}, pooled "
          f"{allg.n_indel.sum() / allg.mb.sum():.2f} indels per Mb (not depth-adjusted).\n",
          md(sa.groupby(["record_type", "type", "mobility_gene"]).size().unstack(fill_value=0).reset_index()), "",
          "## Panel a (`panel_a_habitats.csv`)\n", md(habs), "",
          f"## Panel b (`panel_b_events.csv`), survey set: {int((se.element_rep == 1).sum()):,} non-redundant elements "
          f"(median {se[se.element_rep == 1].element_bp.median():,.0f} bp) by the mobility gene inside\n",
          md(events[(events.set == "survey") & (events.element_rep == 1)].groupby("mobility_gene").element_bp.agg(
              ["size", "median"]).sort_values("size", ascending=False).rename(
              columns={"size": "elements", "median": "median_bp"}).join(
              events[events.set == "survey"].groupby("mobility_gene").size().rename("records")), index=True), "",
          "## Counted events by the finddel annotate class of their record (survey set; not a paper panel)\n",
          md(events[events.set == "survey"].groupby("sv_class").event_bp.agg(["size", "median"]).sort_values(
              "size", ascending=False).rename(columns={"size": "events", "median": "median_bp"}), index=True), "",
          f"## Depth regression (`model_fit.tsv`, `depth_diagnostics.tsv`)\n",
          f"Depth term chosen by AIC: **{form}** (" + ", ".join(
              f"{k} {joint[k].aic:.1f}" for k in FORMS) + f"). Dispersion alpha {J.alpha:.2f}. Reference depth "
          f"{REF_DEPTH:.0f}x. Relative yield of the depth curve: " + ", ".join(
              f"{d:.0f}x {np.interp(d, curve.depth, curve.relative_to_ref):.2f}" for d in (5, 10, 20, 30, 50, 100, 300)) + ".\n",
          md(pd.DataFrame(fit_rows).query("table == 'lr_test' and not model.str.startswith('recombinase')")[
              ["term", "model", "lr_chi2", "df", "p"]]), "",
          "Observed vs predicted events per depth stratum (joint model, chosen form):\n",
          md(diag[(diag.check == "observed_vs_predicted") & (diag.depth_form == form)][
              ["group", "genomes", "observed", "predicted", "ratio", "events_of_top5_genomes", "mean_pearson_residual",
               "pct_with_event_observed", "pct_with_event_predicted"]]), "",
          "Spearman of depth vs density, raw and adjusted:\n",
          md(diag[diag.check.str.startswith("spearman_depth")].pivot(index="group", columns="check", values="rho"), index=True), "",
          "## Habitats at the reference depth (model D+H; `model_estimates.tsv`)\n",
          md(ea[(ea.model == "D+H")].drop(columns=["model", "factor", "host_group"]).sort_values(
              "est_per_mb", ascending=False)), "",
          "## Phyla at the reference depth (model D+P)\n",
          md(ea[(ea.model == "D+P")].drop(columns=["model", "factor"]).sort_values(
              "est_per_mb", ascending=False)), "",
          "## Each factor given the other (joint model D+H+P)\n",
          md(ea[(ea.model == "D+H+P")].drop(columns=["model"])[
              ["factor", "level", "genomes", "samples", "est_per_mb", "ci_lo", "ci_hi", "ci_unit"]]), "",
          f"## Indels with a recombinase inside (plot option --cd recombinase): {int(s.n_recombinase.sum()):,} indels, "
          f"{int((s.n_recombinase > 0).sum()):,} of {len(s):,} genomes have one (the others are in the fit with 0); "
          f"depth term {rform}\n",
          md(er[er.model.isin(["D+H", "D+P"])].drop(columns=["response", "raw_median_per_mb", "adj_median_per_mb", "host_group"])
             .sort_values(["factor", "est_per_mb"], ascending=[True, False])), "",
          md(pd.DataFrame(fit_rows).query("table == 'lr_test' and model.str.startswith('recombinase')")[
              ["term", "model", "lr_chi2", "df", "p"]]), "",
          "## Genome length (supplementary figure)\n",
          md(pd.DataFrame(fit_rows).query("table in ('length_coef', 'spearman_length')").dropna(axis=1, how="all")), "",
          "## Sensitivity (`sensitivity.tsv`), events per Mb at the reference depth\n",
          md(sens.pivot_table(index=["factor", "level"], columns="variant", values="est_per_mb"), index=True), ""]
    with open(f"{a.out}/LANDSCAPE.md", "w") as fh:
        fh.write("\n".join(doc))
    print(f"depth form {form}; source data {a.out}/indel_landscape_source_data.csv ({len(allg):,} genomes, {len(s):,} in the models); "
          f"numbers {a.out}/LANDSCAPE.md")


if __name__ == "__main__":
    sys.exit(main())
