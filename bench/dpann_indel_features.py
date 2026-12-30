#!/usr/bin/env python
"""Features of DPANN InDels vs CPR / archaea (other) / bacteria (other), from the release tables only.

Read-only tables analysis (no gene calling, no HMM). Annotation statements use the common scope
event_bp >= 10 kb AND annotated == yes (every dataset annotated that range), so the denominators are comparable.
Outputs TSVs under --out.
"""
import argparse, os, re, itertools
import numpy as np, pandas as pd
from scipy import stats

REL = "/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-16/"
GROUPS = ["DPANN", "CPR", "archaea (other)", "bacteria (other)"]
OTHERS = GROUPS[1:]
HABS = ["mine (CoronaMine boiler adit filter)", "soil", "sludge wwtp"]


def fisher(a, b, c, d):
    return stats.fisher_exact([[a, b], [c, d]])[1]


def mwu(x, y):
    x = pd.Series(x).dropna(); y = pd.Series(y).dropna()
    if len(x) < 2 or len(y) < 2:
        return np.nan
    return stats.mannwhitneyu(x, y, alternative="two-sided")[1]


def qs(x):
    x = np.asarray(x, float)
    if len(x) == 0:
        return [np.nan] * 5
    return list(np.quantile(x, [0.1, 0.25, 0.5, 0.75, 0.9]))


def scopes(t):
    yield "all", t
    for h in HABS:
        yield h.split(" (")[0], t[t.habitat == h]


def q1_q2(t, out):
    rows, trows = [], []
    for sc, d in scopes(t):
        for g in GROUPS:
            x = d[d.host_group == g]
            n = len(x)
            if n == 0:
                continue
            r = dict(scope=sc, group=g, n=n, n_genomes=x.genome_id.nunique(),
                     INS=(x.type == "INS").sum(), DEL=(x.type == "DEL").sum(), REP=(x.type == "REP").sum())
            for k, v in zip(["q10", "q25", "median", "q75", "q90"], qs(x.event_bp)):
                r["size_" + k] = v
            r["ge10kb"] = (x.event_bp >= 10000).sum(); r["ge50kb"] = (x.event_bp >= 50000).sum()
            r["share_ge10kb"] = r["ge10kb"] / n
            r["share_ge50kb"] = r["ge50kb"] / n
            for k, v in zip(["q10", "q25", "median", "q75", "q90"], qs(x.af)):
                r["af_" + k] = v
            r["af_lt0.2"] = (x.af < 0.2).sum(); r["af_0.2_0.5"] = ((x.af >= 0.2) & (x.af <= 0.5)).sum()
            r["af_gt0.5"] = (x.af > 0.5).sum(); r["af_ge0.9"] = (x.af >= 0.9).sum()
            r["id_median_of_median"] = x.read_identity_median.median()
            r["id_min_median"] = x.read_identity_min.median()
            r["support_median"] = x.support.median()
            r["share_PASS"] = (x["filter"] == "PASS").mean()
            rows.append(r)
        D = d[d.host_group == "DPANN"]
        for g in OTHERS:
            O = d[d.host_group == g]
            if len(D) == 0 or len(O) == 0:
                continue
            ct = pd.crosstab(d[d.host_group.isin(["DPANN", g])].host_group, d[d.host_group.isin(["DPANN", g])].type)
            p_type = stats.chi2_contingency(ct)[1] if ct.shape == (2, 3) and (ct.sum() > 0).all() else np.nan
            trows.append(
                         dict(scope=sc, vs=g, nD=len(D), nO=len(O), p_type_chi2=p_type,
                              p_size_mwu=mwu(D.event_bp, O.event_bp),
                              p_ge10kb_fisher=fisher((D.event_bp >= 1e4).sum(), (D.event_bp < 1e4).sum(), (O.event_bp >= 1e4).sum(), (O.event_bp < 1e4).sum()),
                              p_ge50kb_fisher=fisher((D.event_bp >= 5e4).sum(), (D.event_bp < 5e4).sum(), (O.event_bp >= 5e4).sum(), (O.event_bp < 5e4).sum()),
                              p_af_mwu=mwu(D.af, O.af),
                              p_afgt05_fisher=fisher((D.af > .5).sum(), (D.af <= .5).sum(), (O.af > .5).sum(), (O.af <= .5).sum()),
                              p_identity_mwu=mwu(D.read_identity_median, O.read_identity_median),
                              p_support_mwu=mwu(D.support, O.support)))
    pd.DataFrame(rows).to_csv(out + "q1q2_type_size_af_by_group.tsv", sep="\t", index=False)
    pd.DataFrame(trows).to_csv(out + "q1q2_tests_dpann_vs.tsv", sep="\t", index=False)


def flags(a):
    kg = a.key_genes.fillna("") + ";" + a.mobility_edge_gene.fillna("")
    a = a.copy()
    a["has_int"] = a.n_integrase.fillna(0) > 0
    a["has_tn"] = a.n_transposase.fillna(0) > 0
    a["edge"] = a.mobility_edge.notna()
    a["t4ss"] = a.n_t4ss.fillna(0) > 0
    a["relax"] = a.n_relaxase.fillna(0) > 0
    a["orit"] = a.has_orit.fillna(0).astype(float) > 0
    a["any_mob"] = a.has_int | a.has_tn
    TYR = r"Tyr recomb|tyrosine recomb|Phage_int|integrase|Xer[CD]"
    SER = r"Resolvase|serine recomb|Pfam:Recombinase|(?<!Tyr )(?<!tyrosine )recombinase"
    ed = a.mobility_edge_gene.fillna("")
    a["tyr"] = kg.str.contains(TYR, case=False, regex=True)
    a["ser"] = kg.str.contains(SER, case=False, regex=True)
    a["tyr_edge"] = ed.str.contains(TYR, case=False, regex=True)
    a["ser_edge"] = ed.str.contains(SER, case=False, regex=True)
    a["cds_per_kb"] = a.n_cds / (a.event_bp / 1000.0)
    return a


def q3_q4(t, out, minbp=10000, excl=(), suf=""):
    a = t[(t.annotated == "yes") & (t.event_bp >= minbp) & ~t.dataset.isin(excl)].copy()
    a = flags(a)
    classes = sorted(a.sv_class.dropna().unique())
    crow, mrow, ctest = [], [], []
    for sc, d in scopes(a):
        for g in GROUPS:
            x = d[d.host_group == g]
            if len(x) == 0:
                continue
            r = dict(scope=sc, group=g, n_annot_ge10kb=len(x), n_genomes=x.genome_id.nunique())
            for c in classes:
                r[c] = (x.sv_class == c).sum()
            crow.append(r)
            m = dict(scope=sc, group=g, n_annot_ge10kb=len(x))
            for f in ["has_int", "has_tn", "any_mob", "edge", "tyr", "ser", "tyr_edge", "ser_edge", "t4ss", "relax", "orit"]:
                m[f] = int(x[f].sum())
            m["cds_per_kb_median"] = x.cds_per_kb.median(); m["n_cds_median"] = x.n_cds.median()
            mrow.append(m)
        D = d[d.host_group == "DPANN"]
        for g in OTHERS + ["all non-DPANN"]:
            O = d[d.host_group != "DPANN"] if g == "all non-DPANN" else d[d.host_group == g]
            if len(D) == 0 or len(O) == 0:
                continue
            for c in classes:
                ctest.append(dict(scope=sc, vs=g, feature="class:" + c, nD=len(D), kD=int((D.sv_class == c).sum()), nO=len(O),
                                  kO=int((O.sv_class == c).sum()),
                                  p_fisher=fisher((D.sv_class == c).sum(), (D.sv_class != c).sum(), (O.sv_class == c).sum(), (O.sv_class != c).sum())))
            for f in ["has_int", "has_tn", "any_mob", "edge", "tyr", "ser", "t4ss", "relax", "orit"]:
                ctest.append(dict(scope=sc, vs=g, feature=f, nD=len(D), kD=int(D[f].sum()), nO=len(O), kO=int(O[f].sum()),
                                  p_fisher=fisher(D[f].sum(), (~D[f]).sum(), O[f].sum(), (~O[f]).sum())))
            ctest.append(dict(scope=sc, vs=g, feature="cds_per_kb(MWU)", nD=len(D), kD=D.cds_per_kb.median(), nO=len(O),
                              kO=O.cds_per_kb.median(), p_fisher=mwu(D.cds_per_kb.dropna(), O.cds_per_kb.dropna())))
    pd.DataFrame(crow).to_csv(out + "q3_class_counts_ge10kb_annotated" + suf + ".tsv", sep="\t", index=False)
    pd.DataFrame(mrow).to_csv(out + "q4_mobility_counts_ge10kb_annotated" + suf + ".tsv", sep="\t", index=False)
    pd.DataFrame(ctest).to_csv(out + "q3q4_tests_dpann_vs" + suf + ".tsv", sep="\t", index=False)
    # IS families and edge-gene tallies, DPANN vs CPR (key_genes text of the edge gene)
    e = a[a.edge].groupby(["host_group", "mobility_edge_gene"]).size().rename("n").reset_index()
    e.sort_values(["host_group", "n"], ascending=[True, False]).to_csv(out + "q4_edge_gene_by_group_ge10kb" + suf + ".tsv", sep="\t", index=False)
    return a


def tok(s):
    if not isinstance(s, str):
        return set()
    return {re.sub(r"\s+with .*$", "", x.strip()) for x in s.split(";") if x.strip()}


def q5(a, out, suf=""):
    """Terms of key_genes (record-level presence) enriched in DPANN vs each group, annotated >= 10 kb."""
    a = a.copy()
    a["terms"] = a.key_genes.map(tok)
    D = a[a.host_group == "DPANN"]
    allterms = set().union(*D.terms) if len(D) else set()
    rows = []
    for term in sorted(allterms):
        kD = D.terms.map(lambda s: term in s).sum()
        for g in OTHERS + ["all non-DPANN"]:
            O = a[a.host_group != "DPANN"] if g == "all non-DPANN" else a[a.host_group == g]
            kO = O.terms.map(lambda s: term in s).sum()
            rows.append(dict(term=term, vs=g, nD=len(D), kD=int(kD), nO=len(O), kO=int(kO),
                             shareD=kD / len(D), shareO=kO / len(O),
                             p_fisher=fisher(kD, len(D) - kD, kO, len(O) - kO)))
    r = pd.DataFrame(rows)
    r.sort_values(["vs", "p_fisher", "kD"], ascending=[True, True, False]).to_csv(out + "q5_key_gene_terms_dpann_vs" + suf + ".tsv", sep="\t", index=False)
    # keyword classes (RM / MTase, TA, CRISPR, glyco, S-layer, RT/DGR, Cas, argonaute)
    kw = {"RM_or_MTase": r"restriction|methyltransferase|Mtase|N6_N4|Methyltransf|HsdR|HsdM|Type I|Type III|Mrr|McrA",
          "toxin_antitoxin": r"toxin|MazE|MazF|RelE|RelB|HigB|VapC|VapB|PemK|HipA|antitoxin|Doc|PIN",
          "CRISPR_Cas": r"Cas\d|CRISPR|cas[1-9]",
          "glycosyltransferase": r"glycosyl|Glyco_trans|Glycos_transf|GT2|GT4",
          "cell_surface_Slayer": r"S-layer|Slayer|surface|Omp|PKD|cohesin|Cadherin|fibronectin|Big_|lipoprotein",
          "RT_DGR": r"reverse transcriptase|RVT|RT_|DGR|group II intron",
          "argonaute": r"argonaute|PAZ|PIWI",
          "DNA_repair_helicase": r"helicase|SNF2|DEAD|UvrD|nuclease|endonuclease",
          "hypothetical_only": r"^hypothetical protein$"}
    krows = []
    for sc, d in scopes(a):
        for g in GROUPS:
            x = d[d.host_group == g]
            if len(x) == 0:
                continue
            kr = dict(scope=sc, group=g, n=len(x))
            for k, pat in kw.items():
                kr[k] = int(x.key_genes.fillna("").str.contains(pat, case=False, regex=True).sum())
            kr["key_genes_empty"] = int(x.key_genes.isna().sum())
            krows.append(kr)
    k = pd.DataFrame(krows)
    k.to_csv(out + "q5_keyword_classes_by_group" + suf + ".tsv", sep="\t", index=False)
    tt = []
    for sc, d in scopes(a):
        D = d[d.host_group == "DPANN"]
        for g in OTHERS + ["all non-DPANN"]:
            O = d[d.host_group != "DPANN"] if g == "all non-DPANN" else d[d.host_group == g]
            if len(D) == 0 or len(O) == 0:
                continue
            for kname, pat in kw.items():
                mD = D.key_genes.fillna("").str.contains(pat, case=False, regex=True)
                mO = O.key_genes.fillna("").str.contains(pat, case=False, regex=True)
                tt.append(dict(scope=sc, vs=g, keyword=kname, nD=len(D), kD=int(mD.sum()), nO=len(O), kO=int(mO.sum()),
                               p_fisher=fisher(mD.sum(), (~mD).sum(), mO.sum(), (~mO).sum())))
    pd.DataFrame(tt).to_csv(out + "q5_keyword_tests" + suf + ".tsv", sep="\t", index=False)


def dpann_cpr_gene_level(t, out):
    """sv_annotation.tsv of the annotation folders of DPANN and CPR records >= 10 kb: Pfam, IS families, tRNA, defense."""
    a = t[(t.annotated == "yes") & (t.event_bp >= 10000) & t.host_group.isin(["DPANN", "CPR"])]
    cache, rows = {}, []
    for _, r in a.iterrows():
        f = r.annotation_folder
        if f not in cache:
            p = os.path.join(f, "sv_annotation.tsv")
            cache[f] = pd.read_csv(p, sep="\t", low_memory=False).set_index("sv_id") if os.path.exists(p) else None
        s = cache[f]
        if s is None or r.record_id not in s.index:
            continue
        x = s.loc[r.record_id]
        if isinstance(x, pd.DataFrame):
            x = x.iloc[0]
        rows.append(dict(record_uid=r.record_uid, host_group=r.host_group, n_cds=x.n_cds, n_hypo=x.n_hypothetical,
                         n_trna=x.n_trna, n_crispr=x.n_crispr, n_is=x.n_is, is_families=x.is_families,
                         n_defense=x.n_defense, pfam=x.pfam_domains, products=x.top_products, gene_symbols=x.gene_symbols))
    g = pd.DataFrame(rows)
    g["hypo_share"] = g.n_hypo / g.n_cds
    g.to_csv(out + "q6_dpann_cpr_gene_level_ge10kb.tsv", sep="\t", index=False)
    s = []
    for grp, x in g.groupby("host_group"):
        s.append(dict(group=grp, n=len(x), hypo_share_median=x.hypo_share.median(), n_with_trna=int((x.n_trna > 0).sum()),
                      n_with_crispr_array=int((x.n_crispr > 0).sum()), n_with_IS=int((x.n_is > 0).sum()),
                      n_with_defense=int((x.n_defense > 0).sum())))
    pd.DataFrame(s).to_csv(out + "q6_gene_level_summary.tsv", sep="\t", index=False)
    D = g[g.host_group == "DPANN"]; C = g[g.host_group == "CPR"]
    pd_ = lambda s: s.fillna("").map(lambda v: {x for x in v.split(";") if x})
    rows = []
    allp = set().union(*pd_(D.pfam))
    for p in sorted(allp):
        kD = pd_(D.pfam).map(lambda s: p in s).sum(); kC = pd_(C.pfam).map(lambda s: p in s).sum()
        rows.append(dict(pfam=p, nD=len(D), kD=int(kD), nC=len(C), kC=int(kC), p_fisher_vs_CPR=fisher(kD, len(D) - kD, kC, len(C) - kC)))
    pd.DataFrame(rows).sort_values(["kD"], ascending=False).to_csv(out + "q5_pfam_dpann_vs_cpr_ge10kb.tsv", sep="\t", index=False)
    isr = []
    for grp, x in g.groupby("host_group"):
        c = pd.Series([f for v in x.is_families.dropna().astype(str) for f in v.split(";") if f]).value_counts()
        isr += [dict(group=grp, family=k, n=int(v)) for k, v in c.items()]
    pd.DataFrame(isr).to_csv(out + "q4_is_families_dpann_cpr.tsv", sep="\t", index=False)


def q7(t, g, a, out):
    D = t[t.host_group == "DPANN"]
    pg = D.groupby(["genome_id", "sample", "habitat", "tax_phylum", "tax_order"]).agg(
        n=("record_uid", "size"), ge1kb=("event_bp", lambda s: (s >= 1000).sum()), ge10kb=("event_bp", lambda s: (s >= 10000).sum()),
        max_bp=("event_bp", "max")).reset_index()
    gl = g[g.host_group == "DPANN"][["genome_id", "genome_length", "depth_used", "dataset", "tax_phylum"]]
    pg = gl.merge(pg, on=["genome_id", "tax_phylum"], how="left").fillna({"n": 0, "ge1kb": 0, "ge10kb": 0, "max_bp": 0})
    pg["per_Mb_ge500"] = pg.n / (pg.genome_length / 1e6)
    pg.sort_values("n", ascending=False).to_csv(out + "q7_per_genome_dpann.tsv", sep="\t", index=False)
    ph = pg.groupby("tax_phylum").agg(genomes=("genome_id", "size"), records=("n", "sum"), ge10kb=("ge10kb", "sum"), Mb=("genome_length", lambda s: s.sum() / 1e6),
                                      depth_median=("depth_used", "median")).reset_index()
    ph["per_Mb"] = ph.records / ph.Mb
    ph.to_csv(out + "q7_per_phylum_dpann.tsv", sep="\t", index=False)
    # all-group per-phylum/per-Mb for the same table, plus gini-like concentration
    top = pg.sort_values("n", ascending=False)
    top["cum_share"] = top.n.cumsum() / top.n.sum()
    top.to_csv(out + "q7_dpann_concentration.tsv", sep="\t", index=False)
    aa = flags(t[(t.host_group == "DPANN") & (t.annotated == "yes") & (t.event_bp >= 10000)])
    aa.groupby(["tax_phylum", "sv_class"]).size().unstack(fill_value=0).to_csv(out + "q7_dpann_class_by_phylum_ge10kb.tsv", sep="\t")
    cols = ["record_uid", "genome_id", "tax_phylum", "tax_order", "habitat", "type", "event_bp", "af", "filter", "support", "closure",
            "sv_class", "confidence", "mobility_edge", "mobility_edge_gene", "n_integrase", "n_transposase", "n_cds", "key_genes"]
    ann = t[(t.host_group == "DPANN") & (t.annotated == "yes")]
    ann.sort_values("event_bp", ascending=False)[cols].to_csv(out + "q7_dpann_annotated_records.tsv", sep="\t", index=False)
    # confound: depth and genome length vs density per group
    gg = g.copy()
    n = t.groupby("genome_id").size()
    gg["n_rec"] = gg.genome_id.map(n).fillna(0)
    gg["per_Mb"] = gg.n_rec / (gg.genome_length / 1e6)
    gg.groupby("host_group").agg(genomes=("genome_id", "size"), len_median=("genome_length", "median"), depth_median=("depth_used", "median"),
                                 per_Mb_median=("per_Mb", "median"), per_Mb_mean=("per_Mb", "mean")).to_csv(out + "q7_group_genome_context.tsv", sep="\t")
    # within DPANN-habitats: genomes of CPR / DPANN by habitat (per Mb)
    hh = gg[gg.habitat.isin(HABS)].groupby(["habitat", "host_group"]).agg(genomes=("genome_id", "size"), per_Mb_median=("per_Mb", "median"),
                                                                             depth_median=("depth_used", "median")).reset_index()
    hh.to_csv(out + "q7_density_by_habitat_group.tsv", sep="\t", index=False)


def extras(t, g, out):
    """AF by depth stratum (detection-power covariate only) and transposase / integrase families from key_genes."""
    d = t.merge(g[["genome_id", "depth_used"]], on="genome_id", how="left")
    d["depth_bin"] = pd.cut(d.depth_used, [0, 10, 20, 40, 1000], labels=["<10x", "10-20x", "20-40x", ">40x"])
    rows = []
    for (b, grp), x in d[d.host_group.isin(GROUPS)].groupby(["depth_bin", "host_group"], observed=True):
        rows.append(dict(depth_bin=b, group=grp, n=len(x), n_genomes=x.genome_id.nunique(), af_median=x.af.median(),
                         share_af_lt02=(x.af < 0.2).mean(), share_af_gt05=(x.af > 0.5).mean(),
                         support_median=x.support.median(), size_median=x.event_bp.median()))
    pd.DataFrame(rows).to_csv(out + "q2_af_by_depth_bin.tsv", sep="\t", index=False)
    a = t[(t.annotated == "yes")].copy()
    kg = a.key_genes.fillna("")
    fam = kg.str.findall(r"(DDE_Tnp_\w+|DDE_\d|IS\d+\w*-like|Transposase[^;]*|Phage_int\w*|Tyr recombinase[^;]*|Resolvase|Recombinase)")
    a["fam"] = fam
    tt = a.explode("fam").dropna(subset=["fam"]).groupby(["host_group", "fam"]).size().rename("n_records").reset_index()
    tt.sort_values(["host_group", "n_records"], ascending=[True, False]).to_csv(out + "q4_mobility_families_all_annotated.tsv", sep="\t", index=False)


def two_genomes(t, out):
    """55 % of DPANN records sit in two susan2 genomes: type / size / AF with and without them, and what they carry."""
    D = t[t.host_group == "DPANN"]
    big = ["susan2_1028_C", "susan2_817_C"]
    rows = []
    for name, x in [("two_genomes", D[D.genome_id.isin(big)]), ("other_32_genomes_with_records", D[~D.genome_id.isin(big)])] + \
                   [(b, D[D.genome_id == b]) for b in big]:
        rows.append(dict(set=name, n=len(x), n_genomes=x.genome_id.nunique(), INS=(x.type == "INS").sum(), DEL=(x.type == "DEL").sum(),
                         REP=(x.type == "REP").sum(), size_median=x.event_bp.median(), size_q90=x.event_bp.quantile(.9),
                         share_ge10kb=(x.event_bp >= 1e4).mean(), af_median=x.af.median(), share_af_gt05=(x.af > .5).mean(),
                         identity_median=x.read_identity_median.median(), support_median=x.support.median(),
                         closure_spanning=(x.closure == "spanning_read").mean()))
    pd.DataFrame(rows).to_csv(out + "q7_two_genome_split.tsv", sep="\t", index=False)
    # tests DPANN without the two genomes vs the other groups
    R = D[~D.genome_id.isin(big)]
    tr = []
    for g in OTHERS:
        O = t[t.host_group == g]
        tr.append(dict(vs=g, nD=len(R), nO=len(O), p_size_mwu=mwu(R.event_bp, O.event_bp), p_af_mwu=mwu(R.af, O.af),
                       median_size_D=R.event_bp.median(), median_size_O=O.event_bp.median(), af_median_D=R.af.median(), af_median_O=O.af.median(),
                       share_ge10kb_D=(R.event_bp >= 1e4).mean(), share_ge10kb_O=(O.event_bp >= 1e4).mean()))
    pd.DataFrame(tr).to_csv(out + "q7_tests_dpann_without_two_genomes.tsv", sep="\t", index=False)
    # hypothetical share of annotated >= 10 kb CDS: DPANN vs CPR (gene-level table)
    gl = pd.read_csv(out + "q6_dpann_cpr_gene_level_ge10kb.tsv", sep="\t")
    pd.DataFrame([dict(test="hypo_share MWU DPANN vs CPR", nD=(gl.host_group == "DPANN").sum(), nC=(gl.host_group == "CPR").sum(),
                       p=mwu(gl[gl.host_group == "DPANN"].hypo_share, gl[gl.host_group == "CPR"].hypo_share))]).to_csv(
        out + "q6_hypothetical_share_test.tsv", sep="\t", index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", default=REL)
    ap.add_argument("--out", default="/groups/banfield/projects/multienv/findel/ladder/reports/dpann_2026-11-16/features/")
    o = ap.parse_args()
    os.makedirs(o.out, exist_ok=True)
    t = pd.read_csv(o.release + "complete_indels_ge500bp.tsv", sep="\t", low_memory=False)
    g = pd.read_csv(o.release + "genomes.tsv", sep="\t")
    q1_q2(t, o.out)
    a = q3_q4(t, o.out)
    q5(a, o.out)
    # second scope: >= 1 kb, only datasets annotated down to 1 kb (not the CPR / DPANN batch, annotated >= 10 kb)
    a1 = q3_q4(t, o.out, 1000, ("CPR", "DPANN"), "_ge1kb_wide_scope")
    q5(a1, o.out, "_ge1kb_wide_scope")
    dpann_cpr_gene_level(t, o.out)
    q7(t, g, a, o.out)
    extras(t, g, o.out)
    two_genomes(t, o.out)


if __name__ == "__main__":
    main()
