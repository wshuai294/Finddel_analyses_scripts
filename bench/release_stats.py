"""Landscape statistics of the complete InDels on the circular complete genomes (a release folder of
bench/release_complete_indels.py): density, habitats, phyla, sizes, types, element classes, AF.

The successor of bench/plot_run2_indels.py (2026-09-25, run2 scan of contigs >= 100 kb): the same quantities on the
release tables `genomes.tsv` and `complete_indels_ge500bp.tsv`, everything written to <release>/stats/.

Rules (each one is repeated in STATS.md):
  events   rows of complete_indels_ge500bp.tsv (complete INS / DEL / REP, 500 bp <= event_bp < 100 kb, every FILTER
           but LOWER_BOUND) with AF < 1 (shuai 2026-09-25: AF = 1 events removed). `_pass` tables count FILTER = PASS.
  genomes  depth_used >= 5x (the 2026-09-25 rule); a genome without an event counts as 0.
  density  events / (genome_length / 1e6) per genome; group tables give the median and mean of the per-genome values
           and the pooled value (events / total Mb).
  sets     survey = prokaryote genomes of the metagenome datasets (the habitat and phylum comparisons);
           phage  = host_group virus, by habitat, never mixed into the prokaryote density;
           mock, isolate = controls, listed in the tables only (isolate is a preselected set, not a survey).
  phylum   tax_phylum, Patescibacteria (older GTDB name) merged into Patescibacteriota; panels show phyla with
           >= --min-genomes genomes, the tables have every phylum.
  no dereplication: one point per genome; the tables give the number of named species per group.
  element classes are compared on the common annotation scope (>= 10 kb, all datasets); a second table gives >= 1 kb
  for the datasets annotated from 1 kb.

  --build  reads the release tables and VCFs, writes the tables and every figure's source data
  (then)   plots from the source data CSVs only and writes STATS.md

usage: release_stats.py --release DIR [--build] [--min-genomes 10] [--repo-copy DIR]
"""
from __future__ import annotations

import argparse
import os
import shutil
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from plot_run2_indels import bars, boxes  # noqa: E402
from summarize_batch import event_size, read_vcf  # noqa: E402

MIN_DEPTH, MAX_AF, MIN_BP, MAX_BP = 5, 1.0, 500, 100000
OLD_SUMMARY = "/groups/banfield/projects/multienv/findel/bench/figures/run2_indels/run2_indels_summary.csv"
TYPES = ["INS", "DEL", "REP"]
ALL_TYPES = TYPES + ["DUP", "INV", "BND"]
SETS = ["survey", "phage", "mock", "isolate"]
GROUPS = ["CPR", "DPANN", "bacteria (other)", "archaea (other)", "virus"]
BINS = [500, 1000, 2000, 5000, 10000, 20000, 50000, 100000]
BIN_LABELS = ["500-1k", "1-2k", "2-5k", "5-10k", "10-20k", "20-50k", "50-100k"]
DEPTH_BINS = [5, 10, 20, 50, 100, np.inf]
DEPTH_LABELS = ["5-10x", "10-20x", "20-50x", "50-100x", ">=100x"]
CLASSES = ["IS_transposon", "integrative_element", "prophage", "phage_satellite", "ICE_conjugative", "plasmid",
           "defense_island", "other_accessory", "unclassified"]
STATUSES = ["complete_500bp_100kb", "lower_bound", "ge_100kb", "lt_500bp", "breakend"]
# the release's habitat strings -> axis labels
HAB_SHORT = {"soil": "soil", "cow bioreactor": "cow bioreactor", "cow": "cow rumen", "ocean": "seawater",
             "human gut (infant)": "infant gut",
             "mine (CoronaMine boiler adit filter)": "mine", "pure culture isolate": "isolate",
             "mock community (96-plex isolate mix)": "mock", "rice field (RES)": "rice field",
             "rice field, rhizosphere (RES)": "rice rhizosphere", "sugarcane": "sugarcane", "mouse": "mouse gut",
             # the public environments (release 2026-11-16) merged into habitats, shuai 2026-11-16 ("归并成生境"): the
             # four activated-sludge sets are one habitat, the two wastewater sets one, public soil = soil,
             # seawater = ocean. The last three are the environments still running on 2026-11-16.
             "sludge": "activated sludge", "sludge madison": "activated sludge", "sludge wwtp": "activated sludge",
             # 2026-12-17 (shuai): bnr_1 / bnr_2 are NOT wastewater. Enuh 2026 (10.1128/mra.01492-25, names
             # PRJNA1156690) sampled the mixed liquor of the aeration basin of a pilot BNR plant = activated sludge;
             # the folder was named wastewater_bnr from the project title and merged into "wastewater" by name on
             # 2026-11-16. The folder name stays.
             "a2o wwtp": "activated sludge", "wastewater bnr": "activated sludge", "wastewater influent": "wastewater",
             "soil public": "soil", "seawater": "seawater", "hot spring": "hot spring", "hypersaline": "hypersaline",
             "freshwater estuary": "freshwater / estuary", "coral": "coral", "lichen": "lichen", "peat": "peat",
             "cheese rind": "cheese rind", "insect gut": "insect gut", "pig gut": "pig gut",
             # the label "ocean" is "seawater" since 2026-12-17 (shuai: "ocean都改为seawater"): the three samples are surface
             # seawater (two of the coastal North Sea at Helgoland); a rename, the environment folders keep their names.
             # "human gut", not "adult gut" (shuai 2026-12-17): humangut_2 is the stool of a 27-month-old child (BioSample
             # SAMN42799984), humangut_1 a commercial reference material; the environment folder keeps its name
             "human adult gut": "human gut", "anaerobic digester": "anaerobic digester", "hot spring ynp": "hot spring",
             # release 2026-11-24: the hot springs are one habitat, the Pomona sludge joins activated sludge, the
             # effluent the wastewater sets; two animal guts of their own.
             # 2026-12-17 (shuai): the two Antarctic samples are NOT hot springs. Their BioSamples (SAMN41942390 /
             # SAMN41942391, Mt. Melbourne and Mt. Rittmann) are soil at 10 cm depth on a volcanic feature; the folder
             # was named hot_spring_antarctic on 2026-11-13 from the project title ("geothermal habitats") without
             # reading the sample record, and merged into "hot spring" by name on 2026-11-24. The folder name stays.
             "hot spring antarctic": "geothermal soil", "hot spring japan": "hot spring", "sludge pomona": "activated sludge",
             "wastewater effluent": "wastewater", "sheep gut": "sheep gut", "panda gut": "panda gut"}
# the 2026-09-25 habitat names -> the labels above
OLD_HAB = {"mine": "mine", "soil": "soil", "cow_bioreactor": "cow bioreactor", "cow_rumen": "cow rumen",
           "ocean": "seawater", "mouse_gut": "mouse gut", "infant_gut": "infant gut", "mock_96plex": "mock",
           "sugarcane": "sugarcane"}
PHYLUM_FIX = {"Patescibacteria": "Patescibacteriota"}
# Okabe-Ito and the Tol extension
HAB_COLORS = {"soil": "#E69F00", "seawater": "#56B4E9", "cow rumen": "#009E73", "cow bioreactor": "#F0E442",
              "infant gut": "#D55E00", "mouse gut": "#CC79A7",
              "sugarcane": "#999999", "mock": "#000000", "mine": "#882255", "rice field": "#44AA99",
              "rice rhizosphere": "#117733", "isolate": "#DDCC77",
              "activated sludge": "#332288", "wastewater": "#88CCEE", "hot spring": "#CC6677", "hypersaline": "#AA4499",
              "freshwater / estuary": "#6699CC", "coral": "#EE8866", "lichen": "#999933", "peat": "#661100",
              "cheese rind": "#EEDD88", "insect gut": "#BBCC33", "pig gut": "#FFAABB", "human gut": "#994455",
              "anaerobic digester": "#225555", "sheep gut": "#77AADD", "panda gut": "#AAAA00", "geothermal soil": "#C2A5CF"}
GROUP_COLORS = {"CPR": "#D55E00", "DPANN": "#0072B2", "bacteria (other)": "#999999", "archaea (other)": "#56B4E9",
                "virus": "#CC79A7"}
TYPE_COLORS = {"INS": "#0072B2", "DEL": "#D55E00", "REP": "#009E73"}
CLASS_COLORS = dict(zip(CLASSES, ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7",
                                  "#999999", "#dddddd"]))
STATUS_LABELS = dict(zip(STATUSES, ["complete, 500 bp to 100 kb", "lower bound (unclosed insertion)", ">= 100 kb",
                                   "< 500 bp", "breakend"]))
STATUS_COLORS = dict(zip(STATUSES, ["#009E73", "#E69F00", "#D55E00", "#bbbbbb", "#56B4E9"]))
STR = {"genome_id": str, "contig": str, "sample": str}


# ----------------------------------------------------------------------------------------------- build
def per_genome(g: pd.DataFrame, t: pd.DataFrame) -> pd.DataFrame:
    """One row per genome of genomes.tsv with its event counts (AF < MAX_AF) and the set it belongs to."""
    assert g.genome_id.is_unique
    full = t.groupby("genome_id").size().reindex(g.genome_id, fill_value=0).values
    assert (full == g.n_in_table.values).all(), "table rows per genome differ from genomes.tsv n_in_table"
    pg = g[["dataset", "sample", "genome_id", "host_group", "tax_class", "tax_order", "tax_family", "tax_genus",
            "tax_species", "genome_length", "depth_used", "n_vcf_records", "n_in_table"]].copy()
    pg.insert(1, "set", np.select([g.host_group.eq("virus"), g.dataset.eq("mock"), g.dataset.eq("isolate")],
                                  ["phage", "mock", "isolate"], "survey"))
    pg.insert(2, "habitat", g.habitat.map(HAB_SHORT))
    assert pg.habitat.notna().all(), f"habitat without a label: {set(g.habitat[pg.habitat.isna()])}"
    pg.insert(6, "phylum", g.tax_phylum.fillna("").replace(PHYLUM_FIX).replace({"": "unassigned"}))
    pg["habitat_release"] = g.habitat
    pg["in_stats"] = pg.depth_used >= MIN_DEPTH
    ev = t[t.af < MAX_AF]
    n = ev.groupby(["genome_id", "type"]).size().unstack(fill_value=0).reindex(columns=TYPES, fill_value=0)
    for ty in TYPES:
        pg[f"n_{ty}"] = n[ty].reindex(pg.genome_id, fill_value=0).values
    pg["n_indel"] = pg[[f"n_{ty}" for ty in TYPES]].sum(axis=1)
    pg["n_ins_del"] = pg.n_INS + pg.n_DEL
    pg["n_indel_pass"] = ev[ev["filter"].eq("PASS")].groupby("genome_id").size().reindex(pg.genome_id, fill_value=0).values
    pg["n_af1_removed"] = pg.n_in_table - pg.n_indel
    pg["event_bp_sum"] = ev.groupby("genome_id").event_bp.sum().reindex(pg.genome_id, fill_value=0).values
    mb = pg.genome_length / 1e6
    pg["indel_per_mb"] = (pg.n_indel / mb).round(3)
    pg["ins_del_per_mb"] = (pg.n_ins_del / mb).round(3)
    pg["indel_per_mb_pass"] = (pg.n_indel_pass / mb).round(3)
    return pg


def events(t: pd.DataFrame, pg: pd.DataFrame) -> pd.DataFrame:
    """The events of the statistics: AF < MAX_AF on a genome of depth >= MIN_DEPTH, with the genome's set and labels."""
    cols = ["record_uid", "genome_id", "type", "event_bp", "removed_bp", "inserted_bp", "filter", "support", "af",
            "closure", "svclass", "annotated", "sv_class", "confidence"]
    ev = t[cols].merge(pg[["genome_id", "dataset", "set", "habitat", "host_group", "phylum", "in_stats"]],
                       on="genome_id", how="left", validate="m:1")
    ev = ev[(ev.af < MAX_AF) & ev.in_stats].drop(columns="in_stats").copy()
    ev["size_bin"] = pd.cut(ev.event_bp, BINS, right=False, labels=BIN_LABELS).astype(str)
    return ev


def summarize(pg: pd.DataFrame, ev: pd.DataFrame, key: str, count: str = "n_indel") -> pd.DataFrame:
    """Per set and `key`: genomes, samples, species, Mb, events, % genomes with an event, densities, sizes."""
    if count == "n_indel_pass":
        ev = ev[ev["filter"].eq("PASS")]
    rows = []
    for (s, k), x in pg[pg.in_stats].groupby(["set", key], sort=False):
        e = ev[(ev.set == s) & (ev[key] == k)]
        mb = x.genome_length.sum() / 1e6
        n = x[count]
        dens = n / (x.genome_length / 1e6)
        sp = x.tax_species.fillna("")
        rows.append({"set": s, key: k, "genomes": len(x), "samples": x["sample"].nunique(),
                     "named_species": sp[sp != ""].nunique(), "genomes_without_species_name": int((sp == "").sum()),
                     "mb": round(mb, 2), "events": int(n.sum()), **{ty: int((e.type == ty).sum()) for ty in TYPES},
                     "pct_genomes_with_event": round(100 * (n > 0).mean(), 1),
                     "median_per_genome": float(n.median()), "median_per_mb": round(dens.median(), 2),
                     "mean_per_mb": round(dens.mean(), 2), "pooled_per_mb": round(n.sum() / mb, 2),
                     "median_event_bp": int(e.event_bp.median()) if len(e) else "",
                     "event_bp_per_mb": round(e.event_bp.sum() / mb, 1),
                     "median_depth": round(x.depth_used.median(), 1)})
    d = pd.DataFrame(rows)
    assert d.events.sum() == len(ev), (key, d.events.sum(), len(ev))
    d["_s"] = d.set.map(SETS.index)
    return d.sort_values(["_s", "events", "genomes"], ascending=[True, False, False]).drop(columns="_s")


def event_groups(ev: pd.DataFrame):
    """The groupings of the event-level tables: (by, group, events)."""
    for s in SETS:
        yield "set", s, ev[ev.set == s]
    sp = ev[ev.set.isin(["survey", "phage"])]
    for k in GROUPS:
        yield "host_group", k, sp[sp.host_group == k]
    for by, s in (("habitat", "survey"), ("phage_habitat", "phage")):
        d = ev[ev.set == s]
        for k in d.habitat.value_counts().index:
            yield by, k, d[d.habitat == k]


def size_tables(ev: pd.DataFrame):
    bins, quant = [], []
    for by, k, d in event_groups(ev):
        for ty in TYPES + ["all"]:
            x = d if ty == "all" else d[d.type == ty]
            if not len(x):
                continue
            c = x.size_bin.value_counts()
            for b in BIN_LABELS:
                bins.append(dict(by=by, group=k, type=ty, size_bin=b, n=int(c.get(b, 0)),
                                 pct=round(100 * c.get(b, 0) / len(x), 1)))
            q = x.event_bp.quantile([0.25, 0.5, 0.75, 0.9]).round().astype(int)
            quant.append(dict(by=by, group=k, type=ty, n=len(x), q25=q[0.25], median=q[0.5], q75=q[0.75], q90=q[0.9],
                              max=int(x.event_bp.max()), n_ge10kb=int((x.event_bp >= 10000).sum()),
                              pct_ge10kb=round(100 * (x.event_bp >= 10000).mean(), 1),
                              total_bp=int(x.event_bp.sum())))
    return pd.DataFrame(bins), pd.DataFrame(quant)


def shares(d: pd.DataFrame, key: str, col: str, cats: list[str], total: str) -> pd.DataFrame:
    """Counts and % of `col`'s categories per `key` (wide)."""
    c = pd.crosstab(d[key], d[col]).reindex(columns=cats, fill_value=0)
    out = c.copy()
    out.insert(0, total, c.sum(axis=1))
    for k in cats:
        out[f"pct_{k}"] = (100 * c[k] / c.sum(axis=1)).round(1)
    return out.sort_values(total, ascending=False).reset_index()


def census(release: str, g: pd.DataFrame) -> pd.DataFrame:
    """Every record of every VCF with its status, in the order of the release's selection
    (bench/release_complete_indels.py): BND, then < 500 bp, then LOWER_BOUND, then >= 100 kb, else complete."""
    rows = []
    for ds, gid, vcf, nrec in zip(g.dataset, g.genome_id, g.vcf, g.n_vcf_records):
        recs = read_vcf(os.path.join(release, vcf), gid)
        assert len(recs) == nrec, (gid, len(recs), nrec)
        for e in recs:
            bp = event_size(e)
            status = ("breakend" if e["type"] == "BND" else "lt_500bp" if bp < MIN_BP else
                      "lower_bound" if "LOWER_BOUND" in e["filter"] else "ge_100kb" if bp >= MAX_BP else
                      "complete_500bp_100kb")
            rows.append(dict(dataset=ds, genome_id=gid, record_id=e["id"], type=e["type"], event_bp=bp,
                             filter=e["filter"], status=status))
    return pd.DataFrame(rows)


def depth_tables(pg: pd.DataFrame):
    d = pg[pg.in_stats & pg.set.eq("survey")].copy()
    d["depth_bin"] = pd.cut(d.depth_used, DEPTH_BINS, right=False, labels=DEPTH_LABELS).astype(str)
    strata, rho = [], []
    for by, key in (("all", None), ("habitat", "habitat"), ("host_group", "host_group")):
        for k, x in ([("survey", d)] if key is None else d.groupby(key)):
            for b in DEPTH_LABELS:
                y = x[x.depth_bin == b]
                if len(y):
                    strata.append(dict(by=by, group=k, depth_bin=b, genomes=len(y),
                                       pct_genomes_with_event=round(100 * (y.n_indel > 0).mean(), 1),
                                       median_per_mb=round(y.indel_per_mb.median(), 2),
                                       pooled_per_mb=round(y.n_indel.sum() / (y.genome_length.sum() / 1e6), 2)))
            if len(x) >= 10:  # Spearman = Pearson of the ranks (no scipy needed)
                rho.append(dict(by=by, group=k, genomes=len(x), median_depth=round(x.depth_used.median(), 1),
                                spearman_depth_vs_per_mb=round(x.depth_used.rank().corr(x.indel_per_mb.rank()), 3)))
    return pd.DataFrame(strata), pd.DataFrame(rho)


def old_vs_new(pg: pd.DataFrame, old_csv: str) -> pd.DataFrame:
    """The 2026-09-25 numbers (complete INS + DEL of contigs >= 100 kb) beside the new ones (survey set)."""
    old = pd.read_csv(old_csv)
    d = pg[pg.in_stats & pg.set.isin(["survey", "mock"])]
    rows = []
    for _, o in old.iterrows():
        key = "habitat" if o.group == "habitat" else "phylum"
        name = OLD_HAB.get(o["name"]) if key == "habitat" else o["name"]
        # the mock community is a habitat of the old figure; phyla are compared on the survey set only
        x = d[d.habitat == name] if key == "habitat" else d[(d.phylum == name) & d.set.eq("survey")]
        if not len(x):
            continue
        mb = x.genome_length.sum() / 1e6
        rows.append(dict(group=key, name=name, old_contigs=o.contigs, old_ins_del=o.indels,
                         old_pct_with_ins_del=o.pct_contigs_with_indel, old_median_per_mb=o.median_per_mb,
                         old_pooled_per_mb=round(o.indels / o.mb, 2), new_genomes=len(x),
                         new_ins_del=int(x.n_ins_del.sum()), new_pct_with_ins_del=round(100 * (x.n_ins_del > 0).mean(), 1),
                         new_median_per_mb_ins_del=round(x.ins_del_per_mb.median(), 2),
                         new_pooled_per_mb_ins_del=round(x.n_ins_del.sum() / mb, 2), new_rep=int(x.n_REP.sum()),
                         new_median_per_mb_with_rep=round(x.indel_per_mb.median(), 2),
                         new_pooled_per_mb_with_rep=round(x.n_indel.sum() / mb, 2)))
    return pd.DataFrame(rows)


def build(release: str, out: str, old_csv: str) -> dict:
    g = pd.read_csv(f"{release}/genomes.tsv", sep="\t", dtype=STR)
    t = pd.read_csv(f"{release}/complete_indels_ge500bp.tsv", sep="\t", dtype=STR, low_memory=False)
    ex = pd.read_csv(f"{release}/excluded.tsv", sep="\t", dtype=STR)
    pg = per_genome(g, t)
    ev = events(t, pg)
    w = lambda d, fn: d.to_csv(os.path.join(out, fn), sep="\t", index=False)  # noqa: E731
    w(pg, "per_genome.tsv")
    for key in ("dataset", "habitat", "host_group", "phylum"):
        w(summarize(pg, ev, key), f"summary_by_{key}.tsv")
        w(summarize(pg, ev, key, "n_indel_pass"), f"summary_by_{key}_pass.tsv")
    sv = pg[pg.in_stats & pg.set.eq("survey")]
    hp = sv.groupby(["habitat", "phylum"]).apply(lambda x: pd.Series(dict(
        genomes=len(x), events=int(x.n_indel.sum()), pct_genomes_with_event=round(100 * (x.n_indel > 0).mean(), 1),
        median_per_mb=round(x.indel_per_mb.median(), 2),
        pooled_per_mb=round(x.n_indel.sum() / (x.genome_length.sum() / 1e6), 2))), include_groups=False).reset_index()
    for c in ("genomes", "events"):
        hp[c] = hp[c].astype(int)
    w(hp.sort_values(["phylum", "genomes"], ascending=[True, False]), "density_habitat_x_phylum.tsv")
    hg = sv.groupby(["host_group", "habitat"]).apply(lambda x: pd.Series(dict(
        genomes=len(x), events=int(x.n_indel.sum()), pct_genomes_with_event=round(100 * (x.n_indel > 0).mean(), 1),
        median_per_mb=round(x.indel_per_mb.median(), 2),
        pooled_per_mb=round(x.n_indel.sum() / (x.genome_length.sum() / 1e6), 2),
        median_depth=round(x.depth_used.median(), 1))), include_groups=False).reset_index()
    for c in ("genomes", "events"):
        hg[c] = hg[c].astype(int)
    hg["_g"] = hg.host_group.map(GROUPS.index)
    w(hg.sort_values(["_g", "genomes"], ascending=[True, False]).drop(columns="_g"), "density_habitat_x_host_group.tsv")
    bins, quant = size_tables(ev)
    w(bins, "size_bins.tsv"); w(quant, "size_quantiles.tsv")
    esv, esp = ev[ev.set == "survey"], ev[ev.set.isin(["survey", "phage"])]
    w(shares(esv, "habitat", "type", TYPES, "events"), "type_by_habitat.tsv")
    w(shares(esp, "host_group", "type", TYPES, "events"), "type_by_host_group.tsv")
    w(shares(ev, "dataset", "type", TYPES, "events"), "type_by_dataset.tsv")
    ann = ev[ev.annotated.eq("yes")]
    a10 = ann[ann.event_bp >= 10000]
    a1 = ann[(ann.event_bp >= 1000) & ~ann.dataset.isin(["CPR", "DPANN"])]
    w(shares(a10[a10.set == "survey"], "habitat", "sv_class", CLASSES, "annotated_events"), "class_by_habitat_ge10kb.tsv")
    w(shares(a10[a10.set.isin(["survey", "phage"])], "host_group", "sv_class", CLASSES, "annotated_events"),
      "class_by_host_group_ge10kb.tsv")
    w(shares(a1[a1.set == "survey"], "habitat", "sv_class", CLASSES, "annotated_events"), "class_by_habitat_ge1kb.tsv")
    cen = census(release, g)
    tab = pd.crosstab([cen.dataset, cen.type], cen.status).reindex(columns=STATUSES, fill_value=0)
    allrow = pd.crosstab(cen.type, cen.status).reindex(columns=STATUSES, fill_value=0)
    allrow.index = pd.MultiIndex.from_product([["all"], allrow.index], names=["dataset", "type"])
    tab = pd.concat([allrow, tab]); tab.insert(0, "records", tab.sum(axis=1))
    tab = tab.reset_index()
    tab["_t"] = tab.type.map(ALL_TYPES.index)
    w(tab.sort_values(["_t"], kind="stable").sort_values("dataset", key=lambda c: c.ne("all"), kind="stable")
      .drop(columns="_t"), "record_census.tsv")
    strata, rho = depth_tables(pg)
    w(strata, "depth_sensitivity.tsv"); w(rho, "depth_spearman.tsv")
    w(old_vs_new(pg, old_csv), "old_vs_new.tsv")
    # reconciliation with the release (the report prints it)
    idr = cen[cen.type.isin(TYPES)]
    chk = dict(genomes=len(g), table_rows=len(t), excluded_rows=len(ex), vcf_records=len(cen),
               census_complete=int((idr.status == "complete_500bp_100kb").sum()),
               census_excluded=int(idr.status.isin(["lower_bound", "ge_100kb"]).sum()),
               af1_rows=int((t.af >= MAX_AF).sum()), genomes_below_depth=int((~pg.in_stats).sum()),
               rows_on_genomes_below_depth=int(((t.af < MAX_AF) & t.genome_id.isin(pg.genome_id[~pg.in_stats])).sum()),
               events_used=len(ev))
    assert chk["census_complete"] == chk["table_rows"] and chk["census_excluded"] == chk["excluded_rows"], chk
    pd.Series(chk).rename("value").rename_axis("check").reset_index().to_csv(
        os.path.join(out, "reconciliation.tsv"), sep="\t", index=False)
    # source data of the figures: one row per genome / per event / per VCF record
    gcols = ["set", "dataset", "habitat", "sample", "genome_id", "host_group", "phylum", "genome_length", "depth_used",
             "n_INS", "n_DEL", "n_REP", "n_indel", "indel_per_mb"]
    s = lambda d, name: d.to_csv(os.path.join(out, f"{name}_source_data.csv"), index=False)  # noqa: E731
    s(sv[gcols], "indel_density")
    s(pg.loc[pg.in_stats & pg.set.isin(["survey", "phage"]), gcols], "indel_density_groups")
    ecols = ["record_uid", "set", "dataset", "habitat", "host_group", "type", "event_bp"]
    s(esp[ecols + ["removed_bp", "inserted_bp"]], "indel_length")
    s(esp[ecols], "indel_types")
    cen.to_csv(os.path.join(out, "indel_types_census_source_data.csv"), index=False)
    s(ann.loc[ann.set.isin(["survey", "phage"]) & (ann.event_bp >= 1000), ecols + ["sv_class", "confidence"]],
      "indel_classes")
    s(esp[ecols + ["af", "support"]], "indel_af")
    return chk


# ------------------------------------------------------------------------------------------------ plots
def style():
    plt.rcParams.update({"font.size": 6, "axes.linewidth": 0.6, "pdf.fonttype": 42, "legend.frameon": False})


def finish(fig, axs, out, name, title, rect=(0, 0, 1, 0.975)):
    for ax, t in zip(axs, "abcdefghij"):
        ax.set_title(t, loc="left", fontweight="bold", fontsize=8, x=-0.12)
    fig.suptitle(textwrap.fill(title, 125), fontsize=7)
    fig.tight_layout(rect=rect)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), dpi=300)
    plt.close(fig)
    print(f"figure {out}/{name}.pdf|.png, source data {out}/{name}_source_data.csv")


def shown_phyla(df, min_genomes):
    n = df.phylum.value_counts()
    return df[df.phylum.isin(n[n >= min_genomes].index) & df.phylum.ne("unassigned")]


def phylum_colors(df):
    return {p: GROUP_COLORS[x.host_group.mode().iloc[0]] for p, x in df.groupby("phylum")}


def group_legend(ax, colors, keys, **kw):
    h = [plt.Rectangle((0, 0), 1, 1, fc=colors[k], alpha=kw.pop("alpha", 0.5), ec="black", lw=0.4) for k in keys]
    ax.legend(h, keys, fontsize=5, handlelength=1, **kw)


def plot_density(out, min_genomes):
    df = pd.read_csv(os.path.join(out, "indel_density_source_data.csv"))
    ph = shown_phyla(df, min_genomes)
    pc = phylum_colors(ph)
    yl = "complete InDels per Mb"
    fig, axs = plt.subplots(2, 2, figsize=(183 / 25.4, 170 / 25.4), gridspec_kw=dict(width_ratios=[1, 1.7]))
    boxes(axs[0, 0], df, "habitat", HAB_COLORS, "indel_per_mb", yl)
    boxes(axs[0, 1], ph, "phylum", pc, "indel_per_mb", yl)
    bars(axs[1, 0], df, "habitat", HAB_COLORS, "genomes with >= 1 InDel (%)")
    bars(axs[1, 1], ph, "phylum", pc, "genomes with >= 1 InDel (%)")
    group_legend(axs[1, 1], GROUP_COLORS, [k for k in GROUPS if GROUP_COLORS[k] in pc.values()], loc="upper right",
                 ncol=2)
    finish(fig, axs.flat, out, "indel_density",
           f"{len(df):,} circular complete prokaryote genomes (depth >= {MIN_DEPTH}x), one point per genome; complete "
           f"INS / DEL / REP of {MIN_BP} bp to 100 kb with AF < 1 (phyla with >= {min_genomes} genomes)",
           rect=(0, 0, 1, 0.965))


def plot_density_groups(out):
    df = pd.read_csv(os.path.join(out, "indel_density_groups_source_data.csv"))
    sv, pv = df[df.set == "survey"], df[df.set == "phage"]
    fig, axs = plt.subplots(2, 2, figsize=(183 / 25.4, 150 / 25.4))
    boxes(axs[0, 0], sv, "host_group", GROUP_COLORS, "indel_per_mb", "complete InDels per Mb")
    bars(axs[0, 1], sv, "host_group", GROUP_COLORS, "genomes with >= 1 InDel (%)")
    n = pv.habitat.value_counts()
    bars(axs[1, 0], pv[pv.habitat.isin(n[n >= 10].index)], "habitat", HAB_COLORS, "phage genomes with >= 1 InDel (%)")
    ax = axs[1, 1]  # pooled density, phages beside the prokaryotes of the same habitat
    pool = df.groupby(["habitat", "set"]).apply(lambda x: x.n_indel.sum() / (x.genome_length.sum() / 1e6),
                                                include_groups=False).unstack()
    pool = pool.reindex(columns=["survey", "phage"])
    pool.loc[~pool.index.isin(n[n >= 10].index), "phage"] = np.nan  # a pooled value of a few 40 kb genomes is noise
    pool = pool.dropna(how="all").sort_values("survey", ascending=False)
    x = np.arange(len(pool))
    ax.bar(x - 0.2, pool.survey, 0.38, color="#999999", alpha=0.6, ec="black", lw=0.5, label="prokaryote genomes")
    ax.bar(x + 0.2, pool.phage, 0.38, color=GROUP_COLORS["virus"], alpha=0.6, ec="black", lw=0.5, label="phage genomes")
    ax.set_xticks(x); ax.set_xticklabels(pool.index, rotation=45, ha="right")
    ax.set_ylabel("pooled complete InDels per Mb")
    ax.legend(fontsize=5); ax.spines[["top", "right"]].set_visible(False)
    finish(fig, axs.flat, out, "indel_density_groups",
           f"Host groups of the {len(sv):,} prokaryote genomes (a, b) and the {len(pv):,} circular phage genomes "
           f"(c, d; phage bars for habitats with >= 10 phages)")


def size_hist(ax, d, density=False):
    """Event size per type on a log axis (40 bins from MIN_BP to MAX_BP); counts, or % of the type's events."""
    edges = np.logspace(np.log10(MIN_BP), np.log10(MAX_BP), 41)
    for k in TYPES:
        x = d.loc[d.type == k, "event_bp"]
        if not len(x):
            continue
        h, _ = np.histogram(x, edges)
        ax.stairs(100 * h / len(x) if density else h, edges, color=TYPE_COLORS[k], lw=0.8, label=f"{k} ({len(x):,})")
    ax.set_xscale("log")
    ax.set_xticks([500, 1000, 2000, 5000, 10000, 20000, 50000, 100000])
    ax.set_xticklabels(["0.5", "1", "2", "5", "10", "20", "50", "100"])
    ax.minorticks_off(); ax.set_xlim(MIN_BP * 0.9, MAX_BP * 1.1)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=5, handlelength=1)


def plot_length(out):
    ev = pd.read_csv(os.path.join(out, "indel_length_source_data.csv"))
    sv = ev[ev.set == "survey"]
    fig, axs = plt.subplots(2, 4, figsize=(183 / 25.4, 115 / 25.4))
    size_hist(axs[0, 0], sv); axs[0, 0].set_ylabel("events"); axs[0, 0].set_xlabel("prokaryotes, size (kb)")
    for ax, k in zip(axs.flat[1:6], GROUPS):
        size_hist(ax, ev[ev.host_group == k], density=True)
        ax.set_xlabel(f"{k}, size (kb)"); ax.set_ylabel("% of the type's events")
    ax = axs[1, 2]  # the two sides of a replacement
    rep = sv[sv.type == "REP"]
    edges = np.logspace(0, 5, 51)
    for col, c, lab in (("removed_bp", TYPE_COLORS["DEL"], "removed"), ("inserted_bp", TYPE_COLORS["INS"], "inserted")):
        ax.stairs(np.histogram(rep[col], edges)[0], edges, color=c, lw=0.8, label=f"{lab} side")
    ax.set_xscale("log"); ax.set_xlabel("REP side length (bp)"); ax.set_ylabel(f"prokaryote REP ({len(rep):,})")
    ax.legend(fontsize=5, handlelength=1); ax.spines[["top", "right"]].set_visible(False)
    ax = axs[1, 3]  # size by habitat
    order = sv.groupby("habitat").event_bp.median().sort_values(ascending=False).index.tolist()
    data = [sv.loc[sv.habitat == k, "event_bp"].values / 1000 for k in order]
    bp = ax.boxplot(data, widths=0.6, showfliers=False, patch_artist=True, medianprops=dict(color="black", lw=0.8),
                    boxprops=dict(lw=0.5), whiskerprops=dict(lw=0.5), capprops=dict(lw=0.5))
    for patch, k in zip(bp["boxes"], order):
        patch.set_facecolor(HAB_COLORS[k]); patch.set_alpha(0.5)
    ax.set_yscale("log"); ax.set_yticks([0.5, 1, 2, 5, 10, 20, 50]); ax.set_yticklabels(["0.5", "1", "2", "5", "10", "20", "50"])
    ax.minorticks_off(); ax.set_xticks(range(1, len(order) + 1))
    ax.set_xticklabels([f"{k} ({len(d):,})" for k, d in zip(order, data)], rotation=90, fontsize=5)
    ax.set_ylabel("size (kb), no fliers"); ax.spines[["top", "right"]].set_visible(False)
    finish(fig, axs.flat, out, "indel_length",
           f"Size of the complete InDels ({MIN_BP} bp to 100 kb, AF < 1): {len(sv):,} on prokaryote genomes, "
           f"{int((ev.set == 'phage').sum()):,} on phage genomes")


def stacked(ax, tab, colors, ylabel, legend=True, **lkw):
    """Stacked % bars: `tab` = counts, rows = groups (drawn in the given order), columns = categories."""
    pct = 100 * tab.div(tab.sum(axis=1), axis=0)
    x, bottom = np.arange(len(tab)), np.zeros(len(tab))
    for c in tab.columns:
        ax.bar(x, pct[c], 0.7, bottom=bottom, color=colors[c], ec="black", lw=0.3, label=c)
        bottom += pct[c].values
    ax.set_xticks(x); ax.set_xticklabels([f"{k} ({n:,})" for k, n in zip(tab.index, tab.sum(axis=1))], rotation=45, ha="right")
    ax.set_ylim(0, 100); ax.set_ylabel(ylabel); ax.spines[["top", "right"]].set_visible(False)
    if legend:
        ax.legend(fontsize=5, handlelength=1, **lkw)


def plot_types(out):
    ev = pd.read_csv(os.path.join(out, "indel_types_source_data.csv"))
    cen = pd.read_csv(os.path.join(out, "indel_types_census_source_data.csv"))
    sv = ev[ev.set == "survey"]
    fig, axs = plt.subplots(1, 3, figsize=(183 / 25.4, 88 / 25.4), gridspec_kw=dict(width_ratios=[2.2, 1.1, 1.3]))
    t = pd.crosstab(sv.habitat, sv.type)[TYPES]
    stacked(axs[0], t.loc[t.sum(axis=1).sort_values(ascending=False).index], TYPE_COLORS, "% of the complete InDels",
            loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3)
    t = pd.crosstab(ev.host_group, ev.type)[TYPES].reindex(GROUPS).dropna()
    stacked(axs[1], t.astype(int), TYPE_COLORS, "% of the complete InDels", legend=False)
    c = pd.crosstab(cen.type, cen.status).reindex(index=["INS", "DEL", "REP", "DUP", "INV", "BND"],
                                                  columns=STATUSES, fill_value=0)
    x, bottom = np.arange(len(c)), np.zeros(len(c))
    for s in STATUSES:
        axs[2].bar(x, c[s], 0.7, bottom=bottom, color=STATUS_COLORS[s], ec="black", lw=0.3, label=STATUS_LABELS[s])
        bottom += c[s].values
    axs[2].set_xticks(x); axs[2].set_xticklabels([f"{k}\n{n:,}" for k, n in zip(c.index, c.sum(axis=1))], fontsize=5)
    axs[2].set_ylabel(f"VCF records ({len(cen):,})")
    axs[2].set_ylim(0, c.sum(axis=1).max() * 1.6)  # room for the legend above the bars
    axs[2].legend(fontsize=5, handlelength=1, loc="upper right")
    axs[2].spines[["top", "right"]].set_visible(False)
    finish(fig, axs.flat, out, "indel_types",
           "Record types: complete INS / DEL / REP by habitat (a, prokaryotes) and host group (b); every VCF record "
           "by type and status (c)", rect=(0, 0, 1, 0.96))


def plot_classes(out):
    ev = pd.read_csv(os.path.join(out, "indel_classes_source_data.csv"))
    big = ev[ev.event_bp >= 10000]
    one = ev[(ev.set == "survey") & ~ev.dataset.isin(["CPR", "DPANN"])]
    fig, axs = plt.subplots(1, 3, figsize=(183 / 25.4, 92 / 25.4), gridspec_kw=dict(width_ratios=[2, 1.1, 2]))
    for ax, d, key, lab in ((axs[0], big[big.set == "survey"], "habitat", ">= 10 kb"),
                            (axs[1], big, "host_group", ">= 10 kb"), (axs[2], one, "habitat", ">= 1 kb")):
        t = pd.crosstab(d[key], d.sv_class).reindex(columns=CLASSES, fill_value=0)
        t = t[t.sum(axis=1) >= 10]  # a share of fewer than 10 events is not drawn (the tables have every group)
        t = t.reindex(GROUPS).dropna().astype(int) if key == "host_group" else \
            t.loc[t.sum(axis=1).sort_values(ascending=False).index]
        stacked(ax, t, CLASS_COLORS, f"% of the annotated InDels {lab}", legend=False)
    h = [plt.Rectangle((0, 0), 1, 1, fc=CLASS_COLORS[c], ec="black", lw=0.3) for c in CLASSES]
    fig.legend(h, [c.replace("_", " ") for c in CLASSES], fontsize=5, ncol=9, loc="upper center",
               bbox_to_anchor=(0.5, 0.925), handlelength=1, columnspacing=1)
    finish(fig, axs.flat, out, "indel_classes",
           "Element class (finddel annotate, rule-based first guess) of the complete InDels: >= 10 kb by habitat (a) "
           "and host group (b), >= 1 kb by habitat (c, datasets annotated from 1 kb); groups with >= 10 annotated events",
           rect=(0, 0, 1, 0.90))


def plot_af(out):
    ev = pd.read_csv(os.path.join(out, "indel_af_source_data.csv"))
    fig, axs = plt.subplots(1, 3, figsize=(183 / 25.4, 70 / 25.4))
    edges = np.linspace(0, 1, 41)
    for ty in TYPES:
        x = ev.loc[ev.type == ty, "af"]
        axs[0].stairs(100 * np.histogram(x, edges)[0] / len(x), edges, color=TYPE_COLORS[ty], lw=0.8,
                      label=f"{ty} ({len(x):,}), median {x.median():.2f}")
    axs[0].set_xlabel("allele fraction"); axs[0].set_ylabel("% of the type's events"); axs[0].legend(fontsize=5)
    keys = [k for k in GROUPS if (ev.host_group == k).any()]
    for ax, key, order, colors in ((axs[1], "host_group", keys, GROUP_COLORS),
                                   (axs[2], "habitat", ev[ev.set == "survey"].groupby("habitat").af.median()
                                    .sort_values(ascending=False).index.tolist(), HAB_COLORS)):
        d = ev if key == "host_group" else ev[ev.set == "survey"]
        data = [d.loc[d[key] == k, "af"].values for k in order]
        bp = ax.boxplot(data, widths=0.6, showfliers=False, patch_artist=True, medianprops=dict(color="black", lw=0.8),
                        boxprops=dict(lw=0.5), whiskerprops=dict(lw=0.5), capprops=dict(lw=0.5))
        for patch, k in zip(bp["boxes"], order):
            patch.set_facecolor(colors[k]); patch.set_alpha(0.5)
        ax.set_xticks(range(1, len(order) + 1))
        ax.set_xticklabels([f"{k} ({len(x):,})" for k, x in zip(order, data)], rotation=45, ha="right")
        ax.set_ylabel("allele fraction, box without fliers")
    for ax in axs:
        ax.spines[["top", "right"]].set_visible(False)
    finish(fig, axs.flat, out, "indel_af", "Allele fraction of the complete InDels (supporting reads over all reads "
           "at the same points; AF = 1 removed)", rect=(0, 0, 1, 0.95))


# ----------------------------------------------------------------------------------------------- report
def md(d: pd.DataFrame, cols: list[str] | None = None, n: int | None = None) -> str:
    d = d[cols] if cols else d
    d = d.head(n) if n else d
    fmt = lambda v: "" if pd.isna(v) else f"{v:,}" if isinstance(v, (int, np.integer)) else str(v)  # noqa: E731
    lines = ["| " + " | ".join(d.columns) + " |", "|" + "---|" * len(d.columns)]
    lines += ["| " + " | ".join(fmt(v) for v in r) + " |" for r in d.itertuples(index=False)]
    return "\n".join(lines)


def report(release: str, out: str, min_genomes: int) -> str:
    def r(fn):
        d = pd.read_csv(os.path.join(out, fn), sep="\t")
        if "median_event_bp" in d:
            d["median_event_bp"] = d.median_event_bp.astype("Int64")
        return d
    chk = r("reconciliation.tsv").set_index("check")["value"]
    pg = r("per_genome.tsv")
    sets = pg[pg.in_stats].set.value_counts()
    S = ["genomes", "samples", "named_species", "mb", "events", "INS", "DEL", "REP", "pct_genomes_with_event",
         "median_per_mb", "mean_per_mb", "pooled_per_mb", "median_event_bp", "event_bp_per_mb", "median_depth"]
    hab, grp, phy, dat = (r(f"summary_by_{k}.tsv") for k in ("habitat", "host_group", "phylum", "dataset"))
    quant = r("size_quantiles.tsv"); bins = r("size_bins.tsv")
    binw = bins[(bins.by == "set") & (bins.group == "survey")].pivot(index="type", columns="size_bin", values="n") \
        .reindex(index=TYPES + ["all"], columns=BIN_LABELS).reset_index()
    cen = r("record_census.tsv"); rho = r("depth_spearman.tsv"); dep = r("depth_sensitivity.tsv")
    cls = lambda fn: r(fn)[lambda d: d.columns[:2].tolist() + [f"pct_{c}" for c in CLASSES]].rename(  # noqa: E731
        columns=lambda c: c.replace("pct_", "% "))
    ovn = r("old_vs_new.tsv")
    L = []
    a = L.append
    a("# Statistics of the complete InDels on the circular complete genomes\n")
    a(f"Built by `bench/release_stats.py` (Finddel repo) from `genomes.tsv`, `complete_indels_ge500bp.tsv` and `vcf/` of "
      f"`{release}`. Every number below is computed by that script; the tables named here are TSV files of this "
      f"folder, each figure has its `<figure>_source_data.csv` beside it. This is the update of the 2026-09-25 "
      f"statistics of the run2 scan (bench/plot_run2_indels.py), see \"Old and new\".\n")
    a("## Rules\n")
    a(f"- Events: the rows of the release table (complete INS / DEL / REP, {MIN_BP} bp <= size < 100 kb, every FILTER "
      f"but LOWER_BOUND) with AF < 1: {chk.af1_rows} of {chk.table_rows:,} rows have AF = 1 and are left out. The "
      f"`*_pass.tsv` tables count FILTER = PASS only.")
    a(f"- Genomes: depth >= {MIN_DEPTH}x ({chk.genomes_below_depth} of {chk.genomes:,} genomes are below, with "
      f"{chk.rows_on_genomes_below_depth} rows). Events used: {chk.events_used:,}. A genome without an event counts as 0.")
    a("- Density = events / Mb of the genome, per genome. `median_per_mb` / `mean_per_mb` = median / mean of the "
      "per-genome values, `pooled_per_mb` = events of the group / its total Mb.")
    a(f"- Sets (`set` column): survey = prokaryote genomes of the metagenome datasets ({sets.get('survey', 0):,}), the "
      f"habitat and phylum comparisons; phage = circular phage genomes ({sets.get('phage', 0):,}), kept apart (median "
      f"length {int(pg[pg.set == 'phage'].genome_length.median()):,} bp); mock ({sets.get('mock', 0)}) and isolate "
      f"({sets.get('isolate', 0)}) = controls, in the tables only (isolate is a preselected set, not a survey).")
    a(f"- Phylum = GTDB phylum, Patescibacteria merged into Patescibacteriota; figures show phyla with >= {min_genomes} "
      f"genomes, the tables every phylum. CPR / DPANN = `host_group` of the release.")
    a("- No dereplication: one point per genome; an organism assembled in several samples is several genomes "
      "(`named_species` = distinct GTDB species names in the group).")
    a("- Depth differs between genomes (subsampled to <= 300x) and a deeper genome shows more low-AF events; see "
      "\"Depth\". The numbers are reported as observed, not corrected.\n")
    a("## Reconciliation with the release\n")
    a(f"genomes {chk.genomes:,}; VCF records {chk.vcf_records:,}; complete INS / DEL / REP of {MIN_BP} bp to 100 kb "
      f"in the VCFs {chk.census_complete:,} = table rows {chk.table_rows:,}; LOWER_BOUND + >= 100 kb "
      f"{chk.census_excluded} = excluded.tsv rows {chk.excluded_rows}; table rows per genome = `n_in_table` of "
      f"genomes.tsv for every genome (asserted).\n")
    a("## Density by dataset (`summary_by_dataset.tsv`)\n")
    a(md(dat, ["set", "dataset"] + S) + "\n")
    a("## Density by habitat (`summary_by_habitat.tsv`, figure `indel_density` a, c)\n")
    a(md(hab, ["set", "habitat"] + S) + "\n")
    a("## Density by host group (`summary_by_host_group.tsv`, figure `indel_density_groups`)\n")
    a(md(grp, ["set", "host_group"] + S) + "\n")
    a(f"## Density by phylum (`summary_by_phylum.tsv`, figure `indel_density` b, d; survey set, >= {min_genomes} genomes)\n")
    a(md(phy[(phy.set == "survey") & (phy.genomes >= min_genomes)], ["phylum"] + S) + "\n")
    a("Phylum and habitat are confounded (the CPR and DPANN genomes come from the mine and the soils): "
      "`density_habitat_x_phylum.tsv` has every habitat x phylum cell, `density_habitat_x_host_group.tsv` the host "
      "groups per habitat (cells with >= 5 genomes below).\n")
    a(md(r("density_habitat_x_host_group.tsv")[lambda d: d.genomes >= 5]) + "\n")
    a("## Size (`size_quantiles.tsv`, `size_bins.tsv`, figure `indel_length`)\n")
    a(md(quant[quant.by.isin(["set", "host_group"]) & ~quant.group.isin(["mock", "isolate"])]) + "\n")
    a("Events per size bin, survey set:\n")
    a(md(binw) + "\n")
    a("## Types (`type_by_habitat.tsv`, `type_by_host_group.tsv`, `type_by_dataset.tsv`, figure `indel_types`)\n")
    a(md(r("type_by_host_group.tsv")) + "\n")
    a(md(r("type_by_habitat.tsv")) + "\n")
    a("Every VCF record by type and status (`record_census.tsv`; status in the order of the release's selection: "
      "breakend, < 500 bp, LOWER_BOUND, >= 100 kb, else complete):\n")
    a(md(cen[cen.dataset == "all"].drop(columns="dataset")) + "\n")
    a("## Element classes (`class_by_*`, figure `indel_classes`)\n")
    a("finddel annotate classes are rule-based first guesses. The datasets were annotated from different sizes (CPR / "
      "DPANN from 10 kb), so the comparison across all of them is at >= 10 kb.\n")
    a("By host group, >= 10 kb (%):\n\n" + md(cls("class_by_host_group_ge10kb.tsv")) + "\n")
    a("By habitat, >= 10 kb (%):\n\n" + md(cls("class_by_habitat_ge10kb.tsv")) + "\n")
    a("By habitat, >= 1 kb, datasets annotated from 1 kb (%):\n\n" + md(cls("class_by_habitat_ge1kb.tsv")) + "\n")
    a("## Depth (`depth_sensitivity.tsv`, `depth_spearman.tsv`)\n")
    a("Spearman correlation of depth and InDels per Mb over the genomes of a group (survey set):\n")
    a(md(rho) + "\n")
    a("All survey genomes by depth stratum:\n")
    a(md(dep[dep.by == "all"].drop(columns=["by", "group"])) + "\n")
    a("## Old and new (`old_vs_new.tsv`)\n")
    a("Old = 2026-09-25: run2 scan, contigs >= 100 kb with a phylum (circular or not), competitive mapping to the whole "
      "assembly, code 07b27c8, complete INS + DEL only. New = circular complete genomes, one-genome mapping at 0.98, "
      "the codes of the batch runs; `ins_del` columns are the like-for-like count, `with_rep` adds the replacements. "
      "The two sets differ in genomes, mapping and code, so a difference is not a change of biology.\n")
    a(md(ovn) + "\n")
    a("## Figures\n")
    for name, what in (("indel_density", "InDels per Mb and % of genomes with an InDel, by habitat and phylum"),
                       ("indel_density_groups", "the same by host group; the phage genomes by habitat"),
                       ("indel_length", "size distributions by type, host group and habitat; the two sides of a REP"),
                       ("indel_types", "INS / DEL / REP shares; every VCF record by type and status"),
                       ("indel_classes", "element classes by habitat and host group"),
                       ("indel_af", "allele fraction by type, host group and habitat")):
        a(f"- `{name}.pdf` / `.png`: {what} (source data `{name}_source_data.csv`"
          + (", `indel_types_census_source_data.csv`" if name == "indel_types" else "") + ")")
    a("\n## Caveats\n")
    a("- The release's caveats hold (README.md one level up): AF counts reads of close relatives, the soil CPR / DPANN "
      "genomes of the CPR / DPANN and soil datasets are different assemblies of partly the same organisms.")
    a("- Records >= 100 kb and unclosed insertions (LOWER_BOUND) are not in the density; they are in excluded.tsv and "
      "in the record census.")
    a("- A REP's size is max(removed, inserted); its two sides are in figure `indel_length` g.")
    a("- Figures leave out small groups (phyla < the genome minimum, phage habitats < 10 genomes, class shares of "
      "< 10 events); the tables have every group.")
    txt = "\n".join(L) + "\n"
    assert chr(8212) not in txt  # no em dash in a generated text
    with open(os.path.join(out, "STATS.md"), "w") as f:
        f.write(txt)
    return txt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", required=True)
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--old-summary", default=OLD_SUMMARY)
    ap.add_argument("--min-genomes", type=int, default=10)
    ap.add_argument("--repo-copy", help="folder for small copies of the figures (bench/figures/release_stats)")
    a = ap.parse_args()
    out = os.path.join(a.release, "stats")
    os.makedirs(out, exist_ok=True)
    if a.build:
        print(build(a.release, out, a.old_summary))
    style()
    plot_density(out, a.min_genomes); plot_density_groups(out); plot_length(out)
    plot_types(out); plot_classes(out); plot_af(out)
    print(report(a.release, out, a.min_genomes))
    if a.repo_copy:
        os.makedirs(a.repo_copy, exist_ok=True)
        for fn in sorted(os.listdir(out)):
            if fn.endswith((".pdf", ".png")):
                shutil.copy(os.path.join(out, fn), a.repo_copy)
    print(f"tables, figures and STATS.md in {out}")


if __name__ == "__main__":
    main()
