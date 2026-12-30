"""The InDels of the phage genomes: types, phage types, lengths, environments, functions (shuai 2026-11-12:
"we should characterize the indels in phages, types, numbers in different phage types, length, envs, functions").
Numbers: docs/BENCH.md "The InDels of the phage genomes"; report ladder/reports/phage_indel_landscape_2026-11-12.md.

Universe: every record of the phage run batch/runs/2026-11-06_a900177 (1,082 circular phage genomes, 47 samples;
1,484 records from 50 bp). Type counts use all of them; sizes, AF, mechanism and functions the complete ones.
Densities follow bench/release_stats.py: events with AF < 1 on genomes with depth_used >= 5, per Mb of genome, a
genome without an event counts as 0; median, mean and pooled (events / total Mb).

Phage types (taxonomy cannot type the set: 1,081 Caudoviricetes, 20 with a family):
  size class        < 50 kb, 50-100 kb, 100-200 kb, >= 200 kb (jumbo)
  genus-like group  bench/phage_genome_clusters.py (intergenomic similarity >= 70 %); groups below 5 genomes pooled
  vOTU              ANI >= 95 % over >= 85 %: the dereplication unit. "Dereplicated" tables keep one genome per
                    vOTU, the one with the highest depth (the best observed copy of that phage).
Mechanism of a complete INS / DEL / REP = the call of bench/satellite_screen/phage_inside_screen.py (screen.tsv);
a LOWER_BOUND record is named by where its tails lie in the sample assembly (tails_excluded.tsv).
Functions: PHROG category of the best profile hit (bench/phage_phrog_search.py, E <= 1e-5; no hit = "no PHROG hit").
Three gene sets against the genes of the genomes at >= 5x:
  removed     genome genes >= 50 % inside a complete DEL or the reference side of a REP (each gene once)
  cut         genome genes a breakpoint falls in (an INS point inside the gene, or a DEL / REP boundary crossing it
              with < 50 % of the gene removed)
  brought in  the genes an INS or the inserted side of a REP carries (>= 90 % of the gene inside the sequence), one
              element per sequence cluster of the screen, so one element seen in four samples is one observation
Enrichment per category: odds ratio and Fisher's exact test of the set against the rest of the genome genes
(removed, cut) or against all genome genes (brought in), Benjamini-Hochberg over all tests. Presence against a
background, not a rate.

usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/phage_indel_landscape_data.py [--out DIR]
"""
import argparse, collections, os

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, spearmanr

R = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()
ap.add_argument("--out", default=f"{R}/phage_indels/2026-11-12")
ap.add_argument("--run", default=f"{R}/batch/runs/2026-11-06_a900177")
ap.add_argument("--release", default=f"{R}/release/complete_indels_2026-11-11")
ap.add_argument("--screen", default=f"{R}/satellites/2026-11-12_phage_inside")
ap.add_argument("--elements", default=f"{R}/satellites/2026-11-09/phage_all_sizes/elements")
ap.add_argument("--fig-dir", default=f"{R}/bench/figures/phage_indel_landscape",
                help="the figure's source data (one row per record / genome / gene set x category) is written here")
a = ap.parse_args()
OUT, T = a.out, f"{a.out}/tables"
MIN_DEPTH, MAX_AF = 5, 1.0
HAB_SHORT = {"soil": "soil", "cow bioreactor": "cow bioreactor", "cow": "cow rumen", "ocean": "ocean",
             "human gut (infant)": "infant gut",
             "sugarcane": "sugarcane", "mouse": "mouse gut"}      # bench/release_stats.py HAB_SHORT
SIZE_EDGES, SIZE_LABELS = [0, 50e3, 100e3, 200e3, np.inf], ["< 50 kb", "50-100 kb", "100-200 kb", ">= 200 kb"]
DEPTH_EDGES, DEPTH_LABELS = [5, 10, 20, 50, 100, np.inf], ["5-10x", "10-20x", "20-50x", "50-100x", ">=100x"]
LEN_EDGES = [50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, np.inf]
LEN_LABELS = ["50-100", "100-200", "200-500", "500-1k", "1-2k", "2-5k", "5-10k", "10-20k", "20-50k", ">=50k"]
TYPES = ["INS", "DEL", "REP", "INV", "DUP", "BND"]
CATS = ["head and packaging", "connector", "tail", "lysis", "DNA, RNA and nucleotide metabolism",
        "integration and excision", "transcription regulation", "moron, auxiliary metabolic gene and host takeover",
        "other", "unknown function", "no PHROG hit"]


def rd(path, **kw):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, **kw)


def save(df, name):
    df.to_csv(f"{T}/{name}.tsv", sep="\t", index=False)
    return df


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, i in zip(range(n, 0, -1), order[::-1]):
        prev = min(prev, p[i] * n / rank)
        q[i] = prev
    return q


# ---------------------------------------------------------------------------------------------- genomes, records
def genomes():
    g = rd(f"{a.release}/genomes.tsv")
    g = g[g.host_group == "virus"].copy()
    g["genome_length"] = g.genome_length.astype(int)
    g["depth_used"] = g.depth_used.astype(float)
    cl = rd(f"{OUT}/clusters/genome_clusters.tsv")
    g = g.merge(cl[["genome_id", "votu", "votu_size", "genus_group", "genus_group_size"]], on="genome_id", how="left")
    assert g.votu.notna().all() and len(g) == 1082, len(g)
    g["votu_size"] = g.votu_size.astype(int); g["genus_group_size"] = g.genus_group_size.astype(int)
    pg = pd.DataFrame(dict(
        genome_id=g.genome_id, sample=g["sample"], habitat=g.habitat.map(HAB_SHORT), genome_length=g.genome_length,
        size_class=pd.cut(g.genome_length, SIZE_EDGES, labels=SIZE_LABELS, right=False).astype(str),
        depth_used=g.depth_used, in_stats=g.depth_used >= MIN_DEPTH,
        depth_bin=pd.cut(g.depth_used, DEPTH_EDGES, labels=DEPTH_LABELS, right=False).astype(str).replace("nan", "<5x"),
        taxonomy=g.taxonomy, votu=g.votu, votu_size=g.votu_size, genus_group=g.genus_group,
        genus_group_size=g.genus_group_size))
    assert pg.habitat.notna().all()
    # one genome per vOTU: the deepest
    best = pg.sort_values(["votu", "depth_used", "genome_id"], ascending=[True, False, True]).drop_duplicates("votu")
    pg["votu_rep"] = pg.genome_id.isin(best.genome_id)
    big = pg.genus_group_size >= 5
    order = pg[big].groupby("genus_group").size().sort_values(ascending=False)
    name = {gid: f"G{i + 1:02d} ({n} genomes)" for i, (gid, n) in enumerate(order.items())}
    pg["genus_label"] = np.where(big, pg.genus_group.map(name), np.where(pg.genus_group_size > 1, "groups of 2-4 genomes", "singleton"))
    return pg


def records(pg):
    ev = rd(f"{a.run}/summary_events.tsv")
    ev = ev[ev.category == "phage"].copy()
    assert len(ev) == 1484, len(ev)
    r = pd.DataFrame(dict(genome_id=ev.genome_id, record=ev["id"], type=ev["type"], pos=ev.pos.astype(int),
                          filter=ev["filter"], complete=ev.complete.eq("True"),
                          event_bp=pd.to_numeric(ev.event_bp, errors="coerce").fillna(0).astype(int),
                          removed_bp=pd.to_numeric(ev["size"], errors="coerce").fillna(0).astype(int),
                          inserted_bp=pd.to_numeric(ev.ins_size, errors="coerce").fillna(0).astype(int),
                          support=pd.to_numeric(ev.support, errors="coerce"), af=pd.to_numeric(ev.af, errors="coerce"),
                          read_identity_median=pd.to_numeric(ev.id_median, errors="coerce"), sv_class=ev.sv_class))
    r = r.merge(pg[["genome_id", "sample", "habitat", "genome_length", "size_class", "depth_used", "in_stats",
                    "depth_bin", "votu", "votu_rep", "genus_label"]], on="genome_id", how="left")
    assert r.habitat.notna().all()
    r["genome_fraction"] = (r.event_bp / r.genome_length).round(5)
    r["len_bin"] = pd.cut(r.event_bp.where(r.complete), LEN_EDGES, labels=LEN_LABELS, right=False).astype(str).replace("nan", "")
    # the event of the densities: complete, AF < 1, genome at >= 5x
    r["event"] = r.complete & (r.af < MAX_AF) & r.in_stats
    # mechanism
    sc = rd(f"{a.screen}/screen.tsv")
    sc = sc.rename(columns={"sv_id": "record"})[["genome_id", "record", "element", "call", "label", "reason",
                                                 "tandem_copy_of_flank", "end_repeat_bp", "cluster", "n_genes_inside",
                                                 "d_independent", "d_same_site", "site_genes"]]
    r = r.merge(sc, on=["genome_id", "record"], how="left")
    tails = rd(f"{a.screen}/tails_excluded.tsv")
    tails["record"] = tails.sv_id.str.replace(r"\.tail[LR]$", "", regex=True)
    cell = tails[tails.placement.str.startswith("another") & tails.best_contig_kind.isin(["other", "provirus"])]
    vir = tails[tails.placement.str.startswith("another") & ~tails.best_contig_kind.isin(["other", "provirus"])]
    cellular = set(zip(cell.genome_id, cell.record)); viral = set(zip(vir.genome_id, vir.record))

    def mech(x):
        key = (x.genome_id, x.record)
        if x["filter"] == "LOWER_BOUND":
            return ("integrated form (tail on a cellular contig)" if key in cellular else
                    "open insertion (tail on a virus contig)" if key in viral else "open insertion (tail not placed)")
        if x.type == "BND":
            return "breakend"
        if x.type in ("INV", "DUP"):
            return {"INV": "inversion", "DUP": "duplication"}[x.type]
        if not isinstance(x.call, str) or not x.call:
            return "not screened"
        if x.call == "no_mobility_gene":
            return "tandem copy of the flank" if x.tandem_copy_of_flank == "1" else "no mobility gene"
        if x.call == "module_exchange":
            return ("gene block with virion genes" if str(x.reason).startswith("virion") else
                    "gene block replaced (REP)" if str(x.reason).startswith("REP") else "gene block, same site in a relative")
        return {"is_or_transposon": "IS / transposon", "homing_element": "homing endonuclease element",
                "recombinase_unproven": "integrase block (allele)", "phage_borne_element_candidate": "integrase element (candidate)"}[x.call]

    r["mechanism"] = r.apply(mech, axis=1)
    return r


# -------------------------------------------------------------------------------------------------- group tables
def per_genome_counts(pg, r):
    ev = r[r.event]
    out = pg.copy()
    for ty in ["INS", "DEL", "REP", "INV", "DUP"]:
        out[f"n_{ty}"] = ev[ev.type == ty].groupby("genome_id").size().reindex(out.genome_id, fill_value=0).values
    out["n_event"] = out[["n_INS", "n_DEL", "n_REP", "n_INV", "n_DUP"]].sum(axis=1)
    out["n_event_ge500"] = ev[ev.event_bp >= 500].groupby("genome_id").size().reindex(out.genome_id, fill_value=0).values
    out["n_event_ge1kb"] = ev[ev.event_bp >= 1000].groupby("genome_id").size().reindex(out.genome_id, fill_value=0).values
    out["n_records_all"] = r.groupby("genome_id").size().reindex(out.genome_id, fill_value=0).values
    out["n_bnd"] = r[r.type == "BND"].groupby("genome_id").size().reindex(out.genome_id, fill_value=0).values
    out["n_lower_bound"] = r[r["filter"] == "LOWER_BOUND"].groupby("genome_id").size().reindex(out.genome_id, fill_value=0).values
    out["event_bp_sum"] = ev.groupby("genome_id").event_bp.sum().reindex(out.genome_id, fill_value=0).values
    mb = out.genome_length / 1e6
    out["event_per_mb"] = (out.n_event / mb).round(3)
    out["event_ge500_per_mb"] = (out.n_event_ge500 / mb).round(3)
    return out


def group_table(pg, by):
    s = pg[pg.in_stats]
    rows = []
    for key, d in s.groupby(by, sort=False):
        key = key if isinstance(key, tuple) else (key,)
        mb = d.genome_length.sum() / 1e6
        rows.append({**dict(zip(by, key)), "genomes": len(d), "samples": d["sample"].nunique(), "votus": d.votu.nunique(),
                     "total_mb": round(mb, 2), "median_length": int(d.genome_length.median()),
                     "median_depth": round(d.depth_used.median(), 1), "events": int(d.n_event.sum()),
                     "INS": int(d.n_INS.sum()), "DEL": int(d.n_DEL.sum()), "REP": int(d.n_REP.sum()),
                     "INV": int(d.n_INV.sum()), "DUP": int(d.n_DUP.sum()),
                     "genomes_with_event_pct": round(100 * (d.n_event > 0).mean(), 1),
                     "per_mb_median": round(d.event_per_mb.median(), 2), "per_mb_mean": round(d.event_per_mb.mean(), 2),
                     "per_mb_pooled": round(d.n_event.sum() / mb, 2),
                     "events_per_genome_mean": round(d.n_event.mean(), 2),
                     "events_ge500": int(d.n_event_ge500.sum()), "ge500_per_mb_pooled": round(d.n_event_ge500.sum() / mb, 2)})
    return pd.DataFrame(rows)


def ordered(df, col, order):
    df = df.copy()
    df["_o"] = df[col].map({k: i for i, k in enumerate(order)}).fillna(len(order))
    return df.sort_values(["_o"] + [c for c in df.columns if c not in ("_o",)][:1]).drop(columns="_o")


# ------------------------------------------------------------------------------------------------------ functions
def functions(pg, r):
    gen = f"{a.screen}/genomes"
    gel = rd(f"{gen}/elements/elements.tsv")
    gid = dict(zip(gel.element, gel.genome_id))
    gp = rd(f"{gen}/elements/proteins.tsv")
    gp["genome_id"] = gp.element.map(gid)
    gp["start"] = gp.start.astype(int); gp["end"] = gp.end.astype(int)
    ph = rd(f"{OUT}/phrog/genomes.best.tsv").set_index("protein")
    gp["phrog"] = gp.protein.map(ph.phrog).fillna("")
    gp["annot"] = gp.protein.map(ph.annot).fillna("")
    gp["category"] = gp.protein.map(ph.category).fillna("no PHROG hit")
    ok = set(pg.genome_id[pg.in_stats])
    gp = gp[gp.genome_id.isin(ok)].copy()
    genes = {g: d for g, d in gp.groupby("genome_id")}
    # the intervals: DEL and REP reference sides from the element table (1-based: removed = pos+1 .. end), INS points
    el = rd(f"{a.elements}/elements.tsv")
    el["rec"] = el.sv_id.str.replace(r"\.ref$", "", regex=True)
    evt = r[r.event & r.type.isin(["INS", "DEL", "REP"])]
    keep = set(zip(evt.genome_id, evt.record))
    removed, cut = set(), set()
    n_iv = 0
    for x in el.itertuples():
        if (x.genome_id, x.rec) not in keep or x.genome_id not in genes or x.flag == "partial_tail":
            continue
        d = genes[x.genome_id]
        pos = int(x.pos)
        if x.svtype == "DEL" or x.flag == "rep_ref_side":
            end = int(x.end)
            lo, hi = pos + 1, end
            n_iv += 1
            ov = (np.minimum(d.end, hi) - np.maximum(d.start, lo) + 1).clip(lower=0)
            frac = ov / (d.end - d.start + 1)
            removed.update(d.protein[frac >= 0.5])
            cut.update(d.protein[(ov > 0) & (frac < 0.5)])
        elif x.svtype in ("INS", "REP") and x.flag != "rep_ref_side":
            if x.svtype == "INS":
                cut.update(d.protein[(d.start <= pos) & (d.end >= pos + 1)])
    cut -= removed
    gp["set"] = np.where(gp.protein.isin(removed), "removed", np.where(gp.protein.isin(cut), "cut", "untouched"))
    # brought in: element proteins of INS / REP inserted sequences, >= 90 % inside, one element per sequence cluster
    ep = rd(f"{a.elements}/proteins.tsv")
    eph = rd(f"{OUT}/phrog/elements.best.tsv").set_index("protein")
    sc = r[r.event & r.type.isin(["INS", "REP"]) & r.element.notna() & (r.element != "")]
    rep_el = sc.sort_values("element").drop_duplicates("cluster")
    size = dict(zip(rep_el.element, rep_el.inserted_bp.where(rep_el.type == "REP", rep_el.event_bp)))
    esize = dict(zip(el.element, el["size"].astype(int)))
    ep = ep[ep.element.isin(set(rep_el.element))].copy()
    ep["start"] = ep.start.astype(int); ep["end"] = ep.end.astype(int)
    s, e = np.minimum(ep.start, ep.end), np.maximum(ep.start, ep.end)
    L = ep.element.map(esize)
    inside = (np.minimum(e, L) - np.maximum(s, 1) + 1).clip(lower=0) / (e - s + 1)
    ep = ep[inside >= 0.9].copy()
    ep["phrog"] = ep.protein.map(eph.phrog).fillna("")
    ep["annot"] = ep.protein.map(eph.annot).fillna("")
    ep["category"] = ep.protein.map(eph.category).fillna("no PHROG hit")
    rec_of = dict(zip(rep_el.element, rep_el.genome_id + "|" + rep_el.record))
    gtab = pd.concat([
        gp[["genome_id", "protein", "start", "end", "strand", "phrog", "annot", "category", "set"]],
        pd.DataFrame(dict(genome_id=ep.element.map(rec_of), protein=ep.protein, start=ep.start, end=ep.end,
                          strand=ep.strand, phrog=ep.phrog, annot=ep.annot, category=ep.category, set="brought in"))])
    save(gtab, "function_genes")
    bg = gp.category.value_counts().reindex(CATS, fill_value=0)
    rows = []
    for name, d, ref in (("removed", gp[gp.set == "removed"], gp[gp.set != "removed"]),
                         ("cut", gp[gp.set == "cut"], gp[gp.set != "cut"]), ("brought in", ep, gp)):
        dc, rc = d.category.value_counts().reindex(CATS, fill_value=0), ref.category.value_counts().reindex(CATS, fill_value=0)
        for c in CATS:
            x, y = int(dc[c]), int(rc[c])
            odds, p = fisher_exact([[x, len(d) - x], [y, len(ref) - y]])
            rows.append(dict(gene_set=name, category=c, genes_in_set=len(d), n=x, share_pct=round(100 * x / max(len(d), 1), 2),
                             background_genes=len(ref), background_n=y, background_share_pct=round(100 * y / len(ref), 2),
                             odds_ratio=round(odds, 3) if np.isfinite(odds) else "inf", p=p))
    en = pd.DataFrame(rows)
    en["q_bh"] = bh(en.p.values)
    en["p"] = en.p.map(lambda v: f"{v:.3g}"); en["q_bh"] = en.q_bh.map(lambda v: f"{v:.3g}")
    save(en, "function_enrichment")
    # the named functions behind the categories
    top = []
    for name, d in (("removed", gp[gp.set == "removed"]), ("cut", gp[gp.set == "cut"]), ("brought in", ep), ("all genome genes", gp)):
        k = d[(d.annot != "") & (d.annot != "NA")]
        vc = k.groupby(["category", "annot"]).size().sort_values(ascending=False)
        for (c, an), n in vc.head(40).items():
            top.append(dict(gene_set=name, category=c, annot=an, n=int(n), share_of_set_pct=round(100 * n / max(len(d), 1), 2)))
    save(pd.DataFrame(top), "function_top_annotations")
    # coding density and the INS points inside genes
    cod = []
    for g, d in genes.items():
        cod.append((g, int((d.end - d.start + 1).sum())))
    cod = pd.DataFrame(cod, columns=["genome_id", "coding_bp"]).merge(pg[["genome_id", "genome_length"]], on="genome_id")
    ins = evt[evt.type == "INS"]
    inside_gene = 0
    for x in ins.itertuples():
        d = genes.get(x.genome_id)
        if d is not None and ((d.start <= x.pos) & (d.end >= x.pos + 1)).any():
            inside_gene += 1
    summ = dict(genome_genes=len(gp), genomes=len(genes), with_phrog_pct=round(100 * (gp.category != "no PHROG hit").mean(), 1),
                known_function_pct=round(100 * (~gp.category.isin(["no PHROG hit", "unknown function"])).mean(), 1),
                removed_genes=int((gp.set == "removed").sum()), cut_genes=int((gp.set == "cut").sum()),
                brought_in_genes=len(ep), brought_in_elements=int(rep_el.element.isin(set(ep.element)).sum()),
                intervals_del_or_rep_ref=n_iv, coding_fraction_pooled=round(cod.coding_bp.sum() / cod.genome_length.sum(), 3),
                ins_events=len(ins), ins_inside_a_gene=inside_gene,
                genomes_without_head_packaging=int((~pd.Series(list(genes)).isin(set(gp.genome_id[gp.category == "head and packaging"]))).sum()))
    save(pd.DataFrame([summ]).T.reset_index().rename(columns={"index": "quantity", 0: "value"}), "function_summary")
    nohead = sorted(set(genes) - set(gp.genome_id[gp.category == "head and packaging"]))
    save(pg[pg.genome_id.isin(nohead)][["genome_id", "habitat", "genome_length", "depth_used", "taxonomy"]], "genomes_without_head_packaging_phrog")
    return summ


def main():
    os.makedirs(T, exist_ok=True)
    pg = genomes()
    r = records(pg)
    pg = per_genome_counts(pg, r)
    save(pg, "per_genome"); save(r, "per_record")
    # 1 types
    t1 = r.groupby(["type", "filter"]).size().unstack(fill_value=0).reindex(TYPES).fillna(0).astype(int)
    t1["all"] = t1.sum(axis=1)
    t1["complete"] = r[r.complete].groupby("type").size().reindex(TYPES, fill_value=0)
    t1["events (AF < 1, depth >= 5x)"] = r[r.event].groupby("type").size().reindex(TYPES, fill_value=0)
    t1.loc["all"] = t1.sum()
    save(t1.reset_index(), "types")
    # 2 phage types, habitats, depth
    save(group_table(pg, ["habitat"]).sort_values("genomes", ascending=False), "by_habitat")
    save(ordered(group_table(pg, ["size_class"]), "size_class", SIZE_LABELS), "by_size_class")
    save(group_table(pg, ["genus_label"]).sort_values("genomes", ascending=False), "by_genus_group")
    save(ordered(group_table(pg, ["depth_bin"]), "depth_bin", DEPTH_LABELS), "by_depth")
    save(group_table(pg, ["habitat", "depth_bin"]), "by_habitat_x_depth")
    save(group_table(pg, ["size_class", "depth_bin"]), "by_size_class_x_depth")
    save(group_table(pg, ["habitat", "size_class"]), "by_habitat_x_size_class")
    rep = pg[pg.votu_rep]
    save(group_table(rep, ["habitat"]).sort_values("genomes", ascending=False), "by_habitat_dereplicated")
    save(ordered(group_table(rep, ["size_class"]), "size_class", SIZE_LABELS), "by_size_class_dereplicated")
    allrow = group_table(pg.assign(all="all phages"), ["all"]); allrow_d = group_table(rep.assign(all="one genome per vOTU"), ["all"])
    save(pd.concat([allrow, allrow_d]), "overall")
    s = pg[pg.in_stats]
    rho = [dict(x="depth_used", y="event_per_mb", n=len(s), spearman=round(spearmanr(s.depth_used, s.event_per_mb)[0], 3)),
           dict(x="genome_length", y="event_per_mb", n=len(s), spearman=round(spearmanr(s.genome_length, s.event_per_mb)[0], 3)),
           dict(x="genome_length", y="n_event", n=len(s), spearman=round(spearmanr(s.genome_length, s.n_event)[0], 3)),
           dict(x="depth_used", y="genome_length", n=len(s), spearman=round(spearmanr(s.depth_used, s.genome_length)[0], 3))]
    save(pd.DataFrame(rho), "spearman")
    # 3 lengths, AF
    c = r[r.complete]
    q = c.groupby("type").event_bp.describe(percentiles=[.1, .25, .5, .75, .9]).reindex(["INS", "DEL", "REP", "INV", "DUP"])
    q["ge_1kb"] = c[c.event_bp >= 1000].groupby("type").size().reindex(q.index, fill_value=0)
    q["ge_10kb"] = c[c.event_bp >= 10000].groupby("type").size().reindex(q.index, fill_value=0)
    q["total_bp"] = c.groupby("type").event_bp.sum().reindex(q.index, fill_value=0)
    save(q.round(1).reset_index(), "length_quantiles")
    lb = c.groupby(["len_bin", "type"]).size().unstack(fill_value=0).reindex(LEN_LABELS).fillna(0).astype(int)
    save(lb.reset_index(), "length_bins")
    save(c.groupby(["size_class", "type"]).event_bp.median().unstack().reindex(SIZE_LABELS).round(0).reset_index(), "length_median_by_size_class")
    save(c.groupby(["habitat", "type"]).event_bp.median().unstack().round(0).reset_index(), "length_median_by_habitat")
    e = r[r.event]
    afq = e.groupby("type").af.describe(percentiles=[.25, .5, .75]).round(3).reset_index()
    save(afq, "af_quantiles")
    save(e.groupby("type").genome_fraction.describe(percentiles=[.5, .9]).round(4).reset_index(), "genome_fraction")
    # 4 mechanism
    m = r.groupby(["mechanism", "type"]).size().unstack(fill_value=0).reindex(columns=TYPES, fill_value=0)
    m["all"] = m.sum(axis=1)
    m["median_bp"] = r[r.complete].groupby("mechanism").event_bp.median()
    save(m.sort_values("all", ascending=False).reset_index(), "mechanism_by_type")
    ci = r[r.complete & r.type.isin(["INS", "DEL", "REP"])]
    for by in ("size_class", "habitat"):
        x = ci.groupby(["mechanism", by]).size().unstack(fill_value=0)
        save(x.reset_index(), f"mechanism_by_{by}")
    # elements: one per sequence cluster
    el = ci[ci.cluster.notna() & (ci.cluster != "")]
    eu = el.drop_duplicates("cluster")
    save(pd.DataFrame(dict(mechanism=eu.mechanism.value_counts().index, elements=eu.mechanism.value_counts().values)), "mechanism_elements")
    # 5 functions
    summ = functions(pg, r) if os.path.exists(f"{OUT}/phrog/genomes.best.tsv") else {}
    # reconciliation
    rec = dict(records=len(r), genomes=len(pg), genomes_with_record=int((pg.n_records_all > 0).sum()),
               genomes_in_stats=int(pg.in_stats.sum()), complete=int(r.complete.sum()),
               complete_ge500_af_lt1_in_table_range=int((r.complete & (r.af < MAX_AF) & r.type.isin(["INS", "DEL", "REP"]) & (r.event_bp >= 500) & (r.event_bp <= 100000)).sum()),
               events=int(r.event.sum()), af_ge_1=int((r.af >= MAX_AF).sum()), votus=pg.votu.nunique(),
               genus_groups=pg.genus_group.nunique(), samples=pg["sample"].nunique(), **{f"type_{k}": int(v) for k, v in r.type.value_counts().items()})
    save(pd.DataFrame([rec]).T.reset_index().rename(columns={"index": "quantity", 0: "value"}), "reconciliation")
    # the figure's source data (bench/plot_phage_indel_landscape.py reads only these)
    os.makedirs(a.fig_dir, exist_ok=True)
    r.to_csv(f"{a.fig_dir}/phage_indel_landscape_source_data.csv", index=False)
    pg.to_csv(f"{a.fig_dir}/phage_indel_landscape_genomes_source_data.csv", index=False)
    if summ:
        pd.read_csv(f"{T}/function_enrichment.tsv", sep="\t").to_csv(f"{a.fig_dir}/phage_indel_landscape_function_source_data.csv", index=False)
        pd.read_csv(f"{T}/function_genes.tsv", sep="\t").to_csv(f"{a.fig_dir}/phage_indel_landscape_function_genes_source_data.csv", index=False)
    for k, v in rec.items():
        print(f"{k}\t{v}")
    for k, v in summ.items():
        print(f"{k}\t{v}")


if __name__ == "__main__":
    main()
