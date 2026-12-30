#!/usr/bin/env python
"""Source data of Figure 3, "the InDels of CPR bacteria" (bench/plot_fig3_cpr.py); shuai 2026-11-13.

The InDels are those of Figure 2 (bench/indel_landscape_data.py: INS / DEL sides >= 500 bp with a mobility gene
inside, a REP = an INS + a DEL, AF < 1, survey set = prokaryote genomes of the metagenomes with depth >= 5x).

  a  recombinase of the recombinase-bearing non-redundant elements per host group (LSR / tyrosine / small serine)
  b  share of the LSR and tyrosine-recombinase elements at a tRNA 3' end per host group, Wilson 95 % interval; the
     tRNA isotypes used by the CPR LSR elements, and (shuai 2026-11-19: "normalized by dividing the average number of
     the tRNA sites in the CPR (dereped)") the same counts per tRNA gene: elements of an isotype / mean number of tRNA
     genes of that isotype in a dereplicated CPR genome (panel_b_trna_norm; --only-trna-norm writes these tables alone)
     (site = records.tsv of bench/release_ie_classify.py on the --sides folder: the att interval touches the last 3 nt
     of a tRNA within 100 bp of the empty-site junction)
  c  the LSR tree (bench/fig3_lsr_tree.py; copied)
  d  the tRNA-Glu(TTC) site of the curated Saccharibacteria genome as modules A-D (from the source data of
     bench/plot_cpr_trna_glu_synteny.py: the module intervals, the tRNA, the copies of its 3' end, the LSR genes)
  e  KEGG BRITE enrichment of the genes on the CPR InDels (bench/infant_enrich_test.py with ENRICH_SCOPE=cpr; copied)
  e of the sections layout (shuai 2026-11-20: "这个结果作为一个panel放进fig 3，为了证明这个基本只出现在CPR"): the elements
     with the two inverted repeats (LSR unit + cargo unit) per host group, LSR elements and all the others
     (panel_e_inverted_repeat; --only-inverted-repeat writes fig3_panel_e_inverted_repeat*.csv / _tests.tsv from the scan
     of bench/lsr_inverted_junction_noncpr.py --elements fig3_elements.csv)
Unit of a, b: the non-redundant element (sequence cluster at 0.95 identity / 0.80 coverage; the representative event of
Figure 2, element_rep). Every element with a recombinase is in a and b, as in Figure 2 and in the text (shuai
2026-12-28): a tyrosine recombinase element whose only proMGE subfamily is cellular (Xer and relatives;
cellular_tyrosine_only of release_ie_classify.py) is counted too; fig3_panel_a.csv gives their number in the column
cellular_tyrosine_only. Until that day they were left out of a, b and the tests (bench/plot_ie_trna_niche.py still does). Tests (CPR against the other bacteria): Fisher's exact test and a permutation of the host-group label over
genomes (the elements of one genome stay together; plot_ie_trna_niche.perm_prop).

--events-only <file>: write the CPR events (record_uid, side, mobility_gene, ...) for the enrichment and stop.
--min-genes N (default 0 = all; the paper uses 3, shuai 2026-12-28): the rule of bench/element_filter.py, applied to the
events before fig3_elements.csv is written, so that a, b, the tRNA tables, the tests and every --only-* step that reads
fig3_elements.csv hold the kept elements (those whose representative has >= N genes). --events-only stays unfiltered
(bench/infant_enrich_test.py asserts the sides of its gene table against it); the content-unit cargo table reads the
enrichment's own events, so --only-cargo needs --cargo-unit cluster with the option; for the same reason the main run
writes neither the content-unit cargo table nor fig3_panel_e_enrichment.csv / fig3_panel_e_summary.tsv with the option.
usage (env sv_bench): python bench/fig3_cpr_data.py [--out DIR] [--sides DIR] [--fig2 DIR] [--tree DIR] [--enrich DIR]
"""
import argparse, collections, csv, glob, os, re, shutil
import numpy as np
import pandas as pd
from scipy import stats
import cpr_names
import element_filter

F = "/groups/banfield/projects/multienv/findel"
REC = ["LSR", "tyrosine_recombinase", "small_serine_recombinase"]
GROUPS = ["CPR", "DPANN", "bacteria (other)", "archaea (other)"]
MOD = {"Cu-ICE core": "A", "module A": "B", "module B": "C", "15.6 kb element": "D"}   # plot_cpr_trna_glu_synteny.py
RNG = np.random.default_rng(1)


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return (c - h, c + h)


def perm_prop(d, ok, n_perm=100000):
    """Permutation of the CPR / other-bacteria label over genomes; statistic = difference of the pooled proportions."""
    g = d.assign(ok=ok.astype(int)).groupby("genome_id").agg(k=("ok", "sum"), n=("ok", "size"),
                                                             cpr=("host_group", lambda s: s.iloc[0] == "CPR"))
    k, n, lab = g.k.to_numpy(float), g.n.to_numpy(float), g.cpr.to_numpy()

    def stat(m):
        return (k * m).sum(-1) / np.maximum((n * m).sum(-1), 1) - (k * ~m).sum(-1) / np.maximum((n * ~m).sum(-1), 1)
    obs = stat(lab[None, :])[0]
    hit, done = 0, 0
    while done < n_perm:
        m = RNG.permuted(np.tile(lab, (5000, 1)), axis=1)
        hit += int((np.abs(stat(m)) >= abs(obs) - 1e-12).sum()); done += 5000
    return (hit + 1) / (done + 1), int(lab.sum()), int((~lab).sum())


def two_by_two(name, d, ok):
    c, b = d.host_group == "CPR", d.host_group == "bacteria (other)"
    d, ok = d[c | b], ok[c | b]
    c = d.host_group == "CPR"
    tab = [[int((ok & c).sum()), int((~ok & c).sum())], [int((ok & ~c).sum()), int((~ok & ~c).sum())]]
    odds, p = stats.fisher_exact(tab)
    pp, gc, gb = perm_prop(d, ok)
    return dict(test=name, CPR=f"{tab[0][0]} / {sum(tab[0])}", other_bacteria=f"{tab[1][0]} / {sum(tab[1])}",
                CPR_share=tab[0][0] / max(1, sum(tab[0])), other_bacteria_share=tab[1][0] / max(1, sum(tab[1])),
                odds_ratio=odds, p_fisher_two_sided=p, p_genome_permutation=pp, genomes_CPR=gc, genomes_other_bacteria=gb)


def panel_d(a):
    # ---- d: the modules of the tRNA-Glu(TTC) site; x = kb from the tRNA 3' end, the element to the right
    s = pd.read_csv(f"{a.synteny}/cpr_trna_glu_synteny_source_data.csv")
    att = pd.read_csv(f"{a.synteny}/cpr_trna_glu_synteny_att_copies.csv")
    rows = []
    for k, (al, x) in enumerate(s.groupby("allele", sort=False)):
        r0 = x.iloc[0]
        anchor = int(r0.el_end) + 1
        kb = lambda p: (anchor - p) / 1000.0     # noqa: E731
        base = dict(row=k, allele=al, former_name=r0["name"])
        rows.append(dict(base, feature="window", name="", start_kb=kb(int(r0.window_bp)), end_kb=kb(1)))
        for seg in str(r0.segments).split(";"):
            nm, iv = seg.rsplit(":", 1)
            p0, p1 = map(int, iv.split("-"))
            rows.append(dict(base, feature="module" if nm in MOD else "host_segment", name=MOD.get(nm, nm),
                             start_kb=kb(p1 + 1), end_kb=kb(p0), length_bp=p1 - p0 + 1))
        for r in x[x.feature == "tRNA"].itertuples():
            rows.append(dict(base, feature="tRNA", name=r.annotation if isinstance(r.annotation, str) else "tRNA",
                             start_kb=kb(r.end + 1), end_kb=kb(r.start), strand=r.strand))
        # one arrow per LSR (shuai 2026-11-13: "画一个 LSR 就好"): the LSR of module C is two adjacent ORFs in E004
        # (a split gene, split_group of the source data); ORFs of one strand less than 100 bp apart are one gene here
        lsr = []
        for r in x[(x.feature == "CDS") & (x.lsr == 1)].sort_values("start").itertuples():
            if lsr and lsr[-1]["strand"] == r.strand and r.start - lsr[-1]["e"] <= 100:
                lsr[-1].update(e=r.end, name=lsr[-1]["name"] + ";" + r.locus, orfs=lsr[-1]["orfs"] + 1)
            else:
                lsr.append(dict(s=r.start, e=r.end, strand=r.strand, name=r.locus, orfs=1))
        for g in lsr:
            rows.append(dict(base, feature="LSR", name=g["name"], start_kb=kb(g["e"] + 1), end_kb=kb(g["s"]), strand=g["strand"],
                             orfs=g["orfs"]))
        for r in att[att.allele == al].itertuples():
            rows.append(dict(base, feature="tRNA_3prime_copy", name=MOD.get(r.unit, r.unit), start_kb=kb(r.copy_end),
                             end_kb=kb(r.copy_end), identical_last10=r.identical_last10))
    pd.DataFrame(rows).to_csv(f"{a.out}/fig3_panel_d_modules.csv", index=False)

# the cargo functions of panel d (GO term of the test, label of the figure)
# (kind, id, column key, label, level: 1 = a part of the row above). kind go = the families with the GO term (the terms of the
# enrichment test); kind ko = the families with the KOfam KO. Mercury is the KO of mercuric reductase, not the GO term
# "response to mercury ion": the GO term also takes MerR-family regulators by fold, which are no mercury marker.
CARGO = [("go", "GO:0009307", "restriction_modification", "restriction-modification", 0),
         ("go", "GO:0009008", "dna_methyltransferase", "DNA methyltransferase", 1),
         ("go", "GO:0015666", "restriction_endonuclease", "restriction endonuclease", 1),
         ("go", "GO:0051607", "antiviral_defense", "antiviral defense (other)", 0),
         ("ko", "K00520", "mercuric_reductase", "mercuric reductase (merA)", 0),
         ("go", "GO:0006412", "translation", "translation", 0)]
CARGO_SETS = [("LSR", "LSR"), ("DDE_IS", "DDE_IS_transposase")]          # set of the test, mobility_gene of events.csv


def panel_cargo(a, run="go_all", unit="content", tag=""):
    """d (cargo form): how many LSR elements and how many transposase-only elements carry a gene of a function, against
    the number expected at random positions of their own genomes (test C of bench/infant_enrich_test.py: every element
    replaced by a window of as many consecutive genes; this removes the size difference between the two kinds of element).
    The numbers of the figure are the test's (enrichment_<set>_go_bp.tsv of `run`); the element table (which element holds
    which family) is rebuilt here with the test's rules and must give the same counts (asserted).
    unit="cluster" (--cargo-unit cluster, 2026-11-28; run = the test run with ENRICH_ELEMENT_UNIT=cluster): the element is the
    non-redundant element of the paper (the representative record side of every sequence cluster, a.cargo_reps =
    fig3_elements.csv rows with element_rep == 1); a representative without a complete gene is an element with window 0.
    tag is appended to the names of the files written (fig3_panel_e_cargo<tag>.csv ...)."""
    E, W = f"{a.enrich}/{run}", f"{a.enrich}/work"
    name, alt, obsolete, parents, cur = {}, {}, set(), collections.defaultdict(set), None
    for l in open("/shared/db/eggnog/go-basic.obo"):
        l = l.rstrip("\n")
        if l.startswith("["):
            cur = None if l != "[Term]" else ""
        elif cur is None:
            continue
        elif l.startswith("id: "):
            cur = l[4:]
        elif l.startswith("name: "):
            name[cur] = l[6:]
        elif l.startswith("alt_id: "):
            alt[l[8:]] = cur
        elif l.startswith("is_a: "):
            parents[cur].add(l[6:].split(" ! ")[0])
        elif l.startswith("relationship: part_of "):
            parents[cur].add(l.split()[2])
        elif l.startswith("is_obsolete: true"):
            obsolete.add(cur)
    anc = {}

    def up(t):
        if t not in anc:
            anc[t] = {t}.union(*[up(q) for q in parents[t]])
        return anc[t]
    # GO of a family = eggNOG-mapper GOs + InterPro2GO + the GO of the best foldseek hit (e <= 1e-5, >= 0.6 of query and target)
    raw, src = collections.defaultdict(set), collections.defaultdict(lambda: collections.defaultdict(set))
    for fn in glob.glob(f"{W}/emapper_*.emapper.annotations"):
        cols = None
        for l in open(fn):
            if l.startswith("#query"):
                cols = l[1:].rstrip("\n").split("\t")
            elif l[0] != "#":
                r = dict(zip(cols, l.rstrip("\n").split("\t")))
                src[r["query"]]["emapper"] |= {g for g in r["GOs"].split(",") if g.startswith("GO:")}
    for fn in glob.glob(f"{W}/ipr_*.tsv"):
        for l in open(fn):
            f = l.rstrip("\n").split("\t")
            if len(f) > 13 and f[13] != "-":
                src[f[0]]["interpro"] |= {g.split("(")[0] for g in f[13].split("|")}
    acc_go, hit = {}, {}
    for l in open(f"{W}/foldseek/swissprot_go.tsv"):
        f = l.rstrip("\n").split("\t")
        acc_go[f[0]] = {g.strip() for g in f[2].split(";") if g.strip().startswith("GO:")}
    for fn in glob.glob(f"{W}/foldseek/swissprot_*.m8"):
        for l in open(fn):
            f = l.rstrip("\n").split("\t")
            if float(f[10]) <= 1e-5 and float(f[12]) >= 0.6 and float(f[13]) >= 0.6 and (f[0] not in hit or float(f[11]) > hit[f[0]][1]):
                hit[f[0]] = (re.sub(r"^AF-|-F\d+-model_v\d+$", "", f[1]), float(f[11]), f[14].split(" ", 1)[-1], float(f[2]))
    for k, h in hit.items():
        src[k]["foldseek"] = acc_go.get(h[0], set())
    go, by = {}, collections.defaultdict(lambda: collections.defaultdict(set))       # family -> terms; family -> term -> sources
    for k, d in src.items():
        for sname, gs in d.items():
            for g in gs:
                g = alt.get(g, g)
                if g in name and g not in obsolete:
                    for t in up(g):
                        by[k][t].add(sname)
        go[k] = set(by[k])
    fam = pd.read_csv(f"{E}/families.tsv", sep="\t").set_index("family")

    def fname(k):
        r = fam.loc[k]
        if isinstance(r.ko, str):
            return f"{r.ko} {r.ko_definition}"
        if k in hit:
            return f"{hit[k][0]} {hit[k][2]} (fold, identity {hit[k][3]:.2f})"
        d = str(r.eggnog_name_description).strip("|")
        return d if d and d != "nan" else k
    p2f = pd.read_csv(f"{W}/families.tsv", sep="\t").set_index("protein").family
    ev = pd.read_csv(f"{a.enrich}/events.csv")
    g = pd.read_csv(f"{W}/indel_genes.tsv", sep="\t")
    g = g[g.used == 1].merge(ev, on=["record_uid", "side"], suffixes=("", "_ev"))
    g["family"] = g.protein.map(p2f)
    gg = pd.read_csv(f"{W}/genome_genes.tsv", sep="\t")
    gg["family"] = gg.protein.map(p2f)
    order = {gid: x.family.to_numpy() for gid, x in gg.groupby("genome_id", sort=False)}     # the genes of a genome in order
    fset = {key: (set(fam.index[fam.ko == tid]) if kind == "ko" else {k for k, v in go.items() if tid in v}) for kind, tid, key, _l, _v in CARGO}

    def position_null(el_list, fs, obs):
        """test C of bench/infant_enrich_test.py for one family set: every element replaced by a window of as many consecutive
        genes at a uniformly random start of its genome (circular); expected number of elements with >= 1 gene of the set and
        the exact two-sided Poisson-binomial P of the observed number"""
        P = []
        for gid, k in el_list:
            arr = order[gid]
            pos = np.flatnonzero(np.isin(arr, list(fs)))
            P.append(np.minimum(np.diff(np.r_[pos, pos[0] + len(arr)]), k).sum() / len(arr) if len(pos) else 0.0)
        pmf = np.zeros(len(P) + 1)
        pmf[0] = 1.0
        for q in P:
            pmf[1:] = pmf[1:] * (1 - q) + pmf[:-1] * q
            pmf[0] *= 1 - q
        return float(np.sum(P)), float(min(1.0, 2 * min(pmf[obs:].sum(), pmf[:obs + 1].sum())))

    rows, summ = [], []
    if unit == "cluster":
        reps = pd.read_csv(a.cargo_reps or f"{a.out}/fig3_elements.csv", dtype=str)
        reps = reps[(reps.host_group == "CPR") & (reps.element_rep == "1")]
        evk = ev.drop_duplicates(["record_uid", "side"]).set_index(["record_uid", "side"])
        assert reps.set_index(["record_uid", "side"]).index.isin(evk.index).all(), "a representative is not in events.csv"
        xs = {k: x for k, x in g.groupby(["record_uid", "side"], sort=False)}
    for sname, mob in CARGO_SETS:
        el = {}          # content: the sides of one family content; cluster: the representative of a sequence cluster
        if unit == "cluster":
            for rp in reps[reps.mobility_gene == mob].itertuples():
                el[rp.element] = [(rp.record_uid, rp.side, xs.get((rp.record_uid, rp.side)), rp.element)]
        else:
            for (uid, side), x in g[g.mobility_gene == mob].groupby(["record_uid", "side"], sort=False):
                el.setdefault(frozenset(x.family), []).append((uid, side, x, None))
        t = pd.concat([pd.read_csv(f"{E}/enrichment_{sname}_{o}.tsv", sep="\t") for o in ("go_bp", "go_mf")]).set_index("term")
        for fs, v in el.items():
            uid, side, x, eid = v[0]
            if unit == "cluster":
                e = evk.loc[(uid, side)]
                mem = ev[ev.element == eid]
                ng, fs = (len(x), frozenset(x.family)) if x is not None else (0, frozenset())
                r = dict(set=sname, mobility_gene=mob, record_uid=uid, side=side, element=eid, record_sides=len(mem), genome_id=e.genome_id,
                         sample=e["sample"], habitat=e.habitat, samples=";".join(sorted(set(mem["sample"].astype(str)))),
                         habitats=";".join(sorted(set(mem.habitat))), genomes=";".join(sorted(set(mem.genome_id))),
                         event_bp=int(e.event_bp), complete_genes=ng, gene_families=len(fs))
            else:
                r = dict(set=sname, mobility_gene=mob, record_uid=uid, side=side, record_sides=len(v), genome_id=x.genome_id.iloc[0],
                         sample=x["sample"].iloc[0], habitat=x.habitat.iloc[0], samples=";".join(sorted({y[2]["sample"].iloc[0] for y in v})),
                         habitats=";".join(sorted({y[2].habitat.iloc[0] for y in v})), genomes=";".join(sorted({y[2].genome_id.iloc[0] for y in v})),
                         event_bp=int(x.event_bp.iloc[0]), complete_genes=len(x), gene_families=len(fs))
            for kind, tid, key, lab, _l in CARGO:
                ks = sorted(fs & fset[key])
                r[key] = int(bool(ks))
                r[key + "_genes"] = "; ".join(fname(k) + (f" [{'+'.join(sorted(by[k][tid]))}]" if kind == "go" else "") for k in ks)
            rows.append(r)
        mine = [r for r in rows if r["set"] == sname]
        for kind, tid, key, lab, level in CARGO:
            k = sum(r[key] for r in mine)
            exp, pv = position_null([(r["genome_id"], r["complete_genes"]) for r in mine], fset[key], k)
            q = t.loc[tid] if tid in t.index else None       # the test's own row of a GO term: the numbers must agree
            if q is not None:
                assert len(el) == int(q.elements_C) and k == int(q.elements_with_term), (sname, tid, k, int(q.elements_with_term))
                if unit == "cluster":
                    assert sum(r["complete_genes"] > 0 for r in mine) == int(q.elements_C_with_gene)
                assert abs(exp - float(q.expected_C)) < 0.006 and abs(np.log10(max(pv, 1e-300)) - np.log10(max(float(q.p_C), 1e-300))) < 0.01, \
                    (sname, tid, exp, q.expected_C, pv, q.p_C)
            lo, hi = wilson(k, len(el))
            summ.append(dict(set=sname, mobility_gene=mob, definition=f"{kind} {tid}", name=name[tid] if kind == "go" else "mercuric reductase (KOfam)",
                             function=lab, level=level, families=len(fset[key]), elements_with=k, elements=len(el), share=k / len(el), ci_lo=lo,
                             ci_hi=hi, expected_elements=exp, expected_share=exp / len(el), p_position=pv,
                             q_position_in_test=float(q.q_C) if q is not None else np.nan, go_sources=run,
                             median_complete_genes=float(np.median([r["complete_genes"] for r in mine])),
                             median_event_bp=float(np.median([r["event_bp"] for r in mine]))))
    pd.DataFrame(summ).to_csv(f"{a.out}/fig3_panel_e_cargo{tag}.csv", index=False)
    # ---- the volcano form of the same test (shuai 2026-11-15: "这个图应该换成差异基因表达那种图"): one point per GO term
    # (biological process and molecular function) and per record set; x = log2 of (elements with the term + 0.5) /
    # (elements expected at random positions of the same genomes + 0.5), y = the two-sided P of that position null, q = BH
    # within the ontology (all from the test's tables). The rows of CARGO carry their label; merA (a KO, no GO term) is
    # added with its own P and counts as significant when P is under the largest P that has q < 0.05 in the set.
    vol = []
    lab_of = {tid: (lab, key) for kind, tid, key, lab, _l in CARGO}
    for sname, mob in CARGO_SETS:
        t = pd.concat([pd.read_csv(f"{E}/enrichment_{sname}_{o}.tsv", sep="\t") for o in ("go_bp", "go_mf")])
        v = pd.DataFrame(dict(set=sname, ontology=t.ontology, definition="go " + t.term, name=t["name"], elements_with=t.elements_with_term,
                              elements=t.elements_C, expected_elements=t.expected_C.astype(float), log2_fold=np.log2(t.fold_C.astype(float)),
                              p_position=t.p_C.astype(float), q_position=t.q_C.astype(float)))
        v["significant"] = (v.q_position < 0.05).astype(int)
        v["label"] = [lab_of.get(d[3:], ("", ""))[0] for d in v.definition]
        pmax = v.p_position[v.significant == 1].max()
        for r in summ:
            if r["set"] == sname and r["definition"].startswith("ko "):
                vol.append(dict(set=sname, ontology="ko", definition=r["definition"], name=r["name"], elements_with=r["elements_with"],
                                elements=r["elements"], expected_elements=r["expected_elements"],
                                log2_fold=float(np.log2((r["elements_with"] + 0.5) / (r["expected_elements"] + 0.5))),
                                p_position=r["p_position"], q_position=np.nan, significant=int(r["p_position"] <= pmax), label=r["function"]))
        vol.extend(v.to_dict("records"))
    vol = pd.DataFrame(vol)
    vol.to_csv(f"{a.out}/fig3_panel_e_volcano{tag}.csv", index=False)
    print("volcano:", vol.groupby("set").agg(terms=("definition", "size"), significant=("significant", "sum")).to_dict("index"))
    print(vol[vol.label != ""][["set", "label", "elements_with", "expected_elements", "log2_fold", "p_position", "q_position", "significant"]].to_string(index=False))
    print(pd.DataFrame(summ)[["set", "function", "families", "elements_with", "elements", "share", "expected_elements", "p_position"]].to_string(index=False))
    # ---- mercuric reductase by habitat: (1) the CPR genomes with the gene anywhere (reference genes or an InDel side of the
    # genome), (2) the LSR elements with it. Fisher: mine against the other habitats.
    el_t = pd.DataFrame(rows)
    two = el_t[el_t.habitats.str.contains(";")]
    print("elements found in two habitats (counted in the habitat of the first record):",
          two[["set", "record_uid", "habitats", "complete_genes", "mercuric_reductase"]].to_string(index=False) if len(two) else 0)
    assert not two.mercuric_reductase.any()
    gn = pd.read_csv(f"{a.release}/genomes.tsv", sep="\t", dtype=str)
    gn = gn[gn.host_group == "CPR"].set_index("genome_id")
    assert set(gg.genome_id) == set(gn.index), "the CPR genomes of the release and of the enrichment differ"
    # the habitat names of events.csv / Figure 2: the release's own short names (stats/per_genome.tsv, bench/release_stats.py HAB_SHORT)
    short = pd.read_csv(f"{a.release}/stats/per_genome.tsv", sep="\t", dtype=str).drop_duplicates("habitat_release").set_index("habitat_release").habitat.to_dict()
    mer = fset["mercuric_reductase"]
    lsr_g = set(";".join(el_t[(el_t.set == "LSR") & (el_t.mercuric_reductase == 1)].genomes).split(";")) - {""}
    gt = pd.DataFrame(dict(habitat=gn.habitat.map(short), sample=gn["sample"], tax_class=gn.tax_class, tax_order=gn.tax_order))
    assert gt.habitat.notna().all()
    gt["merA_genes_in_genome"] = gg[gg.family.isin(mer)].groupby("genome_id").size().reindex(gt.index).fillna(0).astype(int)
    gt["merA_genes_on_indel_sides"] = g[g.family.isin(mer)].groupby("genome_id").size().reindex(gt.index).fillna(0).astype(int)
    gt["mercuric_reductase"] = ((gt.merA_genes_in_genome + gt.merA_genes_on_indel_sides) > 0).astype(int)
    gt["merA_on_LSR_element"] = gt.index.isin(lsr_g).astype(int)
    gt.to_csv(f"{a.out}/fig3_panel_e_cargo_genomes{tag}.csv")
    hab, tests = [], []
    for unit, d in (("CPR genomes", gt), ("LSR elements", el_t[el_t.set == "LSR"])):
        for h, x in d.groupby("habitat"):
            k, n = int(x.mercuric_reductase.sum()), len(x)
            lo, hi = wilson(k, n)
            hab.append(dict(unit=unit, habitat=h, with_merA=k, n=n, share=k / n, ci_lo=max(0.0, lo), ci_hi=hi, samples=x["sample"].nunique()))
        m = d.habitat == "mine"
        tab = [[int(d.mercuric_reductase[m].sum()), int((1 - d.mercuric_reductase[m]).sum())],
               [int(d.mercuric_reductase[~m].sum()), int((1 - d.mercuric_reductase[~m]).sum())]]
        tests.append(dict(test=f"{unit} with a mercuric reductase gene, mine against the other habitats", mine=f"{tab[0][0]} / {sum(tab[0])}",
                          other=f"{tab[1][0]} / {sum(tab[1])}", p_fisher_two_sided=stats.fisher_exact(tab)[1],
                          samples_mine=d[m]["sample"].nunique(), samples_other=d[~m]["sample"].nunique()))
    pd.DataFrame(hab).to_csv(f"{a.out}/fig3_panel_e_cargo_habitat{tag}.csv", index=False)
    pd.DataFrame(tests).to_csv(f"{a.out}/fig3_panel_e_cargo_tests{tag}.tsv", sep="\t", index=False)
    print(pd.DataFrame(hab).to_string(index=False)); print(pd.DataFrame(tests).to_string(index=False))
    mg = gt[gt.habitat == "mine"]
    print("mine genomes with merA:", int(mg.mercuric_reductase.sum()), "of", len(mg), "| of them with merA on an LSR element:",
          int(mg.merA_on_LSR_element.sum()), "| orders of the mine genomes with merA:", mg[mg.mercuric_reductase == 1].tax_order.value_counts().to_dict(),
          "| LSR elements per habitat:", el_t[el_t.set == "LSR"].habitat.value_counts().to_dict(),
          "| transposase-only elements per habitat:", el_t[el_t.set == "DDE_IS"].habitat.value_counts().to_dict())
    el_t.to_csv(f"{a.out}/fig3_panel_e_cargo_elements{tag}.csv", index=False)

def panel_b_trna_norm(a):
    """Panel b, the tRNA isotypes of the CPR LSR elements per tRNA gene (shuai 2026-11-19). An isotype with more genes
    offers more sites: the count of an isotype (fig3_panel_b_trna.csv) is divided by the mean number of tRNA genes of that
    isotype in a CPR genome. Genomes = the CPR genomes of the survey, one per strain cluster (--clusters =
    genome_clusters.csv of bench/indel_landscape_derep.py, ANI >= 99 % and aligned fraction >= 70 %, the dereplication
    of Figure 2). tRNA genes = tRNAscan-SE -B on the whole genome (--trna-dir, bench/cpr_all_lsr_set.py trna; the isotype
    names are those of the site calls); calls flagged pseudo and the types Undet / Sup are not counted.
    Writes fig3_panel_b_trna_genomes.csv (one row per CPR genome: its tRNA genes per isotype), fig3_panel_b_trna_norm.csv
    (one row per isotype) and fig3_panel_b_trna_norm_tests.tsv (the counts against an even use of every tRNA gene)."""
    cl = pd.read_csv(a.clusters, dtype=str)
    cl = cl[cl.host_group == "CPR"].reset_index(drop=True)
    rows = []
    for r in cl.itertuples():
        f = f"{a.trna_dir}/{r.genome_id}.trna.out"
        assert os.path.exists(f), f"no tRNAscan-SE output for {r.genome_id}"
        n = collections.Counter(); pseudo = other = 0
        for line in open(f).read().splitlines()[3:]:
            x = [v.strip() for v in line.split("\t")]
            if "pseudo" in x[9]:
                pseudo += 1
            elif x[4] in ("Undet", "Sup"):
                other += 1
            else:
                n[x[4]] += 1
        rows.append(dict(genome_id=r.genome_id, sample=r.sample, habitat=r.habitat, cluster=r.cluster,
                         is_representative=int(r.is_representative), tRNA_genes=sum(n.values()), pseudo_left_out=pseudo,
                         undet_sup_left_out=other, **{f"tRNA-{k}": v for k, v in n.items()}))
    g = pd.DataFrame(rows).fillna(0)
    isos = sorted(c[5:] for c in g.columns if c.startswith("tRNA-"))
    g[[f"tRNA-{k}" for k in isos]] = g[[f"tRNA-{k}" for k in isos]].astype(int)
    g = g[list(g.columns[:8]) + [f"tRNA-{k}" for k in isos]]
    g.to_csv(f"{a.out}/fig3_panel_b_trna_genomes.csv", index=False)
    rep = g[g.is_representative == 1]
    el = pd.read_csv(f"{a.out}/fig3_panel_b_trna.csv").set_index("isotype").elements
    named = el.drop("Undet", errors="ignore")
    assert set(named.index) <= set(isos), f"isotypes of the elements without a tRNA gene in the genomes: {set(named.index) - set(isos)}"
    t = pd.DataFrame(dict(isotype=isos))
    t["elements"] = t.isotype.map(named).fillna(0).astype(int)
    t["genomes"] = len(rep)
    t["genomes_with_gene"] = [int((rep[f"tRNA-{k}"] > 0).sum()) for k in isos]
    t["tRNA_genes"] = [int(rep[f"tRNA-{k}"].sum()) for k in isos]
    t["mean_tRNA_genes_per_genome"] = t.tRNA_genes / len(rep)
    t["elements_per_tRNA_gene"] = t.elements / t.mean_tRNA_genes_per_genome
    tot = t.mean_tRNA_genes_per_genome.sum()
    t["expected_elements_even_use"] = t.elements.sum() * t.mean_tRNA_genes_per_genome / tot
    t["mean_tRNA_genes_per_genome_all_genomes"] = [g[f"tRNA-{k}"].mean() for k in isos]      # without the dereplication
    t = t.sort_values(["elements_per_tRNA_gene", "elements"], ascending=False)
    t.to_csv(f"{a.out}/fig3_panel_b_trna_norm.csv", index=False)
    # the counts against an even use of every tRNA gene: chi-square statistic, P from multinomial draws (expected
    # counts below 5 for the rare isotypes)
    e = t.expected_elements_even_use.to_numpy()
    chi = float((((t.elements - e) ** 2) / e).sum())
    sim = RNG.multinomial(int(t.elements.sum()), e / e.sum(), size=200000)
    p = (1 + int(((((sim - e) ** 2) / e).sum(1) >= chi - 1e-9).sum())) / (len(sim) + 1)
    pd.DataFrame([dict(test="tRNA isotypes of the CPR LSR elements against an even use of every tRNA gene",
                       elements=int(t.elements.sum()), elements_without_isotype_left_out=int(el.get("Undet", 0)),
                       isotypes=len(t), genomes=len(rep), genomes_before_dereplication=len(g),
                       mean_tRNA_genes_per_genome=tot, elements_per_tRNA_gene_even_use=t.elements.sum() / tot,
                       chi_square=chi, draws=len(sim), p_multinomial=p)]).to_csv(
        f"{a.out}/fig3_panel_b_trna_norm_tests.tsv", sep="\t", index=False)
    print(f"b, per tRNA gene: {len(rep)} dereplicated CPR genomes of {len(g)}, {tot:.1f} tRNA genes per genome "
          f"({int(g.pseudo_left_out.sum())} pseudo and {int(g.undet_sup_left_out.sum())} Undet / Sup calls left out in all genomes); "
          f"{int(t.elements.sum())} elements with an isotype, even use = {t.elements.sum() / tot:.2f} per gene; chi-square {chi:.1f}, P = {p:.2g}")
    print(t.round(2).to_string(index=False))


def panel_e_inverted_repeat(a):
    """Panel e of the sections layout: is the inverted repeat of the CPR LSR elements (tree c) found outside CPR?
    Input = arch_elements.tsv of `bench/lsr_inverted_junction_noncpr.py --elements <out>/fig3_elements.csv`: the arm rule
    of the CPR scan on every non-redundant element of this figure (the 5,928 of fig3_elements.csv, one record each).
    An element counts when it has BOTH repeats and the two inner copies abut (|gap| <= 10 bp: element = s . U1 . rc(s) |
    rc(e) . U2 . e, the LSR unit and the cargo unit of tree c). An element whose two ends are each other's inverted repeat
    (the terminal inverted repeat of an IS) has both arms too, with a large negative gap, and does not count; neither does
    an element with one repeat only (both stay in the tables: one_repeat_only, both_repeats_not_abutting).
    Not counted either (shuai 2026-11-20: "用规则排除这种IS假阳性"): a record that ends inside one direct repeat
    (ends_in_one_direct_repeat of the scan: each arm is a direct copy of the flank beyond the other end of the record). It
    is a deletion between two direct copies of an IS with a third copy inverted between them; the two arms are the two
    parts of one IS copy cut by the breakpoint and the inverted copy gives both inner copies (R09595, R17037).
    Tests: CPR against the other bacteria, LSR elements (Fisher + the permutation of the host-group label over genomes
    of the other panels); LSR against the other elements within CPR and within the other bacteria (Fisher)."""
    d = pd.read_csv(f"{a.ir_scan}/arch_elements.tsv", sep="\t", low_memory=False)
    el = pd.read_csv(f"{a.out}/fig3_elements.csv", low_memory=False)
    assert set(d.record_uid + "|" + d.element) == set(el.record_uid + "|" + el.element), "the scan is not on the elements of this figure"
    d["set"] = d.set.map({"LSR": "LSR elements", "non-LSR": "other elements"})
    d["two_inverted_repeats"] = d.two_block.astype(int)                 # clean_both and not ends_in_one_direct_repeat
    d["abutting_repeats_of_one_direct_repeat"] = ((d.clean_both == 1) & (d.ends_in_one_direct_repeat == 1)).astype(int)
    d["one_repeat_only"] = d.call.isin(["s_only", "e_only"]).astype(int)
    d["both_repeats_not_abutting"] = ((d.call == "both") & (d.clean_both == 0)).astype(int)
    cols = ["element", "record_uid", "set", "element_class", "host_group", "tax_phylum", "tax_class", "tax_genus", "habitat", "genome_id", "type",
            "tRNA", "element_len", "two_inverted_repeats", "one_repeat_only", "both_repeats_not_abutting", "abutting_repeats_of_one_direct_repeat",
            "s_arm_in_right_flank", "e_arm_in_left_flank", "s_arm", "s_arm_len", "s_arm_pid",
            "e_arm", "e_arm_len", "e_arm_pid", "gap", "site", "unit1_size", "unit2_size", "recombinase_genes_in_element", "recombinase_units"]
    # ggKbase group of a CPR genome next to its GTDB class (shuai 2026-12-18, "全都换成ggkbase name": the paper's CPR lineage name; tax_class stays and is
    # the GTDB class, not a group under another name); empty for non-CPR rows; cpr_names.group raises KeyError for a CPR genome without a name
    d["ggkbase_broad_group"] = [cpr_names.group(g) if h == "CPR" else "" for g, h in zip(d.genome_id, d.host_group)]
    cols.insert(cols.index("tax_class") + 1, "ggkbase_broad_group")
    d[cols].rename(columns={"element_class": "mobility_gene", "s_arm": "start_arm", "s_arm_len": "start_arm_bp", "s_arm_pid": "start_arm_identity",
                            "e_arm": "end_arm", "e_arm_len": "end_arm_bp", "e_arm_pid": "end_arm_identity", "gap": "gap_between_inner_copies",
                            "site": "internal_site", "s_arm_in_right_flank": "start_arm_part_in_flank_after_the_record",
                            "e_arm_in_left_flank": "end_arm_part_in_flank_before_the_record"}).to_csv(f"{a.out}/fig3_panel_e_inverted_repeat_elements.csv", index=False)
    shuf = pd.read_csv(f"{a.ir_scan}/summary.tsv", sep="\t")
    shuf = shuf[shuf.set == "LSR shuffled"].set_index("host_group").clean_both.to_dict()
    rows = []
    for s in ("LSR elements", "other elements"):
        for g in GROUPS:
            x = d[(d.set == s) & (d.host_group == g)]
            if not len(x):
                continue
            k = int(x.two_inverted_repeats.sum())
            lo, hi = wilson(k, len(x))
            rows.append(dict(set=s, host_group=g, elements=len(x), genomes=x.genome_id.nunique(), two_inverted_repeats=k, share=k / len(x),
                             ci_lo=lo, ci_hi=hi, one_repeat_only=int(x.one_repeat_only.sum()),
                             both_repeats_not_abutting=int(x.both_repeats_not_abutting.sum()),
                             abutting_repeats_of_one_direct_repeat=int(x.abutting_repeats_of_one_direct_repeat.sum()),
                             two_inverted_repeats_in_shuffled_elements=shuf.get(g, "") if s == "LSR elements" else ""))
    S = pd.DataFrame(rows)
    S.to_csv(f"{a.out}/fig3_panel_e_inverted_repeat.csv", index=False)
    L = d[d.set == "LSR elements"]
    tests = [two_by_two("LSR elements with the two inverted repeats", L, L.two_inverted_repeats == 1)]
    for g in ("CPR", "bacteria (other)"):
        x = d[d.host_group == g]
        is_l, ok = x.set == "LSR elements", x.two_inverted_repeats == 1
        tab = [[int((ok & is_l).sum()), int((~ok & is_l).sum())], [int((ok & ~is_l).sum()), int((~ok & ~is_l).sum())]]
        odds, p = stats.fisher_exact(tab)
        tests.append(dict(test=f"{g}: LSR elements against the other elements, with the two inverted repeats",
                          LSR_elements=f"{tab[0][0]} / {sum(tab[0])}", other_elements=f"{tab[1][0]} / {sum(tab[1])}", odds_ratio=odds,
                          p_fisher_two_sided=p))
    pd.DataFrame(tests).to_csv(f"{a.out}/fig3_panel_e_inverted_repeat_tests.tsv", sep="\t", index=False)
    print(S.round(4).to_string(index=False))
    print(pd.DataFrame(tests).to_string(index=False))
    print("not counted, the record ends inside one direct repeat:")
    print(d[d.abutting_repeats_of_one_direct_repeat == 1][["element", "set", "element_class", "tax_phylum", "tax_genus", "element_len",
                                                           "s_arm_len", "e_arm_len"]].to_string(index=False))
    out = d[(d.two_inverted_repeats == 1) & (d.host_group != "CPR")]
    print("with the two inverted repeats outside CPR:")
    print(out[["element", "set", "element_class", "tax_phylum", "tax_genus", "habitat", "genome_id", "tRNA", "element_len"]].to_string(index=False))


def panel_c_tree_set(a):
    """Panel c against the elements of the figure (shuai 2026-11-20: "把树c也换成271的元件集"). The tree of
    bench/plot_lsr_ir_tree.py was built from the 274 representative CPR LSR records of the release; this step checks that
    every tip is one of the CPR LSR elements of this figure and is on the figure's record of it (fig3_elements.csv; the
    tables carry `element` next to `rec`; an AssertionError otherwise) and writes
    fig3_panel_c_ir_elements.csv, one row per CPR LSR element of the figure: its tip, or why it has none, the repeats
    drawn on the tree and the call of panel e. A tip needs a full-length LSR gene inside the element (the rule of
    bench/fig3_lsr_tree.py: pattern_common.classify_protein == LSR on a gene of class in_element); an element that the
    figure classes as LSR on fragments of the gene has no protein to place in the tree."""
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "cpr_elements"))
    from pattern_common import classify_protein
    el = pd.read_csv(f"{a.out}/fig3_elements.csv", low_memory=False)
    el = el[(el.host_group == "CPR") & (el.mobility_gene == "LSR")]
    tips = pd.read_csv(f"{a.ir_tree}/tips.csv", keep_default_na=False)
    rp = pd.read_csv(f"{a.ir_tree}/tip_repeats.csv", keep_default_na=False).set_index("element")
    stray = sorted(set(tips.element) - set(el.element))
    assert not stray, f"tips of the tree that are not CPR LSR elements of the figure: {stray}"
    with open(f"{a.sides}/records.tsv") as fh:            # the rows of the figure's record of every element
        recs = element_filter.record_rows(csv.DictReader(fh, delimiter="\t"), el.to_dict("records"))
    rec_of = {r["element"]: r["rec"] for r in recs}
    uid_of = {r["rec"]: r["record_uid"] for r in recs}
    off = sorted((e, x) for e, x in zip(tips.element, tips.rec) if x != rec_of[e])
    assert not off, f"tips that are not on the figure's record of the element: {off}"
    pf = collections.defaultdict(set)
    want = set(rec_of.values())
    for line in open(f"{a.sides}/mob.domtbl"):
        if line[0] != "#":
            f = line.split()
            if f[0].rsplit("_", 1)[0] in want:
                pf[f[0]].add(f[3])
    g = pd.read_csv(f"{a.sides}/context_genes.tsv", sep="\t")
    g = g[g.rec.isin(want) & g["class"].isin(["in_element", "flank_edge"])]
    sr = collections.defaultdict(list)                     # serine recombinase genes of the representative record
    for q in g.itertuples():
        d = pf.get(q.protein, set()) & {"Resolvase", "Recombinase", "Zn_ribbon_recom"}
        if d:
            sr[q.rec].append((q.protein, int(q.aa_len), getattr(q, "_7", None) or g.loc[q.Index, "class"],
                              classify_protein(sorted(pf[q.protein]), int(q.aa_len))[0], int(q.start), int(q.end), "+".join(sorted(d))))
    ir = pd.read_csv(f"{a.out}/fig3_panel_e_inverted_repeat_elements.csv", low_memory=False)
    ir = ir[(ir.set == "LSR elements") & (ir.host_group == "CPR")].set_index("element")
    tip = tips.set_index("element")
    rows = []
    for r in el.itertuples():
        rec = rec_of[r.element]
        x = sr.get(rec, [])
        why = ""
        if r.element not in tip.index:
            assert not any(k[2] == "in_element" and k[3] == "LSR" for k in x), (r.element, "a full-length LSR gene inside the element and no tip")
            why = ("full-length LSR gene at the element end, outside or mostly outside it; a fragment inside"
                   if any(k[3] == "LSR" for k in x) else "LSR gene split or truncated: fragments only")
        e = ir.loc[r.element]
        assert not e.abutting_repeats_of_one_direct_repeat, r.element     # a CPR LSR element of that kind would need its own call below
        rows.append(dict(element=r.element, rec=rec, record_uid=r.record_uid, genome_id=r.genome_id, habitat=r.habitat,
                         record_of_the_tree=uid_of[rec], same_record=int(uid_of[rec] == r.record_uid),
                         tip=tip.protein.get(r.element, ""), why_no_tip=why,
                         serine_recombinase_genes="; ".join(f"{k[0]}:{k[1]} aa:{k[3]}:{k[6]}:{k[4]}..{k[5]}:{k[2]}" for k in x),
                         tree_layout=rp.layout.get(r.element, ""), tree_lsr_repeat_bp=rp.lsr_repeat_bp.get(r.element, ""),
                         tree_cargo_repeat_bp=rp.cargo_repeat_bp.get(r.element, ""), tree_call_source=rp.source.get(r.element, ""),
                         panel_e_call=("both, abutting (counted)" if e.two_inverted_repeats else "both, not abutting"
                                       if e.both_repeats_not_abutting else "one repeat only" if e.one_repeat_only else "none")))
    out = pd.DataFrame(rows)
    out.to_csv(f"{a.out}/fig3_panel_c_ir_elements.csv", index=False)
    t = out[out.tip != ""]
    print(f"c: {len(tips)} tips, all among the {len(el)} CPR LSR elements of the figure; {len(out) - len(t)} elements without a tip:",
          out[out.tip == ""].why_no_tip.value_counts().to_dict(), "| their panel e calls:", out[out.tip == ""].panel_e_call.value_counts().to_dict())
    print("tree record is not the figure's record of the element:", int((out.same_record == 0).sum()), "elements,", int((t.same_record == 0).sum()), "of them tips")
    print(pd.crosstab(out.tree_layout.replace("", "(no tip)"), out.panel_e_call, margins=True).to_string())
    d = t[(t.tree_layout == "LSR unit and cargo unit") != t.panel_e_call.str.startswith("both, abutting")]
    print("tips where c (both rings) and e (counted) differ:")
    print(d[["element", "same_record", "tree_layout", "tree_call_source", "panel_e_call"]].to_string(index=False))


PFAM_LABEL = {"HTH_5": "ArsR-type regulator", "MerC": "MerC", "AhpC-TSA": "peroxiredoxin",
              "Pyr_redox_2": "pyridine nucleotide-disulfide oxidoreductase"}   # short labels of panel d (example element)
# the colour class of a cargo gene of panel d = a function class of the CPR gene maps (bench/cpr_gene_map_common.py CLASSES)
PFAM_CLASS = {"HTH_5": "regulation", "MerC": "metal / stress / metabolism (host-benefit cargo)",
              "AhpC-TSA": "metal / stress / metabolism (host-benefit cargo)", "Pyr_redox_2": "metal / stress / metabolism (host-benefit cargo)"}


def panel_d_example(a):
    """--only-example <element>: the source data of the real element of panel d (shuai 2026-11-25: "d图明显有问题，位置不精确，
    可以找一个真实的例子，放上去"). One CPR LSR element with the two inverted repeats, every feature at its measured position:
    fig3_panel_d_example_features.csv (one row per drawn feature), fig3_panel_d_example_meta.csv (one row) and
    fig3_panel_d_example_att.csv (the att sites at base resolution: empty site, element start, element end, internal site).
    Coordinates: 1-based closed, in ELEMENT coordinates (1 = first base of the element, 0 and below = the flank before it,
    > element_len = the flank after it), plus the genome coordinates. Only a DEL record is taken (the element lies in the
    assembled genome, so every coordinate is a genome coordinate; an INS would need the assembled insert).
    Read: context_meta.tsv / context_genes.tsv / records.tsv of --sides (genes), fig3_panel_e_inverted_repeat_elements.csv
    of --out (the repeat copies of the scan), the release table (record position, support, AF), --trna-dir (tRNAscan-SE of
    the genome), --example-pfam (Pfam domtblout of the element proteins), fig3_panel_e_cargo_elements.csv (KOfam merA).
    Measured here, not copied: the two copies of each repeat are compared base by base (reverse complement) on the
    genome sequence, and the table's LSR gene must be the gene of context_genes.tsv (same orientation)."""
    el, fl = a.only_example, a.example_flank
    ir = pd.read_csv(f"{a.out}/fig3_panel_e_inverted_repeat_elements.csv")
    ir = ir[ir.element == el]
    assert len(ir) == 1 and int(ir.two_inverted_repeats.iloc[0]) == 1, f"{el}: not one element with the two inverted repeats"
    ir = ir.iloc[0]
    assert ir.type == "DEL", f"{el}: the example must be a DEL record (element in the genome), this one is {ir.type}"
    # the figure's record of the element: its rec id is not the element id when the cluster seed is another record
    rr = pd.read_csv(f"{a.sides}/records.tsv", sep="\t", low_memory=False)
    rr = rr[rr.record_uid == ir.record_uid]
    assert len(rr) == 1 and rr.cluster.iloc[0] == el, f"{el}: {ir.record_uid} is not one record of this element in records.tsv"
    rec, att_core_len = rr.rec.iloc[0], int(rr.att_core_len.iloc[0])
    rel = pd.read_csv(f"{a.release}/complete_indels_ge500bp.tsv", sep="\t", low_memory=False)
    r = rel[rel.record_uid == ir.record_uid].iloc[0]
    g0, g1, n = int(r.start), int(r.end), int(r.end) - int(r.start) + 1          # the element in the genome, 1-based closed
    assert n == int(ir.element_len), "element length of the release and of the scan differ"
    seq = "".join(x.strip() for x in open(r.genome_fasta) if not x.startswith(">")).upper()
    comp = str.maketrans("ACGT", "TGCA")
    E = lambda s_, e_: seq[g0 - 1 + s_ - 1:g0 - 1 + e_]                          # noqa: E731  element coordinates, closed
    rows = []

    def add(feature, name, s_, e_, strand, label="", product="", source="", **kw):
        rows.append(dict(element=el, feature=feature, name=name, start=int(s_), end=int(e_), strand=strand,
                         genome_start=g0 - 1 + int(s_), genome_end=g0 - 1 + int(e_), label=label, product=product,
                         source=source, **kw))
    # ---- the repeats: outer copy | inner copy | identity of the scan; measured again on the genome
    units = {}
    for arm, col in (("start", "start_arm"), ("end", "end_arm")):
        o, i, pid = ir[col].split("|")
        (os_, oe), (is_, ie) = [tuple(int(v) for v in x.split("-")) for x in (o, i)]
        A, B = E(os_, oe), E(is_, ie).translate(comp)[::-1]
        assert len(A) == len(B), f"{el} {arm} arm: the two copies differ in length"
        mm = sum(x != y for x, y in zip(A, B))
        units[arm] = dict(outer=(os_, oe), inner=(is_, ie), bp=len(A), mismatches=mm, scan_identity=float(pid))
    site = units["start"]["inner"][1]                                             # last base of the first unit
    assert units["end"]["inner"][0] == site + 1, f"{el}: the inner copies do not abut"
    # the LSR gene of the scan and of the sides folder
    lsr = [(int(s_), int(e_), st) for s_, e_, st in re.findall(r"(-?\d+)-(-?\d+)\(([+-])\)", str(ir.recombinase_genes_in_element))]
    assert len(lsr) == 1, f"{el}: {len(lsr)} recombinase genes in the element, the example needs exactly one"
    cg = pd.read_csv(f"{a.sides}/context_genes.tsv", sep="\t")
    cg = cg[cg.rec == rec].rename(columns={"class": "where"})
    hit = cg[(cg.start == lsr[0][0]) & (cg.end == lsr[0][1]) & (cg.strand == lsr[0][2])]
    assert len(hit) == 1, f"{el}: the LSR gene of the scan is not a gene of context_genes.tsv (other orientation or record?)"
    lsr_unit = "end" if lsr[0][0] > site else "start"
    for arm in ("start", "end"):
        u = units[arm]
        pair = "LSR unit" if arm == lsr_unit else "cargo unit"
        inward = "+" if arm == "start" else "-"
        for which, (s_, e_), st in (("outer", u["outer"], inward), ("inner", u["inner"], "-" if inward == "+" else "+")):
            add("repeat copy", f"{pair} repeat, {which} copy", s_, e_, st, label=f"{u['bp']} bp", source="fig3_panel_e_inverted_repeat_elements.csv",
                repeat_bp=u["bp"], mismatches_measured=u["mismatches"], identity_measured=round(100 * (1 - u["mismatches"] / u["bp"]), 2),
                identity_scan=u["scan_identity"])
    add("unit", "cargo unit" if lsr_unit == "end" else "LSR unit", 1, site, ".", source="internal site of the scan")
    add("unit", "LSR unit" if lsr_unit == "end" else "cargo unit", site + 1, n, ".", source="internal site of the scan")
    # ---- genes: Pfam of the element proteins, merA by KOfam
    pf = collections.defaultdict(list)
    if a.example_pfam and os.path.exists(a.example_pfam):
        for ln in open(a.example_pfam):
            if ln.startswith("#"):
                continue
            x = ln.split()
            if x[0].startswith(rec + "_") and float(x[6]) < 1e-5:           # hmmsearch --domtblout: target = protein, query = Pfam
                pf[x[0]].append((float(x[6]), x[3]))
    ce = f"{a.out}/fig3_panel_e_cargo_elements.csv"
    mera = False
    if os.path.exists(ce):
        c = pd.read_csv(ce)
        c = c[c.record_uid == ir.record_uid]
        mera = bool(len(c) and int(c.mercuric_reductase.iloc[0]) == 1)
    for g in cg[(cg.end >= 1 - fl) & (cg.start <= n + fl)].itertuples():
        doms = [d for _, d in sorted(pf.get(g.protein, []))]
        fclass = ""
        if g.protein == hit.protein.iloc[0]:
            feat, lab, prod = "LSR gene", "LSR", "large serine recombinase"
        elif g.where == "in_element":
            feat = "cargo gene"
            fclass = next((PFAM_CLASS[d] for d in doms if d in PFAM_CLASS), "")
            lab = next((PFAM_LABEL[d] for d in doms if d in PFAM_LABEL), "")
            prod = lab
            if mera and "Pyr_redox_2" in doms and "Pyr_redox_dim" in doms:
                lab, prod = "mercuric reductase MerA", "mercuric reductase (KOfam K00520 on the element; Pfam Pyr_redox_2 + Pyr_redox_dim)"
        else:
            feat, lab, prod = "host gene", "", ""
        add(feat, g.protein, g.start, g.end, g.strand, label=lab, product=prod, source="context_genes.tsv", aa_len=int(g.aa_len),
            pfam=";".join(doms), function_class=fclass if feat == "cargo gene" else "")
    # ---- tRNA genes of the window (tRNAscan-SE of the genome)
    tf = f"{a.trna_dir}/{r.genome_id}.trna.out"
    for ln in open(tf).read().splitlines()[3:]:
        x = [v.strip() for v in ln.split("\t")]
        b, e_ = int(x[2]), int(x[3])
        lo, hi = min(b, e_), max(b, e_)
        if hi >= g0 - fl and lo <= g1 + fl:
            st = "+" if b < e_ else "-"
            end3 = hi if st == "+" else lo                                         # genome position of the tRNA 3' end
            add("tRNA", f"tRNA-{x[4]}({x[5]})", lo - g0 + 1, hi - g0 + 1, st, label=f"tRNA-{x[4]}({x[5]})", product=f"tRNAscan-SE score {x[8]}",
                source=os.path.basename(tf), bp_between_3prime_end_and_element=min(abs(end3 - g0), abs(end3 - g1)) - 1)
    # ---- the att core (shuai 2026-11-25: "插入位置不是在tRNA内部吗 ... back to back inverted repeat之间没有overlap吗"): the bases at
    # the element start that are repeated right after the element end (the record's boundary is left-normalised, so the
    # crossover lies anywhere in this core and the element can be shifted right by up to its length); its inverted copy
    # at the internal site is the end of the first unit's inner copy AND pairs with the copy after the element end, i.e.
    # the two inner repeat copies overlap by the core once the core after the element is counted.
    P = lambda pos: seq[g0 - 1 + pos - 1]                                         # noqa: E731
    core = 0
    while P(1 + core) == P(n + 1 + core):
        core += 1
    ext = 0                                                                       # second unit's inner copy extended over the site
    while P(site - ext).translate(comp) == P(n + 1 + ext):
        ext += 1
    attp = E(units["end"]["outer"][0], n) + E(1, units["start"]["outer"][1])       # junction of the excised circle: end + start
    internal = E(units["start"]["inner"][0], units["end"]["inner"][1])
    inv_attp = attp.translate(comp)[::-1] == internal
    if core:
        add("att core", "core at the element start", 1, core, "+", label=E(1, core), source="measured: direct repeat of the element start after the element end")
        add("att core", "core after the element end", n + 1, n + core, "+", label=E(n + 1, n + core), source="measured")
    if ext:
        add("att core", "inverted core at the internal site", site - ext + 1, site, "-", label=E(site - ext + 1, site),
            source="measured: reverse complement of the bases after the element end")
    # the repeat of the second unit WITH the core: its inner copy runs back over the inverted core at the internal site, its
    # outer copy on over the core after the element end; compared base by base like the others
    if ext:
        u2 = units["end"]
        ci, co = (site - ext + 1, u2["inner"][1]), (u2["outer"][0], n + ext)
        A, B = E(*co), E(*ci).translate(comp)[::-1]
        mm = sum(x != y for x, y in zip(A, B))
        assert len(A) == len(B)
        pair = "LSR unit" if lsr_unit == "end" else "cargo unit"
        for which, (s_, e_), st in (("inner", ci, "+"), ("outer", co, "-")):
            add("repeat copy with the core", f"{pair} repeat with the core, {which} copy", s_, e_, st, label=f"{len(A)} bp", source="measured",
                repeat_bp=len(A), mismatches_measured=mm, identity_measured=round(100 * (1 - mm / len(A)), 2))
    # ---- the att sites at base resolution, aligned on the core (shuai 2026-11-25: the panel "并不能显示完整的插入机制"):
    # empty site = host | core | tRNA; element start = host | core | element; element end = element | core | tRNA;
    # internal site read on the other strand = element end | core | element start, i.e. the two element ends joined at
    # the core (the junction of the excised circle). Each arm is ARM bases; the columns say what each arm is.
    trna = [x for x in rows if x["feature"] == "tRNA" and x["strand"] == "-" and n < x["start"] <= n + core + 1]
    assert lsr_unit == "end" and len(trna) == 1 and core and ext == core, \
        f"{el}: the att table needs the LSR unit and a reverse-strand tRNA at the element end, and one core shared at the internal site"
    ARM = 15
    rc_ = lambda x: x.translate(comp)[::-1]                                       # noqa: E731
    t0 = trna[0]["start"]                                                         # first tRNA base (its 3' end), element coordinates
    att = [("empty site", "without the element (empty site)", E(1 - ARM, 0), E(n + 1, n + core), E(n + core + 1, n + core + ARM), "host", "tRNA", "+", t0 - (n + 1)),
           ("element start", "element start", E(1 - ARM, 0), E(1, core), E(core + 1, core + ARM), "host", "element start", "+", -1),
           ("element end", "element end", E(n - ARM + 1, n), E(n + 1, n + core), E(n + core + 1, n + core + ARM), "element end", "tRNA", "+", t0 - (n + 1)),
           ("internal site", "internal site, other strand", rc_(E(site + 1, site + ARM)), rc_(E(site - core + 1, site)),
            rc_(E(site - core - ARM + 1, site - core)), "element end", "element start", "-", -1)]
    A_ = pd.DataFrame([dict(element=el, site=k_, label=lab, left_seq=l_, core_seq=c_, right_seq=r_, left_kind=lk, right_kind=rk, strand_shown=st,
                            trna_first_core_base=tc if tc >= 0 else "") for k_, lab, l_, c_, r_, lk, rk, st, tc in att]).set_index("site")
    same = (A_.loc["internal site", ["left_seq", "core_seq", "right_seq"]].tolist()
            == [A_.loc["element end", "left_seq"], A_.loc["element start", "core_seq"], A_.loc["element start", "right_seq"]])
    A_["equals_the_two_element_ends_joined_at_the_core"] = ["", "", "", int(same)]
    A_.reset_index().to_csv(f"{a.out}/fig3_panel_d_example_att.csv", index=False)
    # ---- reads of the genome's own sample at the site (primary alignments): with the deletion = the empty site; with the
    # element = across an element boundary by >= 100 bp on both sides, no deletion
    rd = dict(reads_empty_site="", reads_through_the_element="", reads_across_the_start_only="", reads_across_the_end_only="")
    bam = a.example_bam or f"{os.path.dirname(r.genome_fasta)}/{r.genome_id}.nc.bam"
    if os.path.exists(bam):
        import pysam
        rd = dict.fromkeys(rd, 0)
        for x in pysam.AlignmentFile(bam).fetch(r.contig, g0 - 200, g1 + 200):
            if x.is_secondary or x.is_supplementary:
                continue
            pos, dele = x.reference_start, False
            for op, ln in x.cigartuples:
                if op == 2 and ln >= 0.8 * n and abs(pos + 1 - g0) <= 50:
                    dele = True
                if op in (0, 2, 3, 7, 8):
                    pos += ln
            lft = x.reference_start < g0 - 100 and x.reference_end > g0 + 100
            rgt = x.reference_start < g1 - 100 and x.reference_end > g1 + 100
            key = "reads_empty_site" if dele else "reads_through_the_element" if lft and rgt else "reads_across_the_start_only" if lft else \
                "reads_across_the_end_only" if rgt else None
            if key:
                rd[key] += 1
    F_ = pd.DataFrame(rows)
    F_.to_csv(f"{a.out}/fig3_panel_d_example_features.csv", index=False)
    lsr_s, lsr_e, lsr_st = lsr[0]
    lu = units[lsr_unit]
    meta = dict(element=el, record_uid=ir.record_uid, genome_id=r.genome_id, contig=r.contig, sample=r["sample"], habitat=ir.habitat,
                tax_class=r.tax_class, ggkbase_broad_group=cpr_names.group(r.genome_id) if ir.host_group == "CPR" else "",   # 2026-12-18, see panel e table
                tax_order=r.tax_order, tax_family=r.tax_family, tax_genus=r.tax_genus, record_type=r.type,
                genome_start=g0, genome_end=g1, element_len=n, flank_drawn=fl, internal_site_after=site,
                cargo_unit_bp=site if lsr_unit == "end" else n - site, lsr_unit_bp=n - site if lsr_unit == "end" else site,
                cargo_repeat_bp=units["start" if lsr_unit == "end" else "end"]["bp"], lsr_repeat_bp=lu["bp"],
                cargo_repeat_mismatches=units["start" if lsr_unit == "end" else "end"]["mismatches"], lsr_repeat_mismatches=lu["mismatches"],
                gap_between_inner_copies=0, lsr_start=lsr_s, lsr_end=lsr_e, lsr_strand=lsr_st,
                lsr_start_after_inner_copy_bp=(lsr_s - lu["inner"][1] - 1) if lsr_unit == "end" else (lu["inner"][0] - lsr_e - 1),
                lsr_bp_beyond_element=(lsr_e - n) if lsr_unit == "end" else (1 - lsr_s),
                tRNA=ir.tRNA, att_core_len=att_core_len,
                att_core_measured_bp=core, inner_copies_overlap_with_core_bp=ext, internal_site_is_inverted_circle_junction=int(inv_attp),
                inverted_circle_junction_bp=len(internal),
                # the same event with the boundaries at the RIGHTMOST of the equivalent placements (the convention of
                # bench/plot_lsr_hairpin_model.py, shuai 2026-11-19): the core next to the first unit stays with the host,
                # the element ends with the core that completes the tRNA
                rightmost_start=core + 1, rightmost_end=n + core, trna_bases_inside_the_element_rightmost=n + core - t0 + 1,
                **rd, bam=bam if os.path.exists(bam) else "", reads_without_the_element=int(r.support), af_of_the_deletion=float(r.af), filter=r["filter"])
    pd.DataFrame([meta]).to_csv(f"{a.out}/fig3_panel_d_example_meta.csv", index=False)
    print(pd.Series(meta).to_string())
    print(F_[["feature", "name", "start", "end", "strand", "label"]].to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=f"{F}/bench/figures/fig3_cpr_indels")
    ap.add_argument("--sides", default=f"{F}/release/indel_mobility_gene_2026-11-13_sides")
    ap.add_argument("--fig2", default=f"{F}/bench/figures/indel_landscape")
    ap.add_argument("--tree", default=f"{F}/release/fig3_lsr_tree_2026-11-13")
    ap.add_argument("--enrich", default=f"{F}/release/cpr_enrichment_2026-11-13")
    ap.add_argument("--synteny", default=f"{F}/bench/figures/cpr_trna_glu_synteny")
    ap.add_argument("--events-only", default="")
    ap.add_argument("--min-genes", type=int, default=0, help="keep elements with >= N genes (bench/element_filter.py); not applied to --events-only")
    ap.add_argument("--release", default=f"{F}/release/complete_indels_2026-11-11")
    ap.add_argument("--only-cargo", action="store_true", help="write only fig3_panel_e_cargo*.csv")
    ap.add_argument("--cargo-unit", default="content", choices=["content", "cluster"],
                    help="element of panel_cargo: family-content units of the test (default) or the non-redundant elements (representative sides of --cargo-reps)")
    ap.add_argument("--cargo-run", default="go_all", help="run folder of the enrichment test under --enrich (go_all_cluster358 for --cargo-unit cluster)")
    ap.add_argument("--cargo-tag", default="", help="appended to the names of the fig3_panel_e_cargo*.csv / fig3_panel_e_volcano.csv written (e.g. _358)")
    ap.add_argument("--cargo-reps", default="", help="fig3_elements.csv for --cargo-unit cluster (default: <out>/fig3_elements.csv)")
    ap.add_argument("--only-d", action="store_true", help="write only fig3_panel_d_modules.csv (needs no site table)")
    ap.add_argument("--only-trna-norm", action="store_true", help="write only fig3_panel_b_trna_norm*.csv / _genomes.csv (reads fig3_panel_b_trna.csv of --out)")
    ap.add_argument("--trna-dir", default=f"{F}/cpr_all_lsr/2026-11-16/trna", help="tRNAscan-SE -B outputs of the CPR genomes, <genome_id>.trna.out")
    ap.add_argument("--clusters", default=f"{F}/bench/figures/indel_landscape_2026-11-16/genome_clusters.csv",
                    help="strain clusters of the survey genomes (bench/indel_landscape_derep.py cluster)")
    ap.add_argument("--only-inverted-repeat", action="store_true",
                    help="write only fig3_panel_e_inverted_repeat*.csv / _tests.tsv (reads fig3_elements.csv of --out and --ir-scan)")
    ap.add_argument("--ir-scan", default=f"{F}/lsr_rna_scar/2026-11-20_fig3_elements",
                    help="output folder of bench/lsr_inverted_junction_noncpr.py --elements <out>/fig3_elements.csv")
    ap.add_argument("--only-tree-set", action="store_true",
                    help="check the tips of panel c against the CPR LSR elements of the figure, write fig3_panel_c_ir_elements.csv "
                         "(reads fig3_elements.csv and fig3_panel_e_inverted_repeat_elements.csv of --out, --ir-tree, --sides)")
    ap.add_argument("--ir-tree", default=f"{F}/bench/figures/lsr_ir_tree_2026-11-19/source_data", help="source data of bench/plot_lsr_ir_tree.py")
    ap.add_argument("--only-example", default="", help="element id (e.g. R01379): write fig3_panel_d_example_{features,meta}.csv, the real "
                                                       "element of panel d of --layout merged (reads --out, --sides, --release, --trna-dir)")
    ap.add_argument("--example-flank", type=int, default=1200, help="bp of host flank on each side of the example element")
    ap.add_argument("--example-bam", default="", help="reads of the genome's own sample (default: <genome folder>/<genome_id>.nc.bam)")
    ap.add_argument("--example-pfam", default=f"{F}/lsr_rna_scar/2026-11-24/inverted_junction/element_pfam.domtbl",
                    help="Pfam domtblout of the element proteins (bench/lsr_inverted_junction.py pfam)")
    a = ap.parse_args()
    if a.min_genes > 0 and a.only_cargo and a.cargo_unit == "content":
        ap.error("--min-genes does not act on the content-unit cargo table; use --cargo-unit cluster")
    if a.only_example:
        return panel_d_example(a)
    if a.only_trna_norm:
        return panel_b_trna_norm(a)
    if a.only_tree_set:
        return panel_c_tree_set(a)
    if a.only_inverted_repeat:
        return panel_e_inverted_repeat(a)
    if a.only_cargo:
        panel_cargo(a, run=a.cargo_run, unit=a.cargo_unit, tag=a.cargo_tag)
        return
    if a.only_d:
        os.makedirs(a.out, exist_ok=True)
        return panel_d(a)
    ev = pd.read_csv(f"{a.fig2}/panel_b_events.csv", low_memory=False, dtype={"sample": str})
    ev = ev[ev.set == "survey"]
    if a.events_only:
        c = ev[ev.host_group == "CPR"]
        c[["record_uid", "side", "mobility_gene", "type", "event_bp", "genome_id", "sample", "habitat", "element",
           "filter", "af"]].to_csv(a.events_only, index=False)
        print(f"{len(c):,} CPR events of {c.genome_id.nunique()} genomes -> {a.events_only}")
        return
    os.makedirs(a.out, exist_ok=True)
    ev = element_filter.representatives(ev, a.min_genes)

    # ---- a, b: one row per non-redundant element
    rec = pd.read_csv(f"{a.sides}/records.tsv", sep="\t", low_memory=False, dtype={"promge_subfamilies_in": str})
    keep = ["record_uid", "side", "tax_phylum", "class_in_element", "promge_subfamilies_in", "cellular_tyrosine_only",
            "tRNA", "tRNA_junction_class", "junction_offset_from_tRNA_3prime_end", "gene_covering_junction",
            "att_core_len", "carrier"]
    n0 = len(ev)
    ev = ev.merge(rec[keep], on=["record_uid", "side"], how="left")
    assert len(ev) == n0 and ev.class_in_element.notna().all(), "events without a row in records.tsv"
    assert (ev.class_in_element == ev.mobility_gene).all(), "the classes of records.tsv and of Figure 2 differ"
    el = ev[ev.element_rep == 1].copy()
    el["at_trna"] = (el.tRNA_junction_class == "3prime_end_of_tRNA").astype(int)
    el["cellular_tyrosine_only"] = el.cellular_tyrosine_only.fillna(0).astype(int)
    el.to_csv(f"{a.out}/fig3_elements.csv", index=False)
    # every element with a recombinase, as in Figure 2 and in the text (shuai 2026-12-28, "都保留"); until then a tyrosine
    # recombinase element whose only subfamily is cellular (Xer, Cyan) was left out of a, b and the tests
    use = el[el.mobility_gene.isin(REC)]
    cellular = use[use.cellular_tyrosine_only == 1].groupby("host_group").size()
    pa = use.groupby(["host_group", "mobility_gene"]).size().unstack(fill_value=0).reindex(index=GROUPS, columns=REC, fill_value=0)
    pa["elements"] = pa.sum(1)
    pa["genomes"] = use.groupby("host_group").genome_id.nunique().reindex(GROUPS, fill_value=0)
    pa["cellular_tyrosine_only"] = cellular.reindex(GROUPS, fill_value=0)      # of `elements`: counted, not left out
    pa.reset_index().to_csv(f"{a.out}/fig3_panel_a.csv", index=False)
    pb = []
    for g in GROUPS:
        for c in ("LSR", "tyrosine_recombinase"):
            x = use[(use.host_group == g) & (use.mobility_gene == c)]
            lo, hi = wilson(int(x.at_trna.sum()), len(x))
            pb.append(dict(host_group=g, mobility_gene=c, elements=len(x), at_trna_3prime_end=int(x.at_trna.sum()),
                           share=x.at_trna.mean() if len(x) else np.nan, ci_lo=lo, ci_hi=hi, genomes=x.genome_id.nunique()))
    pb = pd.DataFrame(pb)
    pb.to_csv(f"{a.out}/fig3_panel_b.csv", index=False)
    x = use[(use.host_group == "CPR") & (use.mobility_gene == "LSR")]
    iso = x[x.at_trna == 1].tRNA.str.extract(r"tRNA-(\w+)")[0].value_counts().rename_axis("isotype").reset_index(name="elements")
    iso.to_csv(f"{a.out}/fig3_panel_b_trna.csv", index=False)
    x[x.at_trna == 1].tRNA.value_counts().rename_axis("tRNA").reset_index(name="elements").to_csv(
        f"{a.out}/fig3_panel_b_trna_anticodon.csv", index=False)
    lt = use[use.mobility_gene.isin(["LSR", "tyrosine_recombinase"])]
    ls = use[use.mobility_gene == "LSR"]
    T = pd.DataFrame([two_by_two("LSR among the LSR + tyrosine recombinase elements", lt, lt.mobility_gene == "LSR"),
                      two_by_two("LSR elements at a tRNA 3' end", ls, ls.at_trna == 1),
                      two_by_two("LSR + tyrosine recombinase elements at a tRNA 3' end", lt, lt.at_trna == 1)])
    T.to_csv(f"{a.out}/fig3_tests.tsv", sep="\t", index=False)
    print("a:", pa.to_string()); print("b:", pb.round(3).to_string(index=False))
    print("CPR LSR elements at a tRNA 3' end, isotypes:", dict(zip(iso.isotype, iso.elements)))
    if os.path.exists(a.clusters) and os.path.isdir(a.trna_dir):
        panel_b_trna_norm(a)
    print("CPR LSR elements, other junction classes:", x[x.at_trna == 0].tRNA_junction_class.value_counts().to_dict())
    print(T[["test", "CPR", "other_bacteria", "odds_ratio", "p_fisher_two_sided", "p_genome_permutation"]].to_string(index=False))

    # ---- c: the tree
    if os.path.exists(f"{a.tree}/lsr_tree.rooted.nwk"):
        for f in ("lsr_tree.rooted.nwk", "lsr_tree_tips.csv", "lsr_events.tsv"):
            shutil.copy(f"{a.tree}/{f}", f"{a.out}/fig3_{f}")

    panel_d(a)
    if os.path.exists(f"{a.enrich}/go_all/enrichment_LSR_go_bp.tsv") and not a.min_genes:      # content units: not filtered
        panel_cargo(a)

    # ---- e: KEGG BRITE enrichment
    # shuai 2026-11-13: "暂时把 panel d 换成 COG 的结果": the run with eggNOG-mapper + InterProScan (sub-folder
    # go_emapper_interpro: the same KEGG rows, plus COG categories and GO) is read when it is there
    en = f"{a.enrich}/go_emapper_interpro" if os.path.exists(f"{a.enrich}/go_emapper_interpro/enrichment_all.tsv") else a.enrich
    if os.path.exists(f"{en}/enrichment_all.tsv") and not a.min_genes:                          # content units: not filtered
        e = pd.read_csv(f"{en}/enrichment_all.tsv", sep="\t")
        e[e.ontology.isin(["kegg_brite", "kegg_pathway", "kegg_category", "cog", "go_bp", "go_mf", "go_cc"])].to_csv(
            f"{a.out}/fig3_panel_e_enrichment.csv", index=False)
        shutil.copy(f"{en}/summary.tsv", f"{a.out}/fig3_panel_e_summary.tsv")
    print("source data:", a.out)


if __name__ == "__main__":
    main()
