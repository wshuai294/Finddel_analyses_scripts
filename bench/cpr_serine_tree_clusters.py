"""What separates the CPR clusters of the serine recombinase tree (every proMGE 50 % cluster as reference)?
shuai 2026-11-10: "CPR 的 recombinase 大致分为两个 cluster。这两个 cluster 有什么 pattern 吗？比如插入位点不同？source 物种
不同？来自的 habitat 不同？" (+ the curated Saccharibacteria InDels as habitat jack_rice).

Clusters come from the topology of the rooted tree, not from the leaf order of the drawing:
  * the CPR-bearing part of the tree is walked from the root along the child holding most CPR tips (the main path);
    CPR tips that leave this path in a side clade holding < SPLIT of the node's CPR tips are `outlier` (before the
    first split, never subdivided) or stay with their parent cluster (after it);
  * a node whose two largest CPR-bearing children both hold >= SPLIT of its CPR tips is a split: the children are
    named A / B, then A1 / A2 ..., down to DEPTH levels. SPLIT only names clades; it decides nothing about an element.
Every cluster is listed with the local support of its stem, its CPR / reference tip counts and what its references are.

Metadata per CPR tip (joined through the catalogue cpr_elements/2026-11-09, element_id = CPRE id):
  site      pattern/integration_sites.tsv of the tip's element: the tRNA when the junction is in / at a tRNA, else the
            gene crossed (Pfam), else intergenic
  host      GTDB class / order / family / genus of the host genome (batch) or the curated genome (Saccharibacteria)
  habitat   mine (CoronaMine: susan, susan2), soil (soil_*), jack_rice (RES rice rhizosphere, curated Saccharibacteria)
  others    element length, LSR length, domains, proMGE subfamily, RDF (SF002), LOOT, element class
Tests: tips sharing a recombinase at 90 % identity (clu90) are ONE unit (the same element seen in susan and susan2, or
in several Saccharibacteria genomes); per attribute a cluster x value table on units and a permutation test of its
chi-square statistic (labels of the units shuffled). The test asks whether the attribute is distributed evenly over
the clusters; relatives share traits, so a small p says "the trait follows the recombinase lineage", nothing more.

usage: python bench/cpr_serine_tree_clusters.py <rooted.nwk> <source_data.csv[.gz]> <tree work dir> <out dir>
       (env sv_bench: pandas, numpy)
"""
import collections, csv, os, re, sys
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_indel_recombinase_tree import parse_newick, to_newick   # noqa: E402

sys.setrecursionlimit(100000)
CAT = "/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09"
SPLIT, DEPTH, NPERM = 0.10, 3, 10000


def annotate(n, cpr):
    if not n["children"]:
        n["tips"] = [n["name"]]; n["c"] = int(n["name"] in cpr)
    else:
        n["tips"] = []
        for c in n["children"]:
            annotate(c, cpr); n["tips"] += c["tips"]
        n["c"] = sum(c["c"] for c in n["children"])
    return n


def name_clusters(root, cpr):
    """tip -> cluster label, clusters = [(label, node)], hierarchy lines"""
    lab, clusters, lines = {}, [], []

    def walk(n, label, depth, dist, main=True):
        kids = sorted((c for c in n["children"] if c["c"]), key=lambda c: -c["c"])
        if not n["children"]:
            lab[n["name"]] = label or "outlier"; return
        if len(kids) >= 2:
            lines.append("  " * depth + f"node CPR {n['c']} / {len(n['tips'])} tips, support {n['name'] or 'NA'}, "
                         f"depth {dist:.2f}, label {label or '-'}: children "
                         + " ; ".join(f"{c['c']}/{len(c['tips'])}" for c in kids))
        if len(kids) >= 2 and kids[1]["c"] >= SPLIT * n["c"] and len(label) < DEPTH \
                and main:
            big = [c for c in kids if c["c"] >= SPLIT * n["c"]]
            for i, c in enumerate(big):
                sub = (label + str(i + 1)) if label else "AB"[i] if len(big) <= 2 else chr(65 + i)
                clusters.append((sub, c, n["name"]))
                walk(c, sub, depth + 1, dist + c["len"], True)
            for c in kids[len(big):]:
                walk(c, label, depth + 1, dist + c["len"], False)
        else:
            for i, c in enumerate(kids):
                walk(c, label, depth + (len(kids) >= 2), dist + c["len"], main and i == 0)
    walk(root, "", 0, 0.0)
    return lab, clusters, lines


def prune(n, keep):
    """the tree restricted to the tips `keep` (unary nodes merged, branch lengths summed)"""
    if not n["children"]:
        return dict(n, children=[]) if n["name"] in keep else None
    kids = [k for k in (prune(c, keep) for c in n["children"]) if k]
    if not kids:
        return None
    if len(kids) == 1:
        kids[0]["len"] += n["len"]; return kids[0]
    return {"children": kids, "name": n["name"], "len": n["len"]}


def nearest_reference(root, tip, isref):
    """the reference tip closest to `tip` inside the smallest clade around `tip` that holds a reference"""
    path = []

    def find(n):
        if n["name"] == tip and not n["children"]:
            return True
        for c in n["children"]:
            if find(c):
                path.append(n); return True
        return False
    find(root)

    def down(n, d):
        if not n["children"]:
            return [(d, n["name"])] if isref(n["name"]) else []
        return [x for c in n["children"] for x in down(c, d + c["len"])]
    for anc in path:   # the parent first
        hits = down(anc, 0.0)
        if hits:
            return min(hits)[1]
    return None


def site_of(r):
    """(site type, site) of an element from its integration_sites row"""
    if r is None:
        return "", ""
    cls = r["tRNA_junction_class"]
    if r["tRNA"] and cls != "no_tRNA_within_100bp":
        return ("tRNA 3' end" if cls == "3prime_end_of_tRNA" else "tRNA other"), r["tRNA"]
    g = r["gene_at_junction"]
    if g.startswith("inside_gene"):
        pf = g.rstrip(")").split(",")[-1]
        return "inside gene", "gene:" + pf
    return "intergenic", "intergenic"


def rank(lineage, k):
    m = re.search(rf"{k}__([^;]*)", lineage or "")
    return m.group(1) if m and m.group(1) else ""


def perm_test(units, col, grp):
    """chi-square statistic of the grp x col table of the units, p by permuting grp (NPERM)"""
    d = units[(units[col] != "") & (units[grp] != "")]
    if d[col].nunique() < 2 or d[grp].nunique() < 2:
        return len(d), float("nan"), float("nan")

    gi, vi = pd.factorize(d[grp])[0], pd.factorize(d[col])[0]
    ng, nv = gi.max() + 1, vi.max() + 1
    e = np.outer(np.bincount(gi, minlength=ng), np.bincount(vi, minlength=nv)) / len(d)

    def chi(g):
        t = np.bincount(g * nv + vi, minlength=ng * nv).reshape(ng, nv)
        return ((t - e) ** 2 / e).sum()
    obs = chi(gi); rng = np.random.default_rng(1)
    hit = sum(chi(rng.permutation(gi)) >= obs - 1e-9 for _ in range(NPERM))
    return len(d), obs, (hit + 1) / (NPERM + 1)


def main(nwk, sd_path, W, out):
    os.makedirs(out, exist_ok=True)
    sd = pd.read_csv(sd_path, dtype=str).fillna("")
    sd["tip_order"] = sd.tip_order.astype(float).astype(int)
    cpr = set(sd[sd.source == "CPR"].tag)
    root = annotate(parse_newick(open(nwk).read()), cpr)
    lab, clusters, lines = name_clusters(root, cpr)
    open(f"{out}/cpr_tips_pruned.nwk", "w").write(to_newick(prune(root, cpr)) + ";\n")
    open(f"{out}/clade_hierarchy.txt", "w").write("\n".join(lines) + "\n")
    info = sd.set_index("tag")
    # the CPR tips with their proMGE references: every reference inside the four level-2 clades (the references the
    # CPR tips are interleaved with) and, for each outlier, the nearest reference of its smallest reference-holding clade
    isref = lambda t: info.at[t, "is_reference"] == "1"   # noqa: E731
    rrow = {}
    for label, node, _ in clusters:
        if len(label) == 2:
            for t in node["tips"]:
                if isref(t):
                    rrow[t] = label
    for t in sorted(cpr):
        if lab[t] == "outlier":
            r = nearest_reference(root, t, isref)
            if r:
                rrow.setdefault(r, "nearest to outlier")
    open(f"{out}/cpr_tips_with_refs.nwk", "w").write(to_newick(prune(root, cpr | set(rrow))) + ";\n")
    pd.DataFrame([dict(tag=t, clade=c, name=info.at[t, "label_name"], mge_type=info.at[t, "element_type"],
                       phylum=rank(info.at[t, "host_lineage"], "p"), host_class=rank(info.at[t, "host_lineage"], "c"),
                       promge_subfamily=info.at[t, "promge_subfamily"], promge_id=info.at[t, "promge_id"],
                       promge_cluster=info.at[t, "promge_cluster"], promge_cell_size=info.at[t, "promge_cell_size"])
                  for t, c in rrow.items()]).to_csv(f"{out}/cpr_serine_two_clusters_refs_source_data.csv", index=False)
    print(len(rrow), "proMGE references kept beside the CPR tips:", dict(collections.Counter(rrow.values())))
    # ---- clusters: support, composition, references inside
    crow = []
    for label, node, sup in clusters:
        refs = [t for t in node["tips"] if info.at[t, "is_reference"] == "1"]
        ours = [t for t in node["tips"] if info.at[t, "is_reference"] != "1"]
        rt = collections.Counter(info.at[t, "element_type"] or "unknown" for t in refs)
        rp = collections.Counter(rank(info.at[t, "host_lineage"], "p") or "unknown" for t in refs)
        rs = collections.Counter(info.at[t, "promge_subfamily"] or "none" for t in refs)
        crow.append(dict(cluster=label, stem_support=node["name"], parent_support=sup, tips=len(node["tips"]),
                         cpr_tips=node["c"], other_own_tips=len(ours) - node["c"], reference_tips=len(refs),
                         reference_mge_types="; ".join(f"{k} {v}" for k, v in rt.most_common(6)),
                         reference_phyla="; ".join(f"{k} {v}" for k, v in rp.most_common(6)),
                         reference_subfamilies="; ".join(f"{k} {v}" for k, v in rs.most_common(4))))
    pd.DataFrame(crow).to_csv(f"{out}/clusters.tsv", sep="\t", index=False)
    # ---- metadata per CPR tip
    er = pd.read_csv(f"{W}/element_recombinases.tsv", sep="\t", dtype=str).fillna("").set_index("tag")
    cat = collections.defaultdict(dict)
    for r in csv.DictReader(open(f"{CAT}/catalogue.tsv"), delimiter="\t"):
        cat[(r["source"], r["genome_id"], r["sample"], r["id"])] = r
    batch = {(k[1], k[3]): v for k, v in cat.items() if k[0] == "batch"}
    extra = {}
    xf = f"{W}/extra_elements.tsv"
    if os.path.exists(xf):
        extra = {r["element"]: r for r in csv.DictReader(open(xf), delimiter="\t")}
    sites = {r["element_id"]: r for r in csv.DictReader(open(f"{CAT}/pattern/integration_sites.tsv"), delimiter="\t")}
    arch = collections.defaultdict(list)
    for r in csv.DictReader(open(f"{CAT}/pattern/lsr_architecture.tsv"), delimiter="\t"):
        arch[r["element_id"]].append(r)
    eln = {r["element_id"]: r for r in csv.DictReader(open(f"{CAT}/elements.tsv"), delimiter="\t")}
    rows = []
    for tag in sorted(cpr, key=lambda t: info.at[t, "tip_order"]):
        t, e = info.loc[tag], er.loc[tag]
        el, genome, rec = tag.split("|")
        if el in extra:
            x = extra[el]; c = cat.get(tuple(x["catalogue_record"].split("|")[:4]))
            host = dict(host_class="Saccharimonadia", host_order="", host_family="", host_genus="", host=genome)
        else:
            c = batch.get((genome, rec)); lin = t.host_lineage
            host = dict(host_class=rank(lin, "c"), host_order=rank(lin, "o"), host_family=rank(lin, "f"),
                        host_genus=rank(lin, "g"), host=rank(lin, "g") or "f:" + rank(lin, "f"))
        eid = c["element_id"] if c else ""
        st, site = site_of(sites.get(eid))
        a = arch.get(eid, [])
        rows.append(dict(tag=tag, tip_order=t.tip_order, cluster=lab[tag], level1=lab[tag][:1] if lab[tag] != "outlier"
                         else "outlier", level2=lab[tag][:2] if lab[tag] != "outlier" else "outlier",
                         habitat=t.get("habitat", ""), sample=e["sample"], genome=genome, record=rec, **host,
                         element_id=eid, site_type=st, site=site,
                         curated_site=(c or {}).get("integration_site", ""), element_bp=t.element_bp,
                         record_type=t.record_type, af=t.af, lsr_aa=t.gene_aa, lsr_domains=t.gene_domains,
                         promge_subfamily=t.promge_subfamily, element_type=t.element_type, clu50=e.get("clu50", ""),
                         clu90=e.get("clu90", ""), lsr_dist_to_edge=e.get("dist_to_edge", ""),
                         rdf_sf002=int(any(x["SF002"] for x in a)) if a else "",
                         loot=int(any(x["LOOT"] for x in a)) if a else "",
                         t4ss=(c or {}).get("n_t4ss", ""), relaxase=(c or {}).get("n_relaxase", ""),
                         element_n_samples=eln.get(eid, {}).get("n_samples", ""),
                         element_n_genomes=eln.get(eid, {}).get("n_genomes", ""),
                         catalogue_join="ok" if c else "no catalogue record"))
    md = pd.DataFrame(rows); md.to_csv(f"{out}/cluster_metadata.tsv", sep="\t", index=False)
    md.to_csv(f"{out}/cpr_serine_two_clusters_source_data.csv", index=False)
    print(len(md), "CPR tips;", dict(md.cluster.value_counts().sort_index()))
    print("join failures:", dict(md.catalogue_join.value_counts()), "| no site:", int((md.site_type == "").sum()))
    # ---- units and tests
    md["site_class"] = md.site.where(md.site_type.str.startswith("tRNA"), md.site_type)
    md["lsr_len_class"] = pd.cut(md.lsr_aa.astype(float), [0, 350, 450, 550, 650, 5000],
                                 labels=["<350", "350-450", "450-550", "550-650", ">650"]).astype(str)
    md["el_len_class"] = pd.cut(md.element_bp.astype(float), [0, 10000, 20000, 50000, 1e9],
                                labels=["5-10 kb", "10-20 kb", "20-50 kb", ">50 kb"]).astype(str)
    for k in ("rdf_sf002", "loot"):
        md[k] = md[k].astype(str)
    attrs = ["habitat", "host_class", "host_order", "host", "site_type", "site_class", "lsr_len_class",
             "el_len_class", "promge_subfamily", "element_type", "rdf_sf002", "loot"]

    def mode(s):
        s = [x for x in s if x != ""]
        return collections.Counter(s).most_common(1)[0][0] if s else ""
    units = md.groupby("clu90").agg({k: mode for k in attrs + ["cluster", "level1", "level2"]}).reset_index()
    units.to_csv(f"{out}/units.tsv", sep="\t", index=False)
    tests, tabs = [], []
    for lvl in ("level1", "level2", "cluster"):
        u = units[units[lvl] != "outlier"]
        for a in attrs:
            n, chi, p = perm_test(u, a, lvl)
            tests.append(dict(level=lvl, attribute=a, units=n, chi2=round(chi, 2), p_perm=p))
            t = pd.crosstab(u[a].replace("", "(none)"), u[lvl]); tt = pd.crosstab(md[a].replace("", "(none)"), md[lvl])
            for v in tt.index:
                for g in tt.columns:
                    tabs.append(dict(level=lvl, attribute=a, value=v, cluster=g, tips=int(tt.at[v, g]),
                                     units=int(t.at[v, g]) if v in t.index and g in t.columns else 0))
    pd.DataFrame(tests).to_csv(f"{out}/tests.tsv", sep="\t", index=False)
    pd.DataFrame(tabs).to_csv(f"{out}/counts.tsv", sep="\t", index=False)
    print(len(units), "units (clu90)"); print(pd.DataFrame(tests).to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:5])
