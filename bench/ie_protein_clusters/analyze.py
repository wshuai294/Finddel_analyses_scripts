"""Step 2 of the protein-cluster annotation of the 54 CPR integrative elements: element groups, protein families,
prevalence over NON-REDUNDANT elements, conserved / universal families.
Element group = single linkage of elements whose 90 %-cluster sets have Jaccard >= 0.5 (copies of one element, its
allele records, the same element in susan / susan2; the observed Jaccard is bimodal: >= 0.52 or <= 0.40).
Family = mmseqs 30 % / cov 0.5 cluster (clu30). Superfamily = families linked by HH-suite profile-profile hits
(superfamilies.tsv from hh_parse.py) when that file exists, else = family.
Core = in >= 50 % of element groups, shell = in >= 3 element groups.
usage: python analyze.py (in this dir, env finddel)"""
import os, re, collections, itertools, pandas as pd
E = pd.read_csv("elements.tsv", sep="\t", dtype={"af": str}); P = pd.read_csv("proteins.tsv", sep="\t").fillna("")
def clu(n):
    c = pd.read_csv(f"clu{n}_cluster.tsv", sep="\t", header=None, names=["rep", "protein"]); return c.set_index("protein").rep
for n in (90, 50, 30): P[f"clu{n}"] = P.protein.map(clu(n))
# element groups
S = P.groupby("element").clu90.apply(set); par = {e: e for e in E.element}
def f(x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
for a, b in itertools.combinations(S.index, 2):
    if len(S[a] & S[b]) / len(S[a] | S[b]) >= 0.5: par[f(a)] = f(b)
E["root"] = E.element.map(f)
order = E.groupby("root").size_bp.max().sort_values(ascending=False).index
gid = {r: f"EG{i + 1:02d}" for i, r in enumerate(order)}; E["element_group"] = E.root.map(gid)

# host lineage = genomes linked by sharing an element group (the same organism in susan / susan2, or close relatives
# carrying one element): the strictest independence unit for "conserved"
hp = {g: g for g in E.genome}
def h(x):
    while hp[x] != x: hp[x] = hp[hp[x]]; x = hp[x]
    return x
for _, grp in E.groupby("element_group"):
    gs = list(grp.genome.unique())
    for g in gs[1:]: hp[h(g)] = h(gs[0])
hl = {r: f"HL{i + 1:02d}" for i, r in enumerate(sorted({h(g) for g in E.genome}))}
E["host_lineage"] = E.genome.map(lambda g: hl[h(g)])
E["host_order"] = E.classification.str.extract(r"o__([^;]*)")[0]
E["host_class"] = E.classification.str.extract(r"c__([^;]*)")[0]
P["element_group"] = P.element.map(E.set_index("element").element_group); P["host_lineage"] = P.element.map(E.set_index("element").host_lineage)
# full Pfam 36 (cut_ga; shuai 2026-11-06: Pfam 36, not the bakta subset; pfam36.domtbl kept for comparison), keep domains with i-Evalue <= 1e-3
dom = collections.defaultdict(list)
if os.path.exists("pfam36.domtbl"):
    for l in open("pfam36.domtbl"):
        if l.startswith("#"): continue
        x = l.split()
        if float(x[12]) <= 1e-3: dom[x[0]].append((int(x[17]), x[3]))
P["pfam"] = P.protein.map(lambda p: ";".join(dict.fromkeys(d for _, d in sorted(dom.get(p, []))))).fillna("")
# HH-suite layer
P["superfamily"] = P.clu30
if os.path.exists("superfamilies.tsv"):
    sf = pd.read_csv("superfamilies.tsv", sep="\t").set_index("family").superfamily; P["superfamily"] = P.clu30.map(sf).fillna(P.clu30)
REC = re.compile(r"Resolvase|Recombinase|Zn_ribbon_recom|Phage_integrase|Phage_int|rve|DDE|Transposase|Tnp|OrfB_IS605|Y1_Tnp")
E2 = E.set_index("element"); P["el_len"] = P.element.map(E2.size_bp)
P["edge_dist"] = P[["el_start", "el_end", "el_len"]].apply(lambda r: max(0, min(r.el_start - 1, r.el_len - r.el_end)), axis=1)
P["rel_pos"] = ((P.el_start + P.el_end) / 2 / P.el_len).round(3)
P["is_recombinase"] = P.pfam.str.contains(REC) | P.bakta_product.str.contains(r"recombinase|integrase|transposase|resolvase", case=False)
NG = E.element_group.nunique()
def summarize(key):
    rows = []
    for fam, g in P.groupby(key):
        els = E2.loc[g.element.unique()]
        prod = collections.Counter(x for x in g.bakta_product if x); pf = collections.Counter(d for x in g.pfam for d in x.split(";") if d)
        rows.append(dict(family=fam, n_proteins=len(g), n_elements=g.element.nunique(), n_element_groups=g.element_group.nunique(),
                         frac_element_groups=round(g.element_group.nunique() / NG, 3), n_host_lineages=g.host_lineage.nunique(), n_genomes=g.genome.nunique(),
                         samples=",".join(sorted(els["sample"].unique())), host_orders=",".join(sorted(els.host_order.unique())),
                         n_host_orders=els.host_order.nunique(), median_aa=int(g.aa_len.median()),
                         pfam=";".join(f"{k}({v})" for k, v in pf.most_common(4)),
                         bakta=";".join(f"{k}({v})" for k, v in prod.most_common(3)),
                         frac_hypothetical=round((g.bakta_product.isin(["hypothetical protein", ""])).mean(), 2),
                         frac_recombinase=round(g.is_recombinase.mean(), 2), median_edge_dist=int(g.edge_dist.median()),
                         frac_within_1kb_of_edge=round((g.edge_dist <= 1000).mean(), 2), rep=fam,
                         element_groups=",".join(sorted(g.element_group.unique()))))
    t = pd.DataFrame(rows).sort_values(["n_element_groups", "n_proteins"], ascending=False)
    t["tier"] = ["core" if x >= 0.5 * NG else "shell" if x >= 3 else "pair" if x == 2 else "unique" for x in t.n_element_groups]
    t.insert(0, "id", [f"{'SF' if key == 'superfamily' else 'F'}{i + 1:03d}" for i in range(len(t))]); return t
F = summarize("clu30"); P["family_id"] = P.clu30.map(F.set_index("family").id)
SF = summarize("superfamily"); P["superfamily_id"] = P.superfamily.map(SF.set_index("family").id)
# co-occurrence of shell+ families across element groups
M = pd.crosstab(P.element_group, P.family_id).clip(upper=1)
keep = F[F.n_element_groups >= 3].id; co = []
for a, b in itertools.combinations(keep, 2):
    i = int((M[a] & M[b]).sum()); u = int((M[a] | M[b]).sum())
    if i >= 2: co.append(dict(a=a, b=b, shared_groups=i, jaccard=round(i / u, 2)))
pd.DataFrame(co).sort_values("jaccard", ascending=False).to_csv("family_cooccurrence.tsv", sep="\t", index=False)
M.to_csv("element_group_x_family.tsv", sep="\t")
E.drop(columns="root").to_csv("elements.tsv", sep="\t", index=False)
P.to_csv("proteins_annotated.tsv", sep="\t", index=False); F.to_csv("family_summary.tsv", sep="\t", index=False)
SF.to_csv("superfamily_summary.tsv", sep="\t", index=False)
print(f"{len(E)} elements in {NG} element groups, {E.host_lineage.nunique()} host lineages, {E.genome.nunique()} genomes; {len(P)} proteins; {len(F)} families, {len(SF)} superfamilies")
print(F.tier.value_counts().to_string()); print(SF.tier.value_counts().to_string())
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print(F[F.n_element_groups >= 3][["id", "n_proteins", "n_element_groups", "n_host_lineages", "n_genomes", "samples", "n_host_orders", "median_aa", "pfam", "bakta", "frac_within_1kb_of_edge"]].to_string(index=False))
