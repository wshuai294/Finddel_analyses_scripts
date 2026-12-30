"""CPR element novelty, Q3: where do the CPR serine recombinases (LSRs) of the catalogue sit relative to known ones?

Reuses, not recomputes: the outgroup tree of bench/cpr_lsr_outgroup_tree.py (FastTree on 1,182 tips: 62 CPR LSRs = 20 curated + 41 batch
genes + ..., Durrant 2023 tested LSRs DUR_, 1,081 Durrant RefSeq-cluster representatives DB_, classical LSRs CLS_, TIGER t(m)RNA
integrases TIGER_, UniProt relatives UP_) at curated_cpr/.../recombinase_tree/outgroup/tree_refs.fasttree.
Recomputed here: (a) per CPR tip, its maximal CPR-only clade (unrooted split sides, as in the outgroup script), nearest non-CPR tip and
patristic distance, from that tree; (b) for the 97 LSRs of the 180 elements >= 5 kb (lsr_query.faa), the tree tip they are >= 95 % identical
to (diamond, 41 of 97) and, for all 97, the best UniProtKB 2025_01 hit outside CPR and the best reference LSR outside CPR
(run_cpr_novelty_lsr_slurm.sh). CPR = lineage contains Patescibacteria group / Candidate phyla radiation or a Patescibacteriota phylum.
usage: python novelty_lsr_relatives.py <novelty dir>
"""
import collections
import csv
import sys

import pandas as pd

ND = sys.argv[1]
OG = "/groups/banfield/projects/multienv/findel/curated_cpr/summary/2026-11-06_50c1fe7/recombinase_tree/outgroup"
CPRDIR = "/groups/banfield/projects/multienv/findel/curated_cpr/summary/2026-11-06_50c1fe7/recombinase_tree/cpr_all"
DUR = f"{OG}/lit/durrant"
TREE = f"{OG}/tree_refs.fasttree"


def parse_newick(t):
    t = t.strip().rstrip(";")
    i = 0
    nodes = []

    def node(parent):
        nodes.append(dict(name="", parent=parent, bl=0.0, kids=[]))
        return len(nodes) - 1

    def rec(parent):
        nonlocal i
        me = node(parent)
        if t[i] == "(":
            i += 1
            while True:
                nodes[me]["kids"].append(rec(me))
                if t[i] == ",":
                    i += 1
                    continue
                if t[i] == ")":
                    i += 1
                    break
        j = i
        while i < len(t) and t[i] not in ",():":
            i += 1
        nodes[me]["name"] = t[j:i]
        if i < len(t) and t[i] == ":":
            i += 1
            j = i
            while i < len(t) and t[i] not in ",()":
                i += 1
            nodes[me]["bl"] = float(t[j:i])
        return me

    rec(None)
    return nodes


def category(tip):
    if tip.startswith("cur_"):
        return "curated_CPR"
    for p in ("CLS_", "DUR_", "DB_", "TIGER_", "UP_"):
        if tip.startswith(p):
            return p.rstrip("_")
    return "batch_CPR"


nodes = parse_newick(open(TREE).read())
tips = [v for v, n in enumerate(nodes) if not n["kids"]]
name = {v: nodes[v]["name"] for v in tips}
allt = set(name.values())
cpr = {t for t in allt if category(t) in ("curated_CPR", "batch_CPR")}
below = {}


def down(v):
    n = nodes[v]
    below[v] = {name[v]} if not n["kids"] else set().union(*(down(k) for k in n["kids"]))
    return below[v]


import sys as _s
_s.setrecursionlimit(10000)
down(0)
sides = []
for v in range(1, len(nodes)):
    sides.append(frozenset(below[v]))
    sides.append(frozenset(allt - below[v]))
pure = sorted([s for s in sides if s and s <= cpr], key=lambda s: -len(s))
clades, covered = [], set()
for s in pure:
    if not (s & covered):
        clades.append(s)
        covered |= s
clades.sort(key=lambda s: -len(s))
clade_of = {}
for k, s in enumerate(clades, 1):
    for t in s:
        clade_of[t] = (f"C{k}", len(s))

# patristic distances to the nearest non-CPR tip
depth = {}


def dd(v, d):
    depth[v] = d
    for k in nodes[v]["kids"]:
        dd(k, d + nodes[k]["bl"])


dd(0, 0.0)


def anc(v):
    a = [v]
    while nodes[a[-1]]["parent"] is not None:
        a.append(nodes[a[-1]]["parent"])
    return a


ancs = {v: anc(v) for v in tips}
byname = {name[v]: v for v in tips}


def pdist(a, b):
    sa = set(ancs[a])
    lca = next(x for x in ancs[b] if x in sa)
    return depth[a] + depth[b] - 2 * depth[lca]


db = {r["cluster_id"]: r for r in csv.DictReader(open(f"{DUR}/lsr_db_clusters.tsv"), delimiter="\t")}
sites = {r["id"]: r for r in csv.DictReader(open(f"{CPRDIR}/lsr_sites.tsv"), delimiter="\t")}
tiprows = {}
for t in sorted(cpr):
    a = byname[t]
    ds = sorted((pdist(a, byname[u]), u) for u in allt if u != t)
    nn = next(x for x in ds if x[1] not in cpr)
    nref = next(x for x in ds if category(x[1]) in ("DB", "DUR", "CLS", "TIGER"))
    n_closer = next(i for i, x in enumerate(ds) if x[1] not in cpr)
    u = nn[1]
    desc = ""
    if u.startswith("DB_"):
        r = db.get(u.replace("DB_", ""), {})
        desc = f"{r.get('host_phylum', '?')}/{r.get('mge_category', '?')}"
    tiprows[t] = dict(tree_tip=t, tree_clade=clade_of[t][0], tree_clade_n=clade_of[t][1],
                      site=sites.get(t, sites.get("cur_G4_385417" if t == "cur_G4" else t, {})).get("site", ""),
                      nearest_nonCPR_tip=u, nearest_nonCPR_dist=round(nn[0], 3), nearest_nonCPR_desc=desc,
                      n_CPR_tips_closer=n_closer, nearest_ref_tip=nref[1], nearest_ref_dist=round(nref[0], 3))

# --------------------------------------------------------------- the 97 LSRs of the elements
q = {}
for line in open(f"{ND}/work/lsr_query.faa"):
    if line[0] == ">":
        k = line[1:].strip()
        q[k] = 0
    else:
        q[k] += len(line.strip())
R = pd.read_csv(f"{ND}/recombinase_irve_scores.tsv", sep="\t").set_index("protein")
t62 = pd.read_csv(f"{ND}/work/lsr_vs_62.tsv", sep="\t", header=None, names="q s pid aln ql sl e b".split())
t62 = t62.sort_values("b", ascending=False).drop_duplicates("q").set_index("q")

refs = pd.read_csv(f"{ND}/lsr/lsr_vs_refs.tsv", sep="\t", header=None, names="q s pid aln ql sl e b".split()) \
    if __import__("os").path.exists(f"{ND}/lsr/lsr_vs_refs.tsv") else pd.DataFrame(columns="q s pid aln ql sl e b".split())
refs["cat"] = refs.s.map(category)
refs = refs[refs.cat.isin(["DB", "DUR", "CLS", "TIGER"])]
refs["qcov"] = refs.aln / refs.ql
refs = refs.sort_values("b", ascending=False).drop_duplicates("q").set_index("q")

cols = "q t pident alnlen qs qe ts te evalue bits qlen tlen taxid taxname lineage".split()
try:
    up = pd.read_csv(f"{ND}/lsr/lsr_vs_uniprot.m8", sep="\t", header=None, names=cols, quoting=csv.QUOTE_NONE)
except FileNotFoundError:
    up = pd.DataFrame(columns=cols)
# the 62 tree LSRs were searched against the same UniProtKB 2025_01 earlier (run_mmseqs_uniprot_slurm.sh, same parameters, same columns): a
# protein >= 95 % identical to a tree tip inherits that tip's hits (copied), only the others need the new search
old62 = pd.read_csv(f"{OG}/cpr_vs_uniprot.m8", sep="\t", header=None, names=cols, quoting=csv.QUOTE_NONE)
tip2prot = {r.s: q for q, r in t62.iterrows() if r.pid >= 95 and r.aln / r.ql >= 0.9}      # tip -> one protein (best)
inh = old62[old62.q.isin(tip2prot)].copy()
inh["q"] = inh.q.map(tip2prot)
inh["src"] = "tree_search_2026-11-07"
up["src"] = "new_search"
up = pd.concat([up[~up.q.isin(set(inh.q))], inh], ignore_index=True)
up["qcov"] = up.alnlen / up.qlen
CPR_NAMES = ("Patescibacteri|Candidate phyla radiation|Saccharibacteria|Berkelbacteria|Gribaldobacteria|Parcubacteria|Microgenomat|"
             "Absconditabacteria|Gracilibacteria|Peregrinibacteria|Dojkabacteria|Katanobacteria|WWE3|Wirthbacteria|Kazan|Doudnabacteria|"
             "Daviesi?bacteri|Levybacteri|Nomuraibacteri|Nomurabacteri|Roizmanbacteri|Collierbacteri|Falkowbacteri|Staskawiczi?bacteri|"
             "Yanofskybacteri|Azambacteri|Magasanikbacteri|Moranbacteri|Portnoybacteri|Pacebacteri|Beckwithbacteri|Campbellbacteri|"
             "Shapirobacteri|Woesebacteri|Amesbacteri|Curtissbacteri|Adlerbacteri|Giovannonibacteri|Jorgensenbacteri|Spechtbacteri|"
             "Uhrbacteri|Vogelbacteri|Wolfebacteri|Kuenenbacteri|Lloydbacteri|Terrybacteri|Zambryskibacteri|Taylorbacteri|Harrisonbacteri|"
             "Niyogibacteri|Sungbacteri|Tagabacteri|Blackburnbacteri|Chisholmbacteri|Colwellbacteri|Fraserbacteri|Buchananbacteri|"
             "Brennerbacteri|Liptonbacteri|Andersenbacteri|Abawacabacteri|Kerfeldbacteri|Montebacteri|Edwardsbacteri|Ryanbacteri")
up["is_cpr"] = up.lineage.fillna("").str.contains(CPR_NAMES) | up.taxname.fillna("").str.contains(CPR_NAMES)


def cls(l):
    l = str(l)
    return "Archaea" if "Archaea" in l else "Eukaryota" if "Eukaryota" in l else "Viruses" if "Viruses" in l else "Bacteria" if "Bacteria" in l else "other"


def phylum(l):
    for x in str(l).split(";"):
        if x.startswith("p_"):
            return x[2:]
    return ""


up["cls"] = up.lineage.map(cls)
up["phylum"] = up.lineage.map(phylum)
rows = []
for p, aa in q.items():
    r = R.loc[p]
    d = dict(protein=p, element_id=r.element_id, aa_len=aa, recomb_class=r.recomb_class, dist_to_element_end=r.dist_to_element_end,
             element_length=r.length, host_genera=r.host_genera)
    if p in t62.index and t62.loc[p, "pid"] >= 95 and t62.loc[p, "aln"] / t62.loc[p, "ql"] >= 0.9:
        t = t62.loc[p, "s"]
        d.update(tiprows.get(t, dict(tree_tip=t)))
        d["tree_tip_pident"] = t62.loc[p, "pid"]
    g = up[up.q == p].sort_values("bits", ascending=False)
    g = g[g.qcov >= 0.5]
    if len(g):
        d.update(up_best_pident=g.pident.iloc[0], up_best_taxon=g.taxname.iloc[0], up_best_is_cpr=bool(g.is_cpr.iloc[0]),
                 up_n_hits=len(g), up_frac_cpr=round(g.is_cpr.mean(), 2))
        nc = g[~g.is_cpr]
        if len(nc):
            d.update(up_nonCPR_pident=nc.pident.iloc[0], up_nonCPR_qcov=round(nc.qcov.iloc[0], 2), up_nonCPR_taxon=nc.taxname.iloc[0],
                     up_nonCPR_class=nc.cls.iloc[0], up_nonCPR_phylum=nc.phylum.iloc[0])
    if p in refs.index:
        s = refs.loc[p]
        desc = ""
        if s.s.startswith("DB_"):
            rr = db.get(s.s.replace("DB_", ""), {})
            desc = f"{rr.get('host_phylum', '?')}/{rr.get('mge_category', '?')}"
        d.update(ref_best=s.s, ref_best_pident=s.pid, ref_best_qcov=round(s.qcov, 2), ref_desc=desc)
    rows.append(d)
T = pd.DataFrame(rows)
T.to_csv(f"{ND}/lsr_relatives.tsv", sep="\t", index=False)
pd.DataFrame(tiprows.values()).to_csv(f"{ND}/work/lsr_tree_tips.tsv", sep="\t", index=False)

print(f"tree: {len(allt)} tips, CPR {len(cpr)}; maximal CPR-only clades {len(clades)} (sizes {[len(s) for s in clades]})")
sm = collections.Counter()
for t in tiprows.values():
    sm[t["nearest_nonCPR_tip"].split("_")[0]] += 1
print("nearest non-CPR tip category among the 62 CPR tips:", dict(sm))
print("LSRs:", len(T), "with a tree tip:", T.get("tree_tip", pd.Series(dtype=str)).notna().sum())
for c in ("up_nonCPR_pident", "ref_best_pident"):
    if c in T:
        print(c, T[c].describe().round(1).to_dict())
if "up_nonCPR_phylum" in T:
    print(T.up_nonCPR_phylum.value_counts().head(10).to_dict())
