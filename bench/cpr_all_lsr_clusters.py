"""Objective clusters of the complete CPR large serine recombinase (LSR) tree (release 2026-11-16).

usage: python bench/cpr_all_lsr_clusters.py <rooted tree .nwk> <W> <out dir> [--coarse-t X] [--fine-t X]
       (env sv_bench: numpy pandas scipy sklearn; MCL is used when `mcl` is on PATH)
   W = /groups/banfield/projects/multienv/findel/cpr_all_lsr/2026-11-16/ ; out dir = W/clusters_<tree tag>/

Tree support (both formats parsed): FastTree local support "0.95" (pass >= 0.90); IQ-TREE "SH-aLRT/UFBoot" such as
"98.2/100" (pass UFBoot >= 95; --min-shalrt adds an SH-aLRT bar, default 0). The format is detected from the labels.

1. Tree clusters, the "max clade" rule of TreeCluster (implemented here): walking from the root, a clade is a cluster
   when its stem support passes AND the maximum pairwise patristic distance among its tips is <= t; otherwise its
   children are examined. A tip is always its own cluster when nothing above it qualifies (singleton). Clusters for a
   smaller t are nested inside those of a larger t. t is scanned over a grid of patristic distances (substitutions per
   site of the tree).
2. Sequence clusters, independent of the tree: pairwise similarity from reps_allvsall.m8 (mmseqs, fident, pair kept
   when min(qcov, tcov) >= 0.7, else 0): (a) connected components at identity 30 / 40 / 50 %, (b) MCL (weights =
   identity, edges >= 30 %, inflation 1.4 / 2 / 3 / 4), (c) average-linkage (UPGMA) on 1 - identity cut at identity
   30 / 40 / 50 / 60 / 70 %. Only the tree tips (609) are compared.
3. Agreement = adjusted Rand index (ARI) between a tree partition and a sequence partition; stability of a level =
   ARI between the partition at t and at the two neighbouring grid values.
4. Levels (defined in `choose_levels`), per-cluster tables, permutation tests of chi-square (cluster x trait).
Outputs in out dir: scan.tsv, seq_methods.tsv, tip_clusters.tsv, cluster_summary_{coarse,fine}.tsv, tests.tsv,
identity_within_between.tsv, comparison_indel_only.tsv, levels.json.
"""
import argparse, collections, json, os, re, shutil, subprocess, sys, tempfile
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from sklearn.metrics import adjusted_rand_score

sys.setrecursionlimit(100000)
NPERM = 10000
MIN_COV = 0.7


# ---------------------------------------------------------------- tree
class Node:
    __slots__ = ("kids", "name", "len", "sup", "shalrt", "parent", "leaves", "h", "diam", "id")

    def __init__(self):
        self.kids, self.name, self.len, self.sup, self.shalrt, self.parent = [], "", 0.0, None, None, None


def parse_newick(s):
    s = s.strip().rstrip(";"); pos = [0]
    def node():
        n = Node()
        if s[pos[0]] == "(":
            pos[0] += 1
            while True:
                k = node(); k.parent = n; n.kids.append(k)
                if s[pos[0]] == ",": pos[0] += 1; continue
                if s[pos[0]] == ")": pos[0] += 1; break
        m = re.match(r"[^,:)(;]*", s[pos[0]:]); n.name = m.group(0); pos[0] += len(m.group(0))
        if pos[0] < len(s) and s[pos[0]] == ":":
            m = re.match(r":([^,)(;]+)", s[pos[0]:]); n.len = float(m.group(1)); pos[0] += len(m.group(0))
        return n
    return node()


def prepare(root):
    """support values, leaves, heights, diameters (max patristic distance among the leaves below a node)"""
    internal = []
    def walk(n):
        if not n.kids:
            n.leaves = [n]; n.h = 0.0; n.diam = 0.0; return
        internal.append(n)
        for k in n.kids: walk(k)
        n.leaves = [l for k in n.kids for l in k.leaves]
        hs = sorted((k.h + k.len for k in n.kids), reverse=True)
        n.h = hs[0]; n.diam = max(max(k.diam for k in n.kids), hs[0] + (hs[1] if len(hs) > 1 else 0.0))
    walk(root)
    fmt = "none"
    labs = [n.name for n in internal if n.name]
    if any("/" in l for l in labs): fmt = "iqtree"
    elif labs and max(float(l) for l in labs) <= 1.0: fmt = "fasttree"
    elif labs: fmt = "single100"
    for n in internal:
        if not n.name: continue
        if "/" in n.name:
            a, b = n.name.split("/")[:2]; n.shalrt, n.sup = float(a), float(b)
        else:
            n.sup = float(n.name)
            if fmt == "single100": n.shalrt = None
    return internal, fmt


def support_ok(n, fmt, min_shalrt):
    if n.sup is None: return False
    if fmt == "fasttree": return n.sup >= 0.9
    ok = n.sup >= 95
    if min_shalrt and n.shalrt is not None: ok = ok and n.shalrt >= min_shalrt
    return ok


def max_clade(root, t, fmt, min_shalrt):
    """TreeCluster max-clade rule: top-down, first node whose stem passes and whose diameter <= t is a cluster."""
    out = []
    def go(n):
        if not n.kids: out.append(n); return
        if n is not root and support_ok(n, fmt, min_shalrt) and n.diam <= t:
            out.append(n); return
        for k in n.kids: go(k)
    go(root)
    return out        # list of nodes (a leaf node = singleton); node.leaves are the members


def partition_labels(clusters, tips):
    lab = {}
    for i, c in enumerate(clusters):
        for l in c.leaves: lab[l.name] = i
    return np.array([lab[t] for t in tips])


# ---------------------------------------------------------------- sequences
def read_fasta(path):
    names, seqs = [], []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"): names.append(line[1:].split()[0]); seqs.append([])
        elif line: seqs[-1].append(line)
    return names, ["".join(s) for s in seqs]


def msa_identity(path, tips):
    """pairwise identity over the columns where both sequences have a residue (>= 50 shared columns), tips order"""
    names, seqs = read_fasta(path)
    idx = {n: i for i, n in enumerate(names)}
    arr = np.array([[ord(c) for c in seqs[idx[t]]] for t in tips], dtype=np.uint8)
    nongap = ((arr != ord("-")) & (arr != ord("."))).astype(np.float32)
    match = np.zeros((len(tips), len(tips)), dtype=np.float32)
    for a in set(arr.flatten().tolist()):
        if a in (ord("-"), ord(".")): continue
        x = (arr == a).astype(np.float32); match += x @ x.T
    shared = nongap @ nongap.T
    with np.errstate(invalid="ignore", divide="ignore"):
        ident = np.where(shared >= 50, match / shared, np.nan)
    return ident


def m8_similarity(path, tips):
    ix = {t: i for i, t in enumerate(tips)}; n = len(tips)
    S = np.zeros((n, n))
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if f[0] not in ix or f[1] not in ix or f[0] == f[1]: continue
        fid, qc, tc = float(f[2]), float(f[4]), float(f[5])
        if min(qc, tc) < MIN_COV: continue
        i, j = ix[f[0]], ix[f[1]]
        S[i, j] = max(S[i, j], fid); S[j, i] = S[i, j]
    np.fill_diagonal(S, 1.0)
    return S


def components(S, thr):
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse import csr_matrix
    return connected_components(csr_matrix(S >= thr), directed=False)[1]


def run_mcl(S, thr, infl, tmp):
    n = len(S); f = os.path.join(tmp, "g.abc")
    with open(f, "w") as o:
        ii, jj = np.where(np.triu(S >= thr, 1))
        for i, j in zip(ii, jj): o.write(f"{i}\t{j}\t{S[i, j]:.4f}\n")
        for i in range(n): o.write(f"{i}\t{i}\t1.0\n")
    out = os.path.join(tmp, f"mcl{infl}.out")
    subprocess.run(["mcl", f, "--abc", "-I", str(infl), "-o", out, "-q", "x", "-V", "all"], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    lab = np.full(n, -1)
    for k, line in enumerate(open(out)):
        for x in line.split(): lab[int(x)] = k
    return lab


def seq_partitions(S):
    parts = {}
    for thr in (0.30, 0.40, 0.50): parts[f"CC_id{int(thr*100)}"] = components(S, thr)
    if shutil.which("mcl"):
        with tempfile.TemporaryDirectory() as tmp:
            for infl in (1.4, 2, 3, 4): parts[f"MCL_I{infl}"] = run_mcl(S, 0.30, infl, tmp)
    D = squareform(1 - S, checks=False)
    Z = linkage(D, "average")
    for thr in (0.30, 0.40, 0.50, 0.60, 0.70):
        parts[f"UPGMA_id{int(thr*100)}"] = fcluster(Z, 1 - thr, "distance")
    return parts


# ---------------------------------------------------------------- scan and levels
def ari(a, b): return adjusted_rand_score(a, b)


def scan(root, fmt, min_shalrt, tips, parts, step=0.1):
    tmax = root.diam
    ts = np.round(np.arange(step, tmax + step, step), 3)
    P, rows = {}, []
    for t in ts:
        nodes = max_clade(root, t, fmt, min_shalrt); P[t] = (nodes, partition_labels(nodes, tips))
    for i, t in enumerate(ts):
        nodes, lab = P[t]; sz = sorted((len(c.leaves) for c in nodes), reverse=True)
        nb = [ari(lab, P[ts[j]][1]) for j in (i - 1, i + 1) if 0 <= j < len(ts)]
        r = {k: ari(lab, v) for k, v in parts.items()}; b = max(r, key=r.get)
        cpr_in5 = sum(1 for c in nodes if sum(1 for l in c.leaves if not l.name.startswith(("CLS_", "DUR_"))) >= 5
                      for l in c.leaves if not l.name.startswith(("CLS_", "DUR_")))
        ncpr = sum(1 for l in root.leaves if not l.name.startswith(("CLS_", "DUR_")))
        row = {"t": t, "n_clusters": len(nodes), "n_singletons": sum(1 for s in sz if s == 1),
               "n_ge5": sum(1 for s in sz if s >= 5), "n_ge10": sum(1 for s in sz if s >= 10), "largest": sz[0],
               "second": sz[1] if len(sz) > 1 else 0, "median_size_nonsingleton": float(np.median([s for s in sz if s > 1])) if any(s > 1 for s in sz) else 0,
               "cpr_share_in_ge5": cpr_in5 / ncpr, "stability": min(nb) if nb else np.nan,
               "ari_best": r[b], "ari_best_method": b, "ari_mean_methods": float(np.mean(list(r.values())))}
        row.update({f"ari_{k}": v for k, v in r.items()})
        rows.append(row)
    return ts, P, pd.DataFrame(rows)


def choose_levels(df, coarse_t=None, fine_t=None):
    """coarse: among plateaus (>= 3 consecutive grid values with the SAME partition, i.e. same cluster count and
    largest size, and 5 <= n_ge5 <= 20 clusters of >= 5 tips) the one with the best ARI to any sequence partition
    (ties: the larger t); t = the median of the plateau.
    fine: below the coarse t, the grid values with ARI_best within 0.01 of the maximum and stability >= 0.95; t = their
    median."""
    key = list(zip(df.n_clusters, df.largest, df.n_singletons, df.second))
    runs, i = [], 0
    while i < len(df):
        j = i
        while j + 1 < len(df) and key[j + 1] == key[i]: j += 1
        runs.append((i, j)); i = j + 1
    cand = [(df.ari_best[i], df.t[i], i, j) for i, j in runs
            if j - i + 1 >= 3 and 5 <= df.n_ge5[i] <= 20]
    info = {}
    if coarse_t is None:
        if cand:
            _, _, i, j = max(cand); coarse_t = float(df.t.iloc[(i + j) // 2]); info["coarse_plateau"] = [float(df.t[i]), float(df.t[j])]
        else:
            coarse_t = float(df.t[df.n_ge5.between(5, 20)].median()) if df.n_ge5.between(5, 20).any() else float(df.t.median())
            info["coarse_plateau"] = None
    if fine_t is None:
        sub = df[(df.t < coarse_t) & (df.stability >= 0.95)]
        if len(sub):
            ok = sub[sub.ari_best >= sub.ari_best.max() - 0.01]; fine_t = float(ok.t.median())
            fine_t = float(sub.t.iloc[(sub.t - fine_t).abs().argmin()])
        else: fine_t = float(df.t[df.t < coarse_t].iloc[-1])
    info["coarse_t"], info["fine_t"] = coarse_t, fine_t
    return coarse_t, fine_t, info


def alpha(i):
    s = ""
    i += 1
    while i: i, r = divmod(i - 1, 26); s = chr(97 + r) + s
    return s


def name_levels(coarse_nodes, fine_nodes):
    """C1.. by decreasing size (ties: the clade's first leaf order); fine C1a.. inside each coarse cluster"""
    coarse_sorted = sorted(range(len(coarse_nodes)), key=lambda i: (-len(coarse_nodes[i].leaves), coarse_nodes[i].leaves[0].name))
    cname = {}
    leaf2c = {}
    for rank, i in enumerate(coarse_sorted):
        cname[i] = f"C{rank + 1}"
        for l in coarse_nodes[i].leaves: leaf2c[l.name] = i
    fine_by_coarse = collections.defaultdict(list)
    for j, f in enumerate(fine_nodes): fine_by_coarse[leaf2c[f.leaves[0].name]].append(j)
    fname = {}
    for i, js in fine_by_coarse.items():
        js = sorted(js, key=lambda j: (-len(fine_nodes[j].leaves), fine_nodes[j].leaves[0].name))
        for k, j in enumerate(js): fname[j] = f"{cname[i]}{alpha(k)}"
    return cname, fname, leaf2c


# ---------------------------------------------------------------- metadata
def is_ref(name): return name.startswith(("CLS_", "DUR_"))


def maj(values, empty="none"):
    c = collections.Counter(v if v != "" else empty for v in values)
    k, n = max(c.items(), key=lambda kv: (kv[1], kv[0])) if c else (empty, 0)
    return k, n, "; ".join(f"{a} {b}" for a, b in c.most_common())


def isotype(trna):
    m = re.match(r"tRNA-([A-Za-z]+)", trna)
    return m.group(1) if m else trna


def load_meta(W):
    g = pd.read_csv(W + "genes.tsv", sep="\t", dtype=str, keep_default_na=False)
    mem = pd.read_csv(W + "members.tsv", sep="\t", dtype=str)
    tp = pd.read_csv(W + "tips.tsv", sep="\t", dtype=str, keep_default_na=False)
    g = g.merge(mem, on="gene", how="left")
    g["trna_target"] = np.where(g.at_tRNA == "1", g.tRNA.replace("", "tRNA-Undet(NNN)"), "not at tRNA")
    g["trna_isotype"] = g.trna_target.map(lambda x: "not at tRNA" if x == "not at tRNA" else isotype(x))
    g["site"] = np.where(g.at_tRNA == "1", "tRNA 3' end", np.where(g.site_type != "", g.site_type, "genome gene, not at tRNA"))
    g["polymorphic"] = g.in_indel.astype(int)          # 1 = in a Finddel InDel (genome gene in an InDel, or indel-only)
    g["loot"] = (pd.to_numeric(g.loot_n, errors="coerce").fillna(0) > 0).astype(int)
    g["pfam_arch"] = g.pfam.map(lambda x: "+".join(sorted(re.sub(r"\(.*?\)", "", d) for d in x.split(";"))) if x else "")
    g["aa_i"] = pd.to_numeric(g.aa)
    return g, tp


def tip_table(g, tp, tips_in_tree):
    by = {r: d for r, d in g.groupby("rep")}
    rows = []
    for _, t in tp.iterrows():
        r = {"tip": t.tip, "reference": int(t.reference), "in_tree": int(t.in_tree), "aa": int(t.aa)}
        d = by.get(t.tip)
        if d is None or t.reference == "1":
            r.update(n_genes=0, n_genomes=0, n_polymorphic=0, n_fixed=0, polymorphic="reference" if t.reference == "1" else "NA")
            for k in ("trna_target", "trna_isotype", "host_class", "host_order", "habitat", "site", "pfam_arch"): r[k] = "reference" if t.reference == "1" else "NA"
            r.update(n_loot=0, loot=0, genomes="")
        else:
            r.update(n_genes=len(d), n_genomes=d.genome.nunique(), n_polymorphic=int(d.polymorphic.sum()),
                     n_fixed=int((1 - d.polymorphic).sum()), genomes=";".join(sorted(d.genome.unique())))
            r["polymorphic"] = "polymorphic" if d.polymorphic.sum() > 0 else "fixed"
            r["trna_target"] = maj(d.trna_target)[0]; r["trna_isotype"] = maj(d.trna_isotype)[0]
            r["host_class"] = maj(d.tax_class)[0]; r["host_order"] = maj(d.tax_order)[0]; r["habitat"] = maj(d.habitat)[0]
            r["site"] = maj(d.site)[0]; r["pfam_arch"] = maj(d.pfam_arch, "indel-only (not searched)")[0]
            r["n_loot"] = int(d.loot.sum()); r["loot"] = int(d.loot.sum() > 0)
        rows.append(r)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- summaries and tests
def cluster_rows(level, nodes, names, g, tt, I, tipidx, fmt):
    tt = tt.set_index("tip"); rows = []
    for i, nd in enumerate(nodes):
        lv = [l.name for l in nd.leaves]
        cpr = [x for x in lv if not is_ref(x)]; refs = [x for x in lv if is_ref(x)]
        d = g[g.rep.isin(cpr)]
        ix = [tipidx[x] for x in lv]
        sub = I[np.ix_(ix, ix)]; iu = np.triu_indices(len(ix), 1)
        med = float(np.nanmedian(sub[iu])) if len(ix) > 1 else np.nan
        mn = float(np.nanmin(sub[iu])) if len(ix) > 1 and np.isfinite(sub[iu]).any() else np.nan
        tr = maj(d.trna_target); iso = maj(d.trna_isotype); hc = maj(d.tax_class); ho = maj(d.tax_order); hb = maj(d.habitat)
        stem = "" if not nd.kids else nd.name
        npoly = int(d.polymorphic.sum()); nfix = len(d) - npoly
        rows.append({"level": level, "cluster": names[i], "n_tips": len(lv), "n_cpr_tips": len(cpr), "n_ref_tips": len(refs),
                     "n_genes": len(d), "n_genomes": d.genome.nunique(),
                     "stem_support": stem if nd.kids else "singleton", "diameter_patristic": nd.diam,
                     "median_identity_msa": med, "min_identity_msa": mn,
                     "references": ";".join(sorted(refs)), "related_to_known_LSR": ("reference-only clade" if not cpr else "yes: " + ";".join(sorted(refs)) if refs else "CPR-only"),
                     "tRNA_target_majority": tr[0], "tRNA_majority_n": tr[1], "tRNA_majority_share": tr[1] / len(d) if len(d) else np.nan,
                     "tRNA_counts": tr[2], "tRNA_isotype_majority": iso[0], "tRNA_isotype_share": iso[1] / len(d) if len(d) else np.nan,
                     "site_counts": maj(d.site)[2], "host_class_majority": hc[0], "host_class_share": hc[1] / len(d) if len(d) else np.nan,
                     "host_class_counts": hc[2], "host_order_majority": ho[0], "host_order_counts": ho[2],
                     "habitat_majority": hb[0], "habitat_share": hb[1] / len(d) if len(d) else np.nan, "habitat_counts": hb[2],
                     "n_polymorphic_genes": npoly, "n_fixed_genes": nfix, "n_indel_only_genes": int((d.source == "indel_only").sum()),
                     "polymorphic_fraction": npoly / len(d) if len(d) else np.nan,
                     "polymorphism_class": ("no CPR genes" if not len(d) else "polymorphic only" if nfix == 0 else "fixed only" if npoly == 0 else "both"),
                     "n_loot": int(d.loot.sum()), "aa_median": float(d.aa_i.median()) if len(d) else np.nan,
                     "aa_min": int(d.aa_i.min()) if len(d) else np.nan, "aa_max": int(d.aa_i.max()) if len(d) else np.nan,
                     "pfam_architecture": maj(d[d.source == "genome"].pfam_arch, "")[2] if len(d[d.source == "genome"]) else "",
                     "members_tips": ";".join(lv)})
    df = pd.DataFrame(rows)
    df["_o"] = df.cluster.map(lambda c: (int(re.match(r"C(\d+)", c).group(1)), c))
    return df.sort_values("_o").drop(columns="_o")


def perm_chi2(labels, values, nperm=NPERM, seed=1, strata=None):
    """chi-square of cluster x value; null = values shuffled over tips (within `strata` when given, which keeps the
    value-stratum association, e.g. tRNA target within host class, and asks what the clusters add to it)"""
    labels = pd.factorize(pd.Series(labels))[0]; values = pd.factorize(pd.Series(values))[0]
    strata = None if strata is None else pd.factorize(pd.Series(strata))[0]
    a, b = labels.max() + 1, values.max() + 1
    def chi(l):
        T = np.bincount(l * b + values, minlength=a * b).reshape(a, b).astype(float)
        E = T.sum(1)[:, None] * T.sum(0)[None, :] / T.sum()
        with np.errstate(invalid="ignore", divide="ignore"): return np.nansum((T - E) ** 2 / E)
    obs = chi(labels); rng = np.random.default_rng(seed); n = len(labels)
    ge = 0
    if strata is None:
        for _ in range(nperm): ge += chi(rng.permutation(labels)) >= obs - 1e-9
    else:
        groups = [np.where(strata == k)[0] for k in range(strata.max() + 1)]
        for _ in range(nperm):
            l = labels.copy()
            for ix in groups: l[ix] = labels[rng.permutation(ix)]
            ge += chi(l) >= obs - 1e-9
    return obs, (ge + 1) / (nperm + 1), np.sqrt(obs / (n * max(1, min(a, b) - 1))), a, b


def run_tests(tt, levels):
    rows = []
    cpr = tt[(tt.reference == 0) & (tt.in_tree == 1)]
    for lv in levels:
        col = f"{lv}_cluster"; size = cpr.groupby(col).size(); keep = cpr[cpr[col].map(size) >= 5]
        for trait in ("trna_target", "trna_isotype", "host_class", "host_order", "habitat", "polymorphic", "loot"):
            obs, p, v, a, b = perm_chi2(keep[col].values, keep[trait].astype(str).values, nperm=NPERM)
            rows.append({"level": lv, "trait": trait, "n_tips": len(keep), "n_clusters": a, "n_values": b,
                         "chi2": obs, "cramers_v": v, "p_perm": p})
        for trait in ("trna_target", "trna_isotype", "habitat", "polymorphic"):
            obs, p, v, a, b = perm_chi2(keep[col].values, keep[trait].astype(str).values, nperm=NPERM, strata=keep.host_class.values)
            rows.append({"level": lv, "trait": trait + " | within host class", "n_tips": len(keep), "n_clusters": a, "n_values": b,
                         "chi2": obs, "cramers_v": v, "p_perm": p})
        # share of tips whose trait equals their cluster's majority (purity)
        for trait in ("trna_target", "host_class", "habitat", "polymorphic"):
            pur = keep.groupby(col)[trait].agg(lambda s: s.value_counts().iloc[0]).sum() / len(keep)
            glob = keep[trait].value_counts().iloc[0] / len(keep)
            rng = np.random.default_rng(2); vals = keep[trait].values; labs = keep[col].values; nl = []
            for _ in range(300):
                nl.append(pd.Series(rng.permutation(vals)).groupby(labs).agg(lambda x: x.value_counts().iloc[0]).sum() / len(keep))
            rows.append({"level": lv, "trait": trait + "_purity", "n_tips": len(keep), "n_clusters": keep[col].nunique(),
                         "n_values": keep[trait].nunique(), "purity": pur, "global_majority_share": glob,
                         "null_purity_mean": float(np.mean(nl)), "null_purity_p": (1 + sum(x >= pur for x in nl)) / (1 + len(nl))})
    return pd.DataFrame(rows)


def prune_tips(root_nwk_text, keep):
    """newick of the tree restricted to `keep` tips: unary nodes collapse (lengths added, support = the lower one)"""
    r = parse_newick(root_nwk_text)
    def go(n):
        if not n.kids: return n if n.name in keep else None
        ks = [x for x in (go(k) for k in n.kids) if x is not None]
        if not ks: return None
        if len(ks) == 1:
            k = ks[0]; k.len += n.len
            if n.kids and k.kids and n.name and k.name:
                pass
            return k
        n.kids = ks
        for k in ks: k.parent = n
        return n
    nr = go(r); nr.parent = None
    return nr


def main():
    global NPERM
    ap = argparse.ArgumentParser()
    ap.add_argument("tree"); ap.add_argument("W"); ap.add_argument("out")
    ap.add_argument("--coarse-t", type=float); ap.add_argument("--fine-t", type=float)
    ap.add_argument("--min-shalrt", type=float, default=0.0); ap.add_argument("--step", type=float, default=0.1)
    ap.add_argument("--nperm", type=int, default=NPERM)
    a = ap.parse_args()
    NPERM = a.nperm
    import warnings; warnings.filterwarnings("ignore")
    W = a.W.rstrip("/") + "/"; os.makedirs(a.out, exist_ok=True)
    text = open(a.tree).read()
    root = parse_newick(text); _, fmt = prepare(root)
    tips = [l.name for l in root.leaves]; tipidx = {t: i for i, t in enumerate(tips)}
    print(f"tree: {len(tips)} tips, support format {fmt}, diameter {root.diam:.3f}")
    g, tp = load_meta(W)
    S = m8_similarity(W + "reps_allvsall.m8", tips)
    parts = seq_partitions(S)
    pd.DataFrame([{"method": k, "n_clusters": len(set(v)), "n_singletons": sum(1 for c in collections.Counter(v).values() if c == 1),
                   "largest": max(collections.Counter(v).values())} for k, v in parts.items()]).to_csv(a.out + "/seq_methods.tsv", sep="\t", index=False)
    ts, P, df = scan(root, fmt, a.min_shalrt, tips, parts, a.step)
    df.to_csv(a.out + "/scan.tsv", sep="\t", index=False, float_format="%.4g")
    ct, ft, info = choose_levels(df, a.coarse_t, a.fine_t)
    print("levels", info)
    tc = ts[np.abs(ts - ct).argmin()]; tf = ts[np.abs(ts - ft).argmin()]
    cn, fn = max_clade(root, tc, fmt, a.min_shalrt), max_clade(root, tf, fmt, a.min_shalrt)
    cname, fname, leaf2c = name_levels(cn, fn)
    cnames = [cname[i] for i in range(len(cn))]; fnames = [fname[j] for j in range(len(fn))]
    leaf2f = {l.name: fnames[j] for j, f in enumerate(fn) for l in f.leaves}
    leaf2cn = {k: cnames[v] for k, v in leaf2c.items()}
    I = msa_identity(W + "align.trim.aln", tips)
    tt = tip_table(g, tp, set(tips))
    tt["coarse_cluster"] = tt.tip.map(leaf2cn).fillna("not in tree"); tt["fine_cluster"] = tt.tip.map(leaf2f).fillna("not in tree")
    tt["tree_order"] = tt.tip.map(tipidx)
    tt.to_csv(a.out + "/tip_clusters.tsv", sep="\t", index=False)
    cs = cluster_rows("coarse", cn, cnames, g, tt, I, tipidx, fmt); fs = cluster_rows("fine", fn, fnames, g, tt, I, tipidx, fmt)
    fs["coarse_parent"] = fs.cluster.str.extract(r"^(C\d+)")[0]
    cs.to_csv(a.out + "/cluster_summary_coarse.tsv", sep="\t", index=False, float_format="%.4g")
    fs.to_csv(a.out + "/cluster_summary_fine.tsv", sep="\t", index=False, float_format="%.4g")
    # tests
    tests = run_tests(tt, ["coarse", "fine"])
    tests.to_csv(a.out + "/tests.tsv", sep="\t", index=False, float_format="%.4g")
    # identity within vs between
    cl = np.array([leaf2cn[t] for t in tips]); fl = np.array([leaf2f[t] for t in tips])
    cprmask = np.array([not is_ref(t) for t in tips]); iu = np.triu_indices(len(tips), 1)
    same_c = (cl[:, None] == cl[None, :])[iu]; same_f = (fl[:, None] == fl[None, :])[iu]
    both_cpr = (cprmask[:, None] & cprmask[None, :])[iu]; iv = I[iu]
    bins = np.arange(0, 1.0001, 0.025); hrows = []
    for lab, m in (("within_fine", same_f), ("within_coarse_between_fine", same_c & ~same_f), ("between_coarse", ~same_c)):
        h, _ = np.histogram(iv[m & both_cpr & np.isfinite(iv)], bins)
        for k in range(len(h)): hrows.append({"class": lab, "identity_from": round(bins[k], 3), "identity_to": round(bins[k + 1], 3), "n_pairs": int(h[k])})
    pd.DataFrame(hrows).to_csv(a.out + "/identity_within_between.tsv", sep="\t", index=False)
    # comparison with the InDel-only view
    comp = []
    for lv, S_ in (("coarse", cs), ("fine", fs)):
        S2 = S_[S_.n_cpr_tips > 0]
        vc = S2.polymorphism_class.value_counts()
        comp.append({"level": lv, "n_clusters_with_cpr": len(S2), **{f"clusters_{k.replace(' ', '_')}": int(vc.get(k, 0)) for k in ("fixed only", "polymorphic only", "both")},
                     "tips_in_fixed_only": int(S2[S2.polymorphism_class == "fixed only"].n_cpr_tips.sum()),
                     "tips_in_polymorphic_only": int(S2[S2.polymorphism_class == "polymorphic only"].n_cpr_tips.sum()),
                     "tips_in_both": int(S2[S2.polymorphism_class == "both"].n_cpr_tips.sum()),
                     "fixed_genes_in_clusters_with_polymorphic": int(S2[S2.polymorphism_class == "both"].n_fixed_genes.sum()),
                     "fixed_genes_total": int(S2.n_fixed_genes.sum()), "polymorphic_genes_total": int(S2.n_polymorphic_genes.sum()),
                     "clusters_with_reference": int((S2.n_ref_tips > 0).sum()), "clusters_CPR_only": int((S2.n_ref_tips == 0).sum())})
    # InDel-only tree, recomputed: tips = polymorphic tips + references, same t, same support rule
    keepset = set(tt[(tt.polymorphic == "polymorphic") | (tt.reference == 1)].tip) & set(tips)
    pr = prune_tips(text, keepset); prepare(pr)
    for lv, t_, full in (("coarse", tc, cs), ("fine", tf, fs)):
        nodes = max_clade(pr, t_, fmt, a.min_shalrt)
        sz = [len([x for x in n.leaves if not is_ref(x.name)]) for n in nodes]
        comp.append({"level": f"{lv}_indel_only_tree_recomputed", "n_clusters_with_cpr": sum(1 for s in sz if s > 0),
                     "clusters_ge5_cpr_tips": sum(1 for s in sz if s >= 5), "n_tips": len(keepset)})
    pd.DataFrame(comp).to_csv(a.out + "/comparison_indel_only.tsv", sep="\t", index=False)
    info.update({"fmt": fmt, "n_tips": len(tips), "tree": a.tree, "coarse_n": len(cn), "fine_n": len(fn),
                 "coarse_sizes": sorted([len(c.leaves) for c in cn], reverse=True), "fine_sizes": sorted([len(c.leaves) for c in fn], reverse=True)})
    json.dump(info, open(a.out + "/levels.json", "w"), indent=1)
    print(json.dumps(info))
    print(cs[["cluster", "n_tips", "n_cpr_tips", "n_ref_tips", "n_genes", "stem_support", "median_identity_msa", "tRNA_target_majority", "tRNA_majority_share", "host_class_majority", "polymorphism_class"]].to_string())
    print(tests.to_string()); print(pd.DataFrame(comp).to_string())


if __name__ == "__main__":
    main()
