"""Figure cpr_genome_tree: species tree of the 95 circular complete CPR genomes of release 2026-11-11 with the number of
LSR insertion sites of each genome (shuai 2026-11-11; data bench/cpr_genome_tree_data.py, tree job
scripts/run_cpr_genome_tree_slurm.sh).
Tree: GTDB-Tk bac120 markers (r232, canonical mask), IQ-TREE 3 (ModelFinder, UFBoot 1000), rooted on six Chloroflexota
and Cyanobacteriota genomes (removed). Branches coloured by GTDB class where a whole clade is one class; dots = UFBoot
>= 90; marker = habitat; bracket = genomes of one organism (ANI >= 99 %) from several samples.
Bars: LSR insertion sites = loci with Finddel complete INS / DEL / REP records (>= 500 bp) of an LSR element, records
sharing a breakpoint within 30 bp being one site; dark = at the 3' end of a tRNA. Only sites that are polymorphic in
the genome's own sample are seen, so the second panel gives the LSR genes of the reference genome; dark = the gene's
3' end within 300 bp of the 3' end of a tRNA gene (tRNAscan-SE).
Reads only cpr_genome_tree_source_data.csv (one row per genome) and cpr_genome_tree_source_data_tree.csv (one row per
node).
usage: python bench/plot_cpr_genome_tree.py [figure dir] [--reps]   (env sv_bench; --reps = one genome per ANI >= 99 %
cluster, with that genome's own counts)"""
import sys, collections, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
plt.rcParams.update({"font.size": 5.5, "font.family": "DejaVu Sans", "pdf.fonttype": 42})
args = [a for a in sys.argv[1:] if not a.startswith("--")]
REPS = "--reps" in sys.argv
D = args[0] if args else "/groups/banfield/projects/multienv/findel/bench/figures/cpr_genome_tree"
G = pd.read_csv(f"{D}/cpr_genome_tree_source_data.csv", dtype=str).fillna("")
for c in ("n_lsr_sites", "n_lsr_sites_tRNA_3prime_end", "n_lsr_sites_other", "n_lsr_genes", "n_lsr_genes_at_tRNA",
          "n_lsr_genes_other", "ani99_cluster_size"):
    G[c] = G[c].astype(int)
T = pd.read_csv(f"{D}/cpr_genome_tree_source_data_tree.csv", dtype=str).fillna("")
T["length"] = T.length.astype(float)
classes = [c for c, _ in collections.Counter(G.tax_class).most_common()]   # of all genomes: one colour per class in both versions
if REPS:   # keep the representative of every ANI cluster; a node left with one child is merged into it
    G = G[G.genome_id == G.ani99_cluster].reset_index(drop=True)
    keep = set(G.genome_id)
    while True:
        par = collections.Counter(T.parent)
        drop = set(T.node[(T.tip == "") & ~T.node.isin(par)]) | set(T.node[(T.tip != "") & ~T.tip.isin(keep)])
        if drop:
            T = T[~T.node.isin(drop)]; continue
        one = [n for n in T.node[T.tip == ""] if par[n] == 1]
        if not one: break
        n = one[0]; r = T[T.node == n].iloc[0]; k = T.index[T.parent == n][0]
        T.loc[k, "length"] += r.length; T.loc[k, "parent"] = r.parent; T = T[T.node != n]
    T = T.reset_index(drop=True)
g = G.set_index("genome_id")
# Okabe-Ito; classes ordered by number of genomes, the yellow darkened for thin lines
PAL = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#B59F00", "#000000"]
COL = dict(zip(classes, PAL)); MIXED = "#7F7F7F"
HAB = {"mine": ("o", "mine (CoronaMine)"), "soil": ("s", "soil"), "rice": ("^", "rice field (RES)")}
def hab(h): return "mine" if h.startswith("mine") else "rice" if h.startswith("rice") else "soil"
DARK, LIGHT = "#3B3B3B", "#B8B8B8"

kids = collections.defaultdict(list); row = {r.node: r for r in T.itertuples()}
root = T.loc[T.parent == "", "node"].iloc[0]
for r in T.itertuples():
    if r.parent: kids[r.parent].append(r.node)
ntip, cls = {}, {}
def count(v):
    if not kids[v]:
        ntip[v] = 1; cls[v] = g.tax_class[row[v].tip]
    else:
        ntip[v] = sum(count(k) for k in kids[v]); s = {cls[k] for k in kids[v]}
        cls[v] = s.pop() if len(s) == 1 else ""
    return ntip[v]
sys.setrecursionlimit(10000); count(root)
for v in kids: kids[v].sort(key=lambda k: ntip[k])   # ladderize
x, y, order = {}, {}, []
def place(v, x0):
    x[v] = x0 + row[v].length
    if not kids[v]:
        y[v] = len(order); order.append(v)
    else:
        for k in kids[v]: place(k, x[v])
        y[v] = (y[kids[v][0]] + y[kids[v][-1]]) / 2
place(root, 0.0)
n = len(order); depth = max(x.values())

# one axes in mm (x) and tip rows (y)
PITCH = 2.25; TOP, BOT = 9.0, 18.0   # mm
Wmm, Hmm = 183.0, n * PITCH + TOP + BOT
X_TREE0, X_TREE1, X_MARK, X_ID, X_TAX, X_ANI = 2.5, 43, 45.5, 47.5, 80, 133.5
PANELS = [("LSR insertion\nsites", "n_lsr_sites_tRNA_3prime_end", "n_lsr_sites_other", 137.5, 154.5),
          ("LSR genes", "n_lsr_genes_at_tRNA", "n_lsr_genes_other", 161.5, 177.5)]   # title, dark, light, x0, x1 (mm)
fig = plt.figure(figsize=(Wmm / 25.4, Hmm / 25.4))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, Wmm); ax.set_ylim(n - 0.5 + BOT / PITCH, -0.5 - TOP / PITCH); ax.axis("off")
sx = (X_TREE1 - X_TREE0) / depth
def X(v): return X_TREE0 + x[v] * sx
for v in T.node:
    c = COL[cls[v]] if cls[v] else MIXED
    xp = X(row[v].parent) if row[v].parent else X_TREE0 - 1.2
    ax.plot([xp, X(v)], [y[v], y[v]], color=c, lw=0.6, solid_capstyle="butt", zorder=2)
    if kids[v]:
        ax.plot([X(v), X(v)], [y[kids[v][0]], y[kids[v][-1]]], color=c, lw=0.6, zorder=2)
        try: ok = float(row[v].ufboot) >= 90
        except ValueError: ok = False
        if ok: ax.plot(X(v), y[v], "o", ms=1.5, color="black", mec="none", zorder=3)
scale = {}
for title, ca, cb, x0, x1 in PANELS:
    smax = max(int((G[ca] + G[cb]).max()), 1); bx = scale[title] = (x1 - x0) / smax
    for t in range(0, smax + 1, 4 if smax <= 12 else 5):
        ax.plot([x0 + t * bx] * 2, [-0.7, n - 0.3], color="#D9D9D9" if t else "#4D4D4D", lw=0.4, zorder=1)
        for yy, va in ((-0.9, "bottom"), (n - 0.1, "top")): ax.text(x0 + t * bx, yy, str(t), ha="center", va=va, fontsize=5)
for i, v in enumerate(order):
    r = g.loc[row[v].tip]
    ax.plot([X(v) + 0.5, X_MARK - 1.3], [i, i], color="#C8C8C8", lw=0.3, ls=(0, (1, 2)), zorder=1)
    ax.plot(X_MARK, i, HAB[hab(r.habitat)][0], ms=2.6, color="white", mec="#333333", mew=0.5, zorder=3)
    ax.text(X_ID, i, row[v].tip.replace("_MG_PACBIO", ""), va="center", ha="left", fontsize=5, color=COL[r.tax_class])
    ax.text(X_TAX, i, "; ".join(t for t in (r.tax_order, r.tax_family, r.tax_genus) if t), va="center", ha="left",
            fontsize=4.8, color="#444444")
    for title, ca, cb, x0, x1 in PANELS:
        a, b, bx = r[ca], r[cb], scale[title]
        ax.barh(i, a * bx, left=x0, height=0.72, color=DARK, lw=0, zorder=2)
        ax.barh(i, b * bx, left=x0 + a * bx, height=0.72, color=LIGHT, lw=0, zorder=2)
        ax.text(x0 + (a + b) * bx + 0.6, i, str(a + b), va="center", ha="left", fontsize=5,
                color="black" if a + b else "#A0A0A0")
# one organism in several samples: a bracket over each run of neighbouring tips of one ANI cluster
tipy = {row[v].tip: i for i, v in enumerate(order)}
for k, sub in G[G.ani99_cluster_size > 1].groupby("ani99_cluster"):
    ys = sorted(tipy[t] for t in sub.genome_id); run = [ys[0]]
    for q in ys[1:] + [None]:
        if q is not None and q == run[-1] + 1: run.append(q); continue
        if len(run) > 1:
            ax.plot([X_ANI - 0.8, X_ANI, X_ANI, X_ANI - 0.8], [run[0] - 0.3, run[0] - 0.3, run[-1] + 0.3, run[-1] + 0.3],
                    color="#333333", lw=0.5, zorder=2)
        run = [q]
hy = -0.5 - 5.2 / PITCH
for title, ca, cb, x0, x1 in PANELS:
    ax.text((x0 + x1) / 2, hy, title, ha="center", va="center", fontsize=6, fontweight="bold")
ax.text(X_ID, hy, "genome", ha="left", va="center", fontsize=6, fontweight="bold")
ax.text(X_TAX, hy, "GTDB order; family; genus", ha="left", va="center", fontsize=6, fontweight="bold")
if not REPS: ax.text(X_ANI, hy, "same\norganism", ha="center", va="center", fontsize=5)
# scale bar and legends below the tree
sb = 0.2; yb = n - 0.5 + 3.0 / PITCH
ax.plot([X_TREE0, X_TREE0 + sb * sx], [yb, yb], color="black", lw=0.7)
ax.text(X_TREE0 + sb * sx + 1, yb, f"{sb} substitutions per site", ha="left", va="center", fontsize=5)
h1 = [Line2D([], [], color=COL[c], lw=1.4, label=f"{c} ({(G.tax_class == c).sum()})") for c in classes]
h1.append(Line2D([], [], color=MIXED, lw=1.4, label="several classes"))
h1.append(Line2D([], [], color="black", marker="o", ms=2, lw=0, label="UFBoot >= 90"))
fig.legend(handles=h1, loc="lower left", bbox_to_anchor=(0.005, 0.5 / Hmm), frameon=False, fontsize=5, ncol=3,
           title="GTDB r232 class (genomes)", title_fontsize=5.5, handlelength=1.6, labelspacing=0.25, columnspacing=1.0,
           alignment="left")
h2 = [Line2D([], [], marker=m, ms=3, color="white", mec="#333333", mew=0.5, lw=0,
             label=f"{lab} ({(G.habitat.map(hab) == k).sum()})") for k, (m, lab) in HAB.items()]
h3 = [Patch(color=DARK, label="at the 3' end of a tRNA"), Patch(color=LIGHT, label="elsewhere")]
fig.legend(handles=h2, loc="lower left", bbox_to_anchor=(0.50, 0.5 / Hmm), frameon=False, fontsize=5, ncol=1,
           title="habitat (genomes)", title_fontsize=5.5, labelspacing=0.25, handletextpad=0.3, alignment="left")
fig.legend(handles=h3, loc="lower right", bbox_to_anchor=(0.995, 0.5 / Hmm), frameon=False, fontsize=5, ncol=1,
           title="LSR insertion sites, LSR genes", title_fontsize=5.5, labelspacing=0.25, handlelength=1.2, alignment="left")
stem = f"{D}/cpr_genome_tree" + ("_reps" if REPS else "")
fig.savefig(stem + ".pdf"); fig.savefig(stem + ".png", dpi=300)
print(stem + ".pdf"); print(stem + ".png"); print(f"{D}/cpr_genome_tree_source_data.csv")
print(f"tips {n}; genomes with >= 1 LSR insertion site {(G.n_lsr_sites > 0).sum()}; sites {G.n_lsr_sites.sum()} "
      f"({G.n_lsr_sites_tRNA_3prime_end.sum()} at the 3' end of a tRNA); max per genome {G.n_lsr_sites.max()} "
      f"({', '.join(G.genome_id[G.n_lsr_sites == G.n_lsr_sites.max()])}); genomes with an LSR gene "
      f"{(G.n_lsr_genes > 0).sum()}, LSR genes {G.n_lsr_genes.sum()} ({G.n_lsr_genes_at_tRNA.sum()} at the 3' end of a tRNA)")
print(G.groupby("tax_class").agg(genomes=("genome_id", "size"), with_site=("n_lsr_sites", lambda s: int((s > 0).sum())),
                                 sites=("n_lsr_sites", "sum"), lsr_genes=("n_lsr_genes", "sum"),
                                 lsr_genes_at_tRNA=("n_lsr_genes_at_tRNA", "sum")).to_string())
