"""Figure: circular tree of the CPR + GTDB r226 large serine recombinase (LSR) set (shuai 2026-11-17).

usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_cpr_gtdb_lsr_tree.py \
         <rooted tree .nwk> <cluster dir> <work dir, e.g. cpr_all_lsr/2026-11-17_gtdb/t70> <figure dir> [--min-tips 40]
  cluster dir = output of bench/cpr_all_lsr_clusters.py on the tree (tip_clusters.tsv, cluster_summary_coarse.tsv) and
  old_vs_new.tsv of bench/cpr_gtdb_lsr_old_vs_new.py (earlier clusters keep their colour and are named
  "C1 (2026-11-16)"; without that file no earlier name is shown).
  work dir = genes.tsv + members.tsv (gene -> tip) of the tree set.
Branches and ring 1: new coarse cluster (the largest clusters coloured, the rest grey, known LSRs black). Ring 2: source of
the tip (a member gene of the HiFi set that lies in an InDel / HiFi genes only / GTDB genes only). Ring 3: host class
(GTDB class name of the majority of the member genes; HiFi-set classes Paceibacteria -> Minisyncoccia and ABY1 ->
Patescibacteriia, the classes of the same orders in GTDB r226; top classes coloured, the rest grey). Panel b: tips per
coloured cluster split by source.
Writes cpr_gtdb_lsr_tree.{png,pdf}, cpr_gtdb_lsr_tree_source_data.csv (one row per tip),
cpr_gtdb_lsr_tree_panel_b_source_data.csv. No tip labels.
"""
import collections, math, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.patches import Wedge, Patch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cpr_all_lsr_clusters import parse_newick, prepare   # noqa: E402
from plot_cpr_all_lsr_tree_simple import layout, xy      # noqa: E402
sys.setrecursionlimit(100000)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.5, "pdf.fonttype": 42, "ps.fonttype": 42})
MM = 1 / 25.4
OLD_COL = {"C1": "#0072B2", "C2": "#D55E00", "C3": "#009E73", "C5": "#E69F00", "C6": "#CC79A7"}
EXTRA_COL = ["#56B4E9", "#882255", "#999933", "#F0E442", "#117733", "#332288", "#AA4499", "#44AA99"]
OTHER, REF, MIXED = "#c4c4c4", "#111111", "#6e6e6e"
SRC_COL = {"InDel": "#A50F15", "HiFi genome only": "#6A3D9A", "GTDB only": "#e1e1e1"}
HOST_COL = ["#332288", "#88CCEE", "#44AA99", "#DDCC77", "#CC6677", "#AA4499"]
CLASS_MAP = {"Paceibacteria": "Minisyncoccia", "ABY1": "Patescibacteriia"}


def main():
    tree, cdir, wdir, fdir = sys.argv[1:5]
    min_tips = int(sys.argv[sys.argv.index("--min-tips") + 1]) if "--min-tips" in sys.argv else 40
    cdir, wdir, fdir = cdir.rstrip("/"), wdir.rstrip("/"), fdir.rstrip("/"); os.makedirs(fdir, exist_ok=True)
    root = parse_newick(open(tree).read()); prepare(root)
    tc = pd.read_csv(cdir + "/tip_clusters.tsv", sep="\t", keep_default_na=False).set_index("tip")
    cs = pd.read_csv(cdir + "/cluster_summary_coarse.tsv", sep="\t", keep_default_na=False).set_index("cluster")
    g = pd.read_csv(wdir + "/genes.tsv", sep="\t", keep_default_na=False)
    m = pd.read_csv(wdir + "/members.tsv", sep="\t").rename(columns={"rep": "tip"})
    g = g.merge(m, on="gene"); g["host"] = g.tax_class.replace(CLASS_MAP)
    g["hifi"] = (g.source != "gtdb").astype(int); g["indel"] = ((g.in_indel.astype(str) == "1") | (g.source == "indel_only")).astype(int)
    a = g.groupby("tip").agg(n_genes=("gene", "size"), n_hifi_genes=("hifi", "sum"), n_indel_genes=("indel", "sum"),
                             host_class=("host", lambda s: sorted(collections.Counter(s).items(), key=lambda kv: (-kv[1], kv[0]))[0][0]))
    a["source"] = np.where(a.n_indel_genes > 0, "InDel", np.where(a.n_hifi_genes > 0, "HiFi genome only", "GTDB only"))
    leaves = root.leaves; names = [l.name for l in leaves]
    ref = {n for n in names if n.startswith(("CLS_", "DUR_"))}
    t = pd.DataFrame({"tip": names}).set_index("tip")
    t["tree_order"] = range(len(names)); t["reference"] = [int(n in ref) for n in names]
    t["coarse_cluster"] = tc.coarse_cluster.reindex(t.index); t["fine_cluster"] = tc.fine_cluster.reindex(t.index)
    t = t.join(a)
    t.loc[t.reference == 1, ["source", "host_class"]] = ["known LSR", "known LSR"]
    # ---- cluster colours and names
    size = t[t.reference == 0].groupby("coarse_cluster").size()
    big = [c for c in size.sort_values(ascending=False).index if size[c] >= min_tips]
    corr = {}                      # old name -> new cluster (majority of the earlier tips)
    ovn = cdir + "/old_vs_new.tsv"
    if os.path.exists(ovn):
        ov = pd.read_csv(ovn, sep="\t").groupby(["old_coarse", "new_coarse"]).n_old_tips.sum().reset_index()
        for oc, d in ov.groupby("old_coarse"):
            if oc in OLD_COL:
                r = d.sort_values("n_old_tips", ascending=False).iloc[0]; corr[oc] = r.new_coarse
    new2old = collections.defaultdict(list)
    for oc, nc in corr.items(): new2old[nc].append(oc)
    col, lname = {}, {}
    ex = iter(EXTRA_COL)
    for c in big:
        if c in new2old:
            olds = sorted(new2old[c]); col[c] = OLD_COL[olds[0]]
            lname[c] = " + ".join(f"{o} (2026-11-16)" for o in olds) + f" = new {c}"
        else:
            col[c] = next(ex, OTHER); lname[c] = f"new {c}"
    for oc, nc in corr.items():                      # earlier cluster whose new cluster is below min_tips: still coloured
        if nc not in col: col[nc] = OLD_COL[oc]; lname[nc] = f"{oc} (2026-11-16) = new {nc}"; big.append(nc)
    kind = {n: ("ref" if n in ref else t.loc[n, "coarse_cluster"] if t.loc[n, "coarse_cluster"] in col else "other") for n in names}
    def colour(k): return REF if k == "ref" else OTHER if k == "other" else col[k]
    topc = [k for k, _ in collections.Counter(t[t.reference == 0].host_class).most_common(len(HOST_COL))]
    hc = {k: HOST_COL[i] for i, k in enumerate(topc)}
    ang, depth = layout(root); n = len(leaves); step = 360.0 / n
    dmax = max(depth[id(l)] for l in leaves); idx = {nm: i for i, nm in enumerate(names)}
    R_TREE = 36.0; sc = R_TREE / dmax
    g1 = (R_TREE + 2, R_TREE + 6); g2 = (g1[1] + 0.5, g1[1] + 4.5); g3 = (g2[1] + 0.5, g2[1] + 4.5); R_END = g3[1]
    LIM = 74
    fig = plt.figure(figsize=(183 * MM, 240 * MM))
    ax = fig.add_axes([0, 0.30, 1, 0.70]); ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-LIM, LIM); ax.set_ylim(-LIM, LIM)
    segs, cols = [], []
    def ncolor(nd):
        ks = {kind[l.name] for l in nd.leaves}
        return colour(next(iter(ks))) if len(ks) == 1 else MIXED
    def draw(nd):
        r = depth[id(nd)] * sc
        if nd.kids:
            aa = [ang[id(k)] for k in nd.kids]; amin, amax = min(aa), max(aa)
            th = np.radians(np.linspace(amin, amax, max(2, int((amax - amin) / 1.5) + 2)))
            segs.append(np.column_stack([r * np.cos(th), r * np.sin(th)])); cols.append(ncolor(nd))
            for k in nd.kids:
                rk = depth[id(k)] * sc; ak = ang[id(k)]
                segs.append(np.array([xy(r, ak), xy(rk, ak)])); cols.append(ncolor(k)); draw(k)
    draw(root)
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=0.3, capstyle="round", zorder=2))
    P = collections.defaultdict(list); PC = collections.defaultdict(list)
    for l in leaves:
        r = t.loc[l.name]; k = kind[l.name]; a0 = ang[id(l)] - step / 2; a1 = ang[id(l)] + step / 2 + 0.03
        rows = (("1", g1, colour(k)), ("2", g2, "white" if k == "ref" else SRC_COL[r.source]),
                ("3", g3, "white" if k == "ref" else hc.get(r.host_class, OTHER)))
        for nm, (ra, rb), c in rows:
            P[nm].append(Wedge((0, 0), rb, a0, a1, width=rb - ra)); PC[nm].append(c)
    for nm in "123": ax.add_collection(PatchCollection(P[nm], facecolors=PC[nm], edgecolors="none", linewidths=0, zorder=3))
    def arc(i0, i1, r, c, lw):
        th = np.radians(np.linspace(ang[id(leaves[i0])] - step / 2, ang[id(leaves[i1])] + step / 2, 60))
        ax.plot(r * np.cos(th), r * np.sin(th), color=c, lw=lw, solid_capstyle="butt", zorder=4)
    R_ARC = R_END + 1.6
    labels = []
    for c in big + ["ref"]:
        ii = sorted(idx[nm] for nm in names if kind[nm] == c)
        runs = []
        for i in ii:
            if runs and i == runs[-1][1] + 1: runs[-1][1] = i
            else: runs.append([i, i])
        run = max(runs, key=lambda r: r[1] - r[0])
        for i0, i1 in runs: arc(i0, i1, R_ARC, colour(c), 1.5)
        am = 0.5 * (ang[id(leaves[run[0]])] + ang[id(leaves[run[1]])])
        short = "known LSRs" if c == "ref" else (new2old[c][0] + " (2026-11-16)" if c in new2old else "new " + c)
        labels.append([am, short, colour(c) if c != "ref" else REF, run[1] - run[0] + 1])
    # label placement: sort by angle, push apart (>= 7 degrees)
    labels.sort(key=lambda x: x[0]); adj = [x[0] for x in labels]
    for _ in range(200):
        for i in range(1, len(adj)):
            if adj[i] - adj[i - 1] < 7.0: d = (7.0 - (adj[i] - adj[i - 1])) / 2; adj[i] += d; adj[i - 1] -= d
    for (am, s, c, _), a2 in zip(labels, adj):
        x, y = xy(R_ARC + 2.2, a2); cc = math.cos(math.radians(a2))
        ax.text(x, y, s, ha="left" if cc > 0.2 else "right" if cc < -0.2 else "center", va="center", fontsize=6.5, color=c,
                fontweight="bold", rotation=0, zorder=6)
    fig.text(0.005, 0.995, "a", fontsize=10, fontweight="bold", va="top")
    # legends
    def leg(handles, title, x, ncol=1):
        return fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(x, 0.30), title=title, fontsize=5.8, title_fontsize=6.2, frameon=False,
                          handlelength=1.1, handleheight=0.9, labelspacing=0.22, borderaxespad=0.2, alignment="left", ncol=ncol)
    cl = [Patch(fc=col[c], label=f"{lname[c]} ({int(size[c])})") for c in big] + [Patch(fc=OTHER, label="other CPR clusters"), Patch(fc=REF, label="known LSR")]
    fig.add_artist(leg(cl, "Ring 1, branches: coarse cluster (tips)", 0.005))
    fig.add_artist(leg([Patch(fc=SRC_COL[k], label=k) for k in SRC_COL], "Ring 2: source of the tip", 0.38))
    hl = [Patch(fc=hc[k], label=k) for k in topc] + [Patch(fc=OTHER, label="other classes")]
    fig.add_artist(leg(hl, "Ring 3: host class (GTDB)", 0.62))
    # ---- panel b
    bx = fig.add_axes([0.33, 0.05, 0.60, 0.115])
    fig.text(0.30, 0.172, "b", fontsize=10, fontweight="bold", va="top")
    grp = big + ["other"]
    pb = []
    for c in grp:
        d = t[(t.reference == 0) & (t.coarse_cluster == c)] if c != "other" else t[(t.reference == 0) & (~t.coarse_cluster.isin(big))]
        r = {"cluster": c if c == "other" else lname[c], "new_cluster": c, "n_tips": len(d)}
        r.update({k: int((d.source == k).sum()) for k in SRC_COL}); pb.append(r)
    pb = pd.DataFrame(pb); y = np.arange(len(pb))[::-1]; left = np.zeros(len(pb))
    for k in SRC_COL:
        bx.barh(y, pb[k], left=left, color=SRC_COL[k], height=0.7, edgecolor="#777777" if k == "GTDB only" else "none", linewidth=0.3); left += pb[k].values
    for yy, v in zip(y, pb.n_tips): bx.text(v + max(pb.n_tips) * 0.01, yy, str(v), va="center", fontsize=5.8)
    bx.set_yticks(y); bx.set_yticklabels([(c.split(" = ")[0] if " = " in c else c) for c in pb.cluster], fontsize=5.8)
    bx.set_xlabel("tips (representatives)", fontsize=6.3); bx.tick_params(labelsize=5.8, length=2); bx.spines[["top", "right"]].set_visible(False)
    bx.set_xlim(0, max(pb.n_tips) * 1.15)
    for ext in ("png", "pdf"): fig.savefig(f"{fdir}/cpr_gtdb_lsr_tree.{ext}", dpi=300)
    plt.close(fig)
    sd = t.reset_index()
    sd["angle_deg"] = sd.tip.map(lambda x: round(ang[id(leaves[idx[x]])], 4))
    sd["ring1_group"] = sd.tip.map(lambda x: lname.get(kind[x], kind[x]) if kind[x] not in ("ref", "other") else kind[x])
    sd["ring3_group"] = [("known LSR" if r.reference else r.host_class if r.host_class in hc else "other classes") for r in sd.itertuples()]
    sd.to_csv(f"{fdir}/cpr_gtdb_lsr_tree_source_data.csv", index=False)
    pb.to_csv(f"{fdir}/cpr_gtdb_lsr_tree_panel_b_source_data.csv", index=False)
    print(pb.to_string()); print("host classes coloured:", topc); print("cluster names:", lname)


if __name__ == "__main__":
    main()
