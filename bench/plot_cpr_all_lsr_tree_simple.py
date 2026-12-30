"""Figure: simplified CPR LSR tree. Point 1: five well supported CPR-only clusters, separate from known LSRs.
Point 2: the LOOT RNA (Rfam RF03000) is concentrated in the fine cluster C1b.
No integration-site ring: a fixed genome LSR has no breakpoint, "gene next to a tRNA" is not its target site, and in C1b
the two disagree (28 of 30 elements with a breakpoint are at a tRNA 3' end although 57 of 85 genes are not tRNA-adjacent).

usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_cpr_all_lsr_tree_simple.py \
         <rooted tree .nwk> <cluster dir> <W = cpr_all_lsr/2026-11-16> <figure dir>
  W/loot_complete/gene_loot.tsv comes from bench/cpr_all_lsr_loot_complete.py (genome-wide LOOT per gene).
Rings (inside to outside): cluster, LOOT RNA present (dark red).
Counting unit of panel b and of the tests = gene (genes.tsv through members.tsv to the representative tip).
Writes cpr_all_lsr_tree_simple.{pdf,png}, *_source_data.csv (one row per tip), *_genes_source_data.csv (one row per gene),
*_panel_b_source_data.csv, loot_before_after.tsv, tests.tsv.
"""
import collections, math, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.patches import Wedge, Patch
from scipy.stats import fisher_exact

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cpr_all_lsr_clusters import parse_newick, prepare   # noqa: E402
sys.setrecursionlimit(100000)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.5, "pdf.fonttype": 42, "ps.fonttype": 42})
MM = 1 / 25.4
MAJOR = ["C1", "C2", "C3", "C5", "C6"]
COL = {"C1": "#0072B2", "C2": "#D55E00", "C3": "#009E73", "C5": "#E69F00", "C6": "#CC79A7"}
OTHER, REF, MIXED, HIL = "#c4c4c4", "#111111", "#6e6e6e", "#F0E442"
SITE_ON, LOOT_ON, STATE_OFF = "#6A3D9A", "#A50F15", "#e4e4e4"   # ring 2 purple, ring 3 dark red: neither is a cluster colour
BCOL = {"C1a": "#0072B2", "C1b": "#0072B2", "C1c": "#0072B2", "C1 other": "#0072B2", "C2": "#D55E00", "C3": "#009E73", "C5": "#E69F00", "C6": "#CC79A7"}


def layout(root):
    leaves = root.leaves; n = len(leaves)
    ang = {id(l): 360.0 * i / n for i, l in enumerate(leaves)}; depth = {}
    def go(nd, d):
        depth[id(nd)] = d
        for k in nd.kids: go(k, d + k.len)
    go(root, 0.0)
    def an(nd):
        if not nd.kids: return ang[id(nd)]
        v = [an(k) for k in nd.kids]; ang[id(nd)] = 0.5 * (min(v) + max(v)); return ang[id(nd)]
    an(root)
    return ang, depth


def sup_txt(v):
    """stem support label: IQ-TREE "SH-aLRT/UFBoot" spelled out on two lines (one line is too wide: neighbouring
    labels collide and the right-hand ones leave the page), a single value (FastTree) as "support x" """
    v = str(v)
    return "SH-aLRT {}\nUFBoot {}".format(*v.split("/")) if "/" in v else "support " + v


def xy(r, a): return r * math.cos(math.radians(a)), r * math.sin(math.radians(a))


def build_tables(cdir, W):
    tt = pd.read_csv(cdir + "/tip_clusters.tsv", sep="\t", keep_default_na=False)
    tt = tt[tt.in_tree == 1].set_index("tip").rename(columns={"n_loot": "n_loot_old", "loot": "loot_old"})
    g = pd.read_csv(W + "/genes.tsv", sep="\t", keep_default_na=False)
    m = pd.read_csv(W + "/members.tsv", sep="\t").rename(columns={"rep": "tip"})
    gl = pd.read_csv(W + "/loot_complete/gene_loot.tsv", sep="\t", keep_default_na=False)
    g = g.merge(m, on="gene").merge(gl[["gene", "loot", "rule", "nearest_hit", "distance_bp"]], on="gene")
    g["loot_before"] = [int(x != "" and float(x) > 0) for x in g.loot_n]
    g["not_at_tRNA"] = 1 - g.at_tRNA.astype(int)
    g["coarse"] = g.tip.map(tt.coarse_cluster); g["fine"] = g.tip.map(tt.fine_cluster)
    g = g[g.tip.map(tt.reference) == 0].copy()
    def group(r):
        if r.coarse == "C1": return r.fine if r.fine in ("C1a", "C1b", "C1c") else "C1 other"
        return r.coarse if r.coarse in MAJOR else "other CPR"
    g["panel_group"] = g.apply(group, axis=1)
    # tip values: not at tRNA = more than half of the member genes not at a tRNA; LOOT = any member gene
    agg = g.groupby("tip").agg(n_genes_used=("gene", "size"), n_not_at_tRNA=("not_at_tRNA", "sum"), n_loot=("loot", "sum"),
                               n_loot_before=("loot_before", "sum"))
    agg["tie"] = (2 * agg.n_not_at_tRNA == agg.n_genes_used).astype(int)
    agg["tip_not_at_tRNA"] = (2 * agg.n_not_at_tRNA > agg.n_genes_used).astype(int)
    agg["tip_loot"] = (agg.n_loot > 0).astype(int)
    agg["tip_loot_before"] = (agg.n_loot_before > 0).astype(int)
    tt = tt.join(agg)
    return tt, g


def stats_tables(tt, g, fdir):
    cpr = g; out = []
    def fe(a, b, label, unit):
        t = [[a.sum(), len(a) - a.sum()], [b.sum(), len(b) - b.sum()]]
        o, p = fisher_exact(t)
        out.append(dict(test=label, unit=unit, C1b_yes=int(a.sum()), C1b_n=len(a), rest_yes=int(b.sum()), rest_n=len(b),
                        C1b_frac=round(a.mean(), 4), rest_frac=round(b.mean(), 4), odds_ratio=o, p_value=p))
    for col, lab in (("loot", "LOOT"),):
        a = cpr[cpr.panel_group == "C1b"][col]; b = cpr[cpr.panel_group != "C1b"][col]; fe(a, b, lab, "gene")
    tc = tt[(tt.reference == 0)]
    for col, lab in (("tip_loot", "LOOT"),):
        a = tc[tc.fine_cluster == "C1b"][col]; b = tc[tc.fine_cluster != "C1b"][col]; fe(a, b, lab, "representative tip")
    # C1b vs the rest of C1 too
    for col, lab in (("loot", "LOOT"),):
        a = cpr[cpr.panel_group == "C1b"][col]; b = cpr[(cpr.coarse == "C1") & (cpr.panel_group != "C1b")][col]
        fe(a, b, lab + " (C1b vs rest of C1)", "gene")
    ts = pd.DataFrame(out); ts.to_csv(fdir + "/tests.tsv", sep="\t", index=False)
    # before / after LOOT per group
    rows = []
    for k, d in g.groupby("panel_group"):
        t = tt[(tt.reference == 0)]
        rows.append(dict(group=k, n_genes=len(d), genes_loot_before=int(d.loot_before.sum()), genes_loot_after=int(d.loot.sum())))
    ba = pd.DataFrame(rows)
    tb = tt[tt.reference == 0].groupby("fine_cluster").agg(n_tips=("aa", "size"), tips_loot_before=("tip_loot_before", "sum"), tips_loot_after=("tip_loot", "sum"))
    tc2 = tt[tt.reference == 0].groupby("coarse_cluster").agg(n_tips=("aa", "size"), tips_loot_before=("tip_loot_before", "sum"), tips_loot_after=("tip_loot", "sum"))
    ba.to_csv(fdir + "/loot_before_after.tsv", sep="\t", index=False)
    with open(fdir + "/loot_before_after.tsv", "a") as f:
        f.write("\n# tips per coarse cluster\n"); tc2.to_csv(f, sep="\t")
        f.write("\n# tips per fine cluster (C1a, C1b, C1c)\n"); tb.loc[["C1a", "C1b", "C1c"]].to_csv(f, sep="\t")
    return ts, ba, tc2, tb


def panel_b_table(g):
    order = ["C1a", "C1b", "C1c", "C1 other", "C2", "C3", "C5", "C6"]
    rows = []
    for k in order:
        d = g[g.panel_group == k]
        rows.append(dict(group=k, n_genes=len(d), n_not_at_tRNA=int(d.not_at_tRNA.sum()), frac_not_at_tRNA=d.not_at_tRNA.mean(),
                         n_loot=int(d.loot.sum()), frac_loot=d.loot.mean()))
    return pd.DataFrame(rows)


def main():
    tree, cdir, W, fdir = sys.argv[1:5]; cdir = cdir.rstrip("/"); W = W.rstrip("/"); fdir = fdir.rstrip("/")
    os.makedirs(fdir, exist_ok=True)
    root = parse_newick(open(tree).read()); prepare(root)
    cs = pd.read_csv(cdir + "/cluster_summary_coarse.tsv", sep="\t", keep_default_na=False).set_index("cluster")
    fs = pd.read_csv(cdir + "/cluster_summary_fine.tsv", sep="\t", keep_default_na=False).set_index("cluster")
    tt, g = build_tables(cdir, W)
    ts, ba, tc2, tb = stats_tables(tt, g, fdir)
    pb = panel_b_table(g)
    ang, depth = layout(root); leaves = root.leaves; n = len(leaves); step = 360.0 / n
    dmax = max(depth[id(l)] for l in leaves)
    idx = {l.name: i for i, l in enumerate(leaves)}
    def kind(name):
        r = tt.loc[name]
        if r.reference == 1: return "ref"
        return r.coarse_cluster if r.coarse_cluster in MAJOR else "other"
    kc = {l.name: kind(l.name) for l in leaves}
    def colour(k): return REF if k == "ref" else OTHER if k == "other" else COL[k]
    # ---- geometry (mm)
    R_TREE = 38.0; sc = R_TREE / dmax
    g1 = (R_TREE + 3, R_TREE + 7.5); g2 = (g1[1] + 0.6, g1[1] + 5.1); R_END = g2[1]
    LIM = 91.5
    FW, FH = 183 * MM, 232 * MM
    fig = plt.figure(figsize=(FW, FH))
    ax = fig.add_axes([0, 0.345, 1, 0.655]); ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-LIM, LIM); ax.set_ylim(-LIM * 0.83, LIM * 0.83)
    # shaded sector behind the C1b clade
    b_idx = [idx[t] for t in tt.index[tt.fine_cluster == "C1b"] if t in idx]
    a0 = ang[id(leaves[min(b_idx)])] - step / 2; a1 = ang[id(leaves[max(b_idx)])] + step / 2
    ax.add_patch(Wedge((0, 0), R_END + 1.2, a0, a1, fc=HIL, ec="none", alpha=0.45, zorder=0))
    # branches
    segs, cols = [], []
    def ncolor(nd):
        ks = {kc[l.name] for l in nd.leaves}
        return colour(next(iter(ks))) if len(ks) == 1 else MIXED
    def draw(nd):
        r = depth[id(nd)] * sc
        if nd.kids:
            a = [ang[id(k)] for k in nd.kids]; amin, amax = min(a), max(a)
            th = np.radians(np.linspace(amin, amax, max(2, int((amax - amin) / 1.5) + 2)))
            segs.append(np.column_stack([r * np.cos(th), r * np.sin(th)])); cols.append(ncolor(nd))
            for k in nd.kids:
                rk = depth[id(k)] * sc; ak = ang[id(k)]
                segs.append(np.array([xy(r, ak), xy(rk, ak)])); cols.append(ncolor(k)); draw(k)
    draw(root)
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=0.4, capstyle="round", zorder=2))
    ax.add_collection(LineCollection([np.array([xy(depth[id(l)] * sc + 0.3, ang[id(l)]), xy(g1[0] - 0.4, ang[id(l)])]) for l in leaves],
                                     colors="#e6e6e6", linewidths=0.12, zorder=1))
    # rings
    P = collections.defaultdict(list); PC = collections.defaultdict(list)
    for l in leaves:
        r = tt.loc[l.name]; k = kc[l.name]; a_0 = ang[id(l)] - step / 2; a_1 = ang[id(l)] + step / 2 + 0.03
        for name, (ra, rb), c in (("1", g1, colour(k)),
                                  ("2", g2, "white" if k == "ref" else LOOT_ON if r.tip_loot == 1 else STATE_OFF)):
            P[name].append(Wedge((0, 0), rb, a_0, a_1, width=rb - ra)); PC[name].append(c)
    for name in "12":
        ax.add_collection(PatchCollection(P[name], facecolors=PC[name], edgecolors="none", linewidths=0, zorder=3))
    # arcs and labels
    def span(pred):
        ii = sorted(idx[t] for t in idx if pred(t)); return ii
    def arc(i0, i1, r, col, lw):
        th = np.radians(np.linspace(ang[id(leaves[i0])] - step / 2, ang[id(leaves[i1])] + step / 2, 60))
        ax.plot(r * np.cos(th), r * np.sin(th), color=col, lw=lw, solid_capstyle="butt", zorder=4)
    def label(a, r, text, col, size=6.5, weight="bold", ha=None):
        x, y = xy(r, a); c = math.cos(math.radians(a)); s = math.sin(math.radians(a))
        h = ha or ("left" if c > 0.35 else "right" if c < -0.35 else "center")
        v = "bottom" if s > 0.7 else "top" if s < -0.7 else "center"
        ax.text(x, y, text, ha=h, va=v, fontsize=size, color=col, fontweight=weight, linespacing=1.15, zorder=6)
    R_ARC = R_END + 2.2
    lab = {}
    for c in MAJOR:
        ii = span(lambda t, c=c: kc[t] == c); i0, i1 = min(ii), max(ii)
        arc(i0, i1, R_ARC, COL[c], 1.6)
        am = 0.5 * (ang[id(leaves[i0])] + ang[id(leaves[i1])])
        lab[c] = (am, f"{c}  ({int(cs.loc[c, 'n_tips'])} tips)\n{sup_txt(cs.loc[c, 'stem_support'])}")
    # C1 label: top, C1b label at its sector
    rr = R_END + 5.2
    for c in ("C1", "C2", "C3", "C5", "C6"):
        am, t = lab[c]
        if c == "C1": am = 100.0
        label(am, rr, t, COL[c])
    # C1b
    ib = span(lambda t: tt.loc[t].fine_cluster == "C1b"); amb = 0.5 * (ang[id(leaves[ib[0]])] + ang[id(leaves[ib[-1]])])
    arc(ib[0], ib[-1], R_ARC + 1.6, "#8a6d00", 1.6)
    label(amb, R_END + 5.2, f"C1b  ({int(fs.loc['C1b', 'n_tips'])} tips)\n{sup_txt(fs.loc['C1b', 'stem_support'])}", "#6b5500")
    # reference bracket (one arc per run of reference tips, one label)
    rt = span(lambda t: kc[t] == "ref"); runs = []
    for i in rt:
        if runs and i == runs[-1][1] + 1: runs[-1][1] = i
        else: runs.append([i, i])
    for i0, i1 in runs: arc(i0, i1, R_ARC, REF, 1.6)
    ar = 0.5 * (ang[id(leaves[rt[0]])] + ang[id(leaves[rt[-1]])])
    label(ar, R_END + 5.2, "known LSRs\n(Bxb1, phiC31, A118,\nTP901-1, SPbeta, TG1 ...)\n" + f"{len(rt)} tips", REF)
    # panel letters
    fig.text(0.005, 0.995, "a", fontsize=10, fontweight="bold", va="top")
    # legend in the upper-left corner of the tree axes
    lg = [Patch(fc=COL[c], label=f"{c}  CPR cluster") for c in MAJOR] + [Patch(fc=OTHER, label="other CPR (small clusters)"), Patch(fc=REF, label="known LSR"),
          Patch(fc=HIL, alpha=0.6, label="C1b sector")]
    l1 = fig.legend(handles=lg, loc="upper left", bbox_to_anchor=(0.01, 0.345), ncol=2, columnspacing=1.2, title="Ring 1 and branches: cluster", fontsize=6, title_fontsize=6.3,
                   frameon=False, handlelength=1.1, handleheight=0.9, labelspacing=0.25, borderaxespad=0.2, alignment="left")
    fig.add_artist(l1)
    lg3 = [Patch(fc=LOOT_ON, label="LOOT RNA present"), Patch(fc=STATE_OFF, label="absent")]
    fig.legend(handles=lg3, loc="upper left", bbox_to_anchor=(0.60, 0.345), title="Ring 2: LOOT RNA (Rfam RF03000)", fontsize=6, title_fontsize=6.3,
              frameon=False, handlelength=1.1, handleheight=0.9, labelspacing=0.25, borderaxespad=0.2, alignment="left")
    # ---- panel b
    bx = [fig.add_axes([0.30, 0.075, 0.45, 0.155])]
    fig.text(0.005, 0.245, "b", fontsize=10, fontweight="bold", va="top")
    y = np.arange(len(pb))[::-1]
    for a, col, ttl in zip(bx, ("frac_loot",), ("Genes with LOOT RNA (%)",)):
        a.barh(y, pb[col] * 100, color=[BCOL[k] for k in pb.group], height=0.7, edgecolor=["#8a6d00" if k == "C1b" else "none" for k in pb.group],
               linewidth=0.9, zorder=2)
        for yy, k in zip(y, pb.group):
            if k == "C1b": a.add_patch(plt.Rectangle((0, yy - 0.5), 100, 1.0, fc=HIL, ec="none", alpha=0.45, zorder=0))
        for yy, v, nn in zip(y, pb[col] * 100, pb["n_" + col[5:] if col == "frac_loot" else "n_not_at_tRNA"]):
            a.text(v + 1.5, yy, f"{v:.0f}% ({nn})", va="center", ha="left", fontsize=6, zorder=3)
        a.set_xlim(0, 125); a.set_xticks([0, 25, 50, 75, 100]); a.set_xlabel(ttl + "\ncounting unit: gene (number of genes in parentheses)", fontsize=6.3)
        a.set_ylim(-0.6, len(pb) - 0.4); a.tick_params(labelsize=6.3, length=2); a.spines[["top", "right"]].set_visible(False)
    bx[0].set_yticks(y); bx[0].set_yticklabels([f"{k} (n={n_})" for k, n_ in zip(pb.group, pb.n_genes)], fontsize=6.3)
    for ext in ("pdf", "png"): fig.savefig(f"{fdir}/cpr_all_lsr_tree_simple.{ext}", dpi=300)
    plt.close(fig)
    # ---- source data
    sd = tt.reset_index()[["tip", "reference", "aa", "tree_order", "coarse_cluster", "fine_cluster", "n_genes", "n_genes_used",
                           "n_loot_before", "tip_loot_before", "n_loot", "tip_loot"]].copy()
    sd["angle_deg"] = sd.tip.map(lambda t: round(ang[id(leaves[idx[t]])], 4))
    sd["ring1_class"] = sd.tip.map(kc)
    sd.loc[sd.reference == 1, ["tip_loot"]] = np.nan
    sd.sort_values("tree_order").to_csv(f"{fdir}/cpr_all_lsr_tree_simple_source_data.csv", index=False)
    g[["gene", "source", "genome", "tip", "coarse", "fine", "panel_group", "loot_before", "loot", "rule", "nearest_hit", "distance_bp"]].to_csv(
        f"{fdir}/cpr_all_lsr_tree_simple_genes_source_data.csv", index=False)
    pb = pb[[c for c in pb.columns if "tRNA" not in c]]
    pb.to_csv(f"{fdir}/cpr_all_lsr_tree_simple_panel_b_source_data.csv", index=False)
    print("figure:", f"{fdir}/cpr_all_lsr_tree_simple.png", "\nsource data:", f"{fdir}/cpr_all_lsr_tree_simple_source_data.csv")
    print(pb.to_string()); print(ts.to_string()); print(ba.to_string()); print(tc2.to_string()); print(tb.loc[["C1a", "C1b", "C1c"]].to_string())


if __name__ == "__main__":
    main()
