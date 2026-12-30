#!/usr/bin/env python
"""Figure: the protein tree of ALL large serine recombinases (LSR) of the circular genomes of release complete_indels_2026-11-20
(bench/all_genome_lsr_tree.py), a circular tree without a title (panel-ready, 180 mm wide).

Branches are coloured by host group (an internal branch gets a group when all tips below it agree, else grey). Rings outside
the tips, inner to outer: (1) host group of the tip; (2) status: LSR on an InDel (polymorphic) that is also a tip of the current
InDel-only tree (Figure 3 supp 4), LSR on an InDel that is new in this tree, LSR of a genome only (invisible in an InDel-only
tree); (3) at a tRNA 3' end (majority of the member genes); (4) bars scaled by log2 of the number of member genes
(the tip is a cluster at 95 % identity).
Reads: <tree dir>/lsr_tree.rooted.nwk and lsr_tree_tips.tsv. Writes to --fig-dir: all_genome_lsr_tree.pdf / .png (300 dpi),
all_genome_lsr_tree_source_data.csv (one row per tip, every plotted value), README.md, COMMAND.txt.
usage (env sv_bench): python bench/plot_all_genome_lsr_tree.py [--tree-dir D] [--fig-dir D] [--repo-copy D]
"""
import argparse
import collections
import csv
import itertools
import math
import os
import shlex
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Wedge

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from release_stats import GROUP_COLORS  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
csv.field_size_limit(10 ** 9)
plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "ps.fonttype": 42})
MM = 1 / 25.4
INK = "#222222"
GCOL = {**GROUP_COLORS, "mixed": "#000000"}
LABEL = {"CPR": "CPR", "bacteria (other)": "other bacteria", "DPANN": "DPANN", "archaea (other)": "other archaea",
         "virus": "virus", "mixed": "mixed"}
ORDER = ["CPR", "bacteria (other)", "DPANN", "archaea (other)", "virus", "mixed"]
STAT = {"InDel, in the current tree": "#E6B800", "InDel, new tip": "#7B3294", "genome only": "#E8E8E8"}
TRNA_C = "#117733"
BAR_C = "#4D4D4D"


def read_newick(path):
    from Bio import Phylo
    sys.setrecursionlimit(100000)
    tree = Phylo.read(path, "newick")

    def conv(c, r):
        n = dict(name=c.name, ch=[], r=r + (c.branch_length or 0.0), sup=c.confidence)
        n["ch"] = [conv(x, n["r"]) for x in c.clades]
        return n
    root = conv(tree.root, 0.0)
    root["r"] = 0.0
    root["ch"] = [conv(x, 0.0) for x in tree.root.clades]
    return root


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tree-dir", default=f"{F}/all_genome_lsr_tree/2026-11-21")
    ap.add_argument("--fig-dir", default=f"{F}/bench/figures/all_genome_lsr_tree")
    ap.add_argument("--repo-copy", default="")
    ap.add_argument("--no-rotate", action="store_true", help="keep the stored child order of the newick")
    ap.add_argument("--name", default="all_genome_lsr_tree", help="basename of the figure and source data files")
    ap.add_argument("--method", default="catalytic domain, FastTree -lg -gamma, midpoint root",
                    help="how the tree was built (README text)")
    ap.add_argument("--support", default="FastTree support", help="what the node support values are (README text)")
    ap.add_argument("--build-command", default="", help="the command line(s) that built --tree-dir (COMMAND.txt); "
                    "default: the catalytic-domain builder bench/all_genome_lsr_tree.py")
    a = ap.parse_args()
    D = a.fig_dir
    os.makedirs(D, exist_ok=True)
    tips = {r["tip"]: r for r in csv.DictReader(open(f"{a.tree_dir}/lsr_tree_tips.tsv"), delimiter="\t") if r["in_tree"] == "1"}
    root = read_newick(f"{a.tree_dir}/lsr_tree.rooted.nwk")

    cprstate = lambda n: int(tips[n["name"]]["host_group"] in ("CPR", "mixed"))  # noqa: E731  (rotation: mixed counts as CPR)

    def tree_leaves(n):
        return [n] if not n["ch"] else [x for c in n["ch"] for x in tree_leaves(c)]

    def circ_stats(seq):
        ch = sum(seq[i] != seq[i - 1] for i in range(len(seq)))
        runs = sum(seq[i] == 1 and seq[i - 1] == 0 for i in range(len(seq))) or int(all(seq))
        return ch, runs

    def tables(n):
        """tab[(state of the first tip, state of the last tip)] = (min changes inside the leaf sequence, (child order, child keys))."""
        if not n["ch"]:
            s_ = cprstate(n)
            n["tab"] = {(s_, s_): (0, None)}
            n["nc"], n["nl"] = s_, 1
            return
        for c in n["ch"]:
            tables(c)
        n["nc"], n["nl"] = sum(c["nc"] for c in n["ch"]), sum(c["nl"] for c in n["ch"])
        k = len(n["ch"])
        perms = (itertools.permutations(range(k)) if k <= 6 else
                 [sorted(range(k), key=lambda i: (n["ch"][i]["nc"] / n["ch"][i]["nl"], i))])
        best = {}
        for perm in perms:
            cur = {key: (v[0], [key]) for key, v in n["ch"][perm[0]]["tab"].items()}
            for ci in perm[1:]:
                nxt = {}
                for (f, l), (cost, pairs) in sorted(cur.items()):
                    for (a_, b_), (cc, _) in sorted(n["ch"][ci]["tab"].items()):
                        key, v = (f, b_), cost + cc + (l != a_)
                        if key not in nxt or v < nxt[key][0]:
                            nxt[key] = (v, pairs + [(a_, b_)])
                cur = nxt
            for key, (cost, pairs) in sorted(cur.items()):
                if key not in best or cost < best[key][0]:       # strict: ties keep the earlier (stored) order
                    best[key] = (cost, (perm, pairs))
        n["tab"] = best

    def apply(n, key):
        if not n["ch"]:
            return
        perm, pairs = n["tab"][key][1]
        old = n["ch"]
        n["ch"] = [old[i] for i in perm]
        for c, pk in zip(n["ch"], pairs):
            apply(c, pk)

    before = [cprstate(x) for x in tree_leaves(root)]
    if not a.no_rotate:
        tables(root)
        key = min(sorted(root["tab"]), key=lambda k_: root["tab"][k_][0] + (k_[0] != k_[1]))
        apply(root, key)
    leaves = tree_leaves(root)
    assert {n["name"] for n in leaves} == set(tips), "tree and tips table differ"
    seq = [cprstate(x) for x in leaves]
    (ch0, ru0), (ch1, ru1) = circ_stats(before), circ_stats(seq)
    print(f"host-state changes between neighbouring tips around the circle (mixed = CPR): stored order {ch0}, "
          f"{'unchanged' if a.no_rotate else 'after rotation'} {ch1}; CPR runs {ru0} -> {ru1}")
    # start angle: the largest CPR arc centred at 270 deg
    nl = len(leaves)
    step = 360.0 / nl
    starts = [i for i in range(nl) if seq[i] == 1 and seq[i - 1] == 0]
    runs = []
    for st in starts:
        j = 0
        while seq[(st + j) % nl] == 1:
            j += 1
        runs.append((j, st))
    cen = 0.0
    if runs:
        ln, st = max(runs, key=lambda x: (x[0], -x[1]))
        cen = st + (ln - 1) / 2
    for i, n in enumerate(leaves):
        n["i"] = i
        n["a"] = 270.0 + (i - cen) * step          # unwrapped: contiguous index ranges are contiguous angle ranges

    def place(n, par=None):
        n["par"] = par
        if n["ch"]:
            for c in n["ch"]:
                place(c, n)
            n["a"] = (min(c["a"] for c in n["ch"]) + max(c["a"] for c in n["ch"])) / 2
            n["g"] = {g for c in n["ch"] for g in c["g"]}
            n["lo"], n["hi"] = min(c["lo"] for c in n["ch"]), max(c["hi"] for c in n["ch"])
            n["ncpr"] = sum(c["ncpr"] for c in n["ch"])
        else:
            n["g"] = {tips[n["name"]]["host_group"]}
            n["lo"] = n["hi"] = n["i"]
            n["ncpr"] = int(tips[n["name"]]["host_group"] == "CPR")     # clades: mixed counts as not CPR (builder rule)
    place(root)

    # the host-majority clades of the builder (maximal, >= 10 tips, >= 85 % of one state), recomputed from the tree
    allnodes = []

    def walk(n):
        allnodes.append(n)
        for c in n["ch"]:
            walk(c)
    walk(root)
    qual = {}
    for n in allnodes:
        sz = n["hi"] - n["lo"] + 1
        if n["ch"] and sz >= 10:
            for state, cnt in (("CPR", n["ncpr"]), ("not CPR", sz - n["ncpr"])):
                if cnt >= 0.85 * sz:
                    qual[(id(n), state)] = (n, state, cnt, sz)
    clades = []
    for (nid, state), (n, _, cnt, sz) in qual.items():
        a_, anc = n["par"], False
        while a_ is not None:
            if (id(a_), state) in qual:
                anc = True
                break
            a_ = a_["par"]
        if not anc:
            assert n["hi"] - n["lo"] + 1 == sz == sum(1 for x in leaves if n["lo"] <= x["i"] <= n["hi"]), "a clade is not one arc"
            clades.append(dict(node=n, state=state, n=sz, nmaj=cnt, sup=n["sup"]))
    ref = {(int(r["n_tips"]), r["majority"], round(float(r["stem_support"]), 4)): r["clade"]
           for r in csv.DictReader(open(f"{a.tree_dir}/clades.tsv"), delimiter="\t")}
    assert len(clades) == len(ref), (len(clades), len(ref))        # every clade of clades.tsv, keys unique
    for c in clades:
        c["id"] = ref[(c["n"], c["state"], round(float(c["sup"]), 4))]       # KeyError = differs from clades.tsv
    clades.sort(key=lambda c: -c["n"])
    stem_ids = {id(c["node"]) for c in clades}
    cl_of = {}
    for c in clades:
        for x in leaves:
            if c["node"]["lo"] <= x["i"] <= c["node"]["hi"]:
                cl_of[x["name"]] = c["id"]
    rmax = max(n["r"] for n in leaves)
    xy = lambda r, an: (r * math.cos(math.radians(an)), r * math.sin(math.radians(an)))  # noqa: E731

    segs, cols, lws = [], [], []

    def col(n):
        return GCOL[next(iter(n["g"]))] if len(n["g"]) == 1 else "#BBBBBB"

    def draw(n):
        for c in n["ch"]:
            segs.append([xy(n["r"], c["a"]), xy(c["r"], c["a"])])
            cols.append(col(c))
            lws.append(0.7 if id(c) in stem_ids else 0.35)
            draw(c)
        if n["ch"]:
            a0, a1 = min(c["a"] for c in n["ch"]), max(c["a"] for c in n["ch"])
            if a1 > a0:
                segs.append([xy(n["r"], a0 + (a1 - a0) * k / 12) for k in range(13)])
                cols.append(col(n))
                lws.append(0.35)
    draw(root)

    W = 180.0
    fig = plt.figure(figsize=(W * MM, W * MM))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_aspect("equal")
    ax.axis("off")
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=lws, capstyle="round"))
    # rings
    r0 = rmax * 1.02
    w = rmax * 0.055
    gap = rmax * 0.012
    bar0 = r0 + 3 * (w + gap)
    barmax = rmax * 0.22
    maxn = max(int(t["n_genes"]) for t in tips.values())
    scale = lambda n: barmax * math.log2(n) / math.log2(maxn) if n > 1 else barmax * 0.04  # noqa: E731
    patches = {k: [] for k in ("g", "s", "t", "b")}
    pcol = {k: [] for k in patches}
    src = []
    for n in leaves:
        t = tips[n["name"]]
        an = n["a"]
        hg = t["host_group"]
        status = ("InDel, in the current tree" if t["in_current_tree"] == "1" else "InDel, new tip") if t["status"] == "InDel" else "genome only"
        trna = int(t["at_tRNA"])
        ng = int(t["n_genes"])
        h = scale(ng)
        a0, a1 = an - step / 2, an + step / 2
        patches["g"].append(Wedge((0, 0), r0 + w, a0, a1, width=w)); pcol["g"].append(GCOL[hg])
        patches["s"].append(Wedge((0, 0), r0 + 2 * w + gap, a0, a1, width=w)); pcol["s"].append(STAT[status])
        if trna:
            patches["t"].append(Wedge((0, 0), r0 + 3 * w + 2 * gap, a0, a1, width=w)); pcol["t"].append(TRNA_C)
        patches["b"].append(Wedge((0, 0), bar0 + h, a0, a1, width=h)); pcol["b"].append(BAR_C)
        # faint guide from the tip to the rings
        segs_g = [xy(n["r"], an), xy(r0, an)]
        ax.plot([segs_g[0][0], segs_g[1][0]], [segs_g[0][1], segs_g[1][1]], color="#E6E6E6", lw=0.15, zorder=0)
        src.append(dict(tip=n["name"], clade=cl_of.get(n["name"], ""), tip_order=n["i"], angle_deg=round(an % 360, 4), tip_radius=round(n["r"], 6), host_group=hg, status=status,
                        at_tRNA_majority=trna, n_genes=ng, bar_height=round(h / barmax, 4), n_genomes=t["n_genomes"],
                        n_genome_genes=t["n_genome_genes"], n_indel_only=t["n_indel_only"], n_in_indel=t["n_in_indel"],
                        in_current_tree=t["in_current_tree"], host_groups=t["host_groups"], phyla=t["phyla"], aa=t["aa"]))
    for k in patches:
        ax.add_collection(PatchCollection(patches[k], facecolors=pcol[k], edgecolors="none", linewidths=0))
    r_arc = bar0 + barmax * 1.06
    lim = r_arc * 1.36
    rng = lambda c: (c["node"]["a"] if False else min(x["a"] for x in leaves if c["node"]["lo"] <= x["i"] <= c["node"]["hi"]) - step / 2,  # noqa: E731
                     max(x["a"] for x in leaves if c["node"]["lo"] <= x["i"] <= c["node"]["hi"]) + step / 2)
    labs = []
    for c in clades:
        a0_, a1_ = rng(c)
        cc = GCOL["CPR"] if c["state"] == "CPR" else "#555555"
        pts = [xy(r_arc, a0_ + (a1_ - a0_) * k / 60) for k in range(61)]
        ax.plot([q[0] for q in pts], [q[1] for q in pts], color=cc, lw=1.8, solid_capstyle="butt")
        c["a0"], c["a1"] = a0_, a1_
        big = c["n"] >= 30
        txt = (f"{c['id']}\n{c['n']} tips, {100 * c['nmaj'] / c['n']:.0f} % {c['state']}\nsupport {c['sup']:g}" if big else c["id"])
        labs.append(dict(am=(a0_ + a1_) / 2, txt=txt, cc=cc, sep=12.0 if big else 4.4))
    labs.sort(key=lambda d: d["am"])
    prev = None
    for d in labs:                      # labels pushed apart along the circle (a leader line joins them to the arc)
        d["la"] = d["am"] if prev is None else max(d["am"], prev["la"] + (prev["sep"] + d["sep"]) / 2)
        prev = d
    for d in labs:
        cx, sx = math.cos(math.radians(d["la"])), math.sin(math.radians(d["la"]))
        xa, ya = xy(r_arc * 1.005, d["am"])
        xb, yb = xy(r_arc * 1.035, d["la"])
        ax.plot([xa, xb], [ya, yb], color=d["cc"], lw=0.3)
        ha = "left" if cx > 0.15 else ("right" if cx < -0.15 else "center")
        va = "center"
        xt, yt = xy(r_arc * 1.04, d["la"])
        ax.text(xt, yt, d["txt"], ha=ha, va=va, fontsize=5.0, color=d["cc"] if d["cc"] != "#555555" else INK, linespacing=1.1)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    # scale bar (substitutions per site)
    sb = 0.5 if rmax > 3 else 0.2
    x0, y0 = -lim * 0.99, -lim * 0.99
    ax.plot([x0, x0 + sb], [y0, y0], color=INK, lw=0.8)
    ax.text(x0 + sb / 2, y0 + lim * 0.012, f"{sb:g}", ha="center", va="bottom", fontsize=5.5)

    # legends
    cnt = collections.Counter(t["host_group"] for t in tips.values())
    scount = collections.Counter(s["status"] for s in src)
    kw = dict(frameon=False, handlelength=0.9, handletextpad=0.4, labelspacing=0.25, borderaxespad=0.0, title_fontsize=5.8,
              fontsize=5.6, alignment="left")
    h1 = [Patch(color=GCOL[g], label=f"{LABEL[g]} ({cnt[g]})") for g in ORDER if cnt[g]]
    h2 = [Patch(color=STAT[k], ec="#999999", lw=0.3, label=f"{k} ({scount[k]})") for k in STAT if scount[k]]
    ntr = sum(s["at_tRNA_majority"] for s in src)
    h3 = [Patch(color=TRNA_C, label=f"at a tRNA 3' end ({ntr})")]
    fig.legend(handles=h1, title="host group (branches, ring 1)", loc="upper left", bbox_to_anchor=(0.005, 0.995), **kw)
    fig.legend(handles=h2 + h3, title="LSR status (ring 2), tRNA site (ring 3)", loc="upper right", bbox_to_anchor=(0.995, 0.995), **kw)
    ns = [1, 10, 100, maxn]
    ns = sorted({n for n in ns if n <= maxn})
    hb = [Line2D([], [], marker="s", ls="", mfc=BAR_C, mec="none", ms=2 + 1.6 * math.log2(n) ** 0.5 * 1.2, label=f"{n} gene" + ("s" if n > 1 else "")) for n in ns]
    fig.legend(handles=hb, title="member genes (ring 4, bar, log2)", loc="lower right", bbox_to_anchor=(0.995, 0.005), **kw)
    fig.text(0.005, 0.045, f"{len(tips)} tips (clusters at 95 % identity)\nscale bar: substitutions per site", fontsize=5.4,
             ha="left", va="bottom", color=INK)

    for ext, kws in (("pdf", {}), ("png", {"dpi": 300})):
        fig.savefig(f"{D}/{a.name}.{ext}", **kws)
    plt.close(fig)
    with open(f"{D}/{a.name}_source_data.csv", "w", newline="") as fo:
        w_ = csv.DictWriter(fo, list(src[0]))
        w_.writeheader()
        w_.writerows(src)
    build = a.build_command or ("/home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/all_genome_lsr_tree.py --out "
                                f"{a.tree_dir} --threads 12")
    open(f"{D}/COMMAND.txt", "w").write(
        "cd /home/shuaiw/Finddel\n" + build.rstrip() + "\n"
        "/home/shuaiw/miniconda3/envs/sv_bench/bin/python " + " ".join(shlex.quote(x) for x in sys.argv) + "\n")
    n_new = sum(s["status"] == "InDel, new tip" for s in src)
    open(f"{D}/README.md", "w").write(f"""# {a.name}

Circular protein tree of all large serine recombinases (LSR; {a.method}) of the
2,469 circular genomes of release complete_indels_2026-11-20: every LSR gene of the genome scan
(F/lsr_genome_census/2026-11-21/genes.tsv) plus the LSRs of the InDels (an inserted element is not in the reference genome),
dereplicated at 95 % identity / 0.8 coverage. Built by bench/all_genome_lsr_tree.py (rules in its docstring), drawn by
bench/plot_all_genome_lsr_tree.py. Report: /home/shuaiw/Finddel/ladder/reports/all_genome_lsr_tree_2026-11-21.md.

Plotted: {len(src)} tips. Branches and ring 1 = host group ({dict(cnt)}). Ring 2 = status: LSR on an InDel and a tip of the
current InDel-only tree ({scount['InDel, in the current tree']}), LSR on an InDel that is new in this tree ({n_new}), LSR of a
genome only ({scount['genome only']}). Ring 3 = the majority of the member genes sits at a tRNA 3' end ({ntr} tips). Ring 4 =
bar height proportional to log2(number of member genes), maximum {maxn} genes.
Source data: {a.name}_source_data.csv (one row per tip: tip, clade, tip_order, angle, tip radius, every ring value, counts).

Tip order: the order of the tips around the circle is a free choice. At every internal node the order of the children was
rotated (topology untouched, exact dynamic programming) so that the number of host-state changes (CPR vs not CPR, a mixed tip
counts as CPR) between neighbouring tips around the circle is minimal: {ch0} changes in the stored newick order, {ch1} after
rotation ({ru0} -> {ru1} CPR runs); the circle is turned so that the largest CPR arc is centred at 270 degrees. Angular
neighbourhood is NOT relatedness: only the nesting of clades is. The arcs outside the bars mark the {len(clades)} host-majority
clades (maximal clades with >= 10 tips and >= 85 % of one state, mixed = not CPR; {a.tree_dir}/clades.tsv),
labelled with tips, share of the majority state and {a.support} of the stem; their stem branches are drawn twice as thick.
Files: {a.name}.pdf, {a.name}.png (300 dpi), COMMAND.txt.
""")
    if a.repo_copy:
        os.makedirs(a.repo_copy, exist_ok=True)
        for f in os.listdir(D):
            shutil.copy(f"{D}/{f}", a.repo_copy)
    for c in clades:
        print(f"{c['id']}: {c['n']} tips, {c['nmaj']} {c['state']}, support {c['sup']}, arc {c['a0'] % 360:.1f}-{c['a1'] % 360:.1f} deg")
    for n in allnodes:
        sz = n["hi"] - n["lo"] + 1
        if n["ch"] and sz in (126, 40):
            ph = collections.Counter(tips[x["name"]]["phyla"].split(" ")[0] for x in leaves if n["lo"] <= x["i"] <= n["hi"])
            print(f"node of {sz} tips, {n['ncpr']} CPR, support {n['sup']}: "
                  f"{(min(x['a'] for x in leaves if n['lo'] <= x['i'] <= n['hi']) - step / 2) % 360:.1f}-"
                  f"{(max(x['a'] for x in leaves if n['lo'] <= x['i'] <= n['hi']) + step / 2) % 360:.1f} deg, phyla {dict(ph.most_common(3))}")
    print("figure:", f"{D}/{a.name}.pdf", f"{D}/{a.name}.png")
    print("source data:", f"{D}/{a.name}_source_data.csv")
    print(len(src), "tips; host", dict(cnt), "; status", dict(scount), "; at tRNA", ntr, "; max member genes", maxn, "; rmax", round(rmax, 3))


if __name__ == "__main__":
    main()
