#!/usr/bin/env python
"""Recombinase tree of the complete InDels >= 5 kb of CPR, DPANN and human gut genomes, with known proMGE reference
elements (tree + tips: bench/indel_recombinase_tree.py --refs; references: bench/promge_refs.py).

Kept simple on purpose (shuai 2026-11-09: "final tree should be simple, only contain name and element type (if any),
colored by source"): a circular tree and one label per tip, `<name>  <element type>`, coloured by source (CPR / DPANN /
human gut / proMGE reference). Element type = the `finddel annotate` class of our records (none for the unannotated
5-10 kb ones) or the proMGE mge_category of a reference. Support dots and a scale bar; nothing else. Every other
property of a tip (subfamily, host, length, AF, ids) is in the source data only.

Rooting: --outgroup <proMGE subfamily> roots on the clade of the reference tips of that subfamily (Xer, the cellular
tyrosine recombinases, for the tyrosine tree) when they are monophyletic in the unrooted tree; else, and without the
option, at the midpoint. The rooting used is printed and written beside the figure (<name>.rooting.txt).

Modes: `prepare` reads the newick and tree_tips.tsv and writes the rooted newick + the source data (one row per tip, in
drawing order); `plot` reads only those two; `all` = both.
usage: python bench/plot_indel_recombinase_tree.py all <tree.nwk|treefile> <tree_tips.tsv> -o <out dir> --name <name>
       [--outgroup Xer] [--title ...]   (matplotlib + pandas: the bakta_env python)"""
import argparse, math, os, re, sys
sys.setrecursionlimit(100000)   # a ladderized tree of tens of thousands of tips is deeper than the default limit
import pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

SRC_COL = {"CPR": "#D55E00", "DPANN": "#CC79A7", "human gut": "#0072B2", "proMGE reference": "#7F7F7F"}  # Okabe-Ito
# the habitats of the run2-environment / rice batch run and a dereplicated cluster spanning several sources
# (bench/derep_serine_tree.py, 2026-11-10)
SRC_COL.update({"soil": "#8C510A", "rice": "#009E73", "cow": "#E69F00", "ocean": "#56B4E9", "mock": "#000000",
                "sugarcane": "#7FBC41", "mouse": "#9E9AC8", "mixed": "#B2182B"})
# a reference tip carries no label when the tree holds more than MANY_REFS references: a dot coloured by its proMGE MGE
# type instead (the full reference set, bench/promge_tree_refs.py)
MANY_REFS = 300
REF_TYPE_COL = {"phage": "#009E73", "phage_like": "#8FD3B6", "conjugative_element": "#E69F00", "mobility_island": "#F0E442",
                "is_tn": "#000000", "integron": "#56B4E9", "cellular": "#999999", "nested": "#DDDDDD"}
REF_TYPE_NAME = {"phage": "phage", "phage_like": "phage-like", "conjugative_element": "conjugative element (CE)",
                 "mobility_island": "mobility island (MI)", "is_tn": "IS / transposon", "integron": "integron",
                 "cellular": "cellular (Xer-like)", "nested": "nested (several types)"}
TYPE_NAME = {"conjugative_element": "CE", "mobility_island": "MI", "is_tn": "IS/Tn", "phage_like": "phage-like",
             "integrative_element": "IE", "ICE_conjugative": "ICE", "IS_transposon": "IS/Tn",
             "defense_island": "defense island", "phage_satellite": "phage satellite", "other_accessory": "accessory"}


# ---------------------------------------------------------------- tree --------------------------------------------
def parse_newick(s):
    s = s.strip().rstrip(";"); pos = [0]

    def node():
        n = {"children": [], "name": "", "len": 0.0}
        if s[pos[0]] == "(":
            pos[0] += 1
            while True:
                n["children"].append(node())
                if s[pos[0]] == ",":
                    pos[0] += 1; continue
                if s[pos[0]] == ")":
                    pos[0] += 1; break
        if pos[0] < len(s) and s[pos[0]] == "'":
            j = s.index("'", pos[0] + 1); n["name"] = s[pos[0] + 1:j]; pos[0] = j + 1
        else:
            m = re.match(r"[^,:)(;]*", s[pos[0]:]); n["name"] = m.group(0); pos[0] += len(m.group(0))
        if pos[0] < len(s) and s[pos[0]] == ":":
            m = re.match(r":([^,)(;]+)", s[pos[0]:]); n["len"] = float(m.group(1)); pos[0] += len(m.group(0))
        return n
    return node()


def to_newick(n):
    body = ("(" + ",".join(to_newick(c) for c in n["children"]) + ")" + n["name"]) if n["children"] else n["name"]
    return body + f":{n['len']:.6g}"


class Graph:
    """The tree as an undirected graph; support values live on edges, so re-rooting keeps them with their split."""

    def __init__(self, root):
        self.nodes, self.adj, self.sup = [], {}, {}
        self._walk(root, None)
        self.leaves = [i for i, n in enumerate(self.nodes) if not n["children"]]

    def _walk(self, n, parent):
        i = len(self.nodes); self.nodes.append(n); self.adj[i] = []
        if parent is not None:
            self.adj[i].append((parent, n["len"])); self.adj[parent].append((i, n["len"]))
            self.sup[frozenset((i, parent))] = n["name"] if n["children"] else ""
        for c in n["children"]:
            self._walk(c, i)

    def from_node(self, src):
        """distances, parent pointers and BFS order from src"""
        d, prev, order = {src: 0.0}, {src: None}, [src]
        for u in order:
            for v, w in self.adj[u]:
                if v not in d:
                    d[v] = d[u] + w; prev[v] = u; order.append(v)
        return d, prev, order

    def rooted_on_edge(self, u, v, x):
        """Root on edge u-v, x from v."""
        w = dict(self.adj[u])[v]

        def build(i, parent, length):
            kids = [build(j, i, wl) for j, wl in self.adj[i] if j != parent]
            nm = self.nodes[i]["name"] if not kids else self.sup.get(frozenset((i, parent)), "")
            return {"children": kids, "name": nm, "len": length}
        s = self.sup.get(frozenset((u, v)), "")
        left, right = build(v, u, x), build(u, v, w - x)
        for side in (left, right):
            if side["children"]:
                side["name"] = s
        return {"children": [left, right], "name": "", "len": 0.0}

    def midpoint(self):
        d0 = self.from_node(self.leaves[0])[0]
        a = max(self.leaves, key=lambda x: d0[x])
        d, prev, _ = self.from_node(a); b = max(self.leaves, key=lambda x: d[x]); half = d[b] / 2
        u = b
        while prev[u] is not None and d[prev[u]] > half:
            u = prev[u]
        v = prev[u]
        return self.rooted_on_edge(u, v, half - d[v])

    def outgroup(self, names):
        """Root on the edge above the clade holding exactly the tips `names`; None when they are not a clade."""
        want = {i for i in self.leaves if self.nodes[i]["name"] in names}
        start = next(i for i in self.leaves if i not in want)
        _, prev, order = self.from_node(start)
        hit = {i: int(i in want) for i in order}; size = {i: int(i in self.leaves) for i in order}
        for i in reversed(order):   # children before parents
            if prev[i] is not None:
                hit[prev[i]] += hit[i]; size[prev[i]] += size[i]
        for i in reversed(order):   # the deepest node whose subtree holds every outgroup tip
            if hit[i] == len(want):
                if size[i] != len(want):
                    return None
                u = prev[i]
                return self.rooted_on_edge(u, i, dict(self.adj[u])[i] / 2)
        return None


def count(n):
    return 1 if not n["children"] else sum(count(c) for c in n["children"])


def ladderize(n):
    for c in n["children"]:
        ladderize(c)
    n["children"].sort(key=count)
    return n


def layout(n, r, leaves, k):
    n["r"] = r + n["len"]
    if not n["children"]:
        n["i"] = k[0]; k[0] += 1; leaves.append(n); return
    for c in n["children"]:
        layout(c, n["r"], leaves, k)
    n["i"] = (n["children"][0]["i"] + n["children"][-1]["i"]) / 2


def support(name):
    """FastTree local support (0-1) or IQ-TREE UFBoot (0-100, possibly 'SH-aLRT/UFBoot'): strong = 0.9 / 95."""
    try:
        v = float(name.split("/")[-1])
    except ValueError:
        return False
    return v >= 95 if v > 1 else v >= 0.9


# ---------------------------------------------------------------- prepare -----------------------------------------
def prepare(nwk, tips_tsv, out, name, outgroup):
    tips = pd.read_csv(tips_tsv, sep="\t", dtype=str).fillna("").set_index("tag")
    g = Graph(parse_newick(open(nwk).read())); how, root = "midpoint", None
    if outgroup:
        og = set(tips[(tips.is_reference == "1") & (tips.promge_subfamily == outgroup)].index)
        og &= {g.nodes[i]["name"] for i in g.leaves}
        root = g.outgroup(og) if og else None
        how = f"outgroup: the {len(og)} proMGE {outgroup} references" if root else \
            f"midpoint ({len(og)} proMGE {outgroup} references are not one clade)"
    root = ladderize(root or g.midpoint())
    rooted = os.path.join(out, f"{name}.rooted.nwk"); open(rooted, "w").write(to_newick(root) + ";\n")
    open(os.path.join(out, f"{name}.rooting.txt"), "w").write(how + "\n")
    leaves = []; layout(root, 0.0, leaves, [0])
    rows = []
    for l in leaves:
        t = tips.loc[l["name"]]
        rows.append(dict(tip_order=l["i"], tag=l["name"], label_name=t["name"], element_type=t.element_type,
                         source=t.source, root_to_tip=round(l["r"], 6),
                         **{k: t[k] for k in tips.columns if k not in ("name", "element_type", "source")}))
    sd = os.path.join(out, f"{name}_source_data.csv"); pd.DataFrame(rows).to_csv(sd, index=False)
    print("rooting:", how)
    return rooted, sd


# ---------------------------------------------------------------- plot --------------------------------------------
def plot(rooted, sd_path, out, name, title):
    root = parse_newick(open(rooted).read()); leaves = []; layout(root, 0.0, leaves, [0])
    sd = pd.read_csv(sd_path, dtype=str).fillna("")
    sd["tip_order"] = sd.tip_order.astype(int)
    assert [l["name"] for l in leaves] == list(sd.sort_values("tip_order").tag), "tree and source data disagree"
    n = len(leaves)
    gap = 6.0; span = 360.0 - gap; start = 90.0 - gap / 2
    ang = lambda i: math.radians(start - (i + 0.5) * span / n)
    scale = 1.0 / max(l["r"] for l in leaves)
    is_ref = sd.source == "proMGE reference"
    dots = is_ref.sum() > MANY_REFS
    # with the full reference set a tip's slot is narrower than any readable label: our tips get a radial bar in the
    # source colour (readable at page size) and the label in a font that fits the slot (readable when zooming the PDF)
    fs = max(0.9, min(4.5, 900 / n))
    fig = plt.figure(figsize=(183 / 25.4, 183 / 25.4))
    ax = fig.add_axes([0.0, 0.0, 1.0, 0.95]); ax.set_aspect("equal"); ax.axis("off")
    xy = lambda rad, th: (rad * math.cos(th), rad * math.sin(th))
    R_LAB = 1.03
    ours = set(sd[~is_ref].tag)
    lw_tree = 0.35 if n <= 3000 else 0.15

    def draw(nd):
        for c in nd["children"]:
            th = ang(c["i"]); p0 = xy(nd["r"] * scale, th); p1 = xy(c["r"] * scale, th)
            ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color="0.3", lw=lw_tree, solid_capstyle="round")
            if n <= 3000 and c["children"] and support(c["name"]) and count(c) >= 3:
                ax.plot(*xy(c["r"] * scale, th), "o", ms=1.2, color="k", zorder=5, mew=0)
            if not c["children"] and (n <= 3000 or c["name"] in ours):   # guides of every tip only on small trees
                p2 = xy(R_LAB - 0.01, th)
                ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color="0.82", lw=0.2, ls=(0, (1, 1.5)))
            draw(c)
        if nd["children"]:
            t1, t2 = ang(nd["children"][0]["i"]), ang(nd["children"][-1]["i"]); rad = nd["r"] * scale
            ts = [t1 + (t2 - t1) * k / 40 for k in range(41)]
            ax.plot([rad * math.cos(t) for t in ts], [rad * math.sin(t) for t in ts], color="0.3", lw=lw_tree)
    draw(root)
    for _, t in sd.iterrows():
        th = ang(t.tip_order); deg = math.degrees(th) % 360; flip = 90 < deg < 270
        et = TYPE_NAME.get(t.element_type, t.element_type).replace("_", " ")
        lab = f"{t.label_name}  {et}" if et else t.label_name
        if dots and t.source == "proMGE reference":
            ax.plot(*xy(R_LAB + 0.012, th), "o", ms=1.6 if n <= 3000 else 0.7, mew=0, color=REF_TYPE_COL.get(t.element_type, "#DDDDDD"))
            continue
        r_txt = R_LAB
        if dots:
            b0, b1 = xy(R_LAB + 0.03, th), xy(R_LAB + 0.09, th)
            ax.plot([b0[0], b1[0]], [b0[1], b1[1]], color=SRC_COL.get(t.source, "k"), lw=0.9, solid_capstyle="butt")
            r_txt = R_LAB + 0.10
        ax.text(*xy(r_txt, th), lab, fontsize=fs, rotation=deg + (180 if flip else 0), rotation_mode="anchor",
                ha="right" if flip else "left", va="center", color=SRC_COL.get(t.source, "k"))
    lim = R_LAB + (0.35 if dots else 0.62); ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    sb = 0.5; x0, y0 = -lim + 0.1, -lim + 0.08
    ax.plot([x0, x0 + sb * scale], [y0, y0], color="k", lw=0.6)
    ax.text(x0 + sb * scale / 2, y0 - 0.025, f"{sb} subst. / site", fontsize=5, ha="center", va="top")
    cnt = sd.source.value_counts()
    tcnt = sd[is_ref].element_type.value_counts()
    ref_handles = [plt.Line2D([], [], marker="o", color=c, ls="none", ms=2.5, label=f"{REF_TYPE_NAME[k]} ({tcnt[k]})")
                   for k, c in REF_TYPE_COL.items() if k in tcnt] if dots else []
    src_handles = [Patch(color=c, label=f"{k} ({cnt[k]})") for k, c in SRC_COL.items()
                   if k in cnt and not (dots and k == "proMGE reference")]
    if dots:
        src_handles.append(Patch(color="none", label=f"proMGE reference ({cnt['proMGE reference']}), dot = MGE type:"))
    ax.legend(handles=src_handles + ref_handles
              + [plt.Line2D([], [], marker="o", color="k", ls="none", ms=2, label="support >= 0.9 / UFBoot >= 95")],
              loc="upper right", fontsize=4.6, frameon=False, handlelength=1.0)
    fig.suptitle(f"{title}: {n} genes", fontsize=7, y=0.985)
    pdf = os.path.join(out, f"{name}.pdf"); fig.savefig(pdf); fig.savefig(pdf.replace(".pdf", ".png"), dpi=300)
    plt.close(fig)
    print("figure", pdf); print("source data", sd_path)
    print(f"tips {n}; sources {cnt.to_dict()}; element types {sd.element_type.replace('', 'none').value_counts().to_dict()}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["prepare", "plot", "all"])
    ap.add_argument("newick", nargs="?"); ap.add_argument("tips", nargs="?")
    ap.add_argument("-o", "--out", required=True); ap.add_argument("--name", required=True)
    ap.add_argument("--outgroup", default=""); ap.add_argument("--title", default="")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    rooted, sd = os.path.join(a.out, f"{a.name}.rooted.nwk"), os.path.join(a.out, f"{a.name}_source_data.csv")
    if a.mode in ("prepare", "all"):
        rooted, sd = prepare(a.newick, a.tips, a.out, a.name, a.outgroup)
    if a.mode in ("plot", "all"):
        plot(rooted, sd, a.out, a.name, a.title)


if __name__ == "__main__":
    main()
