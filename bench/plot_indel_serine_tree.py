#!/usr/bin/env python
"""Figure: the catalytic-domain tree of every serine recombinase (small and large) carried by an InDel of release
complete_indels_2026-11-24 (bench/indel_serine_tree.py; IQ-TREE Q.PFAM+F+R10, UFBoot), and where the staphylococcal
cassette chromosome recombinases (ccrA / ccrB / ccrC of SCC / SCCmec) sit relative to the CPR recombinases.

  a  the whole tree, circular, midpoint rooted. Branches coloured by host group (an internal branch gets a group when
     every non-reference tip below it agrees, else grey). Ring 1 = host group of the tip, ring 2 = serine class (large
     serine recombinase, small serine recombinase, reference). Outer arcs = the maximal clades >= 10 tips with >= 85 %
     CPR tips (the rule of bench/all_genome_lsr_fulltree.py). Stars = the ccr tips (ours and the two references).
  b  the neighbourhood of ccrB / ccrC (the smallest clade >= --zoom-tips tips holding both) and of ccrA (the smallest
     clade >= --zoom-tips-a tips), rectangular, with tip names; node dots = UFBoot >= 0.95 (black) / >= 0.80 (grey).
  c  for every CPR tip, the patristic distance to its nearest CPR tip and to its nearest ccr tip (histograms, medians),
     and the best amino-acid identity of each ccr protein to any CPR tip (mmseqs).

Reads ONLY the two source data files that `bench/indel_serine_tree.py figdata` writes into --fig-dir:
indel_serine_tree_source_data.csv (one row per node of the tree, every plotted value of a tip) and
indel_serine_tree_distances_source_data.csv (one row per CPR tip and per ccr tip). Writes indel_serine_tree.pdf /
.png (300 dpi), README.md, COMMAND.txt there; --repo-copy DIR copies the PDF / PNG / README (not the data).
usage (env sv_bench): python bench/plot_indel_serine_tree.py [--fig-dir D] [--repo-copy D]
"""
import argparse
import collections
import csv
import math
import os
import shlex
import shutil
import statistics
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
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
XL, XR, YB, YT = 1.15, 1.62, 1.45, 1.22             # panel a: the axes limits in units of the tree radius
INK = "#222222"
GREY = "#C8C8C8"
CCR = "#009E73"                                     # Okabe-Ito bluish green: the ccr tips, in every panel
REFC = "#444444"
GCOL = {**GROUP_COLORS, "mixed": "#000000", "reference": REFC}
SSR_C = {"large (LSR)": "#E3E3E3", "small": "#000000", "reference": "#FFFFFF"}
GENE_LABEL = {"ccrA": "ccrA", "ccrB": "ccrB", "ccrC": "ccrC", "CcrB2": "CcrB2 (ref, type II)",
              "CcrC1": "CcrC1 (ref, type V)"}


def ssr_key(s):
    if s.startswith("reference"):
        return "reference"
    return "small" if s == "small_SR" else "large (LSR)"


def load(fig_dir):
    rows = list(csv.DictReader(open(f"{fig_dir}/indel_serine_tree_source_data.csv")))
    nodes, kids, root = {}, collections.defaultdict(list), None
    for r in rows:
        n = int(r["node"])
        r["node"], r["bl"] = n, float(r["branch_length"])
        r["sup"] = float(r["support_ufboot"]) if r["support_ufboot"] else None
        nodes[n] = r
        if r["parent"] == "":
            root = n
        else:
            kids[int(r["parent"])].append(n)
    return nodes, kids, root


def annotate(nodes, kids, root):
    """Per node: tips below it (ladderized order), depth, host-group set of the non-reference tips below."""
    order, stack = [], [root]
    while stack:
        n = stack.pop()
        order.append(n)
        stack.extend(kids[n])
    size, groups = {}, {}
    for n in reversed(order):
        if not kids[n]:
            size[n] = 1
            g = nodes[n]["host_group"]
            groups[n] = set() if g == "reference" else {g}
        else:
            size[n] = sum(size[k] for k in kids[n])
            groups[n] = set().union(*(groups[k] for k in kids[n]))
    for n in kids:
        kids[n].sort(key=lambda k: size[k])
    depth = {root: 0.0}
    tips, stack = [], [root]
    while stack:
        n = stack.pop()
        if not kids[n]:
            tips.append(n)
        for k in reversed(kids[n]):
            depth[k] = depth[n] + nodes[k]["bl"]
            stack.append(k)
    return size, groups, depth, tips


def below(kids, n):
    out, stack = [], [n]
    while stack:
        x = stack.pop()
        if kids[x]:
            stack.extend(reversed(kids[x]))
        else:
            out.append(x)
    return out


def branch_color(nodes, groups, n):
    g = groups[n]
    if len(g) == 1:
        return GCOL[next(iter(g))]
    return REFC if not g else GREY


def italic_genus(name):
    """A Latin genus is italic; a GTDB placeholder (digits, all capitals) is not."""
    if name and name.isalpha() and name[0].isupper() and name[1:].islower():
        return rf"$\it{{{name}}}$"
    return name


def tip_label(r):
    if r["is_ref"] == "1":
        base = r["tip"].replace("CLS_", "").replace("DUR_", "").replace("PRO_", "proMGE ")
        sp = r["genera_or_species"]
        return f"{base} (ref)" if not sp else f"{base} (ref, {sp})"
    genus = r["genera_or_species"].split(";")[0]
    ph = r["phyla"].split(";")[0]
    rec = r["records"].split(";")[0].replace("|findel_", " ")
    more = r["records"].count(";")
    who = italic_genus(genus) if genus else ph
    lab = f"{who}, {rec}" + (f" (+{more})" if more else "")
    if r["ccr_gene"]:
        lab = rf"$\bf{{{r['ccr_gene']}}}$  " + lab
    return lab


# ------------------------------------------------------------------ panel a

def panel_circle(ax, nodes, kids, root, size, groups, depth, tips):
    N = len(tips)
    gap = math.radians(12)
    ang = {t: math.pi / 2 - gap / 2 - (2 * math.pi - gap) * i / (N - 1) for i, t in enumerate(tips)}
    order, stack = [], [root]
    while stack:
        n = stack.pop()
        order.append(n)
        stack.extend(kids[n])
    for n in reversed(order):
        if kids[n]:
            ang[n] = sum(ang[k] for k in kids[n]) / len(kids[n])
    R = max(depth[t] for t in tips)
    segs, cols = [], []
    for n in order:
        col = branch_color(nodes, groups, n)
        p = int(nodes[n]["parent"]) if nodes[n]["parent"] != "" else None
        r0 = depth[p] if p is not None else 0.0
        segs.append([(r0 * math.cos(ang[n]), r0 * math.sin(ang[n])),
                     (depth[n] * math.cos(ang[n]), depth[n] * math.sin(ang[n]))])
        cols.append(col)
        if kids[n]:
            a0, a1 = min(ang[k] for k in kids[n]), max(ang[k] for k in kids[n])
            th = np.linspace(a0, a1, max(2, int(abs(a1 - a0) / 0.01) + 2))
            segs.append(list(zip(depth[n] * np.cos(th), depth[n] * np.sin(th))))
            cols.append(col)
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=0.28, capstyle="round"))
    # dotted guides from each tip to the rings
    guide = [[(depth[t] * math.cos(ang[t]), depth[t] * math.sin(ang[t])),
              (R * 1.005 * math.cos(ang[t]), R * 1.005 * math.sin(ang[t]))] for t in tips]
    ax.add_collection(LineCollection(guide, colors="#EDEDED", linewidths=0.12, zorder=0))
    step = math.degrees((2 * math.pi - gap) / (N - 1))
    w = R * 0.035
    r1, r2 = R * 1.015, R * 1.015 + w * 1.15
    patches, pc = [], []
    for t in tips:
        d = math.degrees(ang[t])
        patches.append(Wedge((0, 0), r1 + w, d - step / 2, d + step / 2, width=w))
        pc.append(GCOL[nodes[t]["host_group"]])
        patches.append(Wedge((0, 0), r2 + w, d - step / 2, d + step / 2, width=w))
        pc.append(SSR_C[ssr_key(nodes[t]["ssr"])])
    ax.add_collection(PatchCollection(patches, facecolors=pc, edgecolors="none"))
    rout = r2 + w
    # CPR-majority clades: outer arcs
    clades = collections.defaultdict(list)
    for t in tips:
        if nodes[t]["cpr_clade"]:
            clades[nodes[t]["cpr_clade"]].append(t)
    for name, ts in sorted(clades.items()):
        a0, a1 = min(ang[t] for t in ts), max(ang[t] for t in ts)
        th = np.linspace(a0 - math.radians(step) / 2, a1 + math.radians(step) / 2, 80)
        ra = rout + R * 0.03
        ax.plot(ra * np.cos(th), ra * np.sin(th), color=GCOL["CPR"], lw=1.6, solid_capstyle="butt")
        r0 = nodes[ts[0]]
        am = (a0 + a1) / 2
        txt = (f"{name}\n{r0['cpr_clade_cpr_tips']} / {r0['cpr_clade_tips']} CPR\n"
               f"UFBoot {float(r0['cpr_clade_support']):.2f}")
        rt = ra + R * 0.05
        ax.text(rt * math.cos(am), rt * math.sin(am), txt, fontsize=5.2, color=GCOL["CPR"],
                ha="left" if math.cos(am) > 0.2 else ("right" if math.cos(am) < -0.2 else "center"),
                va="bottom" if math.sin(am) > 0.2 else ("top" if math.sin(am) < -0.2 else "center"), linespacing=1.05)
    # ccr tips: a star per tip; tips that sit together get ONE label block (ours in italics, its reference beside it)
    ccr = sorted((t for t in tips if nodes[t]["is_ccr"] == "1"), key=lambda t: ang[t])
    rs = rout + R * 0.075
    for t in ccr:
        a = ang[t]
        ax.plot([depth[t] * math.cos(a), rs * math.cos(a)], [depth[t] * math.sin(a), rs * math.sin(a)],
                color=CCR, lw=0.5, zorder=4)
        ax.plot(rs * math.cos(a), rs * math.sin(a), marker="*", ms=6.5, color=CCR, mec="black", mew=0.3, zorder=5)
    blocks = []
    for t in ccr:
        if blocks and abs(ang[t] - ang[blocks[-1][-1]]) < 0.08:
            blocks[-1].append(t)
        else:
            blocks.append([t])
    for b in blocks:
        ours = [t for t in b if nodes[t]["is_ref"] != "1"]
        refs = {nodes[t]["ccr_gene"][3]: nodes[t]["ccr_gene"] for t in b if nodes[t]["is_ref"] == "1"}
        lines = []
        for t in ours:
            g = nodes[t]["ccr_gene"]
            ref = refs.get(g[3].upper())
            lines.append(rf"$\bf{{\it{{{g}}}}}$" + (f" + {ref} (ref.)" if ref else ""))
        am = sum(ang[t] for t in b) / len(b)
        rt = rs + R * 0.06
        ax.text(rt * math.cos(am), rt * math.sin(am), "\n".join(lines), fontsize=5.6, color=CCR,
                ha="left" if math.cos(am) > 0 else "right", va="center", linespacing=1.15)
    # scale bar
    x0, y0 = -R * 1.08, -R * 1.34
    ax.plot([x0, x0 + 1.0], [y0, y0], color=INK, lw=0.8)
    ax.text(x0, y0 - R * 0.025, "1 substitution per site", ha="left", va="top", fontsize=5.5)
    ax.set_xlim(-XL * R, XR * R)                       # room for the clade and ccr names on the right and below
    ax.set_ylim(-YB * R, YT * R)
    ax.set_aspect("equal")
    ax.axis("off")
    gc = collections.Counter(nodes[t]["host_group"] for t in tips)
    sc = collections.Counter(ssr_key(nodes[t]["ssr"]) for t in tips)
    h1 = [Patch(color=GCOL[k], label=f"{k} ({gc[k]})") for k in
          ["CPR", "bacteria (other)", "DPANN", "archaea (other)", "virus", "mixed", "reference"] if gc[k]]
    h2 = [Patch(fc=SSR_C[k], ec="#888888", lw=0.3, label=f"{k} ({sc[k]})") for k in SSR_C if sc[k]]
    h3 = [Line2D([], [], marker="*", ls="", ms=6.5, color=CCR, mec="black", mew=0.3,
                 label=f"SCC $\\it{{ccr}}$ ({len(ccr)} tips)"),
          Line2D([], [], color=GCOL["CPR"], lw=1.6, label="clade >= 85 % CPR")]
    fig = ax.figure
    kw = dict(fontsize=5.3, title_fontsize=5.6, frameon=False, handlelength=1.0, labelspacing=0.25,
              bbox_transform=fig.transFigure, loc="upper left")
    l1 = ax.legend(handles=h1, title="ring 1 and branches: host group", bbox_to_anchor=(0.035, 0.985), ncol=2,
                   columnspacing=1.0, **kw)
    l1._legend_box.align = "left"
    ax.add_artist(l1)
    l2 = ax.legend(handles=h2, title="ring 2: serine recombinase", bbox_to_anchor=(0.30, 0.985), **kw)
    l2._legend_box.align = "left"
    ax.add_artist(l2)
    ax.legend(handles=h3, bbox_to_anchor=(0.455, 0.965), **{**kw, "handlelength": 1.2, "labelspacing": 0.3})
    return dict(tips=N, groups=dict(gc), ssr=dict(sc), ccr=len(ccr),
                clades={k: (nodes[v[0]]["cpr_clade_cpr_tips"], nodes[v[0]]["cpr_clade_tips"],
                            nodes[v[0]]["cpr_clade_support"]) for k, v in clades.items()})


# ------------------------------------------------------------------ panel b

def clade_at_least(nodes, kids, size, start, n_min):
    n = start
    while size[n] < n_min and nodes[n]["parent"] != "":
        n = int(nodes[n]["parent"])
    return n


def mrca(nodes, a, b):
    anc = set()
    n = a
    while True:
        anc.add(n)
        if nodes[n]["parent"] == "":
            break
        n = int(nodes[n]["parent"])
    n = b
    while n not in anc:
        n = int(nodes[n]["parent"])
    return n


def clade_width(nodes, kids, top):
    w, stack = 0.0, [(top, 0.0)]
    while stack:
        n, x = stack.pop()
        w = max(w, x)
        stack.extend((k, x + nodes[k]["bl"]) for k in kids[n])
    return w


def draw_rect(ax, nodes, kids, top, y0, xlab, xscale=1.0):
    """Rectangular phylogram of the clade under `top`, tip names at x = xlab; returns the next free y and the tips."""
    ts = below(kids, top)
    y = {t: y0 + i for i, t in enumerate(ts)}
    x = {top: 0.0}
    order, stack = [], [top]
    while stack:
        n = stack.pop()
        order.append(n)
        for k in kids[n]:
            x[k] = x[n] + nodes[k]["bl"] * xscale
            stack.append(k)
    for n in reversed(order):
        if kids[n]:
            y[n] = sum(y[k] for k in kids[n]) / len(kids[n])
    grp = {}
    for n in reversed(order):
        if not kids[n]:
            g = nodes[n]["host_group"]
            grp[n] = set() if g == "reference" else {g}
        else:
            grp[n] = set().union(*(grp[k] for k in kids[n]))
    segs, cols = [], []
    for n in order:
        col = GCOL[next(iter(grp[n]))] if len(grp[n]) == 1 else (REFC if not grp[n] else "#9A9A9A")
        if n != top:
            p = int(nodes[n]["parent"])
            segs.append([(x[p], y[n]), (x[n], y[n])])
            cols.append(col)
        if kids[n]:
            segs.append([(x[n], min(y[k] for k in kids[n])), (x[n], max(y[k] for k in kids[n]))])
            cols.append(col)
            s = nodes[n]["sup"]
            if s is not None and s >= 0.80 and n != top:
                ax.plot(x[n], y[n], "o", ms=2.1, color="black" if s >= 0.95 else "#9A9A9A", mec="none", zorder=5)
    ax.add_collection(LineCollection(segs, colors=cols, linewidths=0.6, capstyle="round"))
    for t in ts:
        r = nodes[t]
        isc = r["is_ccr"] == "1"
        ax.plot([x[t], xlab - 0.03], [y[t], y[t]], color="#E6E6E6", lw=0.25, zorder=0)
        if isc:
            ax.plot(x[t], y[t], marker="*", ms=5.5, color=CCR, mec="black", mew=0.3, zorder=6)
        lab = tip_label(r) + ("  [CPR]" if r["host_group"] == "CPR" else "")
        ax.text(xlab, y[t], lab, fontsize=4.4, va="center", ha="left",
                color=CCR if isc else (GCOL["CPR"] if r["host_group"] == "CPR" else INK))
    return y0 + len(ts), ts


def panel_zoom(ax, nodes, kids, size, tips, n_bc, n_a):
    gene = {nodes[t]["ccr_gene"]: t for t in tips if nodes[t]["is_ccr"] == "1" and nodes[t]["is_ref"] != "1"}
    top_bc = clade_at_least(nodes, kids, size, mrca(nodes, gene["ccrB"], gene["ccrC"]), n_bc)
    top_a = clade_at_least(nodes, kids, size, int(nodes[gene["ccrA"]]["parent"]), n_a)
    xm = max(clade_width(nodes, kids, top_a), clade_width(nodes, kids, top_bc))
    T = xm / 0.27                                    # the trees take 27 % of the panel, the tip names the rest
    xlab = xm + 0.02 * T
    ynext, ts_a = draw_rect(ax, nodes, kids, top_a, 0, xlab)
    ax.text(-0.012 * T, (ynext - 1) / 2, f"$\\it{{ccrA}}$\nclade\n{len(ts_a)} tips", fontsize=5.0, ha="right",
            va="center", color=INK, linespacing=1.1)
    y1 = ynext + 2.2
    yend, ts_bc = draw_rect(ax, nodes, kids, top_bc, y1, xlab)
    ax.text(-0.012 * T, y1 + (len(ts_bc) - 1) / 2, f"$\\it{{ccrB}}$ /\n$\\it{{ccrC}}$\nclade\n{len(ts_bc)} tips",
            fontsize=5.0, ha="right", va="center", color=INK, linespacing=1.1)
    ax.plot([0, 0.5], [yend + 0.6, yend + 0.6], color=INK, lw=0.8)
    ax.text(0.25, yend + 1.0, "0.5 subst. per site", fontsize=5.0, ha="center", va="top")
    ax.set_xlim(-0.10 * T, 0.90 * T)
    ax.set_ylim(yend + 2.6, -1.2)
    ax.axis("off")
    h = [Line2D([], [], marker="o", ls="", ms=2.6, color="black", mec="none", label="UFBoot >= 0.95"),
         Line2D([], [], marker="o", ls="", ms=2.6, color="#9A9A9A", mec="none", label=">= 0.80")]
    ax.legend(handles=h, loc="lower right", bbox_to_anchor=(1.0, -0.01), fontsize=5.0, frameon=False, ncol=2,
              handletextpad=0.1, columnspacing=0.8)
    comp = lambda ts: dict(collections.Counter(nodes[t]["host_group"] for t in ts))
    return dict(ccrBC_clade_tips=len(ts_bc), ccrBC_support=nodes[top_bc]["sup"], ccrBC_hosts=comp(ts_bc),
                ccrA_clade_tips=len(ts_a), ccrA_support=nodes[top_a]["sup"], ccrA_hosts=comp(ts_a))


# ------------------------------------------------------------------ panel c

def panel_dist(ax, fig_dir):
    rows = list(csv.DictReader(open(f"{fig_dir}/indel_serine_tree_distances_source_data.csv")))
    cpr = [r for r in rows if r["kind"] == "CPR tip"]
    d_self = [float(r["dist_nearest_CPR"]) for r in cpr if r["dist_nearest_CPR"] not in ("", "nan")]
    d_ccr = [float(r["dist_nearest_ccr"]) for r in cpr]
    bins = np.arange(0, max(d_ccr) + 0.25, 0.2)
    ax.hist(d_self, bins=bins, color=GCOL["CPR"], alpha=0.85, label=f"to the nearest CPR tip (n = {len(d_self)})")
    ax.hist(d_ccr, bins=bins, color=CCR, alpha=0.85, label=f"to the nearest $\\it{{ccr}}$ tip (n = {len(d_ccr)})")
    m1, m2 = statistics.median(d_self), statistics.median(d_ccr)
    ymax = ax.get_ylim()[1]
    for m, c in ((m1, GCOL["CPR"]), (m2, CCR)):
        ax.axvline(m, color=c, lw=0.7, ls="--")
    ax.text(m1 + 0.12, ymax * 0.92, f"median {m1:.2f}", color=GCOL["CPR"], fontsize=5.4, ha="left", va="center")
    ax.text(m2 + 0.12, ymax * 0.92, f"median {m2:.2f}, min {min(d_ccr):.2f}", color=CCR, fontsize=5.4, ha="left",
            va="center")
    ident = [(r["tip"], float(r["best_CPR_aa_identity"]), r["aligned_aa"]) for r in rows
             if r["kind"] == "ccr tip" and r["best_CPR_aa_identity"]]
    txt = ("best aa identity, $\\it{ccr}$ to any\nCPR tip: " + ", ".join(f"{100 * i:.0f}" for _t, i, _a in ident)
           + " %")
    ax.text(0.995, 0.62, txt, transform=ax.transAxes, fontsize=5.2, ha="right", va="center", color=INK)
    ax.set_xlabel("distance from a CPR tip (substitutions per site)", fontsize=6)
    ax.set_ylabel("CPR tips", fontsize=6, labelpad=2)
    ax.tick_params(labelsize=5.5, length=2, width=0.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(0.5)
    ax.legend(fontsize=5.2, frameon=False, loc="lower left", bbox_to_anchor=(-0.02, 1.0), handlelength=1.0,
              labelspacing=0.2, borderaxespad=0.2)
    return dict(n_cpr=len(cpr), median_nearest_cpr=round(m1, 3), median_nearest_ccr=round(m2, 3),
                min_nearest_ccr=round(min(d_ccr), 3), ccr_best_cpr_identity={t: i for t, i, _a in ident})


# ------------------------------------------------------------------ main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig-dir", default=f"{F}/bench/figures/indel_serine_tree")
    ap.add_argument("--repo-copy", default=None)
    ap.add_argument("--zoom-tips", type=int, default=30, help="panel b: the ccrB / ccrC clade holds at least this many tips")
    ap.add_argument("--zoom-tips-a", type=int, default=7, help="panel b: the ccrA clade holds at least this many tips")
    a = ap.parse_args()
    nodes, kids, root = load(a.fig_dir)
    size, groups, depth, tips = annotate(nodes, kids, root)

    H = 132
    wa = 0.60
    fig = plt.figure(figsize=(183 * MM, H * MM))
    ax_a = fig.add_axes([0.0, 0.0, wa, wa * 183 / H * (YB + YT) / (XL + XR)])
    ax_b = fig.add_axes([0.612, 0.365, 0.386, 0.615])
    ax_c = fig.add_axes([0.682, 0.08, 0.308, 0.165])
    ka = panel_circle(ax_a, nodes, kids, root, size, groups, depth, tips)
    kb = panel_zoom(ax_b, nodes, kids, size, tips, a.zoom_tips, a.zoom_tips_a)
    kc = panel_dist(ax_c, a.fig_dir)
    for ax, letter, x, y in ((ax_a, "a", 0.005, 0.985), (ax_b, "b", 0.612, 0.985), (ax_c, "c", 0.612, 0.335)):
        fig.text(x, y, letter, fontsize=9, fontweight="bold", va="top", ha="left")
    for ext in ("pdf", "png"):
        fig.savefig(f"{a.fig_dir}/indel_serine_tree.{ext}", dpi=300)
    plt.close(fig)

    cmd = "python " + " ".join(shlex.quote(x) for x in [os.path.relpath(__file__, os.path.dirname(HERE))] + sys.argv[1:])
    open(f"{a.fig_dir}/COMMAND.txt", "w").write(
        "python bench/indel_serine_tree.py figdata <work>/iqtree.rooted.nwk <fig dir> --work <work>\n" + cmd + "\n")
    with open(f"{a.fig_dir}/README.md", "w") as fo:
        fo.write(
            "# Serine recombinases (small and large) of the InDels: catalytic-domain tree, SCC ccr vs CPR\n\n"
            "Drawn by `bench/plot_indel_serine_tree.py` from the two source data files in this folder (written by "
            "`bench/indel_serine_tree.py figdata`). Tree: every gene with a Pfam Resolvase domain inside an InDel "
            "element of release complete_indels_2026-11-24, clusters at 95 % identity, plus the LSR and proMGE "
            "references; hmmalign to Pfam Resolvase (146 columns), IQ-TREE Q.PFAM+F+R10, UFBoot 1000, midpoint root.\n\n"
            "**Figure | Serine recombinases of the InDels and the SCC ccr recombinases.** "
            f"**(a)** Catalytic-domain tree of {ka['tips']} serine recombinases; rings: host group, large or small "
            f"serine recombinase; arcs: the clades >= 85 % CPR; stars: ccr. **(b)** The clades around ccrA and around "
            f"ccrB / ccrC. **(c)** Distance of each of the {kc['n_cpr']} CPR tips to its nearest CPR tip (median "
            f"{kc['median_nearest_cpr']:.2f}) and to its nearest ccr tip (median {kc['median_nearest_ccr']:.2f}).\n\n"
            "| file | content |\n|---|---|\n"
            "| indel_serine_tree.pdf / .png | the figure (183 mm) |\n"
            "| indel_serine_tree_source_data.csv | one row per node of the rooted tree: parent, branch length, UFBoot "
            "(0..1), and for a tip its host group, serine class, ccr gene, genus, records, CPR clade |\n"
            "| indel_serine_tree_distances_source_data.csv | one row per CPR tip (distance to the nearest CPR tip and "
            "to the nearest ccr tip) and per ccr tip (nearest CPR tip, best amino-acid identity to a CPR tip) |\n")
    if a.repo_copy:
        os.makedirs(a.repo_copy, exist_ok=True)
        for fn in ("indel_serine_tree.pdf", "indel_serine_tree.png", "README.md", "COMMAND.txt"):
            shutil.copy(f"{a.fig_dir}/{fn}", f"{a.repo_copy}/{fn}")
    print("figure:", f"{a.fig_dir}/indel_serine_tree.pdf", f"{a.fig_dir}/indel_serine_tree.png")
    print("source data:", f"{a.fig_dir}/indel_serine_tree_source_data.csv",
          f"{a.fig_dir}/indel_serine_tree_distances_source_data.csv")
    print("panel a:", ka)
    print("panel b:", kb)
    print("panel c:", kc)


if __name__ == "__main__":
    main()
