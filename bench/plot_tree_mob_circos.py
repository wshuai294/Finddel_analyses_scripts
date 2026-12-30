#!/usr/bin/env python
"""Circular tree of the mobility genes at the edges of long InDels (/groups/banfield/projects/multienv/findel/bench/figures/tree_mob): the tree inside, rings outside
(environment, the three cargo rings defense / metal / IS200-IS605, record type, element length, allele fraction, T4SS),
tip labels outermost. The element-class ring was replaced by the cargo rings on 2026-11-06 (shuai): the class label is
the only property with NO phylogenetic signal on this tree (p = 1.0), while the cargo categories carry it
(CPR_edge_tree/README_function.md). Reads the newick, edge_proteins.tsv, and the per-element gene tables
<run>/<category>/<genome>/annot/sv_genes.tsv for the cargo. No ete3.
usage: python bench/plot_tree_mob_circos.py <family.nwk> <edge_proteins.tsv> -o <out dir> [--name serine_recombinase_circos]
(matplotlib: the bakta_env python)"""
import argparse, os, re, math
import pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Patch
from matplotlib.lines import Line2D
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import strip_id_prefix

OKABE = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000", "#999999"]
ENV_COL = {"mine": "#8C510A", "soil": "#DFC27D", "human gut": "#C7EAE5"}   # one colour family per ring (shuai 2026-11-05): browns / viridis / magenta-black-grey / blue bars / orange bars / purple
SAMPLE_COL = ENV_COL   # the ring shows the environment type, not the sample name (shuai 2026-11-05)
def environment(sample):
    return "mine" if sample.startswith("susan") else ("soil" if sample.startswith("soil") else "human gut")
CLASS_COL = {"integrative_element": "#440154", "ICE_conjugative": "#3B528B", "defense_island": "#21918C", "IS_transposon": "#5EC962", "phage_satellite": "#882255", "prophage": "#FDE725", "other_accessory": "#BBBBBB", "unclassified": "#E5E5E5"}  # kept for the source data, no longer a ring
TYPE_COL = {"INS": "#E7298A", "DEL": "#1A1A1A", "REP": "#B2B2B2"}
# the three cargo rings (shuai 2026-11-06), one Okabe-Ito hue each, white = the category is absent
CARGO = ["defense", "metal", "is200"]
CARGO_COL = {"defense": "#009E73", "metal": "#D55E00", "is200": "#CC79A7"}
CARGO_NAME = {"defense": "defense / RM / MTase", "metal": "metal regulator (arsR / merR / merA)", "is200": "IS200/IS605 transposase"}
BATCH_RUN = "/groups/banfield/projects/multienv/findel/batch/runs/2026-11-05_a2a5675"

_GENES = {}
def cargo(run, genome, record):
    """The cargo categories of one element, from the gene table of finddel annotate. Same rule as
    CPR_edge_tree/tree_function_signal.py, so the figure and the permutation test read one definition."""
    if genome not in _GENES:
        tab = {}
        for cat in ("CPR", "DPANN", "human"):
            fn = f"{run}/{cat}/{genome}/annot/sv_genes.tsv"
            if os.path.exists(fn):
                g = pd.read_csv(fn, sep="\t", dtype=str).fillna("")
                for sv, sub in g.groupby("sv_id"):
                    tab[sv] = (";".join(sub["tags"]), " ".join(sub["product"]))
                break
        _GENES[genome] = tab
    tags, prod = _GENES[genome].get(record, ("", ""))
    return {"defense": int("defense" in tags or bool(re.search(r"estriction|ethyltransferase|ethylase", prod))),
            "metal": int("metal" in tags),
            "is200": int("IS200/IS605" in prod)}

def parse_newick(s):
    s = s.strip().rstrip(";"); pos = [0]
    def node():
        n = {"children": [], "name": "", "len": 0.0}
        if s[pos[0]] == "(":
            pos[0] += 1
            while True:
                n["children"].append(node())
                if s[pos[0]] == ",": pos[0] += 1; continue
                if s[pos[0]] == ")": pos[0] += 1; break
        m = re.match(r"[^,:)(;]*", s[pos[0]:]); n["name"] = m.group(0); pos[0] += len(m.group(0))
        if pos[0] < len(s) and s[pos[0]] == ":":
            m = re.match(r":([^,)(;]+)", s[pos[0]:]); n["len"] = float(m.group(1)); pos[0] += len(m.group(0))
        return n
    return node()

def layout(n, r, leaves, k):
    n["r"] = r + n["len"]
    if not n["children"]:
        n["i"] = k[0]; k[0] += 1; leaves.append(n); return
    for c in n["children"]: layout(c, n["r"], leaves, k)
    n["i"] = (n["children"][0]["i"] + n["children"][-1]["i"]) / 2

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("newick"); ap.add_argument("meta"); ap.add_argument("-o", "--out", required=True); ap.add_argument("--name", default=None)
    ap.add_argument("--run", default=BATCH_RUN, help="batch run directory holding <category>/<genome>/annot/sv_genes.tsv (the cargo)")
    ap.add_argument("--title", default="serine recombinases at the edges of CPR long InDels (>= 10 kb), batch run 2026-11-05_a2a5675")
    a = ap.parse_args()
    name = a.name or os.path.basename(a.newick).replace(".nwk", "") + "_circos"
    os.makedirs(a.out, exist_ok=True)
    root = parse_newick(open(a.newick).read()); leaves = []; layout(root, 0.0, leaves, [0])
    meta = pd.read_csv(a.meta, sep="\t", dtype=str).fillna("").set_index("tag")
    # host taxonomy (GTDB) from the batch manifests (shuai 2026-11-05: a ring for the host taxa)
    tax = {}
    for cat in ("CPR", "DPANN", "human"):
        fn = f"/groups/banfield/projects/multienv/findel/batch/{cat}/manifest.tsv"
        if os.path.exists(fn):
            for _, m in pd.read_csv(fn, sep="\t", dtype=str).iterrows(): tax[m.genome_id] = m.classification
    def lvl(g, i):
        p = tax.get(g, "").split(";"); return p[i][3:] if len(p) > i and len(p[i]) > 3 else ""
    n = len(leaves)
    # ---- source data: one row per tip (raw values of everything drawn) ----
    rows = []
    for l in leaves:
        r = meta.loc[l["name"]]
        clu = r.get("clu50", ""); clu_size = int((meta.get("clu50", pd.Series(dtype=str)) == clu).sum()) if clu else 1
        rows.append(dict(tip_order=l["i"], tag=l["name"], genome=r.genome, sample=r["sample"], environment=environment(r["sample"]), host_phylum=lvl(r.genome, 1), host_class=lvl(r.genome, 2), host_order=lvl(r.genome, 3), host_family=lvl(r.genome, 4), record=r.record, side=r.side, record_type=r.type,
                         element_bp=int(float(r.size_bp)), af=float(r.af), sv_class=r.sv_class, t4ss=int(r.n_t4ss or 0) > 0,
                         **{f"cargo_{k}": v for k, v in cargo(a.run, r.genome, r.record).items()},
                         cluster50=clu, cluster50_size=clu_size, edge_gene_aa=int(float(r.aa_full)) if r.aa_full else "", root_to_tip=l["r"]))
    sd = pd.DataFrame(rows); sd_path = os.path.join(a.out, f"{name}_source_data.csv"); sd.to_csv(sd_path, index=False)
    sd = sd.set_index("tag")
    # ---- geometry ----
    gap = 12.0; span = 360.0 - gap; start = 90.0 + gap / 2          # angles clockwise from the top, a gap at the top for the scale
    ang = lambda i: math.radians(start - (i + 0.5) * span / n)      # leaf slot centre
    slot = math.radians(span / n)
    rmax = max(l["r"] for l in leaves); R_TREE = 1.0; scale = R_TREE / rmax
    ring_w = 0.055; r0 = R_TREE + 0.03
    rings = ["sample", "defense", "metal", "is200", "type", "length", "af", "t4ss"]   # the 50 % cluster ring was dropped (shuai 2026-11-05), the class ring replaced by the three cargo rings (shuai 2026-11-06); both stay in the source data
    rr = {k: (r0 + j * (ring_w + 0.012), r0 + j * (ring_w + 0.012) + ring_w) for j, k in enumerate(rings)}
    rr["length"] = (rr["length"][0], rr["length"][0] + 0.16); shift = 0.16 - ring_w
    for k in ("af", "t4ss"): rr[k] = (rr[k][0] + shift, rr[k][1] + shift)
    rr["af"] = (rr["af"][0], rr["af"][0] + 0.10); shift2 = 0.10 - ring_w; rr["t4ss"] = (rr["t4ss"][0] + shift2, rr["t4ss"][1] + shift2)
    r_label = rr["t4ss"][1] + 0.02
    fig = plt.figure(figsize=(183 / 25.4, 183 / 25.4)); ax = fig.add_axes([0.0, 0.0, 0.76, 1.0]); ax.set_aspect("equal"); ax.axis("off")
    xy = lambda r, th: (r * math.cos(th), r * math.sin(th))
    # ---- tree ----
    def draw(nd):
        for c in nd["children"]:
            th = ang(c["i"]); p0 = xy(nd["r"] * scale, th); p1 = xy(c["r"] * scale, th)
            ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color="0.25", lw=0.6, solid_capstyle="round")
            if c["children"] and c["name"]:
                try:
                    if float(c["name"]) >= 0.9: ax.plot(*xy(c["r"] * scale, th), "o", ms=2.2, color="k", zorder=5)
                except ValueError: pass
            draw(c)
        if nd["children"]:
            t1, t2 = ang(nd["children"][0]["i"]), ang(nd["children"][-1]["i"]); rad = nd["r"] * scale
            ts = [t1 + (t2 - t1) * k / 40 for k in range(41)]
            ax.plot([rad * math.cos(t) for t in ts], [rad * math.sin(t) for t in ts], color="0.25", lw=0.6)
    draw(root)
    # ---- rings ----
    def wedge(i, r_in, r_out, color, alpha=1.0):
        th = math.degrees(ang(i)); w = math.degrees(slot) * 0.92
        ax.add_patch(Wedge((0, 0), r_out, th - w / 2, th + w / 2, width=r_out - r_in, facecolor=color, edgecolor="none", alpha=alpha))
    clusters = [c for c in sd.cluster50.unique() if c and (sd.cluster50 == c).sum() > 1]
    clu_col = {c: OKABE[j % len(OKABE)] for j, c in enumerate(clusters)}
    max_kb = sd.element_bp.max() / 1000
    for tag, r in sd.iterrows():
        i = r.tip_order
        wedge(i, *rr["sample"], ENV_COL.get(r.environment, "#999999"))
        for k in CARGO: wedge(i, *rr[k], CARGO_COL[k] if r[f"cargo_{k}"] else "white")
        wedge(i, *rr["type"], TYPE_COL.get(r.record_type, "#999999"))
        h = (r.element_bp / 1000) / max_kb * (rr["length"][1] - rr["length"][0])
        wedge(i, rr["length"][0], rr["length"][0] + h, "#4292C6")
        wedge(i, rr["af"][0], rr["af"][0] + r.af * (rr["af"][1] - rr["af"][0]), "#E6550D")
        if r.t4ss: ax.plot(*xy((rr["t4ss"][0] + rr["t4ss"][1]) / 2, ang(i)), marker="*", ms=5, color="#984EA3", zorder=6)
        th = ang(i); deg = math.degrees(th) % 360; flip = 90 < deg < 270
        ax.text(*xy(r_label, th), f"{r.genome} {strip_id_prefix(r.record)}", fontsize=4.2, rotation=deg + (180 if flip else 0),
                rotation_mode="anchor", ha="right" if flip else "left", va="center", color=ENV_COL.get(r.environment, "k"))
    # ring guides (thin circles) and ring names at the gap
    for k in rings:
        for rad in rr[k]:
            ax.add_patch(plt.Circle((0, 0), rad, fill=False, lw=0.25, color="0.8"))
        ax.text(*xy((rr[k][0] + rr[k][1]) / 2, math.radians(90)), {"sample": "environment", "defense": "defense", "metal": "metal", "is200": "IS200/IS605", "type": "INS/DEL/REP",                 "length": f"length (max {max_kb:.0f} kb)", "af": "AF (0-1)", "t4ss": "T4SS"}[k], fontsize=4.5, ha="center", va="center", rotation=0)
    # scale bar for the tree
    sb = 0.5; ax.plot([-0.9, -0.9 + sb * scale], [-1.0 - 0.0, -1.0], color="k", lw=0.8); ax.text(-0.9 + sb * scale / 2, -1.04, f"{sb} subst./site", fontsize=5, ha="center", va="top")
    lim = r_label + 0.55; ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    # ---- legends ----
    lax = fig.add_axes([0.77, 0.05, 0.22, 0.9]); lax.axis("off")
    h = [Patch(color="none", label="environment")] + [Patch(color=c, label=s) for s, c in ENV_COL.items() if s in set(sd.environment)]
    h += [Patch(color="none", label=""), Patch(color="none", label="cargo inside the element")] + [Patch(color=CARGO_COL[k], label=CARGO_NAME[k]) for k in CARGO]
    h += [Patch(color="none", label=""), Patch(color="none", label="record type")] + [Patch(color=c, label=k) for k, c in TYPE_COL.items() if k in set(sd.record_type)]
    h += [Patch(color="none", label=""), Patch(color="#4292C6", label="element length (bar)"), Patch(color="#E6550D", label="allele fraction (bar)"),
          Line2D([], [], marker="*", color="#984EA3", ls="none", label="T4SS genes inside"), Line2D([], [], marker="o", color="k", ls="none", ms=3, label="support >= 0.9")]
    lax.legend(handles=h, loc="upper left", fontsize=5, frameon=False, handlelength=1.2, labelspacing=0.35)
    fig.suptitle(a.title + f": {n} genes", fontsize=7, y=0.985)
    pdf = os.path.join(a.out, f"{name}.pdf"); fig.savefig(pdf); fig.savefig(pdf.replace(".pdf", ".png"), dpi=300); plt.close(fig)
    print("figure", pdf); print("source data", sd_path)
    print(f"tips {n}; environments {sd.environment.value_counts().to_dict()}; samples {sd['sample'].value_counts().to_dict()}; classes {sd.sv_class.value_counts().to_dict()}; types {sd.record_type.value_counts().to_dict()}; "
          f"length {sd.element_bp.min()}-{sd.element_bp.max()} bp; AF {sd.af.min()}-{sd.af.max()}; T4SS {int(sd.t4ss.sum())}; multi-member clusters {len(clusters)}; "
          f"cargo " + ", ".join(f"{k} {int(sd['cargo_' + k].sum())}" for k in CARGO))

if __name__ == "__main__":
    main()
