"""Figure cpr_ie_families: the conserved protein superfamilies of the 54 CPR integrative elements (batch run
2026-11-05_a2a5675, >= 10 kb complete InDels, sv_class integrative_element).
(a) per superfamily (>= 3 element groups), the number of independent host lineages (of 13) carrying it;
(b) presence of each superfamily in each element group (rows; elements of one group = copies / alleles / the same
element in susan and susan2), coloured by functional category; rows ordered by host lineage.
Reads only the source data written by CPR_IE_protein_clusters/fig_data.py:
  cpr_ie_families_source_data.csv (one row per element x superfamily membership = the raw points)
  cpr_ie_families_source_data_superfamilies.csv (per-superfamily annotation; host lineage counts recomputed below)
usage: python bench/plot_cpr_ie_families.py [figure dir]"""
import sys, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import strip_id_prefix
D = sys.argv[1] if len(sys.argv) > 1 else "/groups/banfield/projects/multienv/findel/bench/figures/cpr_ie_families"
R = pd.read_csv(f"{D}/cpr_ie_families_source_data.csv"); S = pd.read_csv(f"{D}/cpr_ie_families_source_data_superfamilies.csv")
plt.rcParams.update({"font.size": 6, "font.family": "DejaVu Sans", "axes.linewidth": 0.5, "pdf.fonttype": 42})
COL = {"recombinase": "#D55E00", "RDF / regulator": "#0072B2", "transposase / RT": "#E69F00", "DNA modification / defense": "#009E73",
       "phage / replication / transfer": "#CC79A7", "transport / surface": "#56B4E9", "unknown": "#8C8C8C"}
NL = R.host_lineage.nunique()
r = R[R.superfamily != "none"]
lin = r.groupby("superfamily").host_lineage.nunique(); grp = r.groupby("superfamily").element_group.nunique()
S = S.set_index("superfamily"); S["n_lin"] = lin; S["n_grp"] = grp
order = list(COL); S["ci"] = S.category.map(order.index)
cols = S.sort_values(["ci", "n_lin", "n_grp"], ascending=[True, False, False]).index.tolist()
# rows: element groups ordered by host lineage (largest lineage first), then group size
g = R.groupby("element_group").agg(lin=("host_lineage", "first"), order=("host_order", "first"), size=("size_bp", "max"),
                                   el=("element", "first"), n=("element", "nunique"))
lsize = g.groupby("lin").size(); g["ls"] = g.lin.map(lsize)
g = g.sort_values(["ls", "lin", "size"], ascending=[False, True, False]); rows = g.index.tolist()
fig = plt.figure(figsize=(183 / 25.4, 185 / 25.4))
ax0 = fig.add_axes([0.36, 0.83, 0.62, 0.12]); ax1 = fig.add_axes([0.36, 0.25, 0.62, 0.575], sharex=ax0)
x = range(len(cols))
ax0.bar(x, [S.loc[c, "n_lin"] for c in cols], width=0.75, color=[COL[S.loc[c, "category"]] for c in cols], edgecolor="white", linewidth=0.5)
ax0.axhline(NL, color="#999999", lw=0.5, ls=":"); ax0.text(len(cols) - 0.5, NL, f"all {NL} host lineages", ha="right", va="bottom", fontsize=5.5, color="#555555")
for i, c in enumerate(cols):
    ax0.text(i, S.loc[c, "n_lin"] + 0.2, f"{int(S.loc[c, 'n_lin'])}", ha="center", va="bottom", fontsize=5)
ax0.set_ylim(0, NL + 2); ax0.set_ylabel("host lineages"); ax0.spines[["top", "right"]].set_visible(False)
ax0.tick_params(axis="x", bottom=False, labelbottom=False); ax0.set_title("a", loc="left", fontweight="bold", fontsize=8, x=-0.56)
pres = set(zip(r.element_group, r.superfamily))
for yi, eg in enumerate(rows):
    for xi, c in enumerate(cols):
        if (eg, c) in pres: ax1.add_patch(plt.Rectangle((xi - 0.4, yi - 0.4), 0.8, 0.8, color=COL[S.loc[c, "category"]], lw=0))
# lineage separators
prev = None
for yi, eg in enumerate(rows):
    if prev is not None and g.loc[eg, "lin"] != prev: ax1.axhline(yi - 0.5, color="#bbbbbb", lw=0.4)
    prev = g.loc[eg, "lin"]
ax1.set_ylim(len(rows) - 0.5, -0.5); ax1.set_xlim(-0.6, len(cols) - 0.4)
lab = [f"{eg} {g.loc[eg, 'order']}  {g.loc[eg, 'el'].split('|')[0]} {strip_id_prefix(g.loc[eg, 'el'].split('|')[1])}"
       f"{' (+' + str(g.loc[eg, 'n'] - 1) + ')' if g.loc[eg, 'n'] > 1 else ''}  {g.loc[eg, 'size'] / 1000:.1f} kb" for eg in rows]
ax1.set_yticks(range(len(rows))); ax1.set_yticklabels(lab, fontsize=4.8)
ax1.set_xticks(list(x)); ax1.set_xticklabels([f"{c} {S.loc[c, 'label']}{' *' if S.loc[c, 'cpr_restricted'] else ''}" for c in cols], rotation=60, ha="right", fontsize=5.5)
ax1.tick_params(length=0); [s.set_visible(False) for s in ax1.spines.values()]
ax1.set_title("b", loc="left", fontweight="bold", fontsize=8, x=-0.56)
fig.legend(handles=[Patch(color=COL[k], label=k) for k in order], loc="lower left", bbox_to_anchor=(0.01, 0.003), ncol=7, handlelength=1.2, columnspacing=1.0, frameon=False, fontsize=5.5)
fig.text(0.99, 0.035, "* every UniProtKB best hit is a Patescibacteria (CPR) protein", ha="right", fontsize=5, color="#555555")
for ext in ("pdf", "png"): fig.savefig(f"{D}/cpr_ie_families.{ext}", dpi=300)
print(f"{D}/cpr_ie_families.pdf"); print(f"{D}/cpr_ie_families_source_data.csv")
print(f"{R.element.nunique()} elements, {len(rows)} element groups, {NL} host lineages, {len(cols)} superfamilies")
print(S.loc[cols, ["label", "category", "n_grp", "n_lin"]].head(12).to_string())
