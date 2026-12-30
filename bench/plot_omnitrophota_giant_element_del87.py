#!/usr/bin/env python
"""Schematic of findel_DEL_87 (susan2_1096_C, Omnitrophota): 86,440 bp integrative element carrying g00965 deleted.
Reads ONLY source_data/*.csv (written by bench/omnitrophota_giant_element_del87_data.py).
Run: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_omnitrophota_giant_element_del87.py"""
import csv, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
OUT = "/groups/banfield/projects/multienv/findel/bench/figures/omnitrophota_giant_element_del87"
GIT = "/home/shuaiw/Finddel/bench/figures/omnitrophota_giant_element_del87"
DS, DE, FL = 1005522, 1091961, 10000
W0, W1 = DS - FL, DE + FL
INS = 1008938
C = dict(giant="#0072B2", lsr="#D55E00", zn="#E69F00", tnp="#CC79A7", other="#9A9A9A", flank="#CFCFCF", ribbon="#E3E3E3", span="#FFF1C9")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "pdf.fonttype": 42, "svg.fonttype": "none"})
genes = list(csv.DictReader(open(OUT + "/source_data/genes.csv")))
def cls(g):
    p = g["pfam_ga"]
    if g["gid"] == "g00965": return "giant"
    if "Recombinase" in p: return "lsr"
    if "Zn_ribbon_recom" in p: return "zn"
    if any(k in p for k in ("DDE_Tnp", "Transposase", "DEDD_Tnp", "UPF0236")): return "tnp"
    return "other" if g["inside_element"] == "1" else "flank"
for g in genes: g["cls"] = cls(g)
LABEL = {"g00969": "large serine recombinase\n(Recombinase + Zn_ribbon_recom;\nproMGE c3_n1ser, below GA)",
         "g01001": "Zn_ribbon_recom", "g00994": "HisKA / HATPase_c", "g00989": "Voltage_CLC", "g00973": "TPR"}
POS = {"g00969": (-0.3, -3.4, "right"), "g00973": (0, -1.6, "center"), "g00989": (0, -1.6, "right"),
       "g00994": (0, -3.2, "center"), "g01001": (0, -1.6, "left")}
fig = plt.figure(figsize=(183 / 25.4, 3.6))
ax = fig.add_axes([0.01, 0.12, 0.98, 0.76]); ax.set_xlim(W0 - 15000, W1 + 800); ax.set_ylim(-0.5, 12.6); ax.axis("off")
YR, YA, H = 7.0, 1.6, 0.9          # ref / alt track centres, arrow half height scale
HL = 1100                           # arrow head length (bp)
def arrow(x0, x1, y, strand, col, h=H, ec="none"):
    hl = min(HL, (x1 - x0) * 0.6)
    if strand == "+": pts = [(x0, y - h/2), (x1 - hl, y - h/2), (x1 - hl, y - h), (x1, y), (x1 - hl, y + h), (x1 - hl, y + h/2), (x0, y + h/2)]
    else: pts = [(x1, y - h/2), (x0 + hl, y - h/2), (x0 + hl, y - h), (x0, y), (x0 + hl, y + h), (x0 + hl, y + h/2), (x1, y + h/2)]
    ax.add_patch(Polygon(pts, closed=True, fc=col, ec=ec, lw=0.3, zorder=3))
# backbone lines and element span
ax.plot([W0, W1], [YR, YR], color="k", lw=0.6, zorder=1)
ax.add_patch(Rectangle((DS, YR - 1.55), DE - DS + 1, 3.1, fc=C["span"], ec="none", zorder=0))
ax.plot([W0, DS - 1], [YA, YA], color="k", lw=0.6, zorder=1); ax.plot([DS, DS + FL], [YA, YA], color="k", lw=0.6, zorder=1)
# ribbons
ax.add_patch(Polygon([(W0, YR - 0.6), (DS - 1, YR - 0.6), (DS - 1, YA + 0.6), (W0, YA + 0.6)], fc=C["ribbon"], ec="none", zorder=0))
ax.add_patch(Polygon([(DE + 1, YR - 0.6), (W1, YR - 0.6), (DS + FL, YA + 0.6), (DS, YA + 0.6)], fc=C["ribbon"], ec="none", zorder=0))
# genes
for g in genes:
    s, e = int(g["start"]), int(g["end"])
    col = C[g["cls"]]
    if e < W0 or s > W1: continue
    s, e = max(s, W0), min(e, W1)
    arrow(s, e, YR, g["strand"], col, h=H * (1.15 if g["cls"] in ("giant",) else 1), ec="k" if g["cls"] != "flank" else "none")
    # alt copies of flank genes
    if int(g["inside_element"]) == 0:
        if e < DS: arrow(s, e, YA, g["strand"], C["flank"])
        elif s > DE: arrow(s - (DE - DS + 1), e - (DE - DS + 1), YA, g["strand"], C["flank"])
# labels
def lab(x, y, t, ha="center", **kw): ax.text(x, y, t, ha=ha, va="bottom", fontsize=6.5, **kw)
g965 = [g for g in genes if g["gid"] == "g00965"][0]
lab((int(g965["start"]) + int(g965["end"])) / 2, YR + 1.25, "g00965, 15,257 aa (no Pfam)", color=C["giant"], fontweight="bold")
for gid, t in LABEL.items():
    g = [x for x in genes if x["gid"] == gid][0]; xm = (int(g["start"]) + int(g["end"])) / 2
    dx, dy, ha = POS[gid]
    ax.plot([xm, xm], [YR - 0.95, YR + dy + 0.1], color="0.4", lw=0.4, zorder=2)
    ax.text(xm + dx * 1000, YR + dy, t, ha=ha, va="top", fontsize=6, color=C[g["cls"]] if g["cls"] in ("lsr", "zn") else "0.2", linespacing=0.95)
# INS_88 triangle above g00965
ax.plot([INS], [YR + 0.95], marker="v", color="k", ms=4.5, zorder=5)
ax.annotate("+363 bp (findel_INS_88)", (INS, YR + 1.0), xytext=(INS + 2000, YR + 2.55), fontsize=6.5, ha="left", va="bottom",
            arrowprops=dict(arrowstyle="-", lw=0.4, color="k"))
# element bracket
yb = YR + 4.3
ax.plot([DS, DS, DE, DE], [yb - 0.3, yb, yb, yb - 0.3], color="k", lw=0.7)
ax.text((DS + DE) / 2, yb + 0.15, "86,440 bp element (deleted: %s-%s)" % (f"{DS:,}", f"{DE:,}"), ha="center", va="bottom", fontsize=7)
# flank labels, junction
ax.text(W0 + FL / 2, YA - 1.0, "left flank 10 kb", ha="center", va="top", fontsize=6.5, color="0.3")
ax.text(W1 + 600, YR + 1.9, "right flank 10 kb", ha="right", va="bottom", fontsize=6.5, color="0.3")
ax.text(W0 - 1500, YR, "ref\n(with element)", ha="right", va="center", fontsize=7, fontweight="bold", linespacing=1.0)
ax.text(W0 - 1500, YA, "alt\n(empty site)", ha="right", va="center", fontsize=7, fontweight="bold", linespacing=1.0)
ax.plot([DS, DS], [YA - 0.9, YA + 0.9], color="#D55E00", lw=1.2, zorder=6)
ax.text(DS + 6000, YA - 1.0, "junction 1,005,521 | 1,091,962: no att / direct repeat (2 bp microhomology),\nno tRNA within 3 kb of either end", ha="left", va="top", fontsize=6.3)
# repeats: breakpoint ticks on ref
for x in (DS, DE): ax.plot([x, x], [YR - 1.3, YR + 1.3], color="#D55E00", lw=1.0, zorder=6)
# scale bar
ax.plot([W1 - 10000, W1], [0.15, 0.15], color="k", lw=0.8); ax.text(W1 - 5000, 0.3, "10 kb", ha="center", va="bottom", fontsize=6.5)
# legend
from matplotlib.patches import Patch
hs = [Patch(fc=C["giant"], ec="k", lw=0.3, label="giant gene (no Pfam)"), Patch(fc=C["lsr"], ec="k", lw=0.3, label="large serine recombinase"),
      Patch(fc=C["zn"], ec="k", lw=0.3, label="Zn_ribbon_recom only"), Patch(fc=C["tnp"], ec="k", lw=0.3, label="transposase (Pfam)"),
      Patch(fc=C["other"], ec="k", lw=0.3, label="other element gene"), Patch(fc=C["flank"], ec="none", label="flank gene")]
fig.legend(handles=hs, loc="lower center", ncol=6, fontsize=6.3, frameon=False, bbox_to_anchor=(0.5, -0.01), handlelength=1.3, columnspacing=1.2)
fig.text(0.01, 0.985, "susan2_1096_C (Omnitrophota), findel_DEL_87: 86,440 bp deletion of an integrative element carrying g00965\nsupport 10, AF 0.14, audit CREDIBLE (empty site from a related strain's reads)", ha="left", va="top", fontsize=7.5, fontweight="bold")
for ext in ("pdf", "png"):
    fig.savefig(f"{OUT}/omnitrophota_giant_element_del87.{ext}", dpi=300)
os.makedirs(GIT, exist_ok=True)
for ext in ("pdf", "png"):
    fig.savefig(f"{GIT}/omnitrophota_giant_element_del87.{ext}", dpi=300)
