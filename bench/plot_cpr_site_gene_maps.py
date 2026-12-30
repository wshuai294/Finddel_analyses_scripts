"""Gene maps of the 13 element alleles of the Sacchari-3 site matrix on one page, each with 6 kb of host on both sides and the
tRNAs (shuai 2026-11-09: "把这里的几个 indel 的基因图画在同一个 pdf 上面，把插入位点前后的宿主基因，还有 tRNA 也画出来。我想看看
他们有没有什么 pattern"). One track per allele, all on one scale, every track oriented so that the site gene (the tRNA, or ychF)
is on the left and the element runs to the right from x = 0 (= the element end next to the site gene); "rev" = drawn as the
reverse complement of the genome. Reads only the source data CSV written by bench/cpr_site_gene_maps.py table.
An exploratory figure: 260 mm wide so that every annotated gene can carry its label.
Sacchari_B: the same page for the alleles of the Sacchari_B site matrix (figure bench/figures/cpr_site_gene_maps_B/).
usage: python bench/plot_cpr_site_gene_maps.py [Sacchari_3|Sacchari_B]   (env sv_bench)"""
import collections, os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, Patch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cpr_gene_map_common import load, cat, label, spread, LSR, HYP, HOST, OTHER, CLASSES

GENOME = sys.argv[1] if len(sys.argv) > 1 else "Sacchari_3"; SUFFIX = "" if GENOME == "Sacchari_3" else "_" + GENOME.split("_")[1]
FIG = f"/groups/banfield/projects/multienv/findel/bench/figures/cpr_site_gene_maps{SUFFIX}"; SRC = f"{FIG}/cpr_site_gene_maps{SUFFIX}_source_data.csv"
R, MERGED = load(SRC)
ORDER = list(dict.fromkeys(r["allele"] for r in R))

# orientation: the site gene (the site's tRNA; ychF) is the feature of that name nearest to an element end; it goes to the left
tracks = []
for a in ORDER:
    rows = [r for r in R if r["allele"] == a]; x0 = rows[0]; es, ee = x0["el_start"], x0["el_end"]; site = x0["site"]
    if site.startswith("tRNA"):
        aa = site[5:8]; cand = [r for r in rows if r["feature"] == "tRNA" and aa.lower() in r["annotation"].lower()]
    else:
        cand = [r for r in rows if r["feature"] == "CDS" and "YchF-GTPase_C" in r["pfam"]]
    def dist(r): return min(abs(r["start"] - ee), abs(r["end"] - ee), abs(r["start"] - es), abs(r["end"] - es))
    if not cand: cand = [r for r in rows if r["feature"] == "tRNA" and dist(r) <= 200]     # tRNAscan-SE -B calls the tRNA-Asn site tRNA "Undet"
    sg = min(cand, key=dist) if cand else None
    right = sg is not None and min(abs(sg["start"] - ee), abs(sg["end"] - ee)) < min(abs(sg["start"] - es), abs(sg["end"] - es))
    anchor, sign = (ee + 1, -1) if right else (es, 1)          # x = sign * (pos - anchor) / 1000: the element spans 0 .. length
    tracks.append(dict(a=a, rows=rows, site=site, name=x0["name"], es=es, ee=ee, anchor=anchor, sign=sign, sg=sg, W=x0["window_bp"], segs=x0["segments"]))

def X(t, p): return t["sign"] * (p - t["anchor"]) / 1000.0

xmin = min(min(X(t, 1), X(t, t["W"])) for t in tracks); xmax = max(max(X(t, 1), X(t, t["W"])) for t in tracks)
# geometry in mm; one track = TH mm = 1 y unit: element band 1-9 mm, gene axis at 5 mm, labels from 9.6 mm (60 degrees, <= 24 characters), title at the top
Wmm = 260; Lmm = 6; TH = 34.0; TOPmm = 4; BOTmm = 26; Hmm = TOPmm + TH * len(tracks) + BOTmm; U = 1 / TH
fig = plt.figure(figsize=(Wmm / 25.4, Hmm / 25.4)); ax = fig.add_axes([Lmm / Wmm, BOTmm / Hmm, (Wmm - 2 * Lmm) / Wmm, TH * len(tracks) / Hmm])
ax.set_xlim(xmin - 0.3, xmax + 0.3); ax.set_ylim(0, len(tracks)); ax.set_yticks([]); [ax.spines[s].set_visible(False) for s in ("left", "right", "top")]
ax.set_xlabel("kb from the element end at the site gene (element to the right; host flanks 6 kb)", fontsize=6.5); ax.tick_params(axis="x", labelsize=6)
SEGC = {"Cu-ICE core": "#FBE3D0", "module A": "#D6ECF7", "module B": "#DDF0D0", "15.6 kb element": "#F3E0F0", "E016 (nested)": "#D6ECF7", "E007": "#FBE3D0"}
MMKB = (Wmm - 2 * Lmm) / (xmax - xmin + 0.6); ROT = 60; FS = 4.2; GAP = 2.05 / MMKB      # label spacing: 4.2 pt lines at 60 degrees need >= 2.05 mm along x
GH = 2.6 * U; BH = 4.0 * U; prev_site = None; summary = []




for i, t in enumerate(tracks):
    y = len(tracks) - 1 - i + 5.0 * U
    if t["site"] != prev_site and i: ax.axhline(len(tracks) - i, color="#888888", lw=0.5, ls=(0, (4, 3)))
    prev_site = t["site"]
    a0, a1 = sorted((X(t, 1), X(t, t["W"]))); ax.plot([a0, a1], [y, y], color="black", lw=0.5, zorder=1)
    e0, e1 = sorted((X(t, t["es"] - 0.5), X(t, t["ee"] + 0.5)))
    segs = [s.rsplit(":", 1) for s in t["segs"].split(";") if s] or [["", f"{t['es']}-{t['ee']}"]]
    for n, se in segs:
        s0, s1 = sorted((X(t, int(se.split("-")[0]) - 0.5), X(t, int(se.split("-")[1]) + 0.5)))
        ax.add_patch(Rectangle((s0, y - BH), s1 - s0, 2 * BH, fc=SEGC.get(n, "#FFF1C9"), ec="none", zorder=0))
        if n: ax.text((s0 + s1) / 2, y - BH + 0.1 * U, n, ha="center", va="bottom", fontsize=4.5, color="#555555", zorder=6)
    for xx in (e0, e1): ax.plot([xx, xx], [y - BH, y + BH], color="#D55E00", lw=0.7, zorder=2)
    ax.text(xmin - 0.2, len(tracks) - i - 1.2 * U, f"{t['site']}   {t['name']}" + ("   (rev)" if t["sign"] < 0 else ""), ha="left", va="top", fontsize=6.5, fontweight="bold")
    labs = []; nl = collections.Counter()
    for r in t["rows"]:
        x0, x1 = sorted((X(t, r["start"] - 0.5), X(t, r["end"] + 0.5))); fwd = (r["strand"] == "+") == (t["sign"] > 0); mid = (x0 + x1) / 2
        if r["feature"] == "CDS":
            n, c = cat(r); nl[n] += 1; hl = min(0.22, x1 - x0)
            pts = [(x0, y - GH), (x1 - hl, y - GH), (x1, y), (x1 - hl, y + GH), (x0, y + GH)] if fwd else [(x1, y - GH), (x0 + hl, y - GH), (x0, y), (x0 + hl, y + GH), (x1, y + GH)]
            ax.add_patch(Polygon(pts, closed=True, fc=c, ec="black", lw=0.35, zorder=3)); lb = label(r)
            if lb: labs.append((mid, lb, "#D55E00" if n == LSR[0] else "#444444" if n == HOST[0] else "black", n == LSR[0]))
        elif r["feature"] == "LOOT":
            ax.add_patch(Rectangle((x0, y - 3.4 * U), x1 - x0, 6.8 * U, fc="#882255", ec="black", lw=0.4, zorder=4)); labs.append((mid, "LOOT RNA", "#882255", False)); nl["LOOT"] += 1
        else:
            issite = r is t["sg"]; ax.add_patch(Rectangle((min(x0, mid - 0.04), y - 3.4 * U), max(x1 - x0, 0.08), 6.8 * U, fc="black" if issite else "#555555", ec="none", zorder=5))
            ax.annotate("", xy=(mid + (0.16 if fwd else -0.16), y - 3.7 * U), xytext=(mid - (0.16 if fwd else -0.16), y - 3.7 * U), arrowprops=dict(arrowstyle="-|>", lw=0.5, color="black", mutation_scale=4), zorder=5)
            labs.append((mid, r["annotation"] + (" = site" if issite else ""), "black", issite)); nl["tRNA"] += 1
    labs.sort(); top = y + BH                                    # labels start above the element band; a leader runs from each gene to its label
    for (mid, lb, col, bold), xl in zip(labs, spread([l[0] for l in labs], GAP)):
        ax.plot([mid, mid, xl, xl], [y + GH + 0.2 * U, top - 0.6 * U, top + 1.2 * U, top + 1.6 * U], color="#888888", lw=0.25, zorder=7)
        ax.text(xl - 0.25 / MMKB, top + 1.8 * U, lb, rotation=ROT, ha="left", va="bottom", rotation_mode="anchor", fontsize=FS, color=col, fontweight="bold" if bold else "normal")
    summary.append((t["a"], t["site"], "rev" if t["sign"] < 0 else "fwd", dict(nl)))
h = [Patch(fc=LSR[1], ec="black", lw=0.35, label=LSR[0])] + [Patch(fc=c, ec="black", lw=0.35, label=n) for n, c in CLASSES] + \
    [Patch(fc=OTHER[1], ec="black", lw=0.35, label=OTHER[0]), Patch(fc=HYP[1], ec="black", lw=0.35, label="unknown"), Patch(fc=HOST[1], ec="black", lw=0.35, label=HOST[0]),
     Patch(fc="black", label="tRNA (black = the site tRNA, grey = other; arrow below = direction)"), Patch(fc="#882255", ec="black", lw=0.4, label="LOOT RNA (Rfam RF03000)"),
     Patch(fc="#FFF1C9", ec="#D55E00", lw=0.7, label="element interval (shaded; orange lines = its ends)")]
fig.legend(handles=h, fontsize=5.5, loc="lower left", bbox_to_anchor=(Lmm / Wmm, 0.004), frameon=False, ncol=3, handlelength=1.5, columnspacing=1.5)
for ext in ("pdf", "png"): fig.savefig(f"{FIG}/cpr_site_gene_maps{SUFFIX}.{ext}", dpi=300)
print("figure:", f"{FIG}/cpr_site_gene_maps{SUFFIX}.pdf", "/ .png"); print("source data:", SRC)
for s in summary: print(" ", *s)
print("frameshift-split ORFs drawn as one gene (group, ORFs, start, end):", *MERGED, sep="\n  ")
