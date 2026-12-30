#!/usr/bin/env python
"""Protein architecture of susan2_1125_C g00802 (reference) vs the protein after DEL_64.

Reads only the source-data CSVs written by bench/omnitrophota_g00802_del64_protein_data.py.
Run in env sv_bench. 1-based closed aa coordinates.
"""
import csv, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon, FancyArrowPatch

OUT = "/groups/banfield/projects/multienv/findel/bench/figures/omnitrophota_g00802_del64_protein"
SD = os.path.join(OUT, "source_data")
NAME = "omnitrophota_g00802_del64_protein"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "pdf.fonttype": 42, "ps.fonttype": 42})
COL = {"membrane": "#0072B2", "regulatory": "#009E73", "enzyme": "#E69F00", "tpr": "#CC79A7"}
FS = "#D55E00"

def rd(n):
    return list(csv.DictReader(open(os.path.join(SD, n))))

summ = {r["key"]: int(float(r["value"])) for r in rd("g00802_del64_summary.csv")}
dom = rd("domains.csv"); tm = rd("tm_helices.csv"); rep = rd("internal_repeats.csv")
L, LA, K = summ["ref_aa"], summ["alt_aa"], summ["retained_aa_end"]
D0, D1, O0 = summ["deleted_aa_start"], summ["deleted_aa_end"], summ["out_of_frame_after_aa_start"]

fig, ax = plt.subplots(figsize=(7.2, 3.3))
YR, YA, H = 2.0, 0.0, 0.34
def bar(y, n):
    ax.add_patch(Rectangle((0, y - H / 2), n, H, fc="#E6E6E6", ec="#555555", lw=0.6, zorder=1))

bar(YR, L); bar(YA, LA)
# retained shading
ax.add_patch(Polygon([(0, YR - H / 2), (K, YR - H / 2), (K, YA + H / 2), (0, YA + H / 2)], fc="#BBBBBB", alpha=0.35, ec="none", zorder=0))

def draw_domains(y, upto):
    for d in dom:
        a, b = int(d["start_aa"]), int(d["end_aa"])
        if a > upto: continue
        weak = d["weak"] == "1"
        ax.add_patch(Rectangle((a, y - H / 2), b - a + 1, H, fc=COL[d["class"]], ec="k", lw=0.4, alpha=0.35 if weak else 0.95, zorder=2))
draw_domains(YR, L); draw_domains(YA, K)
# repeats: union of repeat modules within 5600-7600
ra = [r for r in rep if 5600 <= int(r["start_a"]) and int(r["end_b"]) <= 7600]
r0 = min(int(r["start_a"]) for r in ra); r1 = max(int(r["end_b"]) for r in ra)
ax.add_patch(Rectangle((r0, YR - H / 2), r1 - r0 + 1, H, fc="#F2F2F2", ec="#666666", hatch="////", lw=0.4, zorder=2))
# TM ticks
for t in tm:
    y = YR if t["protein"] == "ref" else YA
    a, b = int(t["start_aa"]), int(t["end_aa"])
    ax.add_patch(Rectangle((a, y - H / 2 - 0.07), max(b - a, 25), H + 0.14, fc="k", ec="k", lw=0.3, zorder=4))
# frameshift tail + stop
ax.add_patch(Rectangle((K, YA - H / 2 - 0.05), LA - K, H + 0.1, fc=FS, ec=FS, lw=0.8, zorder=5))
ax.plot([LA], [YA], marker="8", ms=7, color=FS, zorder=6)
ax.annotate("frameshift tail (11 aa) + stop", xy=(LA, YA), xytext=(LA + 700, YA + 0.02), fontsize=6.5, color=FS, va="center",
            arrowprops=dict(arrowstyle="-", lw=0.5, color=FS))
# out of frame segment on ref
ax.add_patch(Rectangle((O0 - 1, YR - H / 2), L - O0 + 1, H, fc="none", ec=FS, lw=1.0, ls=(0, (2, 1)), zorder=5))
# deleted span bracket below ref bar
yb = YR - 0.8
ax.plot([D0, D0, D1, D1], [yb + 0.07, yb, yb, yb + 0.07], color="k", lw=0.8)
ax.plot([O0, O0, L, L], [yb + 0.07, yb, yb, yb + 0.07], color=FS, lw=0.8)
ax.text(L, yb - 0.1, "273 aa out of frame\n(aa %s-%s)" % (format(O0, ","), format(L, ",")), ha="right", va="top", fontsize=6.5, color=FS)
ax.text((D0 + D1) / 2 - 800, yb - 0.1, "DEL_64: 33,194 bp deleted (frameshift), aa %s-%s" % (format(D0, ","), format(D1, ",")), ha="center", va="top", fontsize=7)
# HD-GYP homology arc
pair = [r for r in rep if 4800 <= int(r["start_a"]) <= 4900 and int(r["start_b"]) > 11000][0]
a = (int(pair["start_a"]) + int(pair["end_a"])) / 2; b = (int(pair["start_b"]) + int(pair["end_b"])) / 2
ax.add_patch(FancyArrowPatch((a, YR + H / 2), (b, YR + H / 2), connectionstyle="arc3,rad=-0.22", arrowstyle="-", lw=0.5, color="#555555", zorder=1))

# labels above ref bar, staggered
labs = {"SpoT-like HD": 2, "LspA-like signal peptidase II": 1, "TPR": 3, "HD-GYP 1": 1, "sigma70-like (weak)": 1,
        "PHP": 2, "HD-GYP 2": 1, "TrmB-like MTase": 2, "Radical SAM": 1}
xtext = {"SpoT-like HD": 600, "LspA-like signal peptidase II": 2700, "TPR": 3900, "HD-GYP 1": 5100,
         "sigma70-like (weak)": 8500, "PHP": 10100, "HD-GYP 2": 11800, "TrmB-like MTase": 13500, "Radical SAM": 14500}
for d in dom:
    a, b = int(d["start_aa"]), int(d["end_aa"]); lv = labs[d["label"]]
    yt = YR + 0.35 + 0.42 * lv
    ax.plot([(a + b) / 2, xtext[d["label"]]], [YR + H / 2, yt - 0.02], color="#777777", lw=0.4, zorder=1)
    ax.text(xtext[d["label"]], yt, "%s\n(%d-%d)" % (d["label"], a, b), ha="center", va="bottom", fontsize=6,
            color="#555555" if d["weak"] == "1" else "k")
# repeat label
ax.text((r0 + r1) / 2, YR - H / 2 - 0.04, "repeat modules (3 divergent copies)\naa %d-%d" % (r0, r1), ha="center", va="top", fontsize=5.8, color="#444444", linespacing=1.0)
# bar titles
ax.text(-250, YR, "ref g00802\n15,478 aa", ha="right", va="center", fontsize=7.5, weight="bold")
ax.text(-250, YA, "after DEL_64\n4,151 aa", ha="right", va="center", fontsize=7.5, weight="bold")
ax.text(K / 2, (YR + YA) / 2 - 0.04, "retained aa 1-%s" % format(K, ","), ha="center", va="center", fontsize=6.5, color="#333333")
# legend
from matplotlib.lines import Line2D
hs = [Rectangle((0, 0), 1, 1, fc=COL[k], ec="k", lw=0.4) for k in ("membrane", "regulatory", "enzyme", "tpr")]
hs += [Rectangle((0, 0), 1, 1, fc="k"), Rectangle((0, 0), 1, 1, fc="#F2F2F2", ec="#666666", hatch="////", lw=0.4)]
ax.legend(hs, ["membrane enzyme", "regulatory / signalling (HD, HD-GYP)", "enzyme", "TPR", "TM helix (tmhmm)", "internal repeat"],
          loc="lower center", bbox_to_anchor=(0.5, -0.02), ncol=6, fontsize=6, frameon=False, handlelength=1.2, columnspacing=1.0)
ax.set_xlim(-3300, L + 400); ax.set_ylim(-0.75, YR + 2.0)
ax.axis("off")
ax.set_title("susan2_1125_C g00802: reference vs DEL_64 protein", fontsize=8.5, weight="bold", loc="left", x=0.0)
fig.text(0.01, 0.045, "Kept: N-terminal membrane module (14 TM, LspA-like, SpoT-like HD) + TPR. Lost: both HD-GYP, PHP, TrmB-like MTase, radical SAM, the 2 TM hairpins\n"
         "and the C-terminal 6-TM module (%.1f%% of the protein). DEL_64 CREDIBLE, 2 molecules." % (100 * (1 - K / L)), fontsize=6.3, va="bottom", ha="left")
fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.17)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, "%s.%s" % (NAME, ext)), dpi=300)
print("fig:", os.path.join(OUT, NAME + ".png")); print("source:", SD)
print("ref %d aa, alt %d aa, retained 1-%d, lost %.1f%%, TM ref %d alt %d" % (L, LA, K, 100 * (1 - K / L),
      sum(t["protein"] == "ref" for t in tm), sum(t["protein"] == "alt" for t in tm)))
for d in dom: print(d["label"], d["start_aa"], d["end_aa"], d["class"], "weak" if d["weak"] == "1" else "")
