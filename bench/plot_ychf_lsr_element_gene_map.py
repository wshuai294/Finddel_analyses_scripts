"""Style since 2026-12-09: every text 7 pt, Arial (bench/paper_fonts.py); page height re-laid out (labels in spread slots of 3.7 mm with leader lines).

Single-track gene map of the 19.5 kb large-serine-recombinase (LSR) element E006 inserted at the start of the host gene ychF of a
Saccharibacteria genome (6 kb host flanks), in the style of Figure 4 (the genes layout of bench/plot_fig_cpr_lsr_profile.py: same x
transform, arrows, element band, 60 degree labels in slots of 2.45 mm, class colours of bench/cpr_gene_map_common.py).

ORIENTATION (--orientation): "reverse" (default, as Figure 4; shuai 2026-12-09) = x_kb = (el_end + 1 - pos) / 1000, the LSR and ychF at
0 on the left, the element to the right, a gene points right when strand == "-". "genome" = the genome direction, x_kb =
(pos - el_start) / 1000, the LSR and ychF at the right end of the element, a gene points right when strand == "+".

Rows: the allele E006 of the table written by bench/cpr_site_gene_maps.py for the Sacchari_3 construct (the element at Sacchari_3
936,445; the same element as the 19.5 kb insertion at Sacchari_8 943,526 of Figure 2a). Window coordinates, 1-based closed.

Usage (env sv_bench, from /home/shuaiw/Findel):
  python bench/plot_ychf_lsr_element_gene_map.py --build    # table -> <out>/ychf_lsr_element_gene_map_source_data.csv
  python bench/plot_ychf_lsr_element_gene_map.py            # source data -> pdf, png, _drawn.csv
"""
import argparse, collections, csv, math, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Polygon, Rectangle
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cpr_gene_map_common as GM  # noqa: E402
import paper_fonts as PF  # noqa: E402
PF.use_paper_font()

F = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()
ap.add_argument("--build", action="store_true", help="write the source data from --table and stop")
ap.add_argument("--table", default=f"{F}/backup/bench_figures_2026-12-04/figures/cpr_site_gene_maps/cpr_site_gene_maps_source_data.csv")
ap.add_argument("--allele", default="E006")
ap.add_argument("--out", default=f"{F}/bench/figures/ychf_lsr_element_gene_map")
ap.add_argument("--orientation", choices=("reverse", "genome"), default="reverse", help="reverse = as Figure 4 (LSR at 0 on the left); genome = genome direction")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
SRC = f"{a.out}/ychf_lsr_element_gene_map_source_data.csv"

if a.build:
    with open(a.table) as fh:
        rd = csv.DictReader(fh)
        rows = [r for r in rd if r["allele"] == a.allele]
        cols = rd.fieldnames
    assert rows, f"no rows of allele {a.allele}"
    with open(SRC, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows of {a.allele} -> {SRC}")
    sys.exit(0)

plt.rcParams.update({"axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "axes.spines.top": False, "axes.spines.right": False})
MM = 1 / 25.4
RA, _merged = GM.load(SRC)
assert all(r["feature"] == "CDS" for r in RA), "a tRNA / LOOT row is present: draw it as Figure 4 does (not implemented here)"
r0 = RA[0]
ES, EE, WIN = r0["el_start"], r0["el_end"], r0["window_bp"]
REV = a.orientation == "reverse"
XK = (lambda p: (EE + 1 - p) / 1000.0) if REV else (lambda p: (p - ES) / 1000.0)   # reverse: 0 = the element end at ychF (Figure 4); genome: 0 = the left end of the element
xmin, xmax = sorted((XK(1), XK(WIN)))
ELKB = (EE - ES + 1) / 1000.0

W, AWMM, GHm, BHm, MAXC = 183.0, 181.0, 1.8, 2.8, 17
ROT, FSL, GAPMM = 60, PF.TEXT_PT, 3.7
PITCH, TOPM, LEGH = 29.0, 5.0, 8.0       # top margin: the longest slanted label (17 characters) ends 1.5 mm under the edge; legend = two rows
AH = PITCH
H = 1 + TOPM + AH + 10.5 + LEGH + 1.0
fig = plt.figure(figsize=(W * MM, H * MM))
ax = fig.add_axes([1 / W, 1 - (1 + TOPM + AH) / H, AWMM / W, AH / H])
MMKB = AWMM / (xmax - xmin + 0.6)
ax.set_xlim(xmin - 0.3, xmax + 0.3); ax.set_ylim(AH, 0); ax.set_yticks([])
for sp in ("left", "right", "top"):
    ax.spines[sp].set_visible(False)
ax.set_xticks(range(0, int(xmax) + 1, 5)); ax.tick_params(axis="x", labelsize=PF.TEXT_PT, length=2)
ax.set_xlabel("kb from the element end at ychF (element to the right; host flanks 6 kb)" if REV else
              "kb from the left end of the element (genome orientation; host flanks 6 kb)", fontsize=PF.TEXT_PT, labelpad=1.5)
y = PITCH - 5.4

NICE = [("Copper-translocating P-type ATPase", "Cu P-type ATPase"), ("Cytochrome C biogenesis", "Cyt c biogenesis"),
        ("Protein-disulfide isomerase", "S-S isomerase"), ("Redoxin + AhpC-TSA", "Redoxin"), ("FtsK_SpoIIIE + AAA_22", "FtsK + AAA_22"),
        ("Aspartate ammonia-lyase", "Asp ammonia-lyase"), ("integron gene cassette", "integron cassette"), ("Restriction endonuclease", "REase"),
        ("helix-turn-helix regula.", "HTH regulator"), ("PLD phosphodiesterase", "PLD domain"), ("Cd", "Cd ATPase"),
        # short forms of this element's names (GM.label cuts at a bracket or at 24 characters; MAXC = 17 as in Figure 4)
        ("Bifunctional", "RelA/SpoT (ppGpp)"), ("ADP-ribosylglycohydrola.", "ADPr hydrolase"), ("Phospholipase/Carboxyle.", "Carboxylesterase"),
        ("Cell division FtsK", "FtsK"), ("HAD family hydrolase", "HAD hydrolase"), ("Heat-shock Hsp70", "Hsp70 (DnaK)"),
        ("Nucleotide exchange fac.", "GrpE"), ("Methionine ABC transpor.", "MetQ-like"), ("Helix-turn-helix regula.", "HTH regulator")]


def nice_name(r):
    if r["where"].startswith("host") or r["annotation"].startswith("unknown") or r["function_class"] in ("unknown", "fold match only"):
        return ""
    lb = GM.label(r)
    if lb == "DNA" and "methyltransferase" in r["annotation"]:
        return "DNA MTase (C5)"
    return dict(NICE).get(lb, lb)


RND = fig.canvas.get_renderer(); INV = ax.transData.inverted()


def box_of(tx):
    e = tx.get_window_extent(RND); (xa_, ya_), (xb_, yb_) = INV.transform([(e.x0, e.y0), (e.x1, e.y1)])
    return (min(xa_, xb_), max(xa_, xb_), min(ya_, yb_), max(ya_, yb_))


a0, a1 = sorted((XK(1), XK(WIN)))
ax.plot([a0, a1], [y, y], color="black", lw=0.5, zorder=1)
s0, s1 = sorted((XK(ES - 0.5), XK(EE + 0.5)))
ax.add_patch(Rectangle((s0, y - BHm), s1 - s0, 2 * BHm, fc="#FFF1C9", ec="none", zorder=0.8))
# no title at the upper left since 2026-12-11 (shuai: "这个图去除左上角的标注"; it was "LSR element at ychF" over the element length, 19.5 kb, which the x axis shows)
for xx in (XK(ES - 0.5), XK(EE + 0.5)):
    ax.plot([xx, xx], [y - BHm, y + BHm], color="#D55E00", lw=0.6, zorder=2)

feat, cands = [], []
for r in RA:
    x0, x1 = sorted((XK(r["start"] - 0.5), XK(r["end"] + 0.5))); fwd = r["strand"] == ("-" if REV else "+"); mid = (x0 + x1) / 2   # reverse (Figure 4): a "-" gene points right; genome: a "+" gene
    nme, c = GM.cat(r); hl = min(0.22, x1 - x0)
    pts = [(x0, y - GHm), (x1 - hl, y - GHm), (x1, y), (x1 - hl, y + GHm), (x0, y + GHm)] if fwd else [(x1, y - GHm), (x0 + hl, y - GHm), (x0, y), (x0 + hl, y + GHm), (x1, y + GHm)]
    ax.add_patch(Polygon(pts, closed=True, fc=c, ec="black", lw=0.35, zorder=3))
    lb = nice_name(r); fi = len(feat)
    inel = r["where"].startswith("element")
    feat.append(dict(feature="CDS", start_bp=r["start"], end_bp=r["end"], drawn_start_kb=round(x0, 4), drawn_end_kb=round(x1, 4), strand=r["strand"],
                     category=nme, label=GM.label(r), label_drawn=0, locus=r["locus"], rep=r["rep"], annotation=r["annotation"],
                     function_class=r["function_class"], pfam=r["pfam"], label_status=""))
    if r["where"] == "host_boundary":
        cands.append((0, mid, "ychf", "black", True, fi))          # replaced below by the italic text
    elif nme == GM.LSR[0]:
        cands.append((0, mid, "LSR", "#D55E00", True, fi))
    elif nme == GM.HOST[0]:
        feat[fi]["label_status"] = "host gene, no label"
    elif nme == "conjugation" and lb:
        cands.append((0, mid, lb, "black", False, fi))
    elif nme == GM.HYP[0]:
        feat[fi]["label_status"] = "unnamed: class unknown"
    elif r["function_class"] == "fold match only":
        feat[fi]["label_status"] = "fold match only, no label"
    elif not lb:
        feat[fi]["label_status"] = "no usable name (annotation: weak or function-free)"
    elif len(lb) > MAXC:
        feat[fi]["label_status"] = f"name too long ({len(lb)} characters)"
    else:
        cands.append((1, mid, lb, "black", False, fi))

# every candidate label is drawn (7 pt labels in slots of GAPMM need more room than the genes give): the label anchors are spread
# by isotonic regression (least squared displacement, minimum spacing GAPMM, order kept); a displaced label keeps a leader line to its gene
order = sorted(cands, key=lambda c: c[1])
g_kb = GAPMM / MMKB
z = [c[1] - i_ * g_kb for i_, c in enumerate(order)]
blocks = []                                            # pool adjacent violators: [mean, count]
for v in z:
    blocks.append([v, 1])
    while len(blocks) > 1 and blocks[-2][0] > blocks[-1][0]:
        m2, n2 = blocks.pop(); m1, n1 = blocks.pop(); blocks.append([(m1 * n1 + m2 * n2) / (n1 + n2), n1 + n2])
bz = [b[0] for b in blocks for _ in range(b[1])]
for i_, (pr, mid, tx, col, bold, fi) in enumerate(order):
    anc = bz[i_] + i_ * g_kb
    ital = tx == "ychf"
    if ital:
        tx = "ychF"
    feat[fi]["label_drawn"] = 1; feat[fi]["label"] = tx
    feat[fi]["label_status"] = "drawn" if abs(anc - mid) * MMKB < 0.3 else f"drawn, anchor shifted {(anc - mid) * MMKB:+.1f} mm (leader line)"
    top = y - BHm
    ax.plot([mid, mid, anc], [y - GHm - 0.2, top - 1.0, top - 3.4], color="#888888", lw=0.25, zorder=7)
    ax.text(anc - 0.25 / MMKB, top - 3.6, tx, rotation=ROT, ha="left", va="bottom", rotation_mode="anchor", fontsize=FSL, color=col,
            fontweight="bold" if bold else "normal", fontstyle="italic" if ital else "normal", zorder=8)

shown = []
for f_ in feat:
    if f_["category"] not in shown:
        shown.append(f_["category"])
SHORT = [(GM.LSR[0], "large serine recombinase", GM.LSR[1]), ("other recombinase / transposase / IS", "other recombinase / IS", "#E69F00"),
         ("conjugation", "conjugation", "#0072B2"), ("replication / repair / nucleic-acid enzyme", "replication / repair", "#009E73"),
         ("defense / restriction-modification", "defense / R-M", "#CC79A7"), ("metal / stress / metabolism (host-benefit cargo)", "metal / stress cargo", "#56B4E9"),
         ("regulation", "regulation", "#F0E442"), (GM.OTHER[0], "other named protein", GM.OTHER[1]), (GM.HYP[0], "unknown", GM.HYP[1]),
         (GM.HOST[0], "host gene", GM.HOST[1])]
hdl = [Patch(fc=c, ec="black", lw=0.35, label=s) for k, s, c in SHORT if k in shown]
ncol = math.ceil(len(hdl) / 2)
fig.legend(handles=hdl, fontsize=PF.TEXT_PT, loc="upper left", bbox_to_anchor=(1.5 / W, 1 - (1 + TOPM + AH + 10.5) / H), frameon=False, ncol=ncol,
           handlelength=1.3, handletextpad=0.5, columnspacing=1.0, labelspacing=0.3, borderaxespad=0.0, borderpad=0.0)

df = pd.DataFrame(feat)
df.to_csv(f"{a.out}/ychf_lsr_element_gene_map_drawn.csv", index=False)
PF.assert_text_sizes(fig)
fig.savefig(f"{a.out}/ychf_lsr_element_gene_map.pdf")
fig.savefig(f"{a.out}/ychf_lsr_element_gene_map.png", dpi=300)
lsr = next(r for r in RA if GM.cat(r)[0] == GM.LSR[0])
inside = [f_ for f_ in feat if ES <= (f_["start_bp"] + f_["end_bp"]) / 2 <= EE and f_["category"] != GM.HOST[0]]
print(f"figure {W:.0f} x {H:.1f} mm; element {EE - ES + 1} bp ({ELKB:.1f} kb), window {WIN} bp")
print("genes per class (whole window):", dict(collections.Counter(f_["category"] for f_ in feat)))
print("element genes per class:", dict(collections.Counter(f_["category"] for f_ in inside)))
print(f"LSR {lsr['end'] - lsr['start'] + 1} bp = {(lsr['end'] - lsr['start'] + 1) // 3 - 1} aa")
print("labels drawn:", int(df.label_drawn.sum()), "dropped:", int((df.label_status.str.startswith("dropped")).sum()))
for f_ in feat:
    if f_["label_status"] not in ("", "drawn", "host gene, no label"):
        print("  ", f_["start_bp"], f_["end_bp"], f_["category"], "|", f_["label"], "|", f_["label_status"])
print(f"{a.out}/ychf_lsr_element_gene_map.png")
