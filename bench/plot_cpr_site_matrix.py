"""Allele frequency matrix of the PB LSR integrative elements in the RES samples, from read counts on Sacchari-3 (shuai 2026-11-08:
"从 reads 出发，统计支持 allele 的 reads 数，来算比例。而且都以 Sacchari-3 为 ref 算"). Rows = the samples with >= 3x depth on Sacchari-3
(RES_* then RES_RHZ_*, by date, name order only: what the two name forms mean is not documented; * = the source sample of an
assembly); columns = the element alleles at the sites (one column per element allele; the empty / absent state of a site is not drawn,
it is 1 - the sum of the site's columns, its reads are in the source data); cell = reads supporting the allele / reads crossing the site's diagnostic junction
(shade and number; the read counts k / n are in the source data; n = 0: "n.d."). Reads only the source data CSV written by
bench/curated_cpr_allele_reads.py count.
usage: python bench/plot_cpr_site_matrix.py   (env sv_bench)"""
import csv, sys, textwrap
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.transforms as mtr
from matplotlib.patches import Rectangle, Patch

# argv[1]: S3 (default; the PB sites on Sacchari-3) or B (the B-type species' sites on Sacchari-B; shuai 2026-11-08 "类似的，画个 Sacchari B 的图")
TAG = sys.argv[1] if len(sys.argv) > 1 else "S3"; GEN = {"S3": "Sacchari-3", "B": "Sacchari-B"}[TAG]
FIG = "/groups/banfield/projects/multienv/findel/bench/figures/cpr_site_matrix" + ("" if TAG == "S3" else "_B"); SRC = f"{FIG}/cpr_site_matrix_source_data.csv"
R = list(csv.DictReader(open(SRC)))
els = [e for e in dict.fromkeys(r["element"] for r in R) if not e.endswith("_empty")]   # empty states stay in the source data, not drawn (shuai 2026-11-08)
SRC_OF = {"RES_22_06_09_W1_D1_B": "Sacchari-1", "RES_22_07_14_D1_D1_B": "Sacchari-2", "RES_RHZ_22_06_09_W1_R3": "Sacchari-3", "RES_RHZ_22_07_05_W1_R2": "Sacchari-4", "RES_RHZ_22_07_14_D2_R1": "Sacchari-8"} if TAG == "S3" else {"RES_RHZ_22_07_14_D2_R1": "Sacchari-B"}
info = {e: next(r for r in R if r["element"] == e) for e in els}
def clab(e):
    i = info[e]; site = i["site"].replace("tRNA-", "")
    return f"{i['name']}\n{int(i['ref_pos']) / 1000:.0f} kb, {site}"
n = len(els)
ALL = list(dict.fromkeys(r["row"] for r in R)); depth = {r["row"]: float(r["state"]) for r in R if r["state"]}
def skey(sm): f = sm.split("_"); rhz = f[1] == "RHZ"; return (rhz, "-".join(f[2:5] if rhz else f[1:4]), sm)
MIN_DEPTH = 3.0 if TAG == "S3" else 2.0; ALL = sorted((sm for sm in ALL if depth.get(sm, 0) >= MIN_DEPTH), key=skey)
# geometry in mm: cells up to 8.5 mm wide, rows 6 mm (two text lines); room above for the allele brackets, below for labels, legend, caption
W = 183; L = 50; CW = min(8.5, (W - L - 16) / n); RH = 5.0; LAB = 30; TOP = 22; BOT = 26
ALLELES_B = [(["E007", "E007_noE016"], "tRNA-Gly: E007 18.4 kb (in the assembly, E016 8.8 kb nested at its start)\n/ E007 alone (E016 excised) + the empty site (not drawn)"),
             (["E008", "E019"], "tRNA-Gln(CTG): 2 elements\n(RM-IE 17.6 kb / HEPN-IE 7.1 kb)"), (["E023", "E005"], "ychF: 2 elements\n(E023 5.9 kb / ychF-IE-B 21.9 kb)")]
ALLELES = ALLELES_B if TAG == "B" else [(["E011", "E013"], "tRNA-Gly: 2 related elements (13.4 / 10.8 kb,\n80 % nt identical) + the empty site (not drawn)"),
           (["E001", "E020", "E018", "E004"], "tRNA-Glu island: 4 element alleles (core 34.4 kb / core + A / core + B / IE-23.5 = a 15.6 kb element\n+ module B, replacing the core and 1.2 kb of flank) + the empty site (not drawn, = 1 - the four columns)"),
           (["E021_resident", "E021"], "tRNA-Asn: 2 elements (resident 8.9 kb element,\nLSR + 8 ORFs / NACHT-IE 6.8 kb; no empty state seen)")]
ALC = "#D55E00"
H = RH * len(ALL); HT = TOP + H + LAB + BOT
fig = plt.figure(figsize=(W / 25.4, HT / 25.4)); ax = fig.add_axes([L / W, (BOT + LAB) / HT, n * CW / W, H / HT])
rows = ALL
for i, row in enumerate(rows):
    y = len(rows) - 1 - i
    for j, e in enumerate(els):
        r = next(x for x in R if x["row"] == row and x["element"] == e); k, tot = int(r["reads"]), int(r["reads_total"])
        if tot == 0:
            ax.add_patch(Rectangle((j, y), 1, 1, fc="#EEEEEE", ec="black", lw=0.5)); ax.text(j + 0.5, y + 0.5, "n.d.", ha="center", va="center", fontsize=4.6, color="#555555"); continue
        f = k / tot
        ax.add_patch(Rectangle((j, y), 1, 1, fc=plt.cm.Blues(0.15 + 0.8 * f) if f > 0 else "white", ec="black", lw=0.5))
        ax.text(j + 0.5, y + 0.5, f"{f:.2f}" if f > 0 else "0", ha="center", va="center", fontsize=5.5, color="white" if f > 0.55 else "black")   # read counts k/n stay in the source data (shuai: "去除 reads 数目")
    ax.text(n + 0.3, y + 0.5, f"{depth.get(row, 0):.1f}", ha="left", va="center", fontsize=5, color="#333333")
    ax.text(-0.15, y + 0.5, row + (" *" if row in SRC_OF else ""), ha="right", va="center", fontsize=5.5)
ax.text(n + 0.3, len(rows) + 0.3, "depth", ha="left", va="center", fontsize=5, color="#333333", style="italic")
ax.set_xlim(0, n); ax.set_ylim(0, len(rows)); ax.set_xticks([j + 0.5 for j in range(n)]); ax.set_xticklabels([clab(e) for e in els], rotation=60, ha="right", va="top", fontsize=5.3, rotation_mode="anchor"); ax.tick_params(axis="x", pad=11)
ax.set_yticks([]); ax.tick_params(length=0); [ax.spines[s].set_visible(False) for s in ax.spines]
# the site track: consecutive columns with the same site label = one site; orange = more than one inserted sequence
tr = mtr.blended_transform_factory(ax.transData, ax.transAxes); groups = []
for j, e in enumerate(els):
    lab_ = info[e]["site"]
    if groups and groups[-1][2] == lab_: groups[-1][1] = j + 1
    else: groups.append([j, j + 1, lab_])
multi = {tuple(g) for g, _ in ALLELES}; hb = 3.2 / H
for j0, j1, lab_ in groups:
    is_multi = any(set(els[j0:j1]) & set(g) for g in multi)
    ax.add_patch(Rectangle((j0 + 0.06, -hb - 0.012), j1 - j0 - 0.12, hb, transform=tr, fc=ALC if is_multi else "#CCCCCC", ec="none", clip_on=False, zorder=6))
    name = lab_.replace("tRNA-", "").split("(")[0]
    if is_multi: name = f"{name}: {j1 - j0} elements"   # the empty site of a multi-element site is a further allele without a column (1 - the columns)
    ax.text((j0 + j1) / 2, -hb / 2 - 0.012, name, transform=tr, ha="center", va="center", fontsize=4.8, color="white" if is_multi else "#333333", clip_on=False, zorder=7)
for k, (grp, text) in enumerate(ALLELES):
    j0, j1 = min(els.index(x) for x in grp), max(els.index(x) for x in grp) + 1; y0 = len(rows) + 1.0 + (k % 2) * 1.6
    ax.plot([j0 + 0.08, j0 + 0.08, j1 - 0.08, j1 - 0.08], [y0, y0 + 0.3, y0 + 0.3, y0], color=ALC, lw=0.9, clip_on=False)
    ax.text((j0 + j1) / 2, y0 + 0.45, text, ha="center", va="bottom", fontsize=5, color=ALC, clip_on=False, linespacing=1.1)
fig.legend(handles=[Patch(fc=ALC, ec="none", label="site bar: orange = several elements at this site (bracket above); grey = one element; a site's empty state = 1 - its columns"),
                    Patch(fc="#EEEEEE", ec="black", lw=0.5, label="n.d.: no read crosses the site's junction in this sample")],
           fontsize=5.5, loc="lower left", bbox_to_anchor=(0.02, 0.075), frameon=False, handlelength=1.4, ncol=1)
fig.text(0.02, 0.004, textwrap.fill(f"Rows: the RES samples with >= {MIN_DEPTH:.0f}x depth on {GEN} (* = source sample of an assembly); depth = mean read depth on {GEN}. Columns: the alleles of the "
         f"{'PB' if TAG == 'S3' else 'B-type'} elements with a large serine recombinase (LSR), every site in {GEN} coordinates" + (" (the 1.66 kb tandem-repeat unit E024 and the related-strain alleles at tRNA-Lys / E035 are left "
         "out)" if TAG == "S3" else " (the small non-LSR InDels E026-E038 are left out)") + ". Cell: reads of the sample supporting the allele / reads crossing the site's diagnostic junction (>= 500 bp aligned on both sides at identity >= 0.98 to the allele's sequence, "
         f"the whole {GEN} with the allele's edit; one junction per allele, reads crossing a junction shared by two alleles are not counted); the read counts k / n are in the source data. Alleles of one "
         "site are exclusive and sum to 1 together with the empty state (not drawn) and the reads of unlisted alleles (\"other\", in allele_reads.tsv)." + (" Defense-ICE is at both tRNA-Gln copies." if TAG == "S3" else ""), 172), fontsize=5.2, va="bottom", linespacing=1.15)
for ext in ("pdf", "png"): fig.savefig(f"{FIG}/cpr_site_matrix.{ext}", dpi=300)
print("figure:", f"{FIG}/cpr_site_matrix.pdf", "/ .png"); print("source data:", SRC)
print("alleles:", n, "| samples:", len(ALL), "| reads at the junctions per sample (min / median / max over sites):",
      {sm: (min(int(r["reads_total"]) for r in R if r["row"] == sm), sorted(int(r["reads_total"]) for r in R if r["row"] == sm)[len(els) // 2], max(int(r["reads_total"]) for r in R if r["row"] == sm)) for sm in ALL})
