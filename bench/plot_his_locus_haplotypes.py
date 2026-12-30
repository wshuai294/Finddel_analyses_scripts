#!/usr/bin/env python
"""Schematic of the two haplotypes of the his-operon locus of the CPR genome susan_1353_L (Microgenomatia; DAHWUD01):
the empty haplotype (host contig) and the inserted haplotype (susan2 contig 3043_L = susan 91882_L), genes labelled.
Reads ONLY <dir>/source_data/{genes,segments,snps,junction_reads}.csv written by bench/his_locus_haplotypes_data.py.
x = position relative to the insertion site (0 = last base before the his element).
usage (env sv_bench): python bench/plot_his_locus_haplotypes.py <dir> [<copy dir>]
"""
import csv
import os
import shutil
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Polygon  # noqa: E402

D = sys.argv[1]
COPY = sys.argv[2] if len(sys.argv) > 2 else None
SD = f"{D}/source_data"
NAME = "his_locus_haplotypes"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6, "pdf.fonttype": 42, "svg.fonttype": "none"})
CATS = [("his", "Histidine biosynthesis operon", "#009E73"),
        ("recombinase", "Serine recombinase (LSR)", "#D55E00"),
        ("transposase", "Transposase (IS)", "#E69F00"),
        ("mobilization", "Mobilization (VirD4 / TraG, relaxase)", "#0072B2"),
        ("homing", "LAGLIDADG homing endonuclease", "#CC79A7"),
        ("other", "Other Pfam domain", "#56B4E9"),
        ("none", "No Pfam / KO hit", "#FFFFFF"),
        ("host", "Host gene (left flank)", "#BBBBBB")]
COL = {c: col for c, _, col in CATS}
genes = list(csv.DictReader(open(f"{SD}/genes.csv")))
segs = list(csv.DictReader(open(f"{SD}/segments.csv")))
snps = list(csv.DictReader(open(f"{SD}/snps.csv")))
jr = list(csv.DictReader(open(f"{SD}/junction_reads.csv")))
for r in genes + segs:
    r["start"], r["end"] = int(r["start"]), int(r["end"])


def n_reads(j, s):
    return sum(1 for r in jr if r["junction"] == j and r["sample"] == s and float(r["identity"]) >= 0.995)


def seg(h, f):
    return next(r for r in segs if r["haplotype"] == h and r["feature"] == f)


SHORT = {"transposase rve": "IS (rve)", "transposase DDE_Tnp_4": "IS (DDE_Tnp_4)", "transposase Y1_Tnp": "Y1 Tnp",
         "transposase DDE_Tnp_1": "IS (DDE_Tnp_1)", "transposase HTH_Tnp_1": "IS (HTH_Tnp_1)", "transposase": "IS",
         "LAGLIDADG endonuclease": "LAGLIDADG", "VirD4 / TraG (T4CP)": "VirD4 / TraG", "His_biosynth domain": "His_biosynth",
         "HAD phosphatase": "HAD", "aminotransferase": "aminotransf.", "methyltransferase": "MTase", "CAP domain": "CAP",
         "NTP transferase": "NTP transf.", "PLD nuclease": "PLD", "hisZ (HisRS-like)": "hisZ"}


def short(lab):
    if lab in SHORT:
        return SHORT[lab]
    for a, b in (("LSR N-term part ", "LSR N-term, "), ("LSR C-term part ", "LSR C-term, "), ("serine recombinase ", "serine rec., "),
                 ("LSR ", "LSR, ")):
        if lab.startswith(a):
            return lab.replace(a, b)
    return lab


INS = seg("inserted", "his_element")["end"]


def X(h, x):
    """Draw coordinate: the empty haplotype's downstream part is shifted by the element length so that the shared parts
    of both haplotypes are drawn one above the other."""
    return x + INS if h == "empty" and x > 0 else x


Y = {"empty": 0.0, "inserted": -4.2}
H = 0.36
fig, ax = plt.subplots(figsize=(183 / 25.4, 105 / 25.4))
xmin = seg("empty", "left_flank")["start"]
xmax = max(X("inserted", seg("inserted", "R2")["end"]), X("empty", seg("empty", "R1")["end"]))
# shared parts: grey bands
for f, txt in (("left_flank", "shared left flank\n(99.97 % identity over 81 kb)"),
               ("shared_859", "shared 859 bp, 1 SNP")):
    e, i = seg("empty", f), seg("inserted", f)
    a, b = X("empty", e["start"]), X("empty", e["end"])
    ax.add_patch(Polygon([(a, Y["empty"] - H), (b, Y["empty"] - H), (b, Y["inserted"] + H), (a, Y["inserted"] + H)],
                         closed=True, fc="#E6E6E6", ec="none", zorder=0))
    ax.text((a + b) / 2, (Y["empty"] + Y["inserted"]) / 2 + (0.7 if f == "left_flank" else 0), txt, ha="center", va="center",
            fontsize=5.5 if f == "left_flank" else 5, color="#555555", rotation=0 if f == "left_flank" else 90)
# backbones (the empty haplotype has no sequence between the two sides of the site: dashed)
ax.plot([xmin, 0], [Y["empty"]] * 2, color="black", lw=0.8, zorder=1)
ax.plot([0, INS], [Y["empty"]] * 2, color="black", lw=0.6, ls=(0, (3, 2)), zorder=1)
ax.plot([INS, X("empty", seg("empty", "R1")["end"])], [Y["empty"]] * 2, color="black", lw=0.8, zorder=1)
ax.plot([xmin, seg("inserted", "R2")["end"]], [Y["inserted"]] * 2, color="black", lw=0.8, zorder=1)
ax.text(X("empty", seg("empty", "R1")["end"]) + 120, Y["empty"], "...", ha="left", va="center", fontsize=7)
ax.text(seg("inserted", "R2")["end"] + 120, Y["inserted"], "contig\nend", ha="left", va="center", fontsize=5, color="#555555")
for h, t in (("empty", "Empty haplotype\nhost contig\nsusan_1353_L"), ("inserted", "Inserted haplotype\nsusan2 contig 3043_L\n(= susan 91882_L)")):
    ax.text(xmin - 250, Y[h], t, ha="right", va="center", fontsize=6, fontweight="bold")
# genes
for g in genes:
    h = g["haplotype"]
    y = Y[h]
    s, e = X(h, g["start"]), X(h, g["end"])
    hl = min(250, (e - s + 1) * 0.45)
    if g["strand"] == "+":
        pts = [(s, y - H), (e - hl, y - H), (e, y), (e - hl, y + H), (s, y + H)]
    else:
        pts = [(e, y - H), (s + hl, y - H), (s, y), (s + hl, y + H), (e, y + H)]
    ax.add_patch(Polygon(pts, closed=True, fc=COL[g["category"]], ec="black", lw=0.4, zorder=3))
    if g["label"]:
        up = h == "empty"
        lab = short(g["label"])
        ax.text((s + e) / 2, y + (H + 0.1 if up else -H - 0.1), lab, rotation=45 if up else -45, ha="left",
                va="bottom" if up else "top", rotation_mode="anchor", fontsize=5,
                fontstyle="italic" if lab.startswith("his") else "normal", zorder=4)
# tRNAs (black boxes); the three at the site are named
NAMED = {"tRNA-Val(TAC)": "right", "tRNA-Leu(CAG)": "right", "tRNA-Leu(GAG)": "left"}
for t in segs:
    if t["feature"] != "tRNA":
        continue
    h = t["haplotype"]
    y = Y[h]
    a, b = X(h, t["start"]), X(h, t["end"])
    ax.add_patch(Polygon([(a, y - 0.22), (b, y - 0.22), (b, y + 0.22), (a, y + 0.22)], closed=True, fc="black", ec="black", lw=0.3, zorder=5))
    nm = t["note"].split()[0]
    if nm in NAMED and h == "inserted":
        ym = (Y["empty"] + Y["inserted"]) / 2 - (0.6 if "Val" in nm else 0)
        ax.text(a - 120 if NAMED[nm] == "right" else b + 120, ym, nm + (" (both)" if "Val" not in nm else ""),
                ha=NAMED[nm], va="center", fontsize=5, zorder=6)
# segment brackets
for h, f, txt, col in (("inserted", "his_element", "his element (findel_INS_42), 11,017 bp\nat the 3' end of tRNA-Leu(CAG)", COL["his"]),
                       ("inserted", "R2", "R2: LSR + IS + VirD4 / TraG + relaxase\nat the 3' end of tRNA-Leu(GAG)", COL["mobilization"]),
                       ("empty", "R1", "R1: IS-rich module + serine recombinase\nat the 3' end of tRNA-Leu(GAG)", COL["transposase"])):
    r = seg(h, f)
    a, b = X(h, r["start"]), X(h, min(r["end"], seg(h, f)["end"]))
    up = h == "empty"
    y = Y[h] + (2.05 if up else -2.05)
    tick = -0.12 if up else 0.12
    ax.plot([a, a, b, b], [y + tick, y, y, y + tick], color=col, lw=1.2)
    ax.text((a + b) / 2, y - tick, txt, ha="center", va="bottom" if up else "top", fontsize=5.8, color=col, fontweight="bold")
# read support at the junctions (susan2 / susan)
J = [("empty", INS / 2, None, "empty_site", "empty site: tRNA-Val and tRNA-Leu(CAG) joined directly", "center", -0.0),
     ("empty", X("empty", seg("empty", "shared_859")["end"]), +1, "empty_into_R1", "into R1", "left", -1.0),
     ("inserted", 0, +1, "ins_left", "left junction", "left", 1.0),
     ("inserted", INS, -1, "ins_right_end", "right junction", "right", 1.0),
     ("inserted", seg("inserted", "shared_859")["end"], +1, "ins_into_R2", "into R2", "left", 1.0)]
for h, x, side, j, lab, ha, dy in J:
    y = Y[h]
    txt = f"{lab}\n{n_reads(j, 'susan2')} / {n_reads(j, 'susan')} reads"
    box = dict(fc="white", ec="#888888", lw=0.3, pad=0.8)
    if side is None:
        ax.text(x, y, txt, ha="center", va="center", fontsize=5, color="#333333", zorder=7, bbox=box)
        continue
    tx = x + side * 250
    ax.annotate(txt, xy=(x, y + (0.4 if dy > 0 else -0.4)), xytext=(tx, y + dy), ha=ha, va="center", fontsize=5, color="#333333",
                zorder=7, bbox=box, arrowprops=dict(arrowstyle="-|>", color="#333333", lw=0.5, mutation_scale=5, shrinkA=0, shrinkB=0))
# SNPs that separate the haplotypes
for sn in snps:
    for h, k, b in (("empty", "x_empty", sn["base_empty"]), ("inserted", "x_inserted", sn["base_inserted"])):
        x = X(h, int(sn[k]))
        yy = Y[h] + (-0.55 if h == "empty" else 0.55)
        ax.plot([x], [yy], marker="v" if h == "empty" else "^", ms=3.2, color="#D55E00", zorder=6)
        ax.text(x + 70, yy, b, fontsize=5, color="#D55E00", va="center", ha="left", zorder=6)
# scale bar
sx, sy = xmax - 2000, Y["empty"] + 3.0
ax.plot([sx, sx + 2000], [sy, sy], color="black", lw=1)
ax.text(sx + 1000, sy + 0.12, "2 kb", ha="center", va="bottom", fontsize=6)
hs = [plt.Rectangle((0, 0), 1, 1, fc=c, ec="black", lw=0.4) for _, _, c in CATS]
hs += [plt.Rectangle((0, 0), 1, 1, fc="black"), plt.Line2D([], [], marker="v", ls="", color="#D55E00", ms=3.5)]
lab = [t for _, t, _ in CATS] + ["tRNA", "SNP that separates the haplotypes in every read"]
fig.legend(hs, lab, loc="lower center", bbox_to_anchor=(0.5, 0.045), ncol=4, fontsize=5.5, frameon=False, handlelength=1.2,
           columnspacing=1.2)
fig.text(0.5, 0.012, "Read counts: susan2 / susan, HiFi reads with >= 99.5 % identity that cross the junction with >= 300 bp on both "
         "sides. Host: CPR, Microgenomatia, genus DAHWUD01; CoronaMine mine water.", ha="center", va="bottom", fontsize=5.3, color="#333333")
ax.set_xlim(xmin - 5600, xmax + 1500)
ax.set_ylim(Y["inserted"] - 2.9, Y["empty"] + 3.4)
ax.axis("off")
fig.subplots_adjust(left=0.005, right=0.995, top=0.995, bottom=0.14)
for ext in ("pdf", "png"):
    fig.savefig(f"{D}/{NAME}.{ext}", dpi=300)
print(f"{D}/{NAME}.pdf")
for h, x, side, j, lab, ha, dy in J:
    print(f"{h:9s} {j:15s} susan2 {n_reads(j, 'susan2')}  susan {n_reads(j, 'susan')}")
if COPY:
    os.makedirs(f"{COPY}/source_data", exist_ok=True)
    for ext in ("pdf", "png"):
        shutil.copy(f"{D}/{NAME}.{ext}", COPY)
    for f in os.listdir(SD):
        if f.endswith(".csv") or f.endswith(".fa"):
            shutil.copy(f"{SD}/{f}", f"{COPY}/source_data/")
