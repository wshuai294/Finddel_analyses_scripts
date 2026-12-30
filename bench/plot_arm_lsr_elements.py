#!/usr/bin/env python
"""CPR LSR elements that end in the tRNA-like arm: gene maps (a), the sequences of their two ends (b) and, for the sites
where another LSR gene or further arms follow the element, the allele without the element beside the allele(s) with it (c).

Reads only the source data of bench/arm_lsr_elements_data.py (arm_lsr_elements_source_data_records.csv, _features.csv,
_alleles.csv). Every record is drawn with its tRNA on the left; the maps of a share one scale, those of c another (no scale
bar: the element length is in the row label).

usage: python bench/plot_arm_lsr_elements.py [--dir bench/figures/arm_lsr_elements]
"""
import argparse
import csv
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Polygon, Rectangle  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cpr_gene_map_common as GM  # noqa: E402
import paper_fonts as PF  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("--dir", default=f"{HERE}/figures/arm_lsr_elements")
a = ap.parse_args()
PF.use_paper_font()
T = PF.TEXT_PT
INK, MUTED = "#222222", "#666666"
TRNA_C, BAND = "#000000", "#F6EEDD"              # the tRNA gene is black, as the site tRNA of Figure 4
# gene colours = those of the other CPR gene maps (bench/cpr_gene_map_common.py); legend names as in Figure 4
COL = {GM.LSR[0]: GM.LSR[1], **GM.CCOL, GM.OTHER[0]: GM.OTHER[1], GM.HYP[0]: GM.HYP[1], GM.HOST[0]: GM.HOST[1]}
SHORT = [(GM.LSR[0], "large serine recombinase"), ("other recombinase / transposase / IS", "other recombinase / IS"),
         ("conjugation", "conjugation"), ("replication / repair / nucleic-acid enzyme", "replication / repair"),
         ("defense / restriction-modification", "defense / R-M"), ("regulation", "regulation"),
         (GM.OTHER[0], "other named protein"), (GM.HYP[0], "unknown"), (GM.HOST[0], "host gene")]
GTTC_C, REP_C, ARM_C = "#8CC4EC", "#F5C56B", "#DCEEFA"
ARM_RE = "GTTC[CT]AA[ACT].TCG"                    # the arm pattern (bench/arm_lsr_elements_data.py ARM)

rows = list(csv.DictReader(open(f"{a.dir}/arm_lsr_elements_source_data_records.csv")))
feats = list(csv.DictReader(open(f"{a.dir}/arm_lsr_elements_source_data_features.csv")))
for f in feats:
    f["start"], f["end"] = int(f["start"]), int(f["end"])

W = 183.0
LEFT_BP, RIGHT_BP = 700, 1800                       # flank drawn on the tRNA side / past the far end
XJ0, XMAX = 54.0, 181.5                             # x of the leftmost drawn base and of the right page limit, mm
LMAX = max(int(r["element_bp"]) for r in rows)
SC = (XMAX - XJ0) / (LEFT_BP + LMAX + RIGHT_BP)     # mm per bp, one scale for all rows
XJ = XJ0 + LEFT_BP * SC                             # x of the tRNA-side junction
PITCH, GH = 8.4, 2.6                                # row pitch and gene height, mm
A_TOP = 5.0
A_H = len(rows) * PITCH
LEG_H = 13.7
B_TOP = A_TOP + A_H + LEG_H + 2.0
BP, CW = 3.25, 1.72                                 # panel b: row pitch, character pitch
NB, NA = int(rows[0]["seq_before"]), int(rows[0]["seq_after"])
BX1, BX2 = 34.0, 111.0                              # x of the first character of the two sequence blocks
C_TOP = B_TOP + 5.2 + len(rows) * BP + 4.5
# panel c: per stacked site the allele without the element (None) and the allele(s) with it; two alleles go on either side
alle = list(csv.DictReader(open(f"{a.dir}/arm_lsr_elements_source_data_alleles.csv")))
for f in alle:
    f["start"], f["end"] = int(f["start"]), int(f["end"])
RIGHT_C, SITE_GAP, RIB = 2000, 2.6, "#E2E2E2"
tracks, yc = [], C_TOP + 4.6
for sid in sorted({r["stacked_site"] for r in rows if r["stacked_site"]}):
    rs = [r for r in rows if r["stacked_site"] == sid]
    assert len(rs) <= 2, sid
    for r in ([None] + rs if len(rs) == 1 else [rs[0], None, rs[1]]):
        tracks.append((sid, r, yc + PITCH / 2 - 0.4))
        yc += PITCH
    yc += SITE_GAP
LC = max(int(r["element_bp"]) for _, r, _ in tracks if r)
SCC = (XMAX - XJ0) / (LEFT_BP + LC + RIGHT_C)       # mm per bp in panel c
XJC = XJ0 + LEFT_BP * SCC
H = yc - SITE_GAP + 6.2

fig = plt.figure(figsize=(W / 25.4, H / 25.4))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(H, 0)                                   # y in mm from the top
ax.axis("off")


def txt(x, y, s, **kw):
    kw.setdefault("fontsize", T)
    kw.setdefault("color", INK)
    kw.setdefault("va", "center")
    return ax.text(x, y, s, **kw)


def gene(x0, x1, y, strand, fc, clipped_tail=False, clipped_head=False):
    h = GH / 2
    head = 0 if clipped_head else min(1.1, x1 - x0)
    if strand == "+":
        pts = [(x0, y - h), (x1 - head, y - h), (x1, y), (x1 - head, y + h), (x0, y + h)]
    else:
        pts = [(x1, y - h), (x0 + head, y - h), (x0, y), (x0 + head, y + h), (x1, y + h)]
    ax.add_patch(Polygon(pts, closed=True, fc=fc, ec=INK, lw=0.35, joinstyle="miter", zorder=3))


def diamond(x, y, r=0.95):
    ax.add_patch(Polygon([(x - r * 0.7, y), (x, y - r), (x + r * 0.7, y), (x, y + r)], closed=True, fc="#000000", ec="none", zorder=5))


def draw_feats(fl, y, X, lo, hi):
    """Genes, tRNA genes and arms of one track; coordinates as in the source data (1 = first base after the junction)."""
    for f in fl:
        s, e = f["start"] - 1, f["end"]
        if e <= lo or s >= hi:
            continue
        if f["kind"] == "gene":
            cs, ce = max(s, lo), min(e, hi)
            tail_cut = (f["strand"] == "+" and cs > s) or (f["strand"] == "-" and ce < e)
            head_cut = (f["strand"] == "+" and ce < e) or (f["strand"] == "-" and cs > s)
            gene(X(cs), X(ce), y, f["strand"], COL[f["gene_class"]], tail_cut, head_cut)
        elif f["kind"] == "tRNA":
            w = max((e - s) * (X(1) - X(0)), 0.9)
            ax.add_patch(Rectangle((X(s) if e > 0 else X(e) - w, y - GH / 2), w, GH, fc=TRNA_C, ec=INK, lw=0.3, zorder=4))
        elif f["kind"] == "arm":
            diamond(X(s), y - GH / 2 - 1.15)


# ---------------------------------------------------------------- a: maps
txt(0.6, 2.4, "a", fontsize=PF.LETTER_PT, fontweight="bold")
txt(XJ, 2.4, "tRNA 3' end", ha="center", color=MUTED)
ax.plot([XJ, XJ], [A_TOP - 1.0, A_TOP + A_H - 1.6], color=MUTED, lw=0.4, ls=(0, (2, 2)), zorder=1)
for i, r in enumerate(rows):
    y = A_TOP + i * PITCH + PITCH / 2 - 0.4
    L = int(r["element_bp"])
    lo, hi = -LEFT_BP, L + RIGHT_BP
    X = lambda p: XJ + p * SC                       # noqa: E731  p = element coordinate - 1 (0 at the junction)
    ax.add_patch(Rectangle((X(0), y - 2.3), L * SC, 4.6, fc=BAND, ec="none", zorder=0))
    ax.plot([X(lo), X(hi)], [y, y], color="#8A8A8A", lw=0.5, zorder=1)
    txt(4.2, y - 1.55, f"{r['n']}  {r['genome_id']}, {r['tRNA'].split('(')[0]}", ha="left")
    txt(4.2, y + 1.55, f"{r['ggkbase_group']}, {r['type']} {L:,} bp, AF {float(r['af']):.2f}", ha="left", color=MUTED)
    draw_feats([f for f in feats if f["n"] == r["n"] and f["drawn"] == "1"], y, X, lo, hi)

# legend of panel a (three lines): the classes that occur in the drawn genes, then the other marks
ly = A_TOP + A_H + 1.6
x = 4.2
present = {f["gene_class"] for f in feats if f["kind"] == "gene"}
assert present <= set(COL), present - set(COL)
for cls, nm in SHORT:
    if cls not in present:
        continue
    t = txt(x + 4.8, ly, nm, ha="left")
    fig.canvas.draw()
    w = t.get_window_extent().width / fig.dpi * 25.4
    if x + 4.8 + w > W - 1.5:                       # next line
        x, ly = 4.2, ly + 4.2
        t.set_position((x + 4.8, ly))
    gene(x, x + 4.0, ly, "+", COL[cls])
    x += 4.8 + w + 3.5
ly2 = ly + 4.2
x = 4.2
ax.add_patch(Rectangle((x, ly2 - GH / 2), 1.2, GH, fc=TRNA_C, ec=INK, lw=0.3))
t = txt(x + 2.0, ly2, "tRNA gene", ha="left")
fig.canvas.draw()
x += 2.0 + t.get_window_extent().width / fig.dpi * 25.4 + 3.5
diamond(x + 0.7, ly2)
t = txt(x + 2.2, ly2, "arm, GTTC[CT]AA[ACT]NTCG, reading towards the far end", ha="left")
fig.canvas.draw()
x += 2.2 + t.get_window_extent().width / fig.dpi * 25.4 + 3.5
ax.add_patch(Rectangle((x, ly2 - 1.5), 4.0, 3.0, fc=BAND, ec="none"))
txt(x + 4.8, ly2, "the inserted / deleted element", ha="left")

# ---------------------------------------------------------------- b: the two ends
txt(0.6, B_TOP + 1.2, "b", fontsize=PF.LETTER_PT, fontweight="bold")
hy = B_TOP + 1.2
for bx, left, right in ((BX1, "tRNA", "element"), (BX2, "element, far end", "flank")):
    xj = bx + NB * CW - CW / 2
    txt(xj - 1.0, hy, left, ha="right", color=MUTED)
    txt(xj + 1.0, hy, right, ha="left", color=MUTED)
txt(BX1 + (NB + NA) * CW + 1.2, hy, "nt", ha="left", color=MUTED)
txt(BX2 + (NB + NA) * CW + 1.2, hy, "nt", ha="left", color=MUTED)
y0 = B_TOP + 5.2
for i, r in enumerate(rows):
    y = y0 + i * BP
    txt(4.2, y, f"{r['n']}  {r['tRNA']}", ha="left")
    ks, kp = int(r["repeat_before_junction"]), min(int(r["repeat_after_junction"]), NA)   # the box stays inside the window
    for bx, s, g in ((BX1, r["tRNA_side_seq"], int(r["GTTC_to_junction_tRNA"])), (BX2, r["far_end_seq"], int(r["GTTC_to_far_end_arm"]))):
        cx = lambda k: bx + k * CW                  # noqa: E731  centre of character k
        gi = NB - g                                 # index of the G of GTTC
        assert s[gi:gi + 4] == "GTTC", (r["n"], s, gi)
        if bx == BX2:                               # the 12 nt of the arm: tinted and framed, GTTC in the stronger blue on top
            assert re.fullmatch(ARM_RE, s[gi:gi + 12]), (r["n"], s[gi:gi + 12])
            ax.add_patch(Rectangle((cx(gi) - CW / 2, y - BP / 2 + 0.25), 12 * CW, BP - 0.5, fc=ARM_C, ec="none", zorder=0))
            ax.add_patch(Rectangle((cx(gi) - CW / 2, y - BP / 2 + 0.25), 12 * CW, BP - 0.5, fc="none", ec=INK, lw=0.5, zorder=4))
        ax.add_patch(Rectangle((cx(gi) - CW / 2, y - BP / 2 + 0.25), 4 * CW, BP - 0.5, fc=GTTC_C, ec="none", zorder=0))
        if ks + kp:
            ax.add_patch(Rectangle((cx(NB - ks) - CW / 2, y - BP / 2 + 0.25), (ks + kp) * CW, BP - 0.5, fc=REP_C, ec="none", zorder=0))
        for k, ch in enumerate(s):
            txt(cx(k), y, ch, ha="center")
        txt(bx + (NB + NA) * CW + 1.2, y, str(g), ha="left")
for bx in (BX1, BX2):
    xj = bx + NB * CW - CW / 2
    ax.plot([xj, xj], [y0 - BP / 2 - 0.3, y0 + (len(rows) - 0.5) * BP + 0.3], color=INK, lw=0.6, zorder=6)
ly = y0 + len(rows) * BP + 1.8
ax.add_patch(Rectangle((4.2, ly - 1.3), 4.0, 2.6, fc=GTTC_C, ec="none"))
t = txt(9.0, ly, "GTTC (nt = from its G to the junction)", ha="left")
fig.canvas.draw()
x = 9.0 + t.get_window_extent().width / fig.dpi * 25.4 + 4.0
ax.add_patch(Rectangle((x, ly - 1.3), 4.0, 2.6, fc=ARM_C, ec=INK, lw=0.5))
t = txt(x + 4.8, ly, "arm, GTTC[CT]AA[ACT]NTCG", ha="left")
fig.canvas.draw()
x += 4.8 + t.get_window_extent().width / fig.dpi * 25.4 + 4.0
ax.add_patch(Rectangle((x, ly - 1.3), 4.0, 2.6, fc=REP_C, ec="none"))
txt(x + 4.8, ly, "bases repeated at the two junctions", ha="left")

# ---------------------------------------------------------------- c: the stacked sites, without and with the element
txt(0.6, C_TOP + 1.9, "c", fontsize=PF.LETTER_PT, fontweight="bold")
txt(XJC, C_TOP + 1.9, "tRNA 3' end", ha="center", color=MUTED)
XC = lambda p: XJC + p * SCC                        # noqa: E731
ax.plot([XJC, XJC], [C_TOP + 3.6, tracks[-1][2] + 2.6], color=MUTED, lw=0.4, ls=(0, (2, 2)), zorder=1)
ref_y = {sid: y for sid, r, y in tracks if r is None}
for sid, r, y in tracks:
    L = int(r["element_bp"]) if r else 0
    lo, hi = -LEFT_BP, L + RIGHT_C
    ax.plot([XC(lo), XC(hi)], [y, y], color="#8A8A8A", lw=0.5, zorder=1)
    if r is None:
        r0 = next(v for s2, v, _ in tracks if s2 == sid and v)
        txt(4.2, y - 1.55, r0["genome_id"], ha="left")
        txt(4.2, y + 1.55, f"assembled genome, {r0['tRNA']}", ha="left", color=MUTED)
        draw_feats([f for f in alle if f["site"] == sid and f["drawn"] == "1"], y, XC, lo, hi)
        continue
    ax.add_patch(Rectangle((XC(0), y - 2.3), L * SCC, 4.6, fc=BAND, ec="none", zorder=0))
    txt(4.2, y - 1.55, f"{r['n']}  allele with the element", ha="left")
    txt(4.2, y + 1.55, f"{r['type']} {L:,} bp, AF {float(r['af']):.2f}", ha="left", color=MUTED)
    draw_feats([f for f in feats if f["n"] == r["n"] and f["drawn"] == "1"], y, XC, lo, hi)
    # the two flanks are the same bases in both alleles (the allele without the element = the flanks joined)
    yr = ref_y[sid]
    e_r, e_x = (GH / 2 + 0.45) * (1 if y > yr else -1), (GH / 2 + 0.45) * (-1 if y > yr else 1)
    for (r0_, r1_), (x0_, x1_) in (((lo, 0), (lo, 0)), ((0, RIGHT_C), (L, L + RIGHT_C))):
        ax.add_patch(Polygon([(XC(r0_), yr + e_r), (XC(r1_), yr + e_r), (XC(x1_), y + e_x), (XC(x0_), y + e_x)], closed=True,
                             fc=RIB, ec="none", zorder=0))
    # the element opens from the one position of the allele without it
    ax.add_patch(Polygon([(XC(0), yr + e_r), (XC(L), y + e_x), (XC(0), y + e_x)], closed=True, fc=BAND, ec="none", zorder=0))
ly = tracks[-1][2] + 5.6
ax.add_patch(Rectangle((4.2, ly - 1.3), 4.0, 2.6, fc=RIB, ec="none"))
txt(9.0, ly, "the same sequence in the alleles of a site; gene colours and marks as in a", ha="left")

sizes = PF.assert_text_sizes(fig)
for ext in ("pdf", "png"):
    fig.savefig(f"{a.dir}/arm_lsr_elements.{ext}", dpi=300)
print(f"{a.dir}/arm_lsr_elements.png  ({W:.0f} x {H:.0f} mm, text sizes {sizes})")
print(f"source data: {a.dir}/arm_lsr_elements_source_data_records.csv, _features.csv, _alleles.csv")
for sid in sorted(ref_y):
    fl = [f for f in alle if f["site"] == sid and f["drawn"] == "1" and f["end"] > 0 and f["start"] <= RIGHT_C]
    print(f"c {sid}: records {[r['n'] for s2, r, _ in tracks if s2 == sid and r]}; without the element, within {RIGHT_C} bp after "
          f"the tRNA: {sum(f['kind'] == 'arm' for f in fl)} arms, "
          f"LSR genes at {[(f['start'], f['end'], f['strand']) for f in fl if f['gene_class'] == GM.LSR[0]]}")
print(f"panel c scale = {SCC / SC:.2f} x panel a")
d = [int(r["GTTC_to_far_end_arm"]) - int(r["GTTC_to_junction_tRNA"]) for r in rows]
print(f"{len(rows)} records, {len({r['genome_id'] for r in rows})} genomes; element {min(int(r['element_bp']) for r in rows):,} to {LMAX:,} bp; "
      f"GTTC further from the junction in the arm than in the tRNA by {sorted(d)} nt; "
      f"arm end to far end {sorted(int(r['arm_end_to_far_end']) for r in rows)} nt")
