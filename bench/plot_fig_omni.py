#!/usr/bin/env python
"""Fig_omni (paper_final_v2, TWO panels since 2026-12-17) and its supplementary figure 2 (three panels): the large genes of the complete
Omnitrophota genomes vary in length within populations. 183 mm wide. Size terms after West-Roberts et al. 2023 (bioRxiv, DOI
10.1101/2023.11.21.568195): a gene longer than 30,000 bp (10,000 aa) is large, a gene of at least 90,000 bp (>= 30,000 aa) is giant.

Main figure (--part main), shuai 2026-12-17 "主图 panel a 放进附件" (the allele maps, the former panel a, are now panel a of supplementary figure 2;
the former panels b and c are a and b; the plot step does not read any allele-map table of the main folder):
 a  Two alleles of the multi-domain large gene g00802 that differ by 33.2 kb (findel_DEL_64): the sequence that only the long
    allele has lies between two dashed lines that cross the gene at the breakpoints and run on to the junction of the short allele.
    Two open frames (colour #C0392B, used nowhere else; shuai 2026-12-17 "在b上标注一个框，表示蛋白结构是从哪里来的。左边蛋白来自Residues
    4,001 - 4,151 右边蛋白来自Residues 4,001 - 4,245") mark the residues of the gene that the renders of panel b show: 4,001-4,245 on the upper
    track (long protein), 4,001-4,151 on the lower track (short protein, ends at the stop bar); residue r spans XE(GS) + 3 (r - 1) SC ..
    XE(GS) + 3 r SC on either track (the alleles are identical up to the first breakpoint). The frames hug the gene (FRAME_PAD), the stop
    bar stands STOP_GAP right of the end of the gene (main window, 2026-12-17: "这里不清楚，而且compact一点").
 b  The predicted structure of that gene's protein at the breakpoint, before and after the deletion (shuai 2026-12-15: "这个图是
    deletion前后的蛋白结构图。作为panel c放进这个主图", then "去掉中间的叠加图，只留左右两张"): two renders in one camera, titled "Short protein,
    residues 4,001-4,151" and "Long protein, residues 4,001-4,245" (en dash in the ranges; the ranges are stated by shuai, the models are not
    in this project). The renders come from shuai's PDF through the data step (PNG files of the source data, cut to one common box); this
    script places them and writes their titles and their key (the pLDDT classes, the sphere at the breakpoint) in the text style of the
    figure. Colours of the key = colours of the renders: the four pLDDT classes are the patches of the PDF's own key, the sphere is read
    from the pixels.
    Layout (shuai 2026-12-17, "放的不对，可以好好规划位置，把图更compact"): the page is 136 mm wide (supplementary figure 2 183 mm) at the SAME mm per aa
    (derived from the 183 mm reference width, asserted equal to the value of supplementary figure 2; key gene_bar_span_aa of a_summary.csv). The key of
    panel a (large gene, domain, TM helix, "structure in b" = the frame, the 5,000 aa scale bar) stands inside panel a, right of the short allele and
    under the long gene, right-aligned at the right end of the upper track, first row at the lower track (at least 1.2 mm from the dashed lines, 5 mm
    from the last gene arrow of the lower track; both asserted). Panel b starts 1.8 mm under the lowest thing of panel a; its pLDDT key is a column of
    five rows right of the renders, renders and column centred together on the page, the page ends 1 mm under the renders.

Supplementary figure 2 (--part supp2), three panels a, b, c (shuai 2026-12-17 "把panel 1 也加入附件，作为附件的第一个panel"; the loci whose
drawn_in is "supplementary figure 2"; locus 4 of its tables is "not drawn"): a = locus 1 (the 60,734 aa gene cut at 26,441 aa with a break
mark; enlarged under its 1,515 bp tandem repeat two rows that are each ONE READ, "reference allele" and "longer allele", with the hatched
diverged start of a unit and a grey arrowhead with the words "read end" where a read ends inside the repeat; read check
bench/omni_array_1515_read_check.py, second sample's read not drawn since shuai 2026-12-16), b = locus 2, c = locus 3 (one box = one unit of
the repeat; the units that one allele has and the other lacks are dark, a differing sequence that is not a copy of the repeat is hatched).
The gene of each locus has its protein domains, TM helices and tandem repeats; each block has its panel letter 6.0 mm above its gene
and 2.0 mm below the last row of the block before. Key at the lower right (large gene, domain, tandem repeat, TM helix, difference,
diverged repeat, 5,000 aa).
Every gene of a, of b and of supplementary figure 2 is drawn the same way and at ONE aa scale (one scale bar, one key).

shuai 2026-12-08 (this layout): "更加compact"; "去除added deleted 等标注，只是difference，我们不知道是insertion还是deletion" (no +,
no "added", no "deleted": the dark boxes and the dark bar of panel b are the DIFFERENCE between two alleles); "panel a 去除中间两个
例子，放在附件" (--part main draws the loci whose drawn_in starts with "main figure", --part supp2 the other two as supplementary figure 2,
same code); "a的legend 可以放在右侧空白"; "panel b 的同源阴影换成线（breakpoint处）"; "panel b的domain颜色换成gold。panel a 基因general
颜色，other array颜色也要定义好"; then "a b use same scale. Also, for a, repeat region and repeat unit is confusing, and why not
mark domain in a?": one aa scale for the two panels; ONE colour and ONE key entry for every tandem repeat (the array that is
enlarged is the one the grey wedge starts from, and its boxes below are its units); Pfam domains (gold, named) and TM helices
(ticks) on the genes of panel a as on the gene of panel b. With the domains inside the genes, the gene id and its length stand in
the left column under the genus (since "add full Omni species name": the full organism name, phylum + genus + "sp.", GTDB names no species for these genomes).
"what does g* mean?": g00965 is the running number of the gene in this project's gene prediction of that genome
(bench/omnitrophota_giant_indels.py), g01830+g00001 one gene cut by the origin of the circular contig; the legends say so.

Text inside the panels is labels only (shuai 2026-12-07); counts, megabases, audit verdicts and every explanation are in the
legend (CAPTION.md, CAPTION_supp2.md) and the README of the figure folder.

Palette (both panels and supplementary figure 2): light grey #E2E2E2 = the gene (and its sequence in the enlargement), gold #DDAA33
= a protein domain, black tick = TM helix, blue #4E84B5 = a tandem repeat (TRF) and its units, dark blue #1B3F66 = the difference
between the alleles, grey #9A9A9A = a flanking gene (the host-gene grey of the paper's gene maps). Gold, blue and dark blue differ
in lightness as well as in hue.

Style since 2026-12-09: every text 7 pt Arial (panel letters 9 pt bold), via bench/paper_fonts.py; the page height follows the text.

Reads ONLY <dir>/source_data/ (written by bench/fig_omni_data.py). Coordinates 1-based closed.
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_fig_omni.py [--part main|supp2] [--fig-dir DIR] [--supp2-dir DIR] [--repo-copy DIR]
       (main: fig_omni.pdf / .png at 600 dpi, --repo-copy also writes Fig_omni.{pdf,png} and source_data/ there;
        supp2: fig_omni_supp2.pdf / .png, --repo-copy writes Fig_omni_supp2_array_variants.{pdf,png} and source_data_supp2/)
"""
import argparse
import csv
import math
import os
import shutil
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, Polygon, Rectangle  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cpr_gene_map_common as GMC  # noqa: E402
import paper_fonts as PF  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()
ap.add_argument("--part", choices=("main", "supp2"), default="main")
ap.add_argument("--fig-dir", default=f"{F}/bench/figures/fig_omni_2026-12-17_compact")
ap.add_argument("--supp2-dir", default=f"{F}/bench/figures/fig_omni_supp2_2026-12-18_unit_label")
ap.add_argument("--repo-copy", default="")
a = ap.parse_args()
MAIN = a.part == "main"
D = a.fig_dir if MAIN else a.supp2_dir
SD = f"{D}/source_data"
SRC = "fig_omni_source_data" if MAIN else "fig_omni_supp2_source_data"
OUT = "fig_omni" if MAIN else "fig_omni_supp2"


def rows(name):
    with open(f"{SD}/{SRC}_{name}.csv") as f:
        return list(csv.DictReader(f))


def kv(name):
    return {r["key"]: r["value"] for r in rows(name)}


def atab(name):
    """A table of the allele maps: the whole of supplementary figure 2 (the main figure does not draw them since 2026-12-17)."""
    assert not MAIN
    return rows(name)


# ---- style: the gene maps of bench/plot_fig5_lsr_host.py, thinner outlines
PF.use_paper_font()
plt.rcParams.update({"hatch.linewidth": 0.35})
INK, MUTED, AXIS = "#222222", "#666666", "#8C8C8C"
W_REF = 183.0                                           # the width the gene scale is derived from (supplementary figure 2 is this wide)
W = 136.0 if MAIN else W_REF                            # page width: the main figure is 1.5 columns wide since 2026-12-17 ("把图更compact")
XT, XR = 34.5, W_REF - 1.0                              # the left edge of the tracks (labels left of it) and the right edge the gene scale is derived from (mm)
GH = 1.3                                                # half height of a gene arrow, mm
FS = FSL = FSE = PF.TEXT_PT                            # text sizes: names, small labels, grey second rows
FSO = PF.TEXT_PT                                               # the organism names of the left column
LW = 0.25                                               # outlines
GENE = "#E2E2E2"                                        # the gene: the body of a large gene in both panels, its sequence in the enlargements
REPEAT = "#4E84B5"                                      # a tandem repeat of the gene (TRF) and, in the enlargement, its units
DIFF = "#1B3F66"                                        # the difference between two alleles (boxes of panel a, the bar of panel b)
DOMAIN = "#DDAA33"                                      # a protein domain, gold
CLS = {"other annotated": GENE, "flanking gene": GMC.HOST[1]}
ROT = 45.0                                              # the domain names above a gene
MERGE_DX, MIN_DX = 3.0, 3.6                             # domain names: neighbours of one name closer than MERGE_DX are one name; names at least MIN_DX apart (mm)

_mf = plt.figure(figsize=(3, 1))                        # a scratch page: text sizes are needed before the page is laid out


def text_wh(txt, fs=FSL, weight="normal", style="normal"):
    """(width, height) of a text in mm."""
    t = _mf.text(0, 0, txt, fontsize=fs, fontweight=weight, fontstyle=style)
    bb = t.get_window_extent(renderer=_mf.canvas.get_renderer())
    t.remove()
    return bb.width / _mf.dpi * 25.4, bb.height / _mf.dpi * 25.4


def name_groups(doms):
    """Domain names above a gene. doms = [(x centre mm, name, family)] -> [(x, text)]: neighbours of one name are written once
    (x n when they are one family), and names are moved apart to MIN_DX."""
    groups = []
    for x, name, fam in sorted(doms):
        if groups and groups[-1]["name"] == name and x - groups[-1]["xs"][-1] < MERGE_DX:
            groups[-1]["xs"].append(x)
            groups[-1]["fam"].add(fam)
        else:
            groups.append(dict(name=name, xs=[x], fam={fam}))
    out = []
    for g in groups:
        x = (g["xs"][0] + g["xs"][-1]) / 2
        if out:
            x = max(x, out[-1][0] + MIN_DX)
        out.append((x, g["name"] + (" ×%d" % len(g["xs"]) if len(g["xs"]) > 1 and len(g["fam"]) == 1 else "")))
    return out


def name_room(groups):
    """Height above a gene arrow that its slanted domain names need (mm)."""
    sn = math.sin(math.radians(ROT))
    return max([0.7 + (w + h) * sn + 0.4 for w, h in (text_wh(t) for _, t in groups)] + [0.0])


# ---- data and page: panel boxes in mm, y grows downwards
SPAN_AA = int((kv("a_summary") if MAIN else kv("summary"))["gene_bar_span_aa"])   # a longer gene is cut here
if MAIN:                                                # the main figure has no allele map (shuai 2026-12-17, "主图 panel a 放进附件")
    loci, alleles, units, garr, a_dom, a_tm = [], [], [], [], [], []
else:                                                   # supplementary figure 2 draws the loci of its tables that say so (locus 4 is "not drawn")
    loci = [L for L in sorted(atab("loci"), key=lambda r: int(r["locus"])) if L["drawn_in"] == "supplementary figure 2"]
    alleles = sorted(atab("alleles"), key=lambda r: (int(r["locus"]), int(r["row"])))
    units = atab("units")
    garr = atab("gene_arrays")
    a_dom, a_tm = atab("domains"), atab("tm_helices")
KW, K_RP, K_GAP = 3.0, 3.4, 4.0                         # the key: box width, row pitch, gap between its two columns (mm)
SG = (XR - 16.0 - XT) / SPAN_AA
assert abs(SG - (182.0 - 16.0 - 34.5) / SPAN_AA) < 1e-9, "the main figure must keep the aa scale of supplementary figure 2"
# # mm per aa: the gene of the main figure and every gene of the supplementary figure (one scale)
A_GR, A_RP = 5.0, 3.3                                   # gene to reference row, row pitch (mm)
UW, UH = 3.0, 1.1                                       # width and half height of one unit box (mm)
Y_A = 0.6
LET_GENE, LET_GAP = 6.0, 2.0                            # panel letter to the gene below it; last row of a block to the next letter (the main figure has 3.1 mm from the row to its letter b; 1.2 is the least)
a_names, a_y, a_let = {}, {}, {}
y_prev = None
for i, L in enumerate(loci):
    aad = min(int(L["gene_aa"]), SPAN_AA)
    a_names[L["locus"]] = name_groups([(XT + (int(d["aa_start"]) + int(d["aa_end"])) / 2 * SG, d["label"], d["pfam"]) for d in a_dom
                                       if d["locus"] == L["locus"] and (int(d["aa_start"]) + int(d["aa_end"])) / 2 < aad])
    room = name_room(a_names[L["locus"]])
    if y_prev is None:                                  # the first gene: below the panel letter and its own domain names
        a_let[L["locus"]] = Y_A
        y = Y_A + max(LET_GENE, room + GH)
    else:                                               # 5.0 mm from the last row to a gene without names, more for the names; and its letter
        a_let[L["locus"]] = y_prev + UH + LET_GAP       # (supplementary figure 2: one letter per locus block, 6.0 mm above its gene as in the main figure)
        y = max(y_prev + max(5.0, UH + 0.6 + room + GH), a_let[L["locus"]] + max(LET_GENE, room + GH))
    a_y[L["locus"]] = y
    y_prev = y + A_GR + (int(L["rows"]) - 1) * A_RP
H_A = y_prev + 2.7 - Y_A if loci else 0.0
GAP_B = 7.5                                             # panel b: upper to lower track
if MAIN:
    sc = kv("a_summary")
    GS, GE = int(sc["gene_start"]), int(sc["gene_end"])
    E0, E1 = int(sc["window_start"]), int(sc["window_end"])
    DS, DE = int(sc["del_first_base"]), int(sc["del_last_base"])
    REF_AA, ALT_AA, KEPT = int(sc["ref_aa"]), int(sc["alt_aa"]), int(sc["retained_aa_end"])
    SC = SG / 3                                         # mm per bp: the aa scale of panel a (shuai 2026-12-08: "a b use same scale")
    DLEN = DE - DS + 1
    genes_b, tms = rows("a_genes"), rows("a_tm_helices")
    doms = [d for d in rows("a_domains") if d["weak"] != "1"]   # the weak sigma70-like hit (COG only) stays in the source data, not in the figure
    DOM_NAME = {"SpoT-like HD": "SpoT-like HD", "LspA-like signal peptidase II": "LspA-like", "TPR": "TPR", "HD-GYP 1": "HD-GYP", "PHP": "PHP",
                "HD-GYP 2": "HD-GYP", "TrmB-like MTase": "TrmB-like MTase", "Radical SAM": "radical SAM"}

    def XE(p):                                          # left edge of base p on the upper track (mm)
        return XT + (p - E0) * SC

    def XE_alt(p):                                      # the same on the lower track: right of the difference everything moves left
        return XE(p if p <= DS else max(DS, p - DLEN))

    b_names = name_groups([((XE(int(d["start_bp"])) + XE(int(d["end_bp"]) + 1)) / 2, DOM_NAME[d["label"]], d["label"]) for d in doms])
    Y_B = Y_A                                           # the first panel of the main figure (since 2026-12-17 the allele maps are not in it)
    yu = Y_B + max(6.2, 0.6 + name_room(b_names) + GH)
    FRAME_PAD, STOP_GAP, STOP_W = 0.2, 0.35, 0.35         # frame beyond the gene above and below; gene end to stop bar; width of the stop bar (mm)
    FRAME, FRAME_LW = "#C0392B", 0.6                    # the frames of panel b: which residues the structures of panel c show (a colour used nowhere else)
    yl = yu + GAP_B
    # compact layout (shuai 2026-12-17, "放的不对，可以好好规划位置，把图更compact"): the key of panel a stands in the blank right of the short allele
    # and under the long gene (right-aligned at the right end of the upper track, first row at the lower track), panel b follows the lowest
    # thing of panel a, the pLDDT key is a column right of the renders; the page is 136 mm wide at the same mm per aa
    KEY_Y0 = yl - 0.6
    N_KEY = 4                                           # large gene, domain, TM helix, structure in b: two columns x two rows, the scale bar under them
    KEY_BOTTOM = KEY_Y0 + (N_KEY + 1) // 2 * K_RP + 1.2
    STOP_BOTTOM = yl + 2.4 + text_wh("stop", FSL, "bold")[1]
    # panel b: the renders of one size side by side with the pLDDT column right of them, centred together; titles above
    c_img = sorted(rows("b_images"), key=lambda r: int(r["panel_order"]))
    assert [r["name"] for r in c_img] == ["short_protein", "long_protein"]
    C_W, C_GAP = 46.0, 10.0                             # width of one render, gap between two (mm)
    C_H = C_W * int(c_img[0]["height_px"]) / int(c_img[0]["width_px"])
    PLDDT = [("pLDDT ≥ 90", "#0053D6"), ("pLDDT 70–90", "#65CBF3"), ("pLDDT 50–70", "#FFDB13"), ("pLDDT < 50", "#FF7D45")]
    SPHERE = "#FE2776"
    C_KEY = [(n, c, "box") for n, c in PLDDT] + [("breakpoint", SPHERE, "dot")]
    C_KEY_GAP = 3.0                                     # second render to the column
    C_KEY_W = max(KW + 1.2 + text_wh(n)[0] for n, _, _ in C_KEY)
    C_X0 = (W - (len(c_img) * C_W + (len(c_img) - 1) * C_GAP + C_KEY_GAP + C_KEY_W)) / 2
    Y_C = max(KEY_BOTTOM, STOP_BOTTOM) + 1.8            # the letter b
    y_ci = Y_C + 3.4                                    # top of the renders
    H = y_ci + C_H + 1.0
else:
    H = Y_A + H_A + 1.0
fig = plt.figure(figsize=(W / 25.4, H / 25.4))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(H, 0)
ax.axis("off")


def letter(x, y, s):
    ax.text(x, y + 0.2, s, fontsize=PF.LETTER_PT, fontweight="bold", ha="left", va="top")


def left_text(y, line1, line2, roman="", italic1=False, x=0.5):
    """The two lines left of a track: the organism (or the allele), then gene and length in grey. roman = an upright end of line 1."""
    w1 = text_wh(line1, FSO, style="italic" if italic1 else "normal")[0] + (text_wh(roman, FSO)[0] if roman else 0.0)
    assert x + max(w1, text_wh(line2, FSE)[0]) < XT - 1.0, "the label '%s%s' / '%s' runs into its track" % (line1, roman, line2)
    t = ax.text(x, y - 1.7, line1, fontsize=FSO, ha="left", va="center", color=INK, fontstyle="italic" if italic1 else "normal")
    if roman:
        ax.annotate(roman, xy=(1, 0.5), xycoords=t, fontsize=FSO, ha="left", va="center", color=INK)
    ax.text(x, y + 1.7, line2, fontsize=FSE, ha="left", va="center", color=MUTED)


def organism(taxon, rank):
    """(italic part, upright part) of the full name of an organism without a species name in GTDB: phylum, lowest named rank and
    'sp.' for a genus (shuai 2026-12-08: "add full Omni species name"; the GTDB species field of the seven genomes is empty)."""
    return "Omnitrophota %s" % taxon, " sp." if rank == "genus" else " bacterium"


def arrow(x0, x1, y, strand, color, flat=False, gh=GH, z=3):
    """The gene arrow of the paper's gene maps; flat = the gene leaves the window at its head side (no head drawn)."""
    hl = 0 if flat else min(1.1, 0.6 * (x1 - x0))
    pts = ([(x0, y - gh), (x1 - hl, y - gh), (x1, y), (x1 - hl, y + gh), (x0, y + gh)] if strand == "+" else
           [(x1, y - gh), (x0 + hl, y - gh), (x0, y), (x0 + hl, y + gh), (x1, y + gh)])
    p = Polygon(pts, closed=True, fc=color, ec=INK, lw=LW, zorder=z)
    ax.add_patch(p)
    return p, pts


def box_in(clip, x0, x1, y, color, z=4):
    """A feature box inside a gene arrow."""
    r = Rectangle((x0, y - GH), x1 - x0, 2 * GH, fc=color, ec="none", zorder=z)
    ax.add_patch(r)
    r.set_clip_path(clip)


def tick_in(clip, x, y):
    """A TM helix inside a gene arrow."""
    ln, = ax.plot([x, x], [y - GH, y + GH], color=INK, lw=0.3, zorder=5, solid_capstyle="butt")
    ln.set_clip_path(clip)


def slanted_names(groups, y):
    """The domain names above the gene at y; returns the right end of the names (mm)."""
    cs = math.cos(math.radians(ROT))
    for x, txt in groups:
        ax.text(x - 0.4, y - GH - 0.7, txt, rotation=ROT, rotation_mode="anchor", ha="left", va="bottom", fontsize=FSL, color=INK)
    return max([x + (text_wh(t)[0] + text_wh(t)[1]) * cs for x, t in groups] + [0.0])


def key(entries, y0, x_used, y_max, xr=XR):
    """The key of the figure, right-aligned at xr (default the right edge of the page of supplementary figure 2); returns its box (x0, y0, x1, y1): two columns filled row by row, the scale bar under them.
    entries = [(name, kind, fill, edge)], kind 'box', 'hatch', 'tick' or 'frame' (an open box with the line width of the frames of panel b). x_used = the right end of what stands left of it."""
    col = [entries[0::2], entries[1::2]]
    cw = [max(KW + 1.2 + text_wh(e[0])[0] for e in c) for c in col]
    bar = 5000 * SG
    w_key = max(cw[0] + K_GAP + cw[1], bar + 1.2 + text_wh("5,000 aa")[0])
    xk = xr - w_key
    assert xk > x_used + 4.0, "the key runs into the drawing left of it (key from %.1f, drawing to %.1f)" % (xk, x_used)
    for ci, c in enumerate(col):
        for ri, (name, kind, fc, ec) in enumerate(c):
            x, y = xk + ci * (cw[0] + K_GAP), y0 + ri * K_RP
            if kind == "tick":
                ax.plot([x + KW / 2, x + KW / 2], [y - 1.1, y + 1.1], color=INK, lw=0.45, solid_capstyle="butt")
            elif kind == "frame":
                ax.add_patch(Rectangle((x, y - 1.1), KW, 2.2, fc="none", ec=ec, lw=FRAME_LW))
            else:
                ax.add_patch(Rectangle((x, y - 1.1), KW, 2.2, fc=fc, ec=ec, lw=LW, hatch="//////" if kind == "hatch" else None))
            ax.text(x + KW + 1.2, y, name, fontsize=FSL, ha="left", va="center", color=INK)
    ysb = y0 + len(col[0]) * K_RP
    ax.plot([xk, xk + bar], [ysb, ysb], color=INK, lw=0.9, solid_capstyle="butt")
    ax.text(xk + bar + 1.2, ysb, "5,000 aa", fontsize=FSL, ha="left", va="center", color=INK)
    assert ysb + 1.2 < y_max, "the key leaves the page"
    return xk, y0 - 1.1, xk + w_key, ysb + 1.2


# ======================================================================================================== the allele maps (panel a)
MIN_MARK = 0.5                                          # the repeat that is enlarged (or the point of the difference) is at least this wide on its gene (mm)
kinds = {u["kind"] for u in units if u["locus"] in {L["locus"] for L in loci}}
assert "lost unit" not in kinds, "every allele drawn is longer than the reference allele (a shorter one needs its own drawing)"
DIVERGED = "diverged start of a unit"                   # in a row that is one read (the locus of bench/omni_array_1515_read_check.py)
assert kinds <= {"unit", "partial unit", "flanking sequence of the gene", "differing unit", "differing sequence that is not a copy of the unit",
                 "differing sequence that is no copy of an array", DIVERGED}, kinds


row_label = {(x["locus"], x["row"]): x.get("row_label", "") for x in alleles}     # set when the row is one read
# shuai 2026-12-16 ("图上标记一下，两个allele read 末尾了"): where a read ends inside the repeat, the row says so: an arrowhead that
# points at the end of the row and the words "read end" (the allele goes on, the read does not; column read_ends of a_alleles.csv)
END_TXT, END_GAP, END_HEAD = "read end", 0.7, 1.2      # the words; row end to arrowhead and arrowhead to words (mm); length of the arrowhead (mm)
END_W = END_GAP + END_HEAD + END_GAP + text_wh(END_TXT)[0]


def read_end_in_repeat(x):
    """True when the row of allele x is one read that ends inside the repeat at its right end (checked against its boxes)."""
    if not x.get("row_label"):
        return False
    us = sorted((u for u in units if u["locus"] == x["locus"] and u["row"] == x["row"]), key=lambda u: float(u["x0"]))
    assert us[0]["kind"].startswith("flanking"), "a read that ends inside the repeat at its LEFT end has no drawing"
    inside = not us[-1]["kind"].startswith("flanking")
    assert inside == x["read_ends"].endswith("inside the repeat"), (x["read"], x["read_ends"], us[-1]["kind"])
    return inside


def a_row(locus, row, y, xo):
    """The boxes of one row (x in box widths from the left edge of the locus, which is at xo mm)."""
    us = [u for u in units if u["locus"] == locus and u["row"] == row]
    xs = [xo + float(u["x0"]) * UW for u in us] + [xo + float(u["x1"]) * UW for u in us]
    # the line of the sequence goes on beyond the boxes; a row that is ONE READ (it has flank boxes, shuai 2026-12-16: "画出真实的reads
    # 表现 ... 每个allele一个代表reads") goes on only where the read does: beyond a flank, not where the read ends inside the repeat
    by_x = sorted(us, key=lambda u: float(u["x0"]))
    is_read = row_label.get((locus, row), "") != ""
    ext = [1.2 if not is_read or u["kind"].startswith("flanking") else 0.0 for u in (by_x[0], by_x[-1])]
    ax.plot([min(xs) - ext[0], max(xs) + ext[1]], [y, y], color=AXIS, lw=0.5, zorder=2)
    for u in us:
        x0, x1 = xo + float(u["x0"]) * UW, xo + float(u["x1"]) * UW
        k = u["kind"]
        if k.startswith("differing sequence") or k == DIVERGED:    # differs and is not a copy of a unit; or, in a read, the diverged start of a unit
            ax.add_patch(Rectangle((x0, y - UH), x1 - x0, 2 * UH, fc="white", ec=DIFF, lw=LW, hatch="//////", zorder=4))
        else:
            fc = DIFF if k == "differing unit" else GENE if k.startswith("flanking") else REPEAT
            ax.add_patch(Rectangle((x0, y - UH), x1 - x0, 2 * UH, fc=fc, ec="white", lw=0.45, zorder=3))


for L in loci:
    y = a_y[L["locus"]]
    letter(0.5, a_let[L["locus"]], "abcdefgh"[loci.index(L)] if not MAIN else "a")
    aa = int(L["gene_aa"])
    array_locus = L["unit_bp"] != ""
    # the gene at whole-gene scale, N-terminus left, drawn like the gene of panel b: domains, TM helices; and its tandem repeats
    cut_bar = aa > SPAN_AA                              # shuai 2026-12-07: the 60,734 aa gene is not drawn at full length
    aad = min(aa, SPAN_AA)
    assert int(L["mark_aa_end"]) < aad, "the difference must lie in the drawn part of the gene"
    pg, pts = arrow(XT, XT + aad * SG, y, "+", GENE, flat=cut_bar)
    for r in garr:                                      # every tandem repeat in one colour; the one that is enlarged is found by the wedge
        if r["locus"] == L["locus"] and r["event_array"] != "1":
            box_in(pg, XT + (int(r["aa_start"]) - 1) * SG, XT + int(r["aa_end"]) * SG, y, REPEAT)
    for d in a_dom:
        if d["locus"] == L["locus"]:
            box_in(pg, XT + (int(d["aa_start"]) - 1) * SG, XT + int(d["aa_end"]) * SG, y, DOMAIN)
    for t in a_tm:
        if t["locus"] == L["locus"]:
            tick_in(pg, XT + (int(t["aa_start"]) + int(t["aa_end"])) / 2 * SG, y)
    m0, m1 = XT + (int(L["mark_aa_start"]) - 1) * SG, XT + int(L["mark_aa_end"]) * SG
    if m1 - m0 < MIN_MARK:
        m0, m1 = (m0 + m1) / 2 - MIN_MARK / 2, (m0 + m1) / 2 + MIN_MARK / 2
    box_in(pg, m0, m1, y, REPEAT if array_locus else DIFF, z=5)
    ax.add_patch(Polygon(pts, closed=True, fc="none", ec=INK, lw=LW, zorder=6))
    x_gene_end = XT + aad * SG
    if cut_bar:                                         # break mark: the gene goes on
        for d in (0.7, 1.7):
            ax.plot([x_gene_end + d - 0.45, x_gene_end + d + 0.45], [y + GH + 0.5, y - GH - 0.5], color=INK, lw=0.5, solid_capstyle="butt", zorder=7)
    x_names = slanted_names(a_names[L["locus"]], y)
    left_text(y, organism(L["taxon"], L["taxon_rank"])[0], "%s, %s aa" % (L["gene"], f"{aa:,}"), roman=organism(L["taxon"], L["taxon_rank"])[1], italic1=True)
    yr = y + A_GR
    al = [v for v in alleles if v["locus"] == L["locus"]]
    labs = []                                           # (size of the difference, grey remark) of every row
    for x in al:
        if x.get("row_label"):                          # a row that is one read: named by its allele, no size (no read spans the longer allele)
            # shuai 2026-12-18 ("a 标上unit长度，和b c保持一致"): the reference row also carries the grey "unit length x TRF copies" of the other loci
            note = "   %s bp × %s" % (f"{int(L['unit_bp']):,}", L["trf_copies"]) if x["kind"] == "reference" and array_locus else ""
            labs.append((x["row_label"], "   second sample" if x["kind"] not in ("reference", "variant") else note, "plain"))
        elif x["kind"] == "reference":
            labs.append(("", "%s bp × %s" % (f"{int(L['unit_bp']):,}", L["trf_copies"]) if array_locus else ""))
        else:                                           # no sign (shuai 2026-12-08): which allele is the older one is not known
            n = abs(int(x["units_changed"])) if array_locus else 0
            lab = "%d unit%s" % (n, "s" if n > 1 else "") if array_locus else "%s bp" % f"{int(x['event_bp']):,}"
            labs.append((lab, "   second sample" if x["kind"] != "variant" else ""))
    labs = [tuple(v) + ("bold",) * (3 - len(v)) for v in labs]
    wls = [(text_wh(lab, weight="bold" if st == "bold" else "normal")[0] if lab else 0.0) + (text_wh(note)[0] if note else 0.0) + 0.3 for lab, note, st in labs]
    ends = [read_end_in_repeat(x) for x in al]          # rows that are a read ending inside the repeat: "read end" before the label
    wls = [w + (END_W if e else 0.0) for w, e in zip(wls, ends)]
    wl = max(wls)
    # the enlargement sits under the repeat it enlarges: its reference row is centred under the repeat, as far as the left edge of
    # the panel and the labels at its right allow
    lu = [u for u in units if u["locus"] == L["locus"]]
    r0, r1 = float(L["ref_x0"]) * UW, float(L["ref_x1"]) * UW       # the array in the reference row (the whole row unless the row is a read with its flanks)
    lo, hi = min(float(u["x0"]) for u in lu) * UW, max(float(u["x1"]) for u in lu) * UW
    # the labels stand in one column right of the longest row; the rows that are reads end at different places, and each label
    # follows its own row (so the reference read can stand under the repeat it comes from)
    reads_locus = any(x.get("row_label") for x in al)
    row_hi = [max(float(u["x1"]) for u in lu if u["row"] == x["row"]) * UW for x in al]
    need = max(h + 2.6 + w for h, w in zip(row_hi, wls)) if reads_locus else hi + 3.0 + wl      # from xo to the right end of the labels
    xo = min(max((m0 + m1) / 2 - (r0 + r1) / 2, XT - lo), XR - need)
    assert xo + lo >= XT - 1e-6, "the enlargement of locus %s does not fit" % L["locus"]
    z0, z1 = xo + r0, xo + r1
    ax.add_patch(Polygon([(m0, y + GH + 0.3), (m1, y + GH + 0.3), (z1, yr - UH - 0.5), (z0, yr - UH - 0.5)], fc="#4D4D4D", alpha=0.12, ec="none", zorder=1))
    for x, (lab, note, st), rh, e in zip(al, labs, row_hi, ends):
        xtxt = xo + rh + 2.6 if reads_locus else xo + hi + 3.0
        a_row(x["locus"], x["row"], yr, xo)
        if e:                                           # the read ends here: arrowhead towards the end of the row, then the words
            xe = xo + rh + END_GAP
            ax.add_patch(Polygon([(xe, yr), (xe + END_HEAD, yr - 0.55), (xe + END_HEAD, yr + 0.55)], closed=True, fc=MUTED, ec="none", zorder=4))
            ax.text(xe + END_HEAD + END_GAP, yr, END_TXT, fontsize=FSL, ha="left", va="center", color=MUTED)
            xtxt = xo + rh + END_W + 2.6
        if lab:
            t = ax.text(xtxt, yr, lab, fontsize=FSL, ha="left", va="center", color=DIFF if st == "bold" else INK, fontweight="bold" if st == "bold" else "normal")
            if note:
                ax.annotate(note, xy=(1, 0.5), xycoords=t, fontsize=FSL, ha="left", va="center", color=MUTED)
        elif note:
            ax.text(xtxt, yr, note, fontsize=FSL, ha="left", va="center", color=MUTED)
        yr += A_RP
    y_last, x_used = y, max(x_gene_end + (2.5 if cut_bar else 0.0), xo + need, x_names)   # the last locus: its gene, the right end of what it draws
assert not loci or abs((yr - A_RP + 2.7) - (Y_A + H_A)) < 1e-6
ent = [("large gene", "box", GENE, INK), ("domain", "box", DOMAIN, "none"), ("tandem repeat", "box", REPEAT, "none"), ("TM helix", "tick", None, None),
       ("difference", "box", DIFF, "none")]
ent_hatch = ("not a repeat copy", "hatch", "white", DIFF)
if not MAIN:                                            # supplementary figure 2: the key in the blank right of its last locus
    # the hatched entry when a locus of the figure differs by a sequence that is no copy of an array (g00965 since 2026-12-15)
    # (locus 1 = the panel a of the main figure: "diverged repeat", the hatched diverged start of a unit in its read rows)
    ent_s = (ent + ([ent_hatch] if any(k == "differing sequence that is no copy of an array" for k in kinds) else [])
             + ([("diverged repeat", "hatch", "white", DIFF)] if DIVERGED in kinds else []))
    key(ent_s, y_last - 0.6, x_used, H)

# ======================================================================================================== panel b (two alleles of g00802)
if MAIN:
    letter(0.5, Y_B, "a")
    ax.plot([XE(E0), XE(E1 + 1)], [yu, yu], color=AXIS, lw=0.5, zorder=2)
    ax.plot([XE_alt(E0), XE_alt(E1 + 1)], [yl, yl], color=AXIS, lw=0.5, zorder=2)
    # shuai 2026-12-08: no bands of shared sequence ("confusing") and no bar over the length ("remove the black line above 33194 ...
    # add two dash line across the first panel and to the line"): a dashed line crosses the upper track at each breakpoint and
    # runs on to the junction of the short allele
    yb = yu + GH + 0.7
    for xb in (XE(DS), XE(DE + 1)):
        ax.plot([xb, xb, XE_alt(DS)], [yu - GH - 0.7, yb, yl - GH - 0.4], color=DIFF, lw=0.5, dashes=(2.2, 1.4), dash_capstyle="butt",
                solid_joinstyle="miter", zorder=8)
    ax.text(XE(DS) + 1.5, yb + 1.5, "%s bp" % f"{DLEN:,}", fontsize=FSL, fontweight="bold", ha="left", va="center", color=DIFF, zorder=2)
    STOP_BP = DE + 3 * (ALT_AA - KEPT) + 3              # last base of the new stop codon (reference coordinates)

    def paint_protein(xa, y, clip, kept_only):
        """Domains (boxes) and TM helices (ticks) of g00802 inside its arrow."""
        for d in doms:
            if not (kept_only and d["retained_in_alt"] != "1"):
                box_in(clip, xa(int(d["start_bp"])), xa(int(d["end_bp"]) + 1), y, DOMAIN)
        for t in tms:
            if not (kept_only and t["retained_in_alt"] != "1"):
                tick_in(clip, xa((int(t["start_bp"]) + int(t["end_bp"]) + 1) / 2), y)

    LOWER_END = 0.0                                     # right end of the last gene arrow of the lower track
    for g in genes_b:
        s, e = int(g["start"]), int(g["end"])
        flat = (g["strand"] == "+" and e > E1) or (g["strand"] == "-" and s < E0)
        s, e = max(s, E0), min(e, E1)
        gcol = CLS[g["cls"]]
        p, pts = arrow(XE(s), XE(e + 1), yu, g["strand"], gcol, flat)
        if g["gid"] == "g00802":
            paint_protein(XE, yu, p, False)
            ax.add_patch(Polygon(pts, closed=True, fc="none", ec=INK, lw=LW, zorder=6))
            p2, pts2 = arrow(XE_alt(s), XE_alt(STOP_BP + 1), yl, "+", gcol)
            paint_protein(XE_alt, yl, p2, True)
            ax.add_patch(Polygon(pts2, closed=True, fc="none", ec=INK, lw=LW, zorder=6))
            # the stop bar stands STOP_GAP right of the end of the gene (shuai 2026-12-17, "这里不清楚": the frame of the short protein
            # ends where the gene ends, and a bar that touched it read as one object with the frame)
            xs = XE_alt(STOP_BP + 1) + STOP_GAP
            ax.add_patch(Rectangle((xs, yl - 2.0), STOP_W, 4.0, fc=INK, ec="none", zorder=7))
            ax.text(xs + STOP_W / 2, yl + 2.4, "stop", ha="center", va="top", fontsize=FSL, color=INK, fontweight="bold")
        elif e < DS or s > DE:
            arrow(XE_alt(s), XE_alt(e + 1), yl, g["strand"], gcol, flat)
            LOWER_END = max(LOWER_END, XE_alt(e + 1))
    # shuai 2026-12-17 ("在b上标注一个框，表示蛋白结构是从哪里来的"): an open frame round the residues of g00802 that the render of panel c shows: the
    # long protein on the upper track, the short protein on the lower track; both alleles are the same up to the first breakpoint, so
    # residue r spans XE(GS) + 3 (r - 1) SC .. XE(GS) + 3 r SC on either track
    FRAMES = {}
    for r_c in c_img:
        r0, r1 = int(r_c["residue_start"]), int(r_c["residue_end"])
        yf = yu if r_c["name"] == "long_protein" else yl
        fx0, fx1 = XE(GS) + 3 * (r0 - 1) * SC, XE(GS) + 3 * r1 * SC
        # compact (shuai 2026-12-17, "compact一点"): the frame hugs the gene (FRAME_PAD above and below) and its line lies inside the
        # residue range (inset by half the line width), so it does not reach the stop bar
        hw = FRAME_LW / 72 * 25.4 / 2
        ax.add_patch(Rectangle((fx0 + hw, yf - GH - FRAME_PAD), fx1 - fx0 - 2 * hw, 2 * (GH + FRAME_PAD), fc="none", ec=FRAME, lw=FRAME_LW, zorder=7.5,
                               joinstyle="miter"))
        FRAMES[r_c["name"]] = (fx0, fx1, yf)
    assert abs(FRAMES["short_protein"][1] - XE_alt(STOP_BP + 1)) < 0.05, "the frame of the short protein must end at the stop bar"
    x_names_b = slanted_names(b_names, yu)
    left_text(yu, organism(sc["taxon"], sc["taxon_rank"])[0], "%s, %s aa" % (sc["gene"], f"{REF_AA:,}"), roman=organism(sc["taxon"], sc["taxon_rank"])[1], italic1=True)
    left_text(yl, "short allele", "%s aa" % f"{ALT_AA:,}")                   # its reads and AF are in the legend (shuai 2026-12-07)
    # the key of the whole figure and its one scale bar: in the blank right of panel b, the scale bar on the line of the lower track
    # shuai 2026-12-15 ("去除多余的legend"): no key entry "not a repeat copy" in the main figure; 2026-12-16 ("把这个加回去吧"): the entry
    # is back, named "diverged repeat": the hatched start of the two allele rows of panel a is the diverged start of a unit (63 % nt
    # and 48 % aa identity to the unit, in frame), not a sequence foreign to the repeat (bench/omni_array_1515_read_check.py)
    # the entry "difference" (the dark boxes) only when a dark box is drawn: not since the rows of panel a are reads
    # the tracks of g00802 draw no tandem repeat and no difference box (domains and TM helices only): no such key entry; "structure in b"
    # names the frames (the renders are panel b)
    ent_m = [e for e in ent if e[0] in ("large gene", "domain", "TM helix")]
    ent_m += [("structure in b", "frame", None, FRAME)]
    assert len(ent_m) == N_KEY
    x_up_end = XE(E1 + 1)                               # right end of the upper track
    assert max(x_up_end, x_names_b) < W - 1.0, "the tracks or the slanted names are within 1 mm of the page edge"
    kb = key(ent_m, KEY_Y0, LOWER_END + 1.0, H, xr=x_up_end)      # >= 5 mm right of the last gene arrow of the lower track
    # clearance of the key box from the dashed breakpoint lines (sampled along them)
    def seg_pts(pts, n=400):
        return [(x0 + (x1 - x0) * t / n, y0 + (y1 - y0) * t / n) for (x0, y0), (x1, y1) in zip(pts, pts[1:]) for t in range(n + 1)]
    dash = []
    for xb in (XE(DS), XE(DE + 1)):
        dash += seg_pts([(xb, yu - GH - 0.7), (xb, yb), (XE_alt(DS), yl - GH - 0.4)])
    KEY_CLEAR = min(math.hypot(max(kb[0] - px, 0, px - kb[2]), max(kb[1] - py, 0, py - kb[3])) for px, py in dash)
    assert KEY_CLEAR >= 1.2, "the key is %.2f mm from the dashed line" % KEY_CLEAR
    KEY_BOX = kb

# ======================================================================================================== panel c (the structure at the breakpoint)
if MAIN:
    letter(0.5, Y_C, "b")
    assert C_X0 > 0.5 + text_wh("b", PF.LETTER_PT, "bold")[0] + 1.0, "the renders touch the panel letter"
    for i, r in enumerate(c_img):
        x = C_X0 + i * (C_W + C_GAP)
        axi = fig.add_axes([x / W, 1 - (y_ci + C_H) / H, C_W / W, C_H / H])
        axi.imshow(mpimg.imread(f"{SD}/{r['file']}"))
        axi.axis("off")
        ttl = "%s, residues %s–%s" % (r["title"], f"{int(r['residue_start']):,}", f"{int(r['residue_end']):,}")      # en dash: a number range
        assert text_wh(ttl)[0] < C_W + C_GAP - 2.0, "the titles of panel b touch"
        ax.text(x + C_W / 2, Y_C + 1.7, ttl, fontsize=FSL, ha="center", va="center", color=INK)
    # the key: the confidence classes of the two renders and the sphere, one column right of the renders, centred on them
    xc = C_X0 + len(c_img) * C_W + (len(c_img) - 1) * C_GAP + C_KEY_GAP
    yc0 = y_ci + C_H / 2 - (len(C_KEY) - 1) / 2 * K_RP
    for k, (n, c, kind) in enumerate(C_KEY):
        yk = yc0 + k * K_RP
        if kind == "dot":
            ax.add_patch(Circle((xc + KW / 2, yk), 1.1, fc=c, ec="none"))
        else:
            ax.add_patch(Rectangle((xc, yk - 1.1), KW, 2.2, fc=c, ec="none"))
        ax.text(xc + KW + 1.2, yk, n, fontsize=FSL, ha="left", va="center", color=INK)
    PLDDT_BOX = (xc, yc0 - 1.1, xc + C_KEY_W, yc0 + (len(C_KEY) - 1) * K_RP + 1.1)

PF.assert_text_sizes(fig)
fig.savefig(f"{D}/{OUT}.png", dpi=600)
fig.savefig(f"{D}/{OUT}.pdf", dpi=600)
print(f"figure: {D}/{OUT}.pdf, {D}/{OUT}.png ({W:.0f} x {H:.1f} mm)")
print(f"source data: {SD}/")
for L in loci:
    print("%s: locus %s %s %s (%s aa)%s: %s" % ("a" if MAIN else "supp2", L["locus"], L["genome"], L["gene"], L["gene_aa"], ", %s bp x %s" % (L["unit_bp"], L["trf_copies"]) if L["unit_bp"] else "", "; ".join(
        "%s%s, %s reads, AF %s, %s" % ("second sample " if x["kind"] != "variant" else "", ("read %s, %s bp, %s repeat units, ends %s (VCF %d units; at least %s by the read check)" % (x["read"], x["read_bp"], x["repeat_units_in_read"], x["read_ends"], abs(int(x["units_changed"])), x["units_min"]) if x.get("read") else "differs by %d units" % abs(int(x["units_changed"]))) if x["units_changed"] else "differs by %s bp (no array)" % x["event_bp"],
                                       x["reads"], x["af"], x["audit"] or "not audited")
        for x in alleles if x["locus"] == L["locus"] and x["kind"] != "reference")))
if MAIN:
    print("a: g00802 %s-%s (+), %s aa; findel_DEL_64 %s-%s = %s bp, support %s, AF %s, audit %s; short allele %s aa (aa 1-%s + %d out-of-frame aa); window %s-%s (%.3f mm per kb), %d genes, %d domains, %d TM helices; one scale, %.5f mm per aa (as supplementary figure 2)" % (
        f"{GS:,}", f"{GE:,}", f"{REF_AA:,}", f"{DS:,}", f"{DE:,}", f"{DLEN:,}", sc["del_support"], sc["del_af"], sc["del_audit"], f"{ALT_AA:,}", f"{KEPT:,}", ALT_AA - KEPT,
        f"{E0:,}", f"{E1:,}", 1000 * SC, len(genes_b), len(doms), len(tms), SG))
    print("a frames (mm): %s" % "; ".join("%s x %.2f-%.2f, y %.2f-%.2f" % (k, v[0], v[1], v[2] - GH - FRAME_PAD, v[2] + GH + FRAME_PAD) for k, v in FRAMES.items()))
    print("key of a (mm): x %.2f-%.2f, y %.2f-%.2f; clear of the dashed lines %.2f mm, of the last lower gene arrow %.2f mm (ends %.2f), right margin of the tracks %.2f mm (names %.2f); pLDDT column x %.2f-%.2f, y %.2f-%.2f; renders from x %.2f" % (
        KEY_BOX[0], KEY_BOX[2], KEY_BOX[1], KEY_BOX[3], KEY_CLEAR, KEY_BOX[0] - LOWER_END, LOWER_END, W - x_up_end, W - x_names_b, PLDDT_BOX[0], PLDDT_BOX[2], PLDDT_BOX[1], PLDDT_BOX[3], C_X0))
    print("b: %s; %s x %s px each (one box for all), drawn %.1f x %.1f mm = %.0f px per inch" % (
        ", ".join("%s (%s)" % (r["title"], r["file"]) for r in c_img), c_img[0]["width_px"], c_img[0]["height_px"], C_W, C_H, int(c_img[0]["width_px"]) / C_W * 25.4))
if a.repo_copy:
    R = a.repo_copy
    name, sdir = ("Fig_omni", "source_data") if MAIN else ("Fig_omni_supp2_array_variants", "source_data_supp2")
    if os.path.isdir(f"{R}/{sdir}"):
        shutil.rmtree(f"{R}/{sdir}")
    os.makedirs(R, exist_ok=True)
    for ext in ("pdf", "png"):
        shutil.copy(f"{D}/{OUT}.{ext}", f"{R}/{name}.{ext}")
    shutil.copytree(SD, f"{R}/{sdir}")
    print(f"repo copy: {R}/{name}.pdf, {R}/{name}.png, {R}/{sdir}/")
