#!/usr/bin/env python
"""STYLE SINCE 2026-12-09 (shuai): every text of the figure is 7 pt Arial (bench/paper_fonts.py), panel letters 9 pt bold; the layout (panel heights,
spacing, label slots, page height) was re-laid out for that size (--panels a, Figure 4, round 2 of 2026-12-09: names slanted 45 degrees over each track, at most 13 characters (short forms in FIGN), a name whose neighbours would touch
is moved sideways (<= 10 mm, order kept, dynamic programme) and joined to its gene by a thin leader line; every row is only as high as its own names need; the
eight LSR names carry the gene id of the identity table (LSR A1 ... LSR D2); panel b = the lower-triangle heatmap of the pairwise protein identity of those eight genes
(--lsr-identity, tables of bench/plot_trna_glu_lsr_identity.py, read only) in the free corner at the lower right; panels a and b carry letters; supp: panel b (R, 125 mm)
takes the right of the first row, the isotype bars the rest, the volcano key moved under the label column; supp2 = the paper's supplementary figure since 2026-12-18).
Figure B, "the profile of the large serine recombinase (LSR) elements of CPR bacteria" (2026-11-18, revision 3).
Style = Figure 2 / bench/plot_fig3_cpr.py: panel letters only, no panel titles, 6-7 pt text, pdf.fonttype 42, bars with a thin ink outline and
the count at the end, colour = one thing (CPR orange, LSR blue, one green for the tRNA). All coordinates 1-based closed; kb = bp / 1000.
Page 183 mm wide. Layout (--panels abcd, default): a full width on top, b (left column, 102 mm, wider when the R panel is wider) and c (the rest of the page) under it, d below at full width.
--panels abc: the same without d (its tables are not read, no source data d), the figure ends under the b / c row.
--panels a (shuai 2026-12-05: "只保留panel a，b c 进附件"; Figure 4 since then): the gene map alone, no panel letter, nothing of b, c, d read; the page ends under
  its x label (183 x 144.8 mm).
--panels supp (the same day; the supplementary figure fig_cpr_lsr_supp_trna_t4ss_cargo.pdf / .png, no gene map): a = the tRNA isotypes of the CPR LSR elements per tRNA
  gene (the bars that were panel b of Figure 3, bench/plot_fig3_cpr.py --layout merged; tables fig3_panel_b_trna_norm.csv / _tests.tsv of --fig3-dir), b = the T4SS
  matrix (the R panel) to its right, c = the volcano in a second row, 95 x 48 mm, the label column and the key to its right. Source data <name>_source_data_{a,b,c}.csv.
--panels supp2 (shuai 2026-12-18: "去掉panel a，c变a"; the supplementary figure fig_cpr_lsr_supp_cargo_t4ss.pdf / .png since then): the supp figure without the isotype
  bars, a = the volcano (the panel c of supp, first row; its axes take the page width left of the label column and the key), b = the T4SS matrix under it in
  the wide form of the R panel (bench/plot_fig_cpr_t4ss_matrix.R <fig dir> --wide=181: lineage names horizontal, keys at the right, 181 mm), both from margin to margin
  (the same day: "layout 优化一下，怎么这么多空白"; the first form of the day had the 95 mm axes and the 125 mm R panel of supp, with blank page at their right).
  The isotype tables are not read. Source data <name>_source_data_{a,b}.csv (a = the volcano's points, b = the matrix).

  a  the elements found at one tRNA gene, tRNA-Glu(TTC) of a Saccharibacteria genome, as a schematic: one row per observed arrangement
     (empty site, A, B + A, C + A, C + D, D), fixed-size rounded boxes (not to scale), the LSR gene of every module at its end next to the
     tRNA pointing 5' to 3' (toward the tRNA), the tRNA with 5' and 3', a triangle at every copy of the tRNA 3' end, the total length at the
     right. Table: fig3_cpr_indels_2026-11-16/fig3_panel_d_modules.csv (written by bench/fig3_cpr_data.py).
  b  T4SS genes of the CPR LSR elements as a presence matrix, drawn with R (shuai 2026-11-20; bench/plot_fig_cpr_t4ss_matrix.R, table by
     bench/cpr_t4ss_matrix_genes.py; the first form, 2026-11-18, was drawn here with the gene kinds as rows, a habitat bar and row totals):
     one row per conjugation gene (names in italics; grouped by component with a bar at the left: MPF = B2, B6, prgI, trsD, B1; VirB4 =
     B4; T4CP = D4; MOB), one column per LSR element that holds at
     least one T4SS gene (the columns of the R panel; every count is read from the tables), a filled cell = the element has a gene of the kind. Gene names as in the legend of shuai's
     slide (definitions and evidence in bench/cpr_t4ss_matrix_genes.py): MOB = a MOB relaxase, a relaxase-family homolog (Pfam
     Replic_Relax alone) or a relaxase recovered by family alignment; B2 = VirB2 pilin (TrbC-type); B6 = VirB6 channel (TrbL-type
     included); prgI = PrgI / VirB3-like; trsD = trsD / prgF / orf17a; B4 = VirB4; B1 = a VirB1-like hydrolase (CHAP / M23) in the
     T4SS locus; D4 = T4CP (VirD4). Two bars on top: the CPR class (GTDB class, release genomes.tsv; Saccharimonadia and Microgenomatia first, the
     class name on its segment) and the system (self-sufficient = all seven genes of the machine, B2, B6, prgI, trsD, B1, B4, D4, MOB not asked;
     machine-less = the rest). No counts. The R panel is placed as vector graphics in the PDF (pypdf) and as its 1200 dpi image in the PNG.
  c  what the elements carry (the volcano of the former Figure 3 panel d): the LSR elements, one point per GO term (fig3_panel_e_volcano.csv,
     fig3_panel_e_cargo.csv in fig3_cpr_indels_2026-11-16/), with the T4CP as a named point from profile_carry.csv (its elements of the cargo
     set). Named points: the labels of the volcano table plus VOLCANO_LABELS below (enriched terms that are not a parent of another
     named term; the gene families behind each term were read in enrichment_LSR_go_{bp,mf}.tsv, column top_indel_genes, before naming it):
     the enriched side, translation and biosynthetic process on the depleted side (cut to six and restored the same evening,
     shuai 2026-11-18: "c太多注释了", then "c吧标签加回去"). One-line x label and a one-row key; the axes fill the right column.
     The layout count, the LSR genes per element (shuai 2026-11-18: removed; the table profile_lsr_count.csv of
     bench/fig_cpr_lsr_profile_data.py stays), the LOOT RNA line, the transposase-only volcano and the merA bars are not in this figure.
  d  one element in distant hosts: the 27 kb element of Microthrix parvicella and a Saccharimonadia genome, two tracks to scale joined by a
     grey band (the element block) with its identity; every gene of the element that has a Pfam-based name (column label of genes.tsv) named over the upper track (shuai 2026-11-18), slanted; the tRNA named under the lower track; junction-spanning
     read counts in grey. The 4.6 kb element of two CPR classes is drawn only with --pairs both. Tables
     (Fig3_supp2_supp3_shared_lsr_elements/): tracks.tsv, genes.tsv, trna.tsv, similarity_links.tsv, element_identity.tsv.
Source data: <fig>_source_data_{a,b,b_counts,b_per_element,c,d}.csv (every drawn value) and source_data/ (copies of every table read).
Usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_fig_cpr_lsr_profile.py [--fig-dir DIR]
       [--repo-copy bench/figures/fig_cpr_lsr_profile] [--pairs first|both] [--carry-table F] [--carry-elements F]
       [--panels abcd|abc|a|supp|supp2] [--fig3-dir DIR with fig3_panel_e_volcano.csv, fig3_panel_e_cargo.csv, fig3_panel_d_modules.csv] [--release DIR]
(run bench/fig_cpr_lsr_profile_data.py first: it writes the carry, LSR count and T4SS tables)
"""
import argparse, collections, csv, math, os, re, shutil, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.legend_handler import HandlerTuple  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from release_stats import GROUP_COLORS, HAB_COLORS  # noqa: E402
import paper_fonts as PF  # noqa: E402
PF.use_paper_font()                          # Arial, every text 7 pt, panel letters 9 pt bold (the paper style since 2026-12-09)

F = "/groups/banfield/projects/multienv/findel"
P = f"{F}/bench/figures/fig_cpr_lsr_profile_2026-11-20"
ap = argparse.ArgumentParser()
ap.add_argument("--fig-dir", default=P)
ap.add_argument("--repo-copy", default="")
ap.add_argument("--carry-table", default=f"{P}/profile_carry.csv")
ap.add_argument("--carry-elements", default=f"{P}/profile_carry_elements.csv")
ap.add_argument("--release", default=f"{F}/release/complete_indels_2026-11-20", help="the release: genomes.tsv gives the GTDB class of panel b")
ap.add_argument("--panel-a", default="genes", choices=["genes", "schematic"], help="panel a: the real gene map of the six alleles (default, full width on top) or the old schematic")
ap.add_argument("--panels", default="abcd", choices=["abcd", "abc", "a", "supp", "supp2"], help="abc: no panel d (its tables are not read, no source data d, no foldseek footnote); the figure ends under the b / c row. "
                "a: the gene map alone (Figure 4 since 2026-12-05; no letter, nothing of b, c, d read). supp: the supplementary figure fig_cpr_lsr_supp_trna_t4ss_cargo, "
                "a = the tRNA isotypes of the CPR LSR elements (the former Figure 3 b), b = the T4SS matrix, c = the volcano; no gene map. "
                "supp2: the supplementary figure fig_cpr_lsr_supp_cargo_t4ss (since 2026-12-18), a = the volcano, b = the T4SS matrix under it; no isotype bars")
ap.add_argument("--fig3-dir", default=f"{F}/bench/figures/fig3_cpr_indels_2026-11-20", help="gives fig3_panel_e_volcano.csv, fig3_panel_e_cargo.csv, fig3_panel_d_modules.csv")
ap.add_argument("--panel-c-tag", default="", help="panel c reads fig3_panel_e_volcano<tag>.csv / fig3_panel_e_cargo<tag>.csv of --fig3-dir (e.g. _358: the LSR set = the 358 non-redundant elements, "
                "bench/fig3_cpr_data.py --cargo-unit cluster); default: the untagged tables")
ap.add_argument("--lsr-identity", default=f"{HERE}/figures/paper_final_v2/fig4_cpr_lsr_profile/supp_lsr_identity", help="folder with trna_glu_lsr_identity_pairs.csv / _genes.csv: panel b of the gene-map figure (--panels a), the pairwise protein identity of the eight LSR genes")
ap.add_argument("--pairs", default="first", choices=["first", "both"], help="the shared pairs of panel d (default: the Microthrix pair only)")
a = ap.parse_args()
D = a.fig_dir
SD = f"{D}/source_data"
os.makedirs(SD, exist_ok=True)
for f in os.listdir(SD):                      # stale copies of earlier revisions
    os.remove(f"{SD}/{f}")
ONLY_A, SUPP = a.panels == "a", a.panels in ("supp", "supp2")   # the gene map alone / a supplementary figure (supp: isotypes, T4SS matrix, volcano)
SUPP2 = a.panels == "supp2"                 # the supplementary figure of two panels: a = the volcano, b = the T4SS matrix (SUPP is also set: same panel sizes)
VLET = "a" if SUPP2 else "c"                # the letter of the volcano (panel and source data file)
NAME = "fig_cpr_lsr_supp_cargo_t4ss" if SUPP2 else "fig_cpr_lsr_supp_trna_t4ss_cargo" if SUPP else "fig_cpr_lsr_profile"
for f in os.listdir(D):
    if f.startswith(f"{NAME}_source_data"):
        os.remove(f"{D}/{f}")
GL = f"{F}/bench/figures/cpr_trna_glu_synteny"
FG3 = a.fig3_dir
DPAN = a.panels == "abcd"                   # panel d drawn
SUP = f"{HERE}/figures/paper_final_v2/fig5_lsr_host/source_data/Fig3_supp2_supp3_shared_lsr_elements"
plt.rcParams.update({"axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "axes.spines.top": False, "axes.spines.right": False})
MM = 1 / 25.4
INK, MUTED, GRID = "#222222", "#666666", "#DDDDDD"
LSR_BLUE = "#0072B2"                       # LSR blue of plot_fig3_cpr.py (MOB_COL["LSR"])
TRNA_C = "#117733"                          # the one green of the tRNA
CLS = collections.OrderedDict([            # classes of the gene maps (no class uses the CPR orange or the tRNA green)
    ("LSR", LSR_BLUE), ("conjugation", "#DDAA33"), ("defense / restriction-modification", "#CC6677"),
    ("metal resistance cargo", "#88CCEE"), ("other element gene", "#FFFFFF"), ("host gene", "#B4B4B4")])
T4CP_C = "#8A5A00"                          # the T4CP: darker than the other conjugation genes
W = 183.0
SCHEM = a.panel_a == "schematic"
assert not (SCHEM and (ONLY_A or SUPP)), "--panels a / supp are forms of the genes layout"
A_TOP, CH = 4.0, 44.0                       # panel a (schematic) axes top / height, mm
LW = 102.0                                  # width of the left column (a over b), mm; the volcano (c) takes the right column
TOPM = 1.0                                  # genes layout: top margin over panel a (rotated label of the first track, panel letter)
PITCHA = 27.0                               # genes layout: only the guess for the page height before the layout is measured (--panels a sets H from the rows)
HA = 6 * PITCHA + 7.8 + TOPM                                  # panel a (genes layout): the gene map at full width on top; b (left) and c (right) under it
R2 = 51.0 if SCHEM else HA + 2.0            # panel b (the T4SS matrix), under panel a
if SUPP:
    R2 = 1.5                                # supp: the first row (a = the isotypes at the left, b = the T4SS matrix at the right) starts the page
R2H = 43.5
VHC = 64.0 if SCHEM else 28.0               # height of the volcano axes, mm (genes layout: shorter, the b / c row is then about as tall as b)
if SUPP:
    VHC = 52.0                              # supp: the volcano has a row of its own, 95 x 48 mm
ISO_X, ISO_W, ISO_PITCH = 20.0, 27.0, 3.6   # supp, panel a: left edge and width of the isotype axes, pitch of its bars, mm
R3 = R2 + R2H + 2.0 if SCHEM else R2 + VHC + 21.0   # genes layout: the row ends with the volcano x label (key stacked at the lower right)
_pb = f"{D}/t4ss_matrix/t4ss_matrix.png"          # the R panel of b (1200 dpi): the row is as tall as the taller of b and c
LWE = LW                                    # left column width in effect: follows the R panel when it is wider than 102 mm (more matrix columns)
BTOL = 1.5                                  # the R panel carries 1 mm of white padding at each side and c starts 3 mm right of the column: a panel up to
                                            # LW + BTOL (release 2026-11-24: 42 columns, 103.0 mm) stands in the column as it is, the volcano does not move
if os.path.exists(_pb):                           # both layouts: panel d starts under the R panel (its top = R2 + 2 + BSH, see panel b)
    _sh = plt.imread(_pb).shape
    R3 = max(R3, R2 + (2.0 if SCHEM else 5.0) + _sh[0] / 1200 * 25.4 + 2.0)
    if _sh[1] / 1200 * 25.4 > LW + BTOL:
        LWE = _sh[1] / 1200 * 25.4
        R3 += 0.0 if SCHEM else 8.0          # wider b: the key of c goes under the x label of c (two rows) instead of right of the axes
NP = 2 if a.pairs == "both" else 1
GLAB = 13.0                                 # room over the upper track for the slanted gene names, mm
PITCH_D = 21.0 + GLAB                       # one pair: the name band, two tracks, the scale bar
R3H = PITCH_D * NP + 2.0
H = R3 + R3H
if not DPAN:                                # abc: the figure ends under the b / c row (R3 = row bottom incl. the x label of c); the height is rounded up to whole
    _s = 600 / 25.4                         # pixels (png dpi) plus the sub-pixel remainder of the abcd height, so that a, b, c fall on the same pixels as in abcd
    H = (math.ceil(R3 * _s) + (H * _s) % 1) / _s
if ONLY_A:                                  # the gene map alone: the page ends under its x label
    H = math.ceil((HA + 1.0) * 600 / 25.4) / (600 / 25.4)
if SUPP:                                    # supp: row 1 = a | b (as tall as the taller of the isotype bars with their x label and the R panel), row 2 = c
    assert os.path.exists(_pb), f"--panels supp needs the R panel {_pb} (bench/plot_fig_cpr_t4ss_matrix.R)"
    S_ROW2 = max(R2 + 3.0 + ISO_PITCH * 16 + 11.5, R2 + 2.0 + plt.imread(_pb).shape[0] / 1200 * 25.4) + 3.5      # top of the volcano row (16 = the most isotype bars)
    H = math.ceil((S_ROW2 + 7 + VHC + 13.0) * 600 / 25.4) / (600 / 25.4)
    if SUPP2:                               # supp2: row 1 = a (the volcano, at the top of the page), row 2 = b (the R panel)
        S_ROW2 = R2                         # top of the volcano row
        M_ROW = R2 + 7 + VHC + 13.0 + 1.5   # top of the matrix row: under the volcano's x label
        H = math.ceil((M_ROW + 2.0 + plt.imread(_pb).shape[0] / 1200 * 25.4 + 0.5) * 600 / 25.4) / (600 / 25.4)
fig = plt.figure(figsize=(W * MM, H * MM))


def box(l, b, w, h):
    return [l / W, 1 - (b + h) / H, w / W, h / H]


def panel(letter, x, y):
    fig.text(x / W, 1 - y / H, letter, fontsize=PF.LETTER_PT, fontweight="bold", va="top", ha="left", color=INK)


def dot(ax, x, y, lo, hi, color):
    """the mark of Figure 2: a point with a white edge on its interval"""
    ax.plot([lo, hi], [y, y], color=color, lw=1.4, solid_capstyle="round", zorder=4)
    ax.plot(x, y, "o", ms=4.2, mfc=color, mec="white", mew=0.6, zorder=5)


def pval(p):
    if p >= 0.01:
        return f"P = {p:.2f}"
    m, e = f"{p:.0e}".split("e")
    return f"P = {m} x 10$^{{{int(e)}}}$"


def wilson(k, n, z=1.96):
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def copy_in(src):
    shutil.copy(src, f"{SD}/{os.path.basename(src)}")


# ====================================================================================================== a
# the schematic of the former Figure 3 panel c (bench/plot_fig3_cpr.py, layout "cargo"): every part a rounded box of fixed size
# (NOT to scale; tint fill, outline in the hue), the total length at the right. A module box holds its LSR gene at the end next to
# the tRNA, pointing 5' -> 3'; the tRNA box carries its 5' and 3' end; a triangle = a copy of the tRNA 3' end at the far end of a module.
if SCHEM:
    copy_in(f"{FG3}/fig3_panel_d_modules.csv")
    md = pd.read_csv(f"{FG3}/fig3_panel_d_modules.csv")
    INKC, MUT2 = INK, MUTED
    SEGC = {"host": ("#EDEDED", "#8C8C8C"), "tRNA": ("#D5E8DA", TRNA_C), "A": ("#FBE8C2", "#E69F00"), "B": ("#E3D9F0", "#7E57A5"),
            "C": ("#ECEDCB", "#8A8A2B"), "D": ("#DCEAF7", "#56B4E9")}
    ax = fig.add_axes(box(1, A_TOP, LW, CH)); panel("a", 1, 1.0)
    ax.set_xlim(0, LW); ax.set_ylim(CH, 0); ax.axis("off")
    ROW, BH, X0 = 6.3, 4.3, 16.5
    WH, WT, WM, GAP = 8.0, 13.5, 21.0, 0.7


    def sbox(x, y, w, key, text=""):
        fc, ec = SEGC[key]
        ax.add_patch(FancyBboxPatch((x, y - BH / 2), w, BH, boxstyle="round,pad=0,rounding_size=0.5", fc=fc, ec=ec, lw=0.7, zorder=2))
        if text:
            ax.text(x + w / 2, y, text, ha="center", va="center", fontsize=PF.TEXT_PT, color=INK, zorder=3)


    srca = []
    nrow = int(md.row.max()) + 1
    for k in range(nrow):
        x = md[md.row == k]
        mods = x[x.feature == "module"].sort_values("start_kb")
        y = 5.5 + k * ROW
        rl = " + ".join(mods.name) if len(mods) else "empty site"
        ax.text(X0 - 2.0, y, rl, ha="right", va="center", fontsize=PF.TEXT_PT, color=INK)
        cx_ = X0
        sbox(cx_, y, WH, "host", "host"); cx_ += WH + GAP
        sbox(cx_, y, WT, "tRNA", "tRNA-Glu")
        if k == 0:
            ax.text(cx_ + 0.3, y - BH / 2 - 0.5, "5'", ha="left", va="bottom", fontsize=PF.TEXT_PT, color=TRNA_C)
            ax.text(cx_ + WT - 0.3, y - BH / 2 - 0.5, "3'", ha="right", va="bottom", fontsize=PF.TEXT_PT, color=TRNA_C)
        cx_ += WT + GAP
        srca.append(dict(row=k, label=rl, part="tRNA", x_mm=X0 + WH + GAP))
        for m in mods.itertuples():
            sbox(cx_, y, WM, m.name)
            ax.add_patch(Polygon([(cx_ + 9.2, y - 1.35), (cx_ + 2.4, y - 1.35), (cx_ + 0.9, y), (cx_ + 2.4, y + 1.35), (cx_ + 9.2, y + 1.35)],
                                 closed=True, fc=LSR_BLUE, ec="none", zorder=4))
            ax.text(cx_ + 5.5, y, "LSR", ha="center", va="center", fontsize=PF.TEXT_PT, fontweight="bold", color="white", zorder=5)
            ax.text(cx_ + 9.6 + (WM - 9.6) / 2 - 0.5, y, m.name, ha="center", va="center", fontsize=PF.TEXT_PT, fontweight="bold", color=INK, zorder=3)
            ax.plot(cx_ + WM + GAP / 2, y - BH / 2 - 0.75, marker="v", ms=2.6, color=TRNA_C, mec="none", zorder=5)
            srca.append(dict(row=k, label=rl, part=f"module {m.name}", x_mm=cx_, length_bp=m.length_bp, start_kb=m.start_kb, end_kb=m.end_kb))
            cx_ += WM + GAP
        sbox(cx_, y, WH, "host", "host"); cx_ += WH
        if len(mods):
            ax.text(cx_ + 2.0, y, f"{mods.length_bp.sum() / 1000:.1f} kb", ha="left", va="center", fontsize=PF.TEXT_PT, color=MUTED)
    ky = 5.5 + nrow * ROW - 1.2                       # the two-entry key under the rows
    ax.plot(X0 + 1.2, ky, marker="v", ms=2.6, color=TRNA_C, mec="none")
    ax.text(X0 + 2.8, ky, "copy of the tRNA 3' end", ha="left", va="center", fontsize=PF.TEXT_PT, color=MUTED)
    kx2 = X0 + 33.0
    ax.add_patch(Polygon([(kx2 + 6.0, ky - 1.0), (kx2 + 2.2, ky - 1.0), (kx2 + 1.2, ky), (kx2 + 2.2, ky + 1.0), (kx2 + 6.0, ky + 1.0)],
                         closed=True, fc=LSR_BLUE, ec="none"))
    ax.text(kx2 + 7.2, ky, "large serine recombinase gene, 5' to 3'", ha="left", va="center", fontsize=PF.TEXT_PT, color=MUTED)
    pd.DataFrame(srca).to_csv(f"{D}/{NAME}_source_data_a.csv", index=False)
elif not SUPP:
    # The real gene map of the six arrangements at tRNA-Glu(TTC) of Sacchari_3 (the panel a of bench/plot_cpr_trna_glu_synteny.py, drawn
    # again here in compact form; the same three source data CSVs, the colour classes and gene labels of bench/cpr_gene_map_common.py).
    # One track per allele on one scale (kb from the 3' end of the site tRNA, element to the right), module shading with its name,
    # LSR genes, LOOT RNA, triangles at the copies of the tRNA 3' end, ribbons between consecutive tracks (nucleotide blocks cut at the
    # element ends; host flank ribbons blue-grey; the protein-only pairs of the links table are not drawn since 2026-12-17).
    # Label rule (5.5 pt, rotated 60 degrees, one slot of GAPMM = 2.45 mm per label (parallel lines 2.1 mm apart for a 5.5 pt font), no label moved): (1) always: the tRNA, LSR genes, LOOT RNA and the
    # conjugation genes (short names); (2) then every other element gene whose name has <= 12 characters and that is not inherited
    # (the supplementary's rule: a gene of a lower track joined to the track above by a >= 95 % nucleotide block is labelled there only),
    # in left-to-right order, if its slot is free; (3) host genes and unnamed genes carry no label. Dropped labels stay in the source data.
    import cpr_gene_map_common as GM
    from matplotlib.patches import Patch
    SRC_A = f"{GL}/cpr_trna_glu_synteny_source_data.csv"
    for f in ("cpr_trna_glu_synteny_source_data.csv", "cpr_trna_glu_synteny_links.csv", "cpr_trna_glu_synteny_att_copies.csv"):
        copy_in(f"{GL}/{f}")
    RA, _merged = GM.load(SRC_A)
    ORDER = list(dict.fromkeys(r["allele"] for r in RA))
    CONJ = {"E001_11": "VirB2/TrbC", "E001_12": "VirB6", "E001_13": "PrgI", "E001_14;E001_15;E001_16": "VirB4 (N)", "E001_17;E001_18": "VirB4",
            "E001_19": "CHAP, TrsG", "E001_20": "T4CP", "E001_21": "CHAP, PrgK", "E001_43": "MOBC"}    # short forms of the exact names of the supplementary
    for r in RA:
        if r["feature"] == "CDS" and r["rep"] in CONJ:
            r["_label"] = CONJ[r["rep"]]
    LK = list(csv.DictReader(open(f"{GL}/cpr_trna_glu_synteny_links.csv")))
    AT = list(csv.DictReader(open(f"{GL}/cpr_trna_glu_synteny_att_copies.csv")))
    for l in LK:
        for k in ("upper_start", "upper_end", "lower_start", "lower_end"):
            l[k] = int(l[k])
        l["identity"] = float(l["identity"])
    MODN = {"Cu-ICE core": "A", "module A": "B", "module B": "C", "15.6 kb element": "D"}; HOSTSEG = "1.2 kb segment"   # names by order of appearance (supplementary)
    SEGBG = {"Cu-ICE core": "#FBE3D0", "module A": "#D6ECF7", "module B": "#DDF0D0", "15.6 kb element": "#F3E0F0"}
    HOSTRIB = "#BFD3E6"
    NTBIN = [(99.0, "#8A8A8A", ">= 99 %"), (90.0, "#B5B5B5", "90-99 %"), (0.0, "#DCDCDC", "< 90 %")]
    C5G, C3G = "#999933", "#117733"
    TT = {}
    for al in ORDER:
        rows = [r for r in RA if r["allele"] == al]; x0 = rows[0]
        TT[al] = dict(rows=rows, es=x0["el_start"], ee=x0["el_end"], anchor=x0["el_end"] + 1, W=x0["window_bp"], segs=x0["segments"])
    XK = lambda al, p_: (TT[al]["anchor"] - p_) / 1000.0
    xmin = min(XK(al, TT[al]["W"]) for al in ORDER); xmax = max(XK(al, 1) for al in ORDER)
    NT = len(ORDER)
    AWMM = 181.0
    BHm, GHm = 2.8, 1.8                              # half height of the module band / of a gene arrow, mm
    MAXC = 17                                         # longest label (characters) that fits the room above a track
    PA = pd.read_csv(f"{F}/curated_cpr/summary/2026-11-06_50c1fe7/struct_annot/protein_annotation.tsv", sep="\t").set_index("id")
    # shorter forms of annotation names (supplementary rules of cpr_gene_map_common.label first, then these); a fold-only gene is named by the
    # description of its best PDB / AlphaFold-SwissProt hit (struct_annot/protein_annotation.tsv) in a short form and marked with an asterisk;
    # BFVD-only fold matches (no description) and weak "unknown; weak hhblits ..." names carry no label
    NICE = [("Copper-translocating P-type ATPase", "Cu P-type ATPase"), ("Copper-translocating P-.", "Cu P-type ATPase"), ("Cytochrome C biogenesis", "Cyt c biogenesis"),
            ("Protein-disulfide isome.", "S-S isomerase"), ("Protein-disulfide isomerase", "S-S isomerase"), ("Redoxin + AhpC-TSA", "Redoxin"), ("FtsK_SpoIIIE + AAA_22", "FtsK + AAA_22"),
            ("Aspartate ammonia-lyase", "Asp ammonia-lyase"), ("integron gene cassette", "integron cassette"), ("Restriction endonuclease", "REase"),
            ("helix-turn-helix regula.", "HTH regulator"), ("PLD phosphodiesterase", "PLD domain"), ("Cd", "Cd ATPase")]
    FOLD_SHORT = {"Q6C6M5": "DNA pol e C-like*", "1hlo": "MAX (bHLH)-like*"}

    def nice_name(r):
        if r["feature"] != "CDS" or r["where"].startswith("host") or r["annotation"].startswith("unknown"):
            return ""
        rep0 = r["rep"].split(";")[0] if r["rep"] else ""
        if r["function_class"] == "fold match only":
            if rep0 not in PA.index or PA.source[rep0] != "foldseek":
                return ""
            return next((v for k, v in FOLD_SHORT.items() if k in r["annotation"]), "")
        lb = GM.label(r)
        if lb == "DNA" and "methyltransferase" in r["annotation"]:       # label() cuts "DNA (cytosine-5-)-methyltransferase" at the bracket
            return "DNA MTase (C5)"
        return dict(NICE).get(lb, lb)

    # ---- names (slanted 45 degrees, 7 pt; shuai 2026-12-09): candidates, short forms, row heights from the names of each row, then placement
    ROT = 45
    C45 = math.sqrt(0.5)
    HT = PF.TEXT_PT * 0.3528 + 0.3                  # height of a text line (mm), descender included
    SPREAD_GAP = 4.0                                 # mm between the anchors of neighbouring slanted names (45 degrees, 7 pt: 2.5 mm / sin 45)
    MAX_SHIFT = 10.0                                 # largest sideways move of a name from its gene, mm (joined to the gene by a leader line)
    RISE = 2.2                                       # baseline of the names above the top of the gene arrows (room for the leaders), mm
    GAPROW = 6.4                                     # from a track to the next row: module names and 5' / 3' marks under the track (5.8 mm) + 0.6
    TITLE_MIN = 10.3                                 # a row's name band is at least as high as its two-line title
    MAXN = 13                                        # longest name drawn (characters)
    MMKB = AWMM / (xmax - xmin + 0.6)
    # short forms of the names that the earlier (DejaVu 5.5 pt) figure drew longer than MAXN characters, or that are drawn here for the first time
    FIGN = {"Copper oxidase": "Cu oxidase", "Cu P-type ATPase": "Cu ATPase", "DNA MTase (C5)": "C5 MTase", "integron cassette": "gene cassette",
            "Aspartate ammonia-lyase": "AspA", "Asp ammonia-lyase": "AspA", "DNA pol e C-like*": "DNA pol e*", "MAX (bHLH)-like*": "MAX bHLH*",
            "HTH cro/C1-type": "HTH cro/C1"}
    # the 68 names (CDS, LOOT RNA, tRNA site) that the committed figure (2026-12-05, paper_final_v2/fig4_cpr_lsr_profile) drew: all are drawn again (asserted below)
    OLD_DRAWN = [('GLU_empty', 6001, 'tRNA (site)'), ('E001', 6085, 'CDS'), ('E001', 7253, 'CDS'), ('E001', 7606, 'CDS'), ('E001', 9550, 'CDS'), ('E001', 11903, 'CDS'), ('E001', 12496, 'CDS'), ('E001', 14958, 'CDS'), ('E001', 16859, 'CDS'), ('E001', 18561, 'CDS'), ('E001', 20895, 'CDS'), ('E001', 21930, 'CDS'), ('E001', 23816, 'CDS'), ('E001', 24441, 'CDS'), ('E001', 25870, 'CDS'), ('E001', 26078, 'CDS'), ('E001', 29829, 'CDS'), ('E001', 31926, 'CDS'), ('E001', 32923, 'CDS'), ('E001', 33249, 'CDS'), ('E001', 35682, 'CDS'), ('E001', 35972, 'CDS'), ('E001', 37576, 'CDS'), ('E001', 38709, 'CDS'), ('E001', 40378, 'tRNA (site)'), ('E020', 7253, 'CDS'), ('E020', 7606, 'CDS'), ('E020', 9550, 'CDS'), ('E020', 11903, 'CDS'), ('E020', 12496, 'CDS'), ('E020', 14958, 'CDS'), ('E020', 37576, 'CDS'), ('E020', 38709, 'CDS'), ('E020', 41571, 'CDS'), ('E020', 45202, 'LOOT RNA'), ('E020', 45978, 'CDS'), ('E020', 47473, 'tRNA (site)'), ('E018', 7253, 'CDS'), ('E018', 7606, 'CDS'), ('E018', 9550, 'CDS'), ('E018', 11903, 'CDS'), ('E018', 12496, 'CDS'), ('E018', 14958, 'CDS'), ('E018', 37576, 'CDS'), ('E018', 38709, 'CDS'), ('E018', 43618, 'CDS'), ('E018', 44649, 'CDS'), ('E018', 45899, 'CDS'), ('E018', 46730, 'CDS'), ('E018', 48252, 'tRNA (site)'), ('E004', 6103, 'CDS'), ('E004', 6820, 'CDS'), ('E004', 7918, 'CDS'), ('E004', 8188, 'CDS'), ('E004', 9352, 'CDS'), ('E004', 10634, 'CDS'), ('E004', 11665, 'CDS'), ('E004', 13376, 'CDS'), ('E004', 14949, 'LOOT RNA'), ('E004', 17067, 'CDS'), ('E004', 17657, 'CDS'), ('E004', 18924, 'CDS'), ('E004', 20086, 'CDS'), ('E004', 27972, 'CDS'), ('E004', 29495, 'tRNA (site)'), ('E004_noB', 14949, 'LOOT RNA'), ('E004_noB', 20086, 'CDS'), ('E004_noB', 21620, 'tRNA (site)')]
    OLD_DRAWN = set(OLD_DRAWN)

    def twidth(txt, bold):                            # text width in mm (drawn once and removed)
        x_ = fig.text(0, 0, txt, fontsize=PF.TEXT_PT, fontweight="bold" if bold else "normal"); e_ = x_.get_window_extent(fig.canvas.get_renderer()); x_.remove()
        return e_.width / fig.dpi / MM

    def inherited(al, r):
        mid = (r["start"] + r["end"]) / 2
        return any(l["lower"] == al and l["kind"] == "nucleotide" and l["identity"] >= 95 and min(l["lower_start"], l["lower_end"]) <= mid <= max(l["lower_start"], l["lower_end"]) for l in LK)

    IDG = pd.read_csv(f"{a.lsr_identity}/trna_glu_lsr_identity_genes.csv").fillna("")       # the eight LSR genes: id = module of the segment holding the start + number in track order
    IDP = pd.read_csv(f"{a.lsr_identity}/trna_glu_lsr_identity_pairs.csv")
    assert len(IDG) == 8 and len(IDP) == 28
    GID = {(r_.allele, int(r_.start)): r_.name for r_ in IDG.itertuples()}
    _lsr_found = set()
    CAND = {al: [] for al in ORDER}                   # name candidates of every track
    ROWST = {}                                        # id(row) -> why a gene carries no name
    for al in ORDER:
        for r in TT[al]["rows"]:
            x0_, x1_ = sorted((XK(al, r["start"] - 0.5), XK(al, r["end"] + 0.5))); mid = (x0_ + x1_) / 2
            tx = col = None; lv = 0; bold = False
            if r["feature"] == "CDS":
                nme, _c = GM.cat(r); lb = nice_name(r)
                if nme == GM.HOST[0]:
                    ROWST[id(r)] = "host gene, no label"
                elif nme == GM.LSR[0]:
                    assert (al, r["start"]) in GID, ("an LSR gene of the map is not in the identity table", al, r["start"])
                    _g = IDG[IDG.name == GID[(al, r["start"])]].iloc[0]
                    assert _g.allele == al and int(_g.end) == r["end"] and _g.locus == r["locus"], (_g.to_dict(), r["locus"], r["end"])
                    _lsr_found.add(GID[(al, r["start"])])
                    tx, col, bold = "LSR " + GID[(al, r["start"])], "#D55E00", True
                elif nme == "conjugation" and lb:
                    tx, col = lb, "black"
                elif nme == GM.HYP[0]:
                    ROWST[id(r)] = "unnamed: class unknown (no hit passed the structure rule)"
                elif not lb:
                    ROWST[id(r)] = "no usable name (annotation: weak or function-free)"
                elif inherited(al, r):
                    ROWST[id(r)] = "inherited: labelled in the track above"
                elif len(FIGN.get(lb, lb)) > MAXN:
                    ROWST[id(r)] = f"name too long ({len(FIGN.get(lb, lb))} characters)"
                else:
                    tx, col, lv = lb, "black", 1
            elif r["feature"] == "LOOT":
                tx, col = "LOOT RNA", "#882255"
            else:
                tx, col, bold = "tRNA-Glu", "black", True
            if tx:
                tx = FIGN.get(tx, tx)
                assert len(tx) <= MAXN, (al, tx)
                w = twidth(tx, bold)
                CAND[al].append(dict(al=al, rid=id(r), x=mid * MMKB, lab=tx, color=col, bold=bold, lv=lv, w=w, ext=C45 * (w + HT + 0.6) + 0.1, aa=r["end"] - r["start"],
                                     req=(al, r["start"], {"CDS": "CDS", "LOOT": "LOOT RNA"}.get(r["feature"], "tRNA (site)")) in OLD_DRAWN, fi=None))
    assert _lsr_found == set(IDG.name), ("the LSR genes of the map and the identity table differ", _lsr_found ^ set(IDG.name))
    # row geometry: a row is as high as the longest name it must carry (rows with short names stay low)
    LEGH = 17.0                                       # the legend (5 rows of 7 pt) stands over the right of the first row
    YT, ROWTOP, EXTR = {}, {}, {}
    ytop = 0.0
    for i, al in enumerate(ORDER):
        EXTR[al] = max([c["ext"] for c in CAND[al] if c["req"]] + [0.0])
        band = max(EXTR[al] + RISE + GHm, TITLE_MIN, (LEGH - GAPROW) if i == 0 else 0.0)
        ROWTOP[al] = ytop; YT[al] = ytop + band; ytop = YT[al] + GAPROW
    AH = ytop
    H = math.ceil((1.0 + TOPM + AH + 10.5) * 600 / 25.4) / (600 / 25.4)        # + tick labels, x label, 1 mm page margin
    fig.set_size_inches(W * MM, H * MM)
    ax = fig.add_axes(box(1, 1 + TOPM, AWMM, AH))
    panel("a", 0, 0.2)                            # the figure has two panels since 2026-12-09: a = the gene maps, b = the LSR identity heatmap
    ax.set_xlim(xmin - 0.3, xmax + 0.3); ax.set_ylim(AH, 0); ax.set_yticks([])
    for sp in ("left", "right", "top"):
        ax.spines[sp].set_visible(False)
    ax.set_xticks([0, 10, 20, 30, 40]); ax.tick_params(axis="x", labelsize=PF.TEXT_PT, length=2)
    ax.set_xlabel("kb from the 3' end of tRNA-Glu(TTC) (element to the right; host flanks 6 kb)", fontsize=PF.TEXT_PT, labelpad=1.5)
    feat, rib = [], []
    RIBP = []                                         # the four corners (mm) of every ribbon
    for l in LK:                                      # ribbons between consecutive tracks
        if l["kind"] != "nucleotide":                 # the protein-only pairs (B + A to C + A: LSR B1 - C1 and the gene beside it) are not drawn (shuai 2026-12-17: panel b gives the LSR identities)
            continue
        u, d = l["upper"], l["lower"]; yu, yd = YT[u] + BHm, YT[d] - BHm
        pts = [(XK(u, l["upper_start"]), yu), (XK(u, l["upper_end"]), yu), (XK(d, l["lower_end"]), yd), (XK(d, l["lower_start"]), yd)]
        RIBP.append([(x_ * MMKB, y_) for x_, y_ in pts])
        if l["kind"] == "nucleotide":
            us, ue, ls, le = l["upper_start"], l["upper_end"], l["lower_start"], l["lower_end"]
            lo2up = lambda q, us=us, ue=ue, ls=ls, le=le: us + (q - ls) * (ue - us) / (le - ls)
            cuts = sorted({us, ue} | {c for c in (TT[u]["es"] - 0.5, TT[u]["ee"] + 0.5) if us < c < ue} | {lo2up(c) for c in (TT[d]["es"] - 0.5, TT[d]["ee"] + 0.5) if us < lo2up(c) < ue})
            for c0, c1 in zip(cuts, cuts[1:]):
                d0, d1 = (ls + (c - us) * (le - ls) / (ue - us) for c in (c0, c1)); mu, md = (c0 + c1) / 2, (d0 + d1) / 2
                host = not (TT[u]["es"] <= mu <= TT[u]["ee"]) and not (TT[d]["es"] <= md <= TT[d]["ee"])
                col = HOSTRIB if host else next(c for t, c, _ in NTBIN if l["identity"] >= t)
                ax.add_patch(Polygon([(XK(u, c0), yu), (XK(u, c1), yu), (XK(d, d1), yd), (XK(d, d0), yd)], closed=True, fc=col, ec="white", lw=0.5, alpha=0.6 if host else 0.45, zorder=0.5))
                rib.append(dict(upper=u, lower=d, kind="nucleotide", piece="host flank" if host else "insertion", identity_percent=l["identity"],
                                upper_start_bp=round(c0 + 0.5), upper_end_bp=round(c1 - 0.5), lower_start_bp=round(min(d0, d1) + 0.5), lower_end_bp=round(max(d0, d1) - 0.5),
                                upper_x0_kb=round(XK(u, c0), 4), upper_x1_kb=round(XK(u, c1), 4), lower_x0_kb=round(XK(d, d0), 4), lower_x1_kb=round(XK(d, d1), 4)))

    nlab = collections.Counter(); ndrop = collections.Counter()
    RND = fig.canvas.get_renderer(); INV = ax.transData.inverted()
    TXTB = []                                         # boxes (kb, mm) of the other texts of the map: arrangement titles, module names, 5' / 3' marks

    def box_of(tx):                                   # data-space rectangle (kb, mm) of a text artist
        e = tx.get_window_extent(RND); (xa_, ya_), (xb_, yb_) = INV.transform([(e.x0, e.y0), (e.x1, e.y1)])
        return (min(xa_, xb_), max(xa_, xb_), min(ya_, yb_), max(ya_, yb_))

    def polyhit(p, q):                                # separating axis test of two convex polygons (or a segment, two points), mm
        for poly_ in (p, q):
            for k in range(len(poly_)):
                ex, ey = poly_[(k + 1) % len(poly_)][0] - poly_[k][0], poly_[(k + 1) % len(poly_)][1] - poly_[k][1]
                pp = [px * -ey + py * ex for px, py in p]; qq = [px * -ey + py * ex for px, py in q]
                if max(pp) < min(qq) or max(qq) < min(pp):
                    return False
        return True

    def rect_poly(b):                                 # a (kb, mm) box as a polygon in mm
        return [(b[0] * MMKB, b[2]), (b[1] * MMKB, b[2]), (b[1] * MMKB, b[3]), (b[0] * MMKB, b[3])]

    def tpoly(c, pos, yb):                            # the rotated text box (mm), 0.3 mm padding
        ox, oy = pos - 0.3 * C45, yb + 0.3 * C45
        wl, hh = c["w"] + 0.6, HT
        return [(ox, oy), (ox + wl * C45, oy - wl * C45), (ox + wl * C45 - hh * C45, oy - wl * C45 - hh * C45), (ox - hh * C45, oy - hh * C45)]
    XLO, XHI = (xmin - 0.3) * MMKB + 0.2, (xmax + 0.3) * MMKB - 0.2

    def feasible(al, c, pos):
        yb = YT[al] - GHm - RISE; pl = tpoly(c, pos, yb)
        return not (min(q[0] for q in pl) < XLO or max(q[0] for q in pl) > XHI or min(q[1] for q in pl) < ROWTOP[al] + 0.2)

    def solve(al, cs):
        """anchors of the names cs (sorted by gene x): >= SPREAD_GAP apart, order kept, within MAX_SHIFT of the gene;
        the smallest sum of squared moves (dynamic programme over a 0.25 mm grid); None when no placement exists"""
        K = int(MAX_SHIFT / 0.25)
        feas = [[c["x"] + k * 0.25 for k in range(-K, K + 1) if feasible(al, c, c["x"] + k * 0.25)] for c in cs]
        if not cs:
            return []
        if any(not f for f in feas):
            return None
        best = [{p_: ((p_ - cs[0]["x"]) ** 2, None) for p_ in feas[0]}]
        for i_ in range(1, len(cs)):
            prev = best[-1]; keys = sorted(prev); cur = {}
            for p_ in feas[i_]:
                ok_ = [q_ for q_ in keys if q_ <= p_ - SPREAD_GAP + 1e-9]
                if ok_:
                    q_ = min(ok_, key=lambda q: prev[q][0]); cur[p_] = (prev[q_][0] + (p_ - cs[i_]["x"]) ** 2, q_)
            if not cur:
                return None
            best.append(cur)
        p_ = min(best[-1], key=lambda q: best[-1][q][0]); out = [p_]
        for i_ in range(len(cs) - 1, 0, -1):
            p_ = best[i_][p_][1]; out.append(p_)
        return out[::-1]
    PLACED = {}
    for al in ORDER:                                  # the names of the committed figure first (all must fit), then the others where they fit without a taller band
        cs = sorted([c for c in CAND[al] if c["req"]], key=lambda c: c["x"])
        pos = solve(al, cs)
        assert pos is not None, (al, "the names of the committed figure do not all fit", [c["lab"] for c in cs])
        for c in sorted([c for c in CAND[al] if not c["req"] and c["ext"] <= EXTR[al] + 1e-6], key=lambda c: (c["lv"], -c["aa"])):
            trial = sorted(cs + [c], key=lambda c: c["x"]); tp = solve(al, trial)
            if tp is not None:
                cs, pos = trial, tp
        for c, p_ in zip(cs, pos):
            c["pos"] = p_
        PLACED[al] = cs
    CBY = {c["rid"]: c for al in ORDER for c in CAND[al]}
    ROWSEP = []                                       # the dotted separators between the tracks (shortened below where they would run through panel b)
    for i, al in enumerate(ORDER):
        t = TT[al]; y = YT[al]
        if i:
            ROWSEP.append(ax.axhline(YT[ORDER[i - 1]] + GAPROW - 0.3, color="#BBBBBB", lw=0.3, ls=(0, (2, 3)), zorder=0.2))
        a0, a1 = sorted((XK(al, 1), XK(al, t["W"]))); ax.plot([a0, a1], [y, y], color="black", lw=0.5, zorder=1)
        us_ = []
        for sg in t["segs"].split(";"):
            nme, se = sg.rsplit(":", 1)
            if nme == HOSTSEG:
                continue
            b0, b1 = (int(v) for v in se.split("-"))
            s0, s1 = sorted((XK(al, b0 - 0.5), XK(al, b1 + 0.5)))
            ax.add_patch(Rectangle((s0, y - BHm), s1 - s0, 2 * BHm, fc=SEGBG.get(nme, "#FFF1C9"), ec="none", zorder=0.8))
            TXTB.append(box_of(ax.text((s0 + s1) / 2, y + BHm + 0.5, f"module {MODN[nme]}", ha="center", va="top", fontsize=PF.TEXT_PT, color="#555555", zorder=6)))
            feat.append(dict(track=i + 1, allele=al, feature="module shading", start_bp=b0, end_bp=b1, drawn_start_kb=round(s0, 4), drawn_end_kb=round(s1, 4),
                             strand="", category="module", label=f"module {MODN[nme]}", label_drawn=1, module=f"module {MODN[nme]}"))
            us_.append((nme, b0, b1))
        us_ = us_[::-1]                                # from the tRNA outwards
        ttl = " + ".join(MODN[n_] for n_, _, _ in us_) + f" ({sum(b - a_ + 1 for _, a_, b in us_) / 1000:.1f} kb)" if us_ else "empty site"
        tl1, _, tl2 = ttl.partition(" (")                # two lines: the arrangement (bold), then its length (grey)
        if tl2:
            ax.text(xmin - 0.2, y - 8.7, tl1, ha="left", va="center", fontsize=PF.TEXT_PT, fontweight="bold", color=INK)
            ax.text(xmin - 0.2, y - 5.3, tl2.rstrip(")"), ha="left", va="center", fontsize=PF.TEXT_PT, color=MUTED)
        else:
            ax.text(xmin - 0.2, y - 6.5, tl1, ha="left", va="center", fontsize=PF.TEXT_PT, fontweight="bold", color=INK)
        for xx in (XK(al, t["es"] - 0.5), XK(al, t["ee"] + 0.5)):
            ax.plot([xx, xx], [y - BHm, y + BHm], color="#D55E00", lw=0.6, zorder=2)
        for r in t["rows"]:
            x0, x1 = sorted((XK(al, r["start"] - 0.5), XK(al, r["end"] + 0.5))); fwd = r["strand"] == "-"; mid = (x0 + x1) / 2
            modname = next((f"module {MODN[n_]}" for n_, b0, b1 in us_ if b0 <= r["start"] and r["end"] <= b1), "")
            if r["feature"] == "CDS":
                nme, c = GM.cat(r); hl = min(0.22, x1 - x0)
                pts = [(x0, y - GHm), (x1 - hl, y - GHm), (x1, y), (x1 - hl, y + GHm), (x0, y + GHm)] if fwd else [(x1, y - GHm), (x0 + hl, y - GHm), (x0, y), (x0 + hl, y + GHm), (x1, y + GHm)]
                ax.add_patch(Polygon(pts, closed=True, fc=c, ec="black", lw=0.35, zorder=3))
                full = GM.label(r)
                fi = len(feat)
                feat.append(dict(track=i + 1, allele=al, feature="CDS", start_bp=r["start"], end_bp=r["end"], drawn_start_kb=round(x0, 4), drawn_end_kb=round(x1, 4),
                                 strand=r["strand"], category=nme, label=full, label_drawn=0, module=modname, locus=r["locus"], rep=r["rep"], annotation=r["annotation"],
                                 function_class=r["function_class"], label_status="host gene, no label" if nme == GM.HOST[0] else ""))
                feat[fi]["label_status"] = ROWST.get(id(r), "")
                if id(r) in CBY:
                    CBY[id(r)]["fi"] = fi
            elif r["feature"] == "LOOT":
                ax.add_patch(Rectangle((x0, y - 2.3), x1 - x0, 4.6, fc="#882255", ec="black", lw=0.4, zorder=4))
                feat.append(dict(track=i + 1, allele=al, feature="LOOT RNA", start_bp=r["start"], end_bp=r["end"], drawn_start_kb=round(x0, 4), drawn_end_kb=round(x1, 4),
                                 strand=r["strand"], category="LOOT RNA", label="LOOT RNA", label_drawn=0, module=modname)); CBY[id(r)]["fi"] = len(feat) - 1
            else:
                ax.add_patch(Rectangle((min(x0, mid - 0.04), y - 2.3), max(x1 - x0, 0.08), 4.6, fc="black", ec="none", zorder=5))
                TXTB.append(box_of(ax.text(x0 - 0.1, y + BHm + 0.4, "5'", ha="right", va="top", fontsize=PF.TEXT_PT, color=C5G, fontweight="bold", zorder=9)))
                TXTB.append(box_of(ax.text(x1 + 0.1, y + BHm + 0.4, "3'", ha="left", va="top", fontsize=PF.TEXT_PT, color=C3G, fontweight="bold", zorder=9)))
                feat.append(dict(track=i + 1, allele=al, feature="tRNA (site)", start_bp=r["start"], end_bp=r["end"], drawn_start_kb=round(x0, 4), drawn_end_kb=round(x1, 4),
                                 strand=r["strand"], category="tRNA", label=r["annotation"], label_drawn=0, module=modname)); CBY[id(r)]["fi"] = len(feat) - 1
        for r in AT:                                   # copies of the tRNA 3' end at the unit ends
            if r["allele"] != al or r["unit"].startswith("tRNA"):
                continue
            xc = XK(al, int(r["copy_end"]) - 0.5)
            ax.plot([xc], [y + BHm + 1.3], marker="^", ms=3.2, mfc=C3G, mec="black", mew=0.25, zorder=9, clip_on=False)
            ax.plot([xc, xc], [y - BHm, y + BHm], color=C3G, lw=0.6, zorder=4.5)
            feat.append(dict(track=i + 1, allele=al, feature="tRNA 3' end copy", start_bp=int(r["copy_end"]) - 9, end_bp=int(r["copy_end"]), drawn_start_kb=round(xc, 4), drawn_end_kb=round(xc, 4),
                             strand="", category="tRNA 3' end copy", label=f"identical last 10 nt: {r['identical_last10']}/10 (not drawn)", label_drawn=0, module=r["unit"]))
        yb = y - GHm - RISE                            # baseline of the slanted names; a leader line joins every name to its gene
        for c in PLACED[al]:
            fi = c["fi"]; xg, xt = c["x"] / MMKB, c["pos"] / MMKB; mv = c["pos"] - c["x"]
            ax.plot([xg, xt], [y - GHm - 0.15, yb], color="#888888", lw=0.3, zorder=7, solid_capstyle="butt")
            ax.text(xt, yb, c["lab"], rotation=ROT, ha="left", va="bottom", rotation_mode="anchor", fontsize=PF.TEXT_PT, color=c["color"],
                    fontweight="bold" if c["bold"] else "normal", zorder=8)
            feat[fi].update(label_drawn=1, label_figure=c["lab"], name_x_mm=round(c["pos"], 3), label_status="drawn" if abs(mv) < 0.05 else f"drawn (moved {mv:+.1f} mm, leader line)")
            nlab[al] += 1
        for c in CAND[al]:
            if "pos" not in c:
                feat[c["fi"]].update(label_figure="", label_status="dropped: no free position within 10 mm" if c["ext"] <= EXTR[al] + 1e-6 else "dropped: the name would make the name band taller")
                ndrop[al] += 1
    hdl = [Patch(fc=GM.LSR[1], ec="black", lw=0.35, label="large serine recombinase")] + \
          [Patch(fc=c, ec="black", lw=0.35, label=n_) for n_, c in [("other recombinase / IS", "#E69F00"), ("conjugation", "#0072B2"), ("replication / repair", "#009E73"),
                                                                      ("defense / R-M", "#CC79A7"), ("metal / stress cargo", "#56B4E9"), ("regulation", "#F0E442")]] + \
          [Patch(fc=GM.OTHER[1], ec="black", lw=0.35, label="other named protein"), Patch(fc=GM.HYP[1], ec="black", lw=0.35, label="unknown"), Patch(fc=GM.HOST[1], ec="black", lw=0.35, label="host gene"),
           Patch(fc="black", label="tRNA-Glu(TTC), the site"), Patch(fc="#882255", ec="black", lw=0.4, label="LOOT RNA"),
           Line2D([], [], marker="^", ls="none", ms=3.5, mfc=C3G, mec="black", mew=0.25, label="tRNA 3' end copy"),
           Patch(fc=HOSTRIB, ec="none", alpha=0.6, label="host flank block (100 %)")] + \
          [Patch(fc=c, ec="none", alpha=0.45, label=f"insertion block {txt}") for _, c, txt in NTBIN[:2]]
    if any(f_["label_drawn"] and str(f_.get("label_figure", "")).endswith("*") for f_ in feat):     # footnote only when a starred name is drawn
        hdl.append(Line2D([], [], marker="$*$", ls="none", ms=4, mfc="black", mec="black", mew=0.1, label="name from a structure match"))
    ax.legend(handles=hdl, fontsize=PF.TEXT_PT, loc="upper left", bbox_to_anchor=(7.6, 1.0), bbox_transform=ax.transData, frameon=False, ncol=4, handlelength=1.3,
              handletextpad=0.5, columnspacing=1.0, labelspacing=0.3, borderaxespad=0.0, borderpad=0.0)
    # ---- panel b (shuai 2026-12-09): pairwise protein identity of the eight LSR genes (tables of bench/plot_trna_glu_lsr_identity.py, read only).
    # Form after shuai's sketch of the same day ("heatmap 参考这个"): the UPPER triangle holds the numbers, the ids stand above the columns and left of the
    # rows, the diagonal cells are dark blue squares, and only high values carry a colour (white up to 35 %, light peach around 47 %, salmon at 98 to 100 %),
    # so the copies of one module stand out. The free lower-left triangle holds the colour bar (the sketch fills it grey).
    from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
    for f_ in ("trna_glu_lsr_identity_pairs.csv", "trna_glu_lsr_identity_genes.csv"):
        copy_in(f"{a.lsr_identity}/{f_}")
    HC, HCY, HG = 4.4, 4.15, 0.5                      # cell pitch in x and in y, white gap, mm (the largest cells whose column ids stay clear of the host-flank ribbon above)
    LABW, LABH = 5.0, 3.2                             # room of the row ids (left) and of the column ids (top), mm
    DIAG = "#2B5D80"                                  # the diagonal squares
    ids = list(IDG.name); n8 = len(ids)
    X1h = (xmax + 0.3) * MMKB - 1.0; X0h = X1h - n8 * HC
    Y1h = AH - 1.0; Y0h = Y1h - n8 * HCY
    pv = {(r_.gene_1, r_.gene_2): float(r_.protein_identity_percent) for r_ in IDP.itertuples()}
    pv.update({(b_, a_): v_ for (a_, b_), v_ in list(pv.items())})
    cmap = LinearSegmentedColormap.from_list("identity", [(0.0, "#FFFFFF"), (0.35, "#FFFFFF"), (0.50, "#F9DDD0"), (1.0, "#EF8F8F")])
    hsrc = []

    def mmrect(x0, y0, w, h, **kw):                   # a rectangle given in mm of the axes
        r_ = Rectangle((x0 / MMKB, y0), w / MMKB, h, **kw); ax.add_patch(r_)
    for i_, gi in enumerate(ids):
        TXTB.append(box_of(ax.text((X0h - 1.0) / MMKB, Y0h + i_ * HCY + HCY / 2, gi, ha="right", va="center_baseline", fontsize=PF.TEXT_PT, color=INK, zorder=4)))       # row id
        TXTB.append(box_of(ax.text((X0h + i_ * HC + HC / 2) / MMKB, Y0h - 0.8, gi, ha="center", va="bottom", fontsize=PF.TEXT_PT, color=INK, zorder=4)))                 # column id
        for j_ in range(i_, n8):
            x_, y_ = X0h + j_ * HC, Y0h + i_ * HCY; gj = ids[j_]
            if i_ == j_:
                mmrect(x_ + HG / 2, y_ + HG / 2, HC - HG, HCY - HG, fc=DIAG, ec="none", lw=0, zorder=3)
                g_ = IDG[IDG.name == gi].iloc[0]
                hsrc.append(dict(record="gene", gene_1=gi, gene_2="", protein_identity_percent="", value_drawn="", fill="", cell_x_mm=round(x_, 3), cell_y_mm=round(y_, 3), cell_mm=HC, cell_height_mm=HCY,
                                 module=g_.module, arrangement=g_.arrangement, track=g_.track, allele=g_.allele, locus=g_.locus, start=int(g_.start), end=int(g_.end)))
                continue
            v_ = pv[(gi, gj)]; fc = cmap(v_ / 100.0)
            mmrect(x_ + HG / 2, y_ + HG / 2, HC - HG, HCY - HG, fc=fc, ec="none", lw=0, zorder=3)
            ax.text((x_ + HC / 2) / MMKB, y_ + HCY / 2, f"{v_:.0f}", ha="center", va="center_baseline", fontsize=PF.TEXT_PT, color=INK, zorder=4)
            hsrc.append(dict(record="pair", gene_1=gi, gene_2=gj, protein_identity_percent=v_, value_drawn=f"{v_:.0f}", fill=matplotlib.colors.to_hex(fc), cell_x_mm=round(x_, 3), cell_y_mm=round(y_, 3), cell_mm=HC, cell_height_mm=HCY))
    # colour bar (0 to 100 %) in the free lower-left triangle: title in the row above the last, bar and ticks in the last row
    CBW, CBH = 18.0, 1.8; cbx0 = X0h + 1.0; cbx1 = cbx0 + CBW; cby0 = Y0h + (n8 - 1) * HCY - 0.9
    grad = np.linspace(0, 100, 101)[None, :]
    ax.pcolormesh(np.linspace(cbx0, cbx1, 102) / MMKB, [cby0, cby0 + CBH], grad, cmap=cmap, vmin=0, vmax=100, zorder=3, rasterized=False)
    ax.add_patch(Rectangle((cbx0 / MMKB, cby0), CBW / MMKB, CBH, fc="none", ec=INK, lw=0.3, zorder=4))
    for v_ in (0, 50, 100):
        xt_ = cbx0 + CBW * v_ / 100.0
        ax.plot([xt_ / MMKB] * 2, [cby0 + CBH, cby0 + CBH + 0.5], color=INK, lw=0.4, zorder=4)
        TXTB.append(box_of(ax.text(xt_ / MMKB, cby0 + CBH + 0.7, str(v_), ha="center", va="top", fontsize=PF.TEXT_PT, color=INK, zorder=4)))
    TXTB.append(box_of(ax.text(cbx0 / MMKB, cby0 - 0.9, "protein identity (%)", ha="left", va="bottom", fontsize=PF.TEXT_PT, color=INK, zorder=4)))
    for ln_ in ROWSEP:                                 # a separator at the height of the heatmap stops left of it (ids and panel letter included)
        if Y0h - LABH - 1.0 <= ln_.get_ydata()[0] <= Y1h + 1.0:
            x0_, x1_ = ax.get_xlim()
            ln_.set_xdata([0.0, ((X0h - LABW - 6.0) / MMKB - x0_) / (x1_ - x0_)])
    # the letter, in the coordinates of the heatmap itself (mm of the axes; panel() takes page mm, which are not the mm of this axes): left of the first
    # row id (the corner above it is where the host-flank ribbon comes closest)
    BLET = (X0h - LABW - 3.6, Y0h + 0.5, X0h - LABW - 0.6, Y0h + HCY - 0.5)
    ax.text(BLET[2] / MMKB, Y0h + HCY / 2, "b", ha="right", va="center_baseline", fontsize=PF.LETTER_PT, fontweight="bold", color=INK, zorder=5)
    hsrc.append(dict(record="colour bar", gene_1="", gene_2="", protein_identity_percent="", value_drawn="0, 50, 100", fill="white to 35 %, #F9DDD0 at 50 %, #EF8F8F at 100 %", cell_x_mm=round(cbx0, 3), cell_y_mm=round(cby0, 3), cell_mm=CBW))
    pd.DataFrame(hsrc).to_csv(f"{D}/fig4_lsr_identity_source_data.csv", index=False)
    # the area the panel takes = two rectangles (the row of column ids; the matrix with the row ids): the corner above the row ids is free
    HEATR = [(X0h - LABW - 0.4, Y0h - 0.2), (X1h + 0.6, Y0h - 0.2), (X1h + 0.6, Y1h + 0.6), (X0h - LABW - 0.4, Y1h + 0.6)]
    HEATT = [(X0h - 0.4, Y0h - LABH - 0.4), (X1h + 0.6, Y0h - LABH - 0.4), (X1h + 0.6, Y0h), (X0h - 0.4, Y0h)]
    LETR = [(BLET[0] - 0.4, BLET[1] - 0.4), (BLET[2] + 0.4, BLET[1] - 0.4), (BLET[2] + 0.4, BLET[3] + 0.4), (BLET[0] - 0.4, BLET[3] + 0.4)]
    for nm_, pl_ in (("heatmap", HEATR), ("heatmap column ids", HEATT), ("letter b", LETR)):
        for rp in RIBP:
            assert not polyhit(pl_, rp), (nm_, "touches a ribbon", rp)
        for al in ORDER:
            t_ = TT[al]; a0_, a1_ = sorted((XK(al, 1), XK(al, t_["W"])))
            assert not polyhit(pl_, [(a0_ * MMKB, YT[al] - GHm), (a1_ * MMKB, YT[al] - GHm), (a1_ * MMKB, YT[al] + 6.0), (a0_ * MMKB, YT[al] + 6.0)]), (nm_, "touches the track of", al)
            for c in PLACED[al]:
                assert not polyhit(pl_, tpoly(c, c["pos"], YT[al] - GHm - RISE)), (nm_, "touches the name", c["lab"])
        for b_ in TXTB:
            if not (b_[2] >= Y0h - LABH - 0.5 and b_[3] <= Y1h + 0.01 and b_[0] >= (X0h - LABW - 0.5) / MMKB):   # the heatmap's own texts (ids, bar); a text box is (kb, kb, mm, mm)
                assert not polyhit(pl_, rect_poly(b_)), (nm_, "touches a text", b_)
    assert Y1h + 0.6 <= AH, "the heatmap runs over the axis"
    print(f"b: heatmap x {1 + X0h:.1f}-{1 + X1h:.1f} mm, y {1 + TOPM + Y0h:.1f}-{1 + TOPM + Y1h:.1f} mm of the page, cell {HC} mm; page {W:.0f} x {H:.1f} mm")
    # ---- checks: every name of the committed figure is drawn; no name touches another name, a leader line or another text of the map
    drawn_now = {(f_["allele"], f_["start_bp"], f_["feature"]) for f_ in feat if f_.get("label_drawn") == 1 and f_["feature"] in ("CDS", "LOOT RNA", "tRNA (site)")}
    assert OLD_DRAWN <= drawn_now, sorted(OLD_DRAWN - drawn_now)
    assert all(len(str(f_["label_figure"])) <= MAXN for f_ in feat if f_.get("label_drawn") == 1 and f_["feature"] in ("CDS", "LOOT RNA", "tRNA (site)"))
    fig.canvas.draw()
    _lg = ax.get_legend().get_window_extent(RND); (_x0, _y0), (_x1, _y1) = INV.transform([(_lg.x0, _lg.y0), (_lg.x1, _lg.y1)])
    assert max(_y0, _y1) <= YT[ORDER[0]] + GAPROW - 0.3, ("the legend runs into the second row", max(_y0, _y1), YT[ORDER[0]] + GAPROW)
    TXTB.append((min(_x0, _x1), max(_x0, _x1), min(_y0, _y1), max(_y0, _y1)))
    _bad = []
    for al in ORDER:
        yb = YT[al] - GHm - RISE
        pl = {id(c): tpoly(c, c["pos"], yb) for c in PLACED[al]}
        for c in PLACED[al]:
            ld = [(c["x"], YT[al] - GHm - 0.15), (c["pos"], yb)]
            for d_ in PLACED[al]:
                if d_ is not c and (polyhit(pl[id(c)], pl[id(d_)]) and id(c) < id(d_) or polyhit(pl[id(d_)], ld)):
                    _bad.append((al, c["lab"], d_["lab"]))
            for b_ in TXTB:
                if polyhit(pl[id(c)], rect_poly(b_)):
                    _bad.append((al, c["lab"], "text box", tuple(round(v, 2) for v in b_)))
            assert abs(c["pos"] - c["x"]) <= MAX_SHIFT + 1e-6
    assert not _bad, _bad
    pd.DataFrame(feat).to_csv(f"{D}/{NAME}_source_data_a.csv", index=False)
    pd.DataFrame(rib).to_csv(f"{D}/{NAME}_source_data_a_ribbons.csv", index=False)
    print("a: gene map, labels drawn per track:", dict(nlab), "dropped:", dict(ndrop))

# ====================================================================================================== b
# T4SS genes of the CPR LSR elements as a presence matrix, drawn with R (shuai 2026-11-20: "用R画这个热图，放在fig 4b"): rows = the eight
# conjugation genes, columns = the LSR elements with a T4SS gene grouped by CPR class, bars for the class and the system
# (self-sufficient / machine-less). bench/cpr_t4ss_matrix_genes.py writes the table, bench/plot_fig_cpr_t4ss_matrix.R the panel
# (<fig dir>/t4ss_matrix/t4ss_matrix.pdf = vector, .png = 1200 dpi). The PNG of this figure holds the panel's PNG at its own size, the
# PDF the panel's PDF page as vector graphics (merged with pypdf after the save; shuai 2026-11-20: "装PDF合并包，4b改成矢量拼接").
if SUPP and not SUPP2:
    # supp, panel a: the tRNA isotypes of the CPR LSR elements per tRNA gene (the bars of bench/plot_fig3_cpr.py --layout merged, panel b, which left
    # Figure 3 on 2026-12-05; same tables of bench/fig3_cpr_data.py, same rule: isotypes with >= 3 elements by rate, the rest pooled in one grey bar)
    for f in ("fig3_panel_b_trna_norm.csv", "fig3_panel_b_trna_norm_tests.tsv"):
        copy_in(f"{FG3}/{f}")
    iso = pd.read_csv(f"{FG3}/fig3_panel_b_trna_norm.csv")
    big, small = iso[iso.elements >= 3].sort_values("elements_per_tRNA_gene", ascending=False), iso[iso.elements < 3]
    inames = [f"tRNA-{r.isotype} ({r.elements})" for r in big.itertuples()] + [f"{len(small)} other isotypes ({int(small.elements.sum())})"]
    ivals = list(big.elements_per_tRNA_gene) + [small.elements.sum() / small.mean_tRNA_genes_per_genome.sum()]
    assert len(inames) <= 16, "more isotype bars than the first row was sized for"
    panel("a", 1, R2)
    ISO_W = (W - 1.0 - plt.imread(_pb).shape[1] / 1200 * 25.4) - 3.0 - ISO_X - 7.0   # the bars end 3 mm before the R panel, 7 mm of room for the value labels
    ix = fig.add_axes(box(ISO_X, R2 + 3.0, ISO_W, ISO_PITCH * len(inames)))
    iy = np.arange(len(inames))
    ix.barh(iy, ivals, height=0.66, color=[TRNA_C] * len(big) + ["#BDBDBD"], edgecolor=INK, linewidth=0.3, zorder=2)
    for yi, v in zip(iy, ivals):
        ix.text(v + max(ivals) * 0.03, yi, f"{v:.1f}", va="center", ha="left", fontsize=PF.TEXT_PT, color=INK)
    ylabs = [n_.replace("7 other isotypes", "7 other\nisotypes") if n_.startswith(f"{len(small)} other") else n_ for n_ in inames]   # the pooled bar's name on two lines (7 pt)
    ix.set_yticks(iy); ix.set_yticklabels(ylabs, linespacing=0.85); ix.set_ylim(len(inames) - 0.4, -0.6); ix.tick_params(axis="y", length=0)
    ix.set_xlim(0, max(ivals) * 1.2); ix.tick_params(axis="x", pad=1.5)
    ix.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5, integer=True))
    ix.set_xlabel("CPR LSR elements\nper tRNA gene", linespacing=0.95)
    pd.DataFrame(dict(bar=inames, isotype=list(big.isotype) + ["other (pooled)"], elements=list(big.elements) + [int(small.elements.sum())],
                      mean_tRNA_genes_per_genome=list(big.mean_tRNA_genes_per_genome) + [small.mean_tRNA_genes_per_genome.sum()],
                      elements_per_tRNA_gene=ivals, pooled_isotypes=[""] * len(big) + [";".join(small.isotype)])).to_csv(f"{D}/{NAME}_source_data_a.csv", index=False)
    print("a (supp): isotype bars:", "; ".join(f"{n} {v:.1f}" for n, v in zip(inames, ivals)))
srcbar = []
PB = f"{D}/t4ss_matrix"
bim = None
if ONLY_A:
    pass
elif os.path.exists(f"{PB}/t4ss_matrix.png"):
    copy_in(a.carry_elements)
    for f in ("t4ss_matrix_genes.csv", "t4ss_matrix_source_data.csv"):
        copy_in(f"{PB}/{f}")
    srcm = pd.read_csv(f"{PB}/t4ss_matrix_source_data.csv")
    TAXC = ["tax_class", "tax_order", "tax_family", "tax_genus", "tax_species"]
    tax = pd.read_csv(f"{a.release}/genomes.tsv", sep="\t", dtype=str, usecols=["genome_id"] + TAXC).set_index("genome_id")
    tax.loc[sorted(set(srcm.genome_id))].to_csv(f"{SD}/genomes_taxonomy_of_panel_b.tsv", sep="\t")     # the rows of genomes.tsv behind the classes
    assert (srcm.tax_class.to_numpy() == tax.loc[srcm.genome_id, "tax_class"].to_numpy()).all(), "the panel was drawn with another release"
    # since 2026-12-18 panel b names its genomes by ggKbase group (bench/cpr_names.py), not by GTDB class; the GTDB columns stay as the genome's
    # taxonomy and the group columns are added (the real group, also when drawn as "other CPR")
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import cpr_names
    tg = tax.loc[sorted(set(srcm.genome_id))].copy()
    tg.insert(0, "ggkbase_broad_group", [cpr_names.group(g) for g in tg.index])
    tg.insert(1, "ggkbase_subgroup", [cpr_names.subgroup(g) for g in tg.index])
    tg.insert(2, "lineage_drawn", [cpr_names.shown(g) for g in tg.index])
    tg.to_csv(f"{SD}/genomes_taxonomy_of_panel_b.tsv", sep="\t")
    img = plt.imread(f"{PB}/t4ss_matrix.png")
    PBW, PBH = img.shape[1] / 1200 * 25.4, img.shape[0] / 1200 * 25.4          # mm (the PNG is 1200 dpi)
    assert PBW <= LWE + BTOL, PBW
    BSH = 0.0 if SCHEM or SUPP else 3.0          # genes layout: panel b centred in the row (c is a few mm taller)
    PBX, PBY = 1.0, R2 + 2.0 + BSH               # the panel's left and top on the page, mm
    if SUPP:
        PBX = W - 1.0 - PBW                      # supp: the R panel at the right of the first row
    if SUPP2:
        PBX, PBY = 1.0, M_ROW + 2.0              # supp2: the R panel in the second row, at the left margin (its wide form, plot_fig_cpr_t4ss_matrix.R --wide=181)
        assert LW + BTOL < PBW <= W - 2.0, f"--panels supp2 places the wide form of the R panel (bench/plot_fig_cpr_t4ss_matrix.R <fig dir> --wide=181); this one is {PBW:.1f} mm wide"
    panel("b", PBX, M_ROW if SUPP2 else R2)
    mx = fig.add_axes(box(PBX, PBY, PBW, PBH)); mx.axis("off")
    bim = mx.imshow(img, aspect="auto", interpolation="lanczos")
    srcm.to_csv(f"{D}/{NAME}_source_data_b.csv", index=False)
else:
    panel("b", 1, R2)
    print(f"WARNING: {PB}/t4ss_matrix.png not found (bench/cpr_t4ss_matrix_genes.py, bench/plot_fig_cpr_t4ss_matrix.R); panel b not drawn")

# ====================================================================================================== d (the shared pair)
if DPAN:                                   # --panels abc: panel d (and its tables SUP) is neither read nor drawn
    for f in ("tracks.tsv", "genes.tsv", "trna.tsv", "similarity_links.tsv", "element_identity.tsv"):
        copy_in(f"{SUP}/{f}")
    TR = pd.read_csv(f"{SUP}/tracks.tsv", sep="\t").fillna("")
    GE = pd.read_csv(f"{SUP}/genes.tsv", sep="\t").fillna("")
    TN = pd.read_csv(f"{SUP}/trna.tsv", sep="\t")
    EI = pd.read_csv(f"{SUP}/element_identity.tsv", sep="\t")
    CX0, CW = 1.0, 181.0
    FSX = f"{F}/shared_element_foldseek/2026-11-19/shared_element_foldseek.tsv"     # bench/shared_element_foldseek.py: foldseek (ProstT5) names of unnamed genes
    FSD = {}
    if os.path.exists(FSX):
        copy_in(FSX)
        for r_ in pd.read_csv(FSX, sep="\t").fillna("").itertuples():
            FSD[(r_.genome_id, int(r_.start), int(r_.end))] = r_
    panel("d", 1, R3)
    cx = fig.add_axes(box(CX0, R3 + 1, CW, R3H)); cx.set_xlim(0, CW); cx.set_ylim(R3H, 0); cx.axis("off")
    XT, XR = 29.0, CW - 1.0
    GH = 1.3
    # gene colours = the classes of panel a and of the other CPR gene maps (bench/cpr_gene_map_common.py; shuai 2026-11-24: "panel d colors should
    # match other figures, LSR should be orange"): genes.tsv class -> panel-a class; a class-less element gene takes the Pfam fallback of the
    # common module, else "other named protein" when it has a Pfam or structure name, else unknown (white); host genes grey
    import cpr_gene_map_common as GMC  # noqa: E402
    GCLS = {"LSR": GMC.LSR, "relaxase": ("conjugation", GMC.CCOL["conjugation"]), "MTase": ("defense / restriction-modification", GMC.CCOL["defense / restriction-modification"]),
            "REase": ("defense / restriction-modification", GMC.CCOL["defense / restriction-modification"]),
            "defence": ("defense / restriction-modification", GMC.CCOL["defense / restriction-modification"]), "HTH": ("regulation", GMC.CCOL["regulation"])}
    LSR_ORANGE = GMC.LSR[1]


    def gene_class(r, named):
        if r.inside_element != "yes":
            return GMC.HOST
        if r["class"] in GCLS:
            return GCLS[r["class"]]
        pf = str(r.pfam_families).lower() if isinstance(r.pfam_families, str) else ""
        for n, rx in GMC.FALLBACK:
            if pf and re.search(rx, pf):
                return n, GMC.CCOL[n]
        return GMC.OTHER if (pf or named) else GMC.HYP


    GENE_NAME = {"glycosyltransferase GT4": "glycosyltransferase", "Shedu (SduA)": "Shedu", "N6/N4 MTase": "N6 / N4 MTase"}   # shorter forms of the table's labels
    FLC = {"a": 4000, "b": 2000}                       # bp of host flank shown on each side
    SCALE = {"a": 5000, "b": 1000}
    srcp = []


    def read_text(s):
        m = re.match(r"junction-spanning reads, left / right: (\d+) / (\d+)", s)
        if m:
            return f"junction reads {m.group(1)} / {m.group(2)}"
        m = re.match(r"insertion, (\d+) supporting reads, allele fraction ([\d.]+)", s)
        return f"{m.group(1)} reads, AF {m.group(2)}" if m else s


    for k, pn in enumerate(("a", "b")[:NP]):
        tr = TR[TR.panel == pn].reset_index(drop=True)
        assert len(tr) == 2
        P0 = k * PITCH_D
        yu, yl = P0 + 1.5 + GLAB, P0 + 12.5 + GLAB     # the gene names stand in the band above the upper track; no empty band above them
        e0, e1 = int(tr.element_start_in_window[0]), int(tr.element_end_in_window[0])
        ebp = int(tr.element_bp[0])
        assert (int(tr.element_end_in_window[1]) - int(tr.element_start_in_window[1]) + 1) == e1 - e0 + 1
        fl = FLC[pn]
        c0 = e0 - fl
        span_bp = (e1 - e0 + 1) + 2 * fl
        SC = (XR - XT) / span_bp
        E0 = [int(v) for v in tr.element_start_in_window]
        sx = lambda bp, e=e0: XT + (bp - (e - fl)) * SC
        nphy, ncls = tr.phylum.nunique(), tr["class"].nunique()
        kind = "two phyla" if nphy > 1 else "two classes of one phylum" if ncls > 1 else "two genomes"
        if NP > 1:                                   # one pair: no title line (the length is in the band text, the hosts at the tracks)
            cx.text(0, P0 + 0.6, f"{ebp:,} bp element, shared by {kind}", fontsize=PF.TEXT_PT, color=MUTED, ha="left", va="top")
        lower = tr.genome_id[1]
        ident = EI[(EI.panel == pn) & (EI.other == lower)].iloc[0]
        idt = f"{float(ident.identity_percent):.2f}".rstrip("0").rstrip(".") if float(ident.identity_percent) < 100 else "100"
        band_txt = f"{idt} % identical" + (f" ({int(ident.differences)} differences, {int(ident.aligned_columns):,} bp)" if int(ident.differences) else f" over {int(ident.aligned_columns):,} bp")
        # grey band = the element block of the two tracks
        cx.add_patch(Polygon([(sx(e0, E0[0]), yu + GH + 0.4), (sx(e1 + 1, E0[0]), yu + GH + 0.4), (sx(E0[1] + (e1 - e0) + 1, E0[1]), yl - GH - 0.4), (sx(E0[1], E0[1]), yl - GH - 0.4)],
                             fc="#4D4D4D", alpha=0.18, ec="none", zorder=1))
        cx.text((sx(e0, E0[0]) + sx(e1 + 1, E0[0])) / 2, (yu + yl) / 2, band_txt, ha="center", va="center", fontsize=PF.TEXT_PT, fontweight="bold", color=INK, zorder=2)
        for j, t in tr.iterrows():
            y = yu if j == 0 else yl
            sx = lambda bp, e=E0[j]: XT + (bp - (e - fl)) * SC
            e0j = E0[j]; e1j = e0j + (e1 - e0)
            g = t.genome_id; win = int(t.window_bp); lo, hi = max(1, e0j - fl), min(win, e1j + fl)
            cx.plot([sx(lo - 1), sx(hi)], [y, y], color="#777777", lw=0.6, zorder=2)
            if t.species and t.phylum != "Patescibacteriota":
                lines = [(t.species, "italic"), (t.phylum, "normal")]
            else:
                lines = [(t["class"], "normal"), (t.genus, "italic")]
            for i, (s, st) in enumerate(lines):
                cx.text(0.0, y - 3.2 + i * 3.1, s, fontsize=PF.TEXT_PT, fontstyle=st, ha="left", va="center", color=INK)
            cx.text(0.0, y - 3.2 + 2 * 3.1, read_text(t.read_evidence), fontsize=PF.TEXT_PT, ha="left", va="center", color=MUTED)
            labs, glabs = [], []
            for _, r in GE[(GE.panel == pn) & (GE.genome_id == g)].iterrows():
                s, e = int(r.start), int(r.end)
                if (s + e) / 2 < lo or (s + e) / 2 > hi:
                    continue
                inel = r.inside_element == "yes"
                fsr = FSD.get((g, s, e))
                cl, fc = gene_class(r, bool(r.label) or (fsr is not None and bool(fsr.short_name)))
                x0, x1 = sx(max(s, lo) - 1), sx(min(e, hi))
                hl = min(1.1, 0.6 * (x1 - x0))
                pts = ([(x0, y - GH), (x1 - hl, y - GH), (x1, y), (x1 - hl, y + GH), (x0, y + GH)] if r.strand == "+" else
                       [(x1, y - GH), (x0 + hl, y - GH), (x0, y), (x0 + hl, y + GH), (x1, y + GH)])
                cx.add_patch(Polygon(pts, closed=True, fc=fc, ec="black", lw=0.35, zorder=3))
                srcp.append(dict(pair=pn, track="upper" if j == 0 else "lower", genome_id=g, start_bp=s, end_bp=e, strand=r.strand, cls=cl, pfam_label=r.label,
                                 inside_element=r.inside_element, x_mm=round(x0, 3), x_end_mm=round(x1, 3),
                                 foldseek_accepted=(int(fsr.accepted) if (fsr := FSD.get((g, s, e))) is not None else ""), foldseek_short_name=(fsr.short_name if fsr is not None else ""),
                                 foldseek_best_hit=(f"{fsr.alphafold_swissprot_description} ({fsr.alphafold_swissprot_target}); e {fsr.alphafold_swissprot_evalue}; coverage {fsr.alphafold_swissprot_qcov} / {fsr.alphafold_swissprot_tcov}" if fsr is not None and fsr.alphafold_swissprot_description != "" else "")))
                if j == 0 and inel and not r.label and fsr is not None and fsr.short_name:      # a gene named by a structure match: asterisk
                    glabs.append(((x0 + x1) / 2, fsr.short_name + "*", INK))
                if j == 0 and inel and r.label:               # every gene of the element with a Pfam-based name (genes.tsv, column label)
                    glabs.append(((x0 + x1) / 2, GENE_NAME.get(r.label, r.label), LSR_ORANGE if cl == GMC.LSR[0] else INK))
            for _, r in TN[(TN.panel == pn) & (TN.genome_id == g)].iterrows():
                s, e = int(r.start), int(r.end)
                if e < lo or s > hi:
                    continue
                xa, xb = sx(s - 1), sx(e)
                cx.add_patch(Rectangle((xa, y - 2.0), max(xb - xa, 0.55), 4.0, fc=TRNA_C, ec="none", zorder=6))
                near = min(abs(s - e1j), abs(e - e1j)) <= 150
                srcp.append(dict(pair=pn, track="upper" if j == 0 else "lower", genome_id=g, start_bp=s, end_bp=e, strand=r.strand, cls="tRNA", pfam_label=r.trna,
                                 inside_element="", x_mm=round(xa, 3), x_end_mm=round(xb, 3)))
                if near:
                    labs.append(((xa + xb) / 2, r.trna.split("(")[0], TRNA_C))
            for xm, txt, col in glabs:                          # slanted names over the upper track, one per named gene of the element
                cx.text(xm - 0.4, y - GH - 0.7, txt, rotation=45, rotation_mode="anchor", ha="left", va="bottom", fontsize=PF.TEXT_PT, color=col,
                        fontweight="bold" if col == LSR_ORANGE else "normal")
            labs.sort()
            # tRNA label of the lower track below it; LSR / relaxase of the upper track above; the tRNA of the upper track above, nudged clear
            prev_x = -1e9
            for xm, txt, col in labs:
                xm = max(xm, prev_x + 9.0 if txt != "LSR" else xm)
                prev_x = xm
                if col == TRNA_C and j == 1:
                    cx.text(xm, y + 2.4, txt, ha="center", va="top", fontsize=PF.TEXT_PT, color=col, fontweight="bold")
                else:
                    cx.text(xm, y - 2.2, txt, ha="center", va="bottom", fontsize=PF.TEXT_PT, color=col, fontweight="bold" if col != INK else "normal")
        sb = SCALE[pn]
        if FSD and k == 0:
            cx.text(0.0, yl + 7.4, "* name from a structure match (foldseek)", ha="left", va="center", fontsize=PF.TEXT_PT, color=MUTED)
        cx.plot([XR - sb * SC, XR], [yl + 7.4] * 2, color="black", lw=1.0)
        cx.text(XR - sb * SC - 1.2, yl + 7.4, f"{sb // 1000} kb", ha="right", va="center", fontsize=PF.TEXT_PT)
        srcp.append(dict(pair=pn, track="pair", genome_id="", start_bp=e0, end_bp=e1, cls="element block (grey band)", pfam_label=band_txt, inside_element="yes",
                         x_mm=round(sx(e0, E0[0]), 3), x_end_mm=round(sx(e1 + 1, E0[0]), 3)))
    pd.DataFrame(srcp).to_csv(f"{D}/{NAME}_source_data_d.csv", index=False)

# ====================================================================================================== c (the volcano)
if not ONLY_A:                             # --panels a: nothing of the volcano is read or drawn
    CT = a.panel_c_tag
    for f in (f"fig3_panel_e_volcano{CT}.csv", f"fig3_panel_e_cargo{CT}.csv"):
        copy_in(f"{FG3}/{f}")
    MOB_LSR = LSR_BLUE
    GROUP_DDE = "#3A3A3A"
    DTOP = 1.0 if SCHEM else R2                 # the volcano: right column, beside panels a and b (schematic) / beside b (genes)
    if SUPP:
        DTOP = S_ROW2                           # supp: the volcano in the second row, at the left
    panel(VLET, 1 if SUPP else LWE + 3, DTOP)
    WIDEB = LWE > LW and not SUPP               # a panel b wider than its column moves and narrows the volcano (not in supp: the volcano is not beside b)
    vo = pd.read_csv(f"{FG3}/fig3_panel_e_volcano{CT}.csv").fillna({"label": ""})
    cg = pd.read_csv(f"{FG3}/fig3_panel_e_cargo{CT}.csv")
    extra = []
    CARRY_NAME = {"t4cp": "coupling protein, T4CP"}      # the only named point of the carry table; virb4 / relaxase / conjugation_module are panel c
    if os.path.exists(a.carry_table):
        copy_in(a.carry_table)
        ca = pd.read_csv(a.carry_table)
        for r in ca.itertuples():
            if r.function in CARRY_NAME and pd.notna(r.expected) and pd.notna(r.p_value):
                extra.append(dict(set="LSR", ontology="carry", definition=r.function, name=r.function, elements_with=int(r.n_with), elements=int(r.n_elements),
                                  expected_elements=r.expected, log2_fold=r.log2_fold, p_position=r.p_value, q_position=np.nan, significant=1, label=CARRY_NAME[r.function]))
    else:
        print(f"WARNING: carry table {a.carry_table} not found; panel c is drawn without the T4CP point")
    if extra:
        vo = pd.concat([vo, pd.DataFrame(extra)], ignore_index=True)
    # more named points (shuai 2026-11-18): enriched terms of the LSR set that are no parent of an already named term. Read before naming
    # (top_indel_genes of the test's tables): the restriction enzyme types and the methyltransferase kinds are KOfam / fold hits of exactly
    # these enzymes; mismatch repair = Vsr patch repair endonuclease, Dam methylase, MutH; phospholipase D = fold hits only (PLD family).
    # Not named on purpose: helicase / DNA translocase (the R subunits of type I and III enzymes), chromatin and epigenetic terms
    # (the C5 methyltransferases), the pH / oxidative stress / host defense terms (one HipB-like regulator), mercury terms (merA is named).
    VOLCANO_LABELS = {"go GO:0009007": "adenine methyltransferase", "go GO:0003886": "cytosine-C5 methyltransferase",
                      "go GO:0015667": "cytosine-N4 methyltransferase", "go GO:0015668": "type III restriction enzyme",
                      "go GO:0009035": "type I restriction enzyme", "go GO:0009036": "type II restriction enzyme",
                      "go GO:0006298": "mismatch repair", "go GO:0004630": "phospholipase D family"}
    for d_, l_ in VOLCANO_LABELS.items():
        m_ = (vo.set == "LSR") & (vo.definition == d_)
        assert m_.sum() == 1, f"VOLCANO_LABELS {d_} ({l_}): {int(m_.sum())} rows in the volcano table {FG3}"
        assert int(vo.significant[m_].iloc[0]) == 1 and float(vo.log2_fold[m_].iloc[0]) > 0, f"VOLCANO_LABELS {d_} ({l_}) is not significant and enriched: {vo[m_].iloc[0].to_dict()}"
        vo.loc[m_, "label"] = l_
    vo["y"] = -np.log10(vo.p_position.clip(lower=1e-300))
    # genes layout: the restriction-modification terms (the nine formerly named points and two coincident ones) form ONE group (explicit list of the keys of the named points; user 2026-11-19),
    # drawn pink (the defense / R-M colour of panel a), one label for the parent term; no text match on GO names
    RM_TERMS = ["go GO:0009008", "go GO:0009307", "go GO:0009007", "go GO:0015666", "go GO:0015668", "go GO:0009035", "go GO:0003886", "go GO:0009036", "go GO:0015667",
                "go GO:0051719", "go GO:0051720"]   # the last two: cytosine-5 methyltransferase on CpN / CpNpG, the same 20 elements and the same point as GO:0003886
    RM_PARENT, RM_COL = "go GO:0009307", "#CC79A7"
    vo["rm_group"] = ((vo.set == "LSR") & vo.definition.isin(RM_TERMS)).astype(int)
    assert int(vo.rm_group.sum()) == len(RM_TERMS), f"every R-M term must be in the volcano table; missing: {sorted(set(RM_TERMS) - set(vo.definition[vo.set == 'LSR']))}"
    YMAX_V, XL = 56.0, (-6.0, 4.6)
    VX0, VW, VH = 112.5, 31.5, VHC             # left edge, width and height of the volcano axes, mm (they fill the right column)
    if SUPP:
        VX0, VW = 14.0, 95.0                   # supp: a wide volcano, the label column and the key to its right
    if WIDEB or SUPP2:                         # a wider panel b: the volcano starts further right; its axes take what is left of the page after the label column and the key
        _rd = fig.canvas.get_renderer()
        _lab = [f"{r.label} ({int(r.elements_with)})" for r in vo[(vo.set == "LSR") & (vo.label != "") & (vo.log2_fold > 0) & (vo.rm_group == 0)].itertuples()]
        def _wmm(t, fs, fw="normal"):              # width of a text in mm (drawn once and removed)
            x_ = fig.text(0, 0, t, fontsize=fs, fontweight=fw); w_ = x_.get_window_extent(_rd).width / fig.dpi / MM; x_.remove()
            return w_
        _pr = vo[vo.definition == RM_PARENT].iloc[0]
        _need = max(max(_wmm(t, PF.TEXT_PT) for t in _lab), _wmm(f"restriction-modification ({int(_pr.elements_with)})", PF.TEXT_PT, "bold"))   # the label column
        _need = max(_need, 3.5 + max(_wmm(k, PF.TEXT_PT) for k in ("q < 0.05", f"R-M terms ({len(RM_TERMS)})", "not significant", "P below the axis range")))   # or the key (handle 3.5 mm)
    if SUPP2:                                  # supp2 (shuai 2026-12-18: "layout 优化一下，怎么这么多空白"): the axes take the page width that the label column
        VW = W - 1.5 - _need - 3.0 - VX0       # (3 mm right of the axes; the key stands in it) leaves, so that the row ends at the right margin as panel b does
    if WIDEB:
        VX0 += LWE - LW
        VW = (W - VX0 - _need - 1.0) / (1 + 0.7 / (XL[1] - XL[0]))         # the leaders end 0.7 x-units right of the axes; 1 mm page margin
        _vmin = _wmm("← depleted", PF.TEXT_PT) + _wmm("enriched →", PF.TEXT_PT) + 3.0         # the two direction labels under the axes must not touch
        assert VW >= _vmin, f"panel b is {LWE:.1f} mm wide: the volcano gets {VW:.1f} mm for its axes (min {_vmin:.1f}) because its label column needs {_need:.1f} mm of the {W - VX0:.1f} mm right of x = {VX0:.1f} mm"
        VW = min(VW, 31.5)
    LSTEP = 3.6 if SCHEM else 3.4 * 56.0 / VHC                                 # pitch of the label column, in y units
    LBX = XL[1] + (3.0 / VW * (XL[1] - XL[0]) if SUPP else 0.7)                # x of the label column: 0.7 x-units right of the axes (supp: 3 mm)
    VSET = [("LSR", MOB_LSR, "LSR elements", VX0, {"translation": (-5.8, 34.0, "left"), "biosynthetic process": (-5.8, 53.5, "left")})]
    if SUPP:                                   # the wide axes: translation named beside its mark, so that its leader does not cross the other label
        VSET = [("LSR", MOB_LSR, "LSR elements", VX0, {"translation": (-5.8, 53.4, "left"), "biosynthetic process": (-5.8, 48.0, "left")})]
    for sname, col, title, x0, inside in VSET:
        v = vo[vo.set == sname].copy()
        vx = fig.add_axes(box(x0, DTOP + 7, VW, VH))
        over = v.y > YMAX_V
        for m, sig, c, z in ((~over & (v.significant == 0), 0, "#D4D4D4", 2), (~over & (v.significant == 1), 1, col, 3)):
            vx.plot(v.log2_fold[m], v.y[m], "o", ms=1.9, mfc=c, mec="none", zorder=z, alpha=1.0 if sig == 0 else 0.75)
        vx.plot(v.log2_fold[over], np.full(over.sum(), YMAX_V), "^", ms=2.6, mfc=col, mec="none", zorder=3, clip_on=False)
        vx.axvline(0, color=INK, lw=0.5, zorder=1)
        vx.set_xlim(*XL); vx.set_ylim(0, YMAX_V); vx.set_xticks([-6, -4, -2, 0, 2, 4]); vx.set_yticks([0, 10, 20, 30, 40, 50])
        vx.grid(color=GRID, lw=0.4); vx.set_axisbelow(True)
        n = int(cg[cg.set == sname].elements.iloc[0])
        vx.text(0.0, 1.035, f"{title} ({n})", transform=vx.transAxes, ha="left", va="bottom", fontsize=PF.TEXT_PT, fontweight="bold", color=col)
        if sname == "LSR":
            vx.set_ylabel("$-$log$_{10}$ P")
        vx.text(0.0, -(5.6 if SCHEM else 4.8) / VH, "← depleted", transform=vx.transAxes, ha="left", va="top", fontsize=PF.TEXT_PT, color=MUTED)
        vx.text(1.0, -(5.6 if SCHEM else 4.8) / VH, "enriched →", transform=vx.transAxes, ha="right", va="top", fontsize=PF.TEXT_PT, color=MUTED)
        lab = v[(v.label != "") & ((v.significant == 1) | (sname == "LSR"))].copy()
        lab["text"] = [f"{r.label} ({int(r.elements_with)})" for r in lab.itertuples()]
        col_r = lab[lab.log2_fold > 0].sort_values("y", ascending=False)
        if not SCHEM:                                 # the R-M group: drawn pink, one label, none of its points in the label column
            rmv = col_r[col_r.rm_group == 1]
            col_r = col_r[col_r.rm_group == 0]
        # the label column: every label at its point's height when free, else pushed down by one pitch (top-down pass), then pushed up
        # from the axis floor (bottom-up pass) so that the column stays inside the axis range; the leader ends at the label's left edge
        ys = []
        for r in col_r.itertuples():
            ys.append(min(r.y, YMAX_V - 2) if not ys else min(r.y, ys[-1] - LSTEP))
        for i in range(len(ys) - 1, -1, -1):
            ys[i] = max(ys[i], 1.0 if i == len(ys) - 1 else ys[i + 1] + LSTEP)
        assert not ys or ys[0] <= YMAX_V, "too many labels for the label column"
        for r, yl in zip(col_r.itertuples(), ys):
            vx.plot(r.log2_fold, min(r.y, YMAX_V), "o", ms=4.2, mfc=col, mec="white", mew=0.6, zorder=5, clip_on=False)
            vx.annotate(r.text, xy=(r.log2_fold, min(r.y, YMAX_V)), xytext=(LBX, yl), ha="left", va="center", fontsize=PF.TEXT_PT, color=INK,
                        annotation_clip=False, arrowprops=dict(arrowstyle="-", lw=0.4, color=MUTED, shrinkA=1.5, shrinkB=2.2, relpos=(0.0, 0.5)))
        if not SCHEM:
            for r in rmv.itertuples():
                vx.plot(r.log2_fold, min(r.y, YMAX_V), "o", ms=4.2, mfc=RM_COL, mec="#333333", mew=0.4, zorder=5, clip_on=False)
            pr = rmv[rmv.definition == RM_PARENT].iloc[0]
            vx.annotate(f"restriction-modification ({int(pr.elements_with)})", xy=(pr.log2_fold, min(pr.y, YMAX_V)), xytext=(LBX, 50.0), ha="left", va="center",
                        fontsize=PF.TEXT_PT, color=RM_COL, fontweight="bold", annotation_clip=False,
                        arrowprops=dict(arrowstyle="-", lw=0.4, color=RM_COL, shrinkA=1.5, shrinkB=2.2, relpos=(0.0, 0.5)))
        for r in lab[(lab.log2_fold <= 0) & (lab.ontology == "carry")].itertuples():            # a depleted named point of the carry table
            vx.plot(r.log2_fold, min(r.y, YMAX_V), "o", ms=4.2, mfc=col, mec="white", mew=0.6, zorder=5)
            vx.annotate(r.text, xy=(r.log2_fold, min(r.y, YMAX_V)), xytext=(-5.8, 20.0), ha="left", va="center", fontsize=PF.TEXT_PT, color=INK,
                        arrowprops=dict(arrowstyle="-", lw=0.4, color=MUTED, shrinkA=1, shrinkB=2.2))
        for nm, (tx, ty, ha) in inside.items():
            assert (v.name == nm).any(), f"the named point '{nm}' is not in the volcano table {FG3}"
            r = v[v.name == nm].sort_values("y", ascending=False).iloc[0]
            vx.plot(r.log2_fold, min(r.y, YMAX_V), "o" if r.y <= YMAX_V else "^", ms=4.2, mfc=col, mec="white", mew=0.6, zorder=5, clip_on=False)
            vx.annotate(f"{nm} ({int(r.elements_with)})", xy=(r.log2_fold, min(r.y, YMAX_V)), xytext=(tx, ty), ha=ha, va="center", fontsize=PF.TEXT_PT,
                        color=INK, arrowprops=dict(arrowstyle="-", lw=0.4, color=MUTED, shrinkA=1, shrinkB=2.2))
    fig.text((VX0 + VW / 2 - (0 if SCHEM or WIDEB or SUPP else 4.0)) / W, 1 - (DTOP + 7 + VH + (10.8 if SCHEM else 9.4 if SUPP else 9.4)) / H, "log$_2$ (observed / expected elements)", ha="center", va="center", fontsize=PF.TEXT_PT, color=INK)
    mk = lambda c, m="o": plt.Line2D([], [], marker=m, ls="", ms=3, mfc=c, mec="none")   # noqa: E731
    KEYS = [(mk(MOB_LSR), "q < 0.05"), (mk("#D4D4D4"), "not significant"), (mk(MOB_LSR, "^"), "P below the axis range")]
    if not SCHEM:
        KEYS.insert(1, (plt.Line2D([], [], marker="o", ls="", ms=3, mfc=RM_COL, mec="#333333", mew=0.3), f"R-M terms ({len(RM_TERMS)})"))
    if SCHEM:
        fig.legend([k[0] for k in KEYS], [k[1] for k in KEYS],
                   frameon=False, loc="upper left", ncol=3, columnspacing=1.0, bbox_to_anchor=((LWE + 6) / W, 1 - (DTOP + 7 + VH + 14.0) / H), handletextpad=0.2,
                   labelspacing=0.25, borderaxespad=0.0, fontsize=PF.TEXT_PT)
    elif SUPP:                                  # supp: the key right of the label column, at the top of the axes
        fig.legend([k[0] for k in KEYS], [k[1] for k in KEYS], frameon=False, loc="upper left", ncol=1, handletextpad=0.2, labelspacing=0.25,
                   borderaxespad=0.0, fontsize=PF.TEXT_PT, bbox_to_anchor=((VX0 + VW + 3.0) / W, 1 - (DTOP + 7 + 12 * VHC / 56.0) / H))
    elif WIDEB:                                 # wider b: the key as two columns under the x label (the axes are too narrow for the x label and the key side by side)
        fig.legend([k[0] for k in KEYS], [k[1] for k in KEYS], frameon=False, loc="upper left", ncol=2, handletextpad=0.2, labelspacing=0.12, columnspacing=1.0,
                   borderaxespad=0.0, fontsize=PF.TEXT_PT, bbox_to_anchor=((VX0 + VW / 2 - 17.0) / W, 1 - (DTOP + 7 + VH + 13.5) / H))
    else:                                       # genes layout: the key as three lines at the lower right, under the label column, right of the ticks
        fig.legend([k[0] for k in KEYS], [k[1] for k in KEYS], frameon=False, loc="upper left", ncol=1, handletextpad=0.2, labelspacing=0.12,
                   borderaxespad=0.0, fontsize=PF.TEXT_PT, bbox_to_anchor=((VX0 + VW + 0.5) / W, 1 - (DTOP + 7 + VH + 2.4) / H))
    if SCHEM:
        vo = vo.drop(columns=["rm_group"])
    vo.to_csv(f"{D}/{NAME}_source_data_{VLET}.csv", index=False)
    if not SCHEM:
        print(f"{VLET}, R-M group ({len(RM_TERMS)} terms):", "; ".join(f"{r.definition} {r.name} {int(r.elements_with)}" for r in vo[vo.rm_group == 1].itertuples()))
        oth = vo[(vo.set == "LSR") & (vo.significant == 1) & (vo.log2_fold > 0) & (vo.rm_group == 0) & vo.name.str.contains("restriction|DNA.{0,25}methyl", case=False, regex=True)]
        print(f"{VLET}, other significant enriched points with 'restriction' or 'DNA methyl' in the name (not coloured):", "; ".join(f"{r.definition} {r.name} {int(r.elements_with)}" for r in oth.itertuples()))

# ------------------------------------------------------------------------------------------------------ save
PF.assert_text_sizes(fig)                  # 7 pt Arial everywhere (9 pt bold letters)
for ext, dpi in (("pdf", None), ("png", 600)):
    if bim is not None:                    # the PNG holds the panel's image; in the PDF the slot stays empty for the vector panel
        bim.axes.set_visible(ext == "png")
    fig.savefig(f"{D}/{NAME}.{ext}", dpi=dpi) if dpi else fig.savefig(f"{D}/{NAME}.{ext}")
if bim is not None:                        # panel b of the PDF: the R panel's own PDF page, placed as vector graphics (pypdf)
    from pypdf import PdfReader, PdfWriter, Transformation
    PT = 72 / 25.4
    wr = PdfWriter(clone_from=f"{D}/{NAME}.pdf")
    _pr = PdfReader(f"{PB}/t4ss_matrix.pdf")
    assert len(_pr.pages) == 1 and len(_pr.pages[0].get_contents().get_data()) > 1000, "the R panel's PDF must be one page that holds the panel (an empty first page = something was drawn or measured on the device before draw())"
    page, pb = wr.pages[0], _pr.pages[0]
    # cairo_pdf cuts the page to whole points (289 x 121 pt for 102 x 43 mm): the page is placed by its top left corner
    assert abs(float(pb.mediabox.width) / PT - PBW) < 0.5 and abs(float(pb.mediabox.height) / PT - PBH) < 0.5, "panel PDF and PNG differ in size"
    page.merge_transformed_page(pb, Transformation().translate(PBX * PT, (H - PBY) * PT - float(pb.mediabox.height)))
    with open(f"{D}/{NAME}.pdf.tmp", "wb") as o:
        wr.write(o)
    os.replace(f"{D}/{NAME}.pdf.tmp", f"{D}/{NAME}.pdf")
plt.close(fig)
if a.repo_copy:
    os.makedirs(a.repo_copy, exist_ok=True)
    for f in os.listdir(a.repo_copy):
        if f.startswith(f"{NAME}_source_data"):
            os.remove(f"{a.repo_copy}/{f}")
    for ext in ("pdf", "png"):
        shutil.copy(f"{D}/{NAME}.{ext}", a.repo_copy)
    for f in os.listdir(D):
        if f.startswith(f"{NAME}_source_data"):
            shutil.copy(f"{D}/{f}", a.repo_copy)
    shutil.rmtree(f"{a.repo_copy}/source_data", ignore_errors=True)
    shutil.copytree(SD, f"{a.repo_copy}/source_data")
print("figure:", f"{D}/{NAME}.pdf", f"{D}/{NAME}.png", f"page {W:.0f} x {H:.1f} mm" if ONLY_A or SUPP else f"page {W:.0f} x {H:.0f} mm")
for r in srcbar:
    print("b:", r)
for pn in (("a", "b")[:NP] if DPAN else ()):
    tr = TR[TR.panel == pn]
    ii = EI[(EI.panel == pn) & (EI.other == tr.genome_id.iloc[1])].iloc[0]
    print(f"d: pair {pn}: {tr.genome_id.iloc[0]} vs {tr.genome_id.iloc[1]}, element {int(tr.element_bp.iloc[0]):,} bp, {ii.identity_percent} % ({ii.differences} differences over {ii.aligned_columns} columns); reads:",
          "; ".join(tr.read_evidence))
if not ONLY_A:
    print(f"{VLET}, LSR volcano:", "; ".join(f"{r.function} {r.elements_with}/{r.elements} expected {r.expected_elements:.1f} P {r.p_position:.1g}" for r in cg[cg.set == "LSR"].itertuples()))
    print(f"{VLET}, named carry points:", [(e["name"], e["elements_with"], round(e["log2_fold"], 2), e["p_position"]) for e in extra])
    print(f"{VLET}, named points:", "; ".join(f"{r.label} {int(r.elements_with)} (expected {r.expected_elements:.1f}, P {r.p_position:.1g})" for r in vo[(vo.set == "LSR") & (vo.label != "")].sort_values("y", ascending=False).itertuples()))
