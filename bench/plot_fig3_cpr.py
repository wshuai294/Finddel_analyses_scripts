#!/usr/bin/env python
"""Figure 3 (text style since 2026-12-09: every text Arial 7 pt, panel letters 9 pt bold, via bench/paper_fonts.py; no monospace font, the bases
of panel a are one centred character per column; the page of elem_top and supp_tree was re-laid out for it).

Figure 3, "the indels of CPR bacteria" (shuai 2026-11-13). Reads only the files of bench/fig3_cpr_data.py.

--layout sections (the default since 2026-11-18) = "Figure A: LSRs dominate in CPR, and the CPR LSR elements are special",
fig3_cpr_lsr_dominance.pdf / .png (183 mm x 186 mm, 600 dpi PNG; left column a, b, right the tree c with its legends, under them the schematic d, then the row e, f (until 2026-11-20: 183 mm x 128 mm, LOOT as d under b); isotypes with < 3 elements in one grey bar); the panels c and d of the single layout (the module
schematic, the cargo volcano plots + merA) belong to bench/plot_fig_cpr_lsr_profile.py, which takes over the former panels c and d of the single layout (no layout panel since 2026-11-18, see d):
  a  integrase class of the integrase-carrying elements per host group (fig3_panel_a.csv): one 100 % stacked bar each, LSR /
     tyrosine recombinase / small serine recombinase (the class colours of Figure 2 d), counts in the wide segments;
     Fisher P of CPR against the other bacteria for LSR among LSR + tyrosine (fig3_tests.tsv)
  b  the share of LSR elements at a tRNA 3' end, CPR against the other bacteria (point + Wilson interval + P), under it
     the tRNA isotypes of the CPR LSR elements PER tRNA GENE (shuai 2026-11-19: "b 应该 normalized by dividing the average
     number of the tRNA sites in the CPR (dereped)"): bar = elements at the isotype / mean number of tRNA genes of the
     isotype in a dereplicated CPR genome (fig3_panel_b_trna_norm.csv of bench/fig3_cpr_data.py), the element count in
     brackets on the y axis, the value at the end of the bar; isotypes with < 3 elements pooled in one grey bar
  c  the tree of the LSRs of the CPR LSR elements marked with the inverted-repeat layout, the main panel (shuai
     2026-11-19: "c 放进附图，把 inverted repeat 的 tree 放进来"): drawn by bench/plot_lsr_ir_tree.py (draw_fan,
     new_tree_parts) from that figure's source data (--ir-tree, copied to fig3_panel_c_ir_*); rings = inverted repeat,
     class, T4SS genes, LOOT RNA. The 254 tips are 254 of the 271 CPR LSR elements of a, b, d, e (asserted; the other 17
     hold only fragments of the LSR gene: fig3_panel_c_ir_elements.csv of bench/fig3_cpr_data.py --only-tree-set). The tree that stood here (LSRs of all habitats, 475 tips, rings host and integration
     site) is the supplementary figure: --layout supp_tree -> fig3_supp4_lsr_tree_all_habitats.pdf / .png
  d  schematic (no data, not to scale; shuai 2026-11-20) of an element with the two inverted repeats: cargo unit and LSR
     unit, each between the two copies of its own inverted repeat, the inner copies abutting at the internal site, the
     LSR gene through the outer copy of its repeat up to the element end, the tRNA touching that end with its 3' end
     (two_unit_schematic; the facts behind every placement are in its docstring)
  f  (d until the schematic of 2026-11-20) LOOT RNA is CPR-only: elements with a LOOT RNA, count / n at the end of the bars (--loot-summary = the LOOT figure's
     supp_loot_a_summary.csv, block "elements"; copied to fig3_panel_e_loot.csv, the file name of the earlier panel letter).
     The earlier panel d, the layout of the tRNA-site LSR elements (LSR gene reads toward the tRNA, LSR gene first at the tRNA
     end, CPR against other bacteria), was removed at shuai's word 2026-11-18; its tables fig3_layout_{elements,summary}.csv and
     fig3_layout_tests.tsv are still written by bench/fig_cpr_lsr_profile_data.py and are no longer read here.
  e  (left of f, under the schematic) the inverted repeats of tree c are a CPR trait (shuai 2026-11-20: "这个结果作为一个panel放进fig 3，为了证明这个基本只出现在
     CPR"): elements with the two inverted repeats (LSR unit + cargo unit, the inner copies abutting), LSR elements and the
     other elements per host group, count / n at the end of the bars, Fisher P of CPR against the other bacteria for the
     LSR elements (fig3_panel_e_inverted_repeat.csv / _tests.tsv of bench/fig3_cpr_data.py --only-inverted-repeat; the scan
     = bench/lsr_inverted_junction_noncpr.py --elements fig3_elements.csv, the elements of a, b, d). A record that ends
     inside one direct repeat (a deletion between two direct IS copies with a third copy inverted between them) is not
     counted: two_block of the scan, R09595 and R17037. The one LSR element
     of the other archaea (0 of 1) is in the table and not drawn.
--layout merged (preview, shuai 2026-11-25: asked whether a, b, e, f can be drawn together) = fig3_cpr_lsr_dominance_merged.pdf / .png:
  the four CPR-against-other-bacteria comparisons of the sections layout (LSR among the integrase-carrying elements, LSR elements
  at a tRNA 3' end, with both inverted repeats, with a LOOT RNA) as ONE panel a of grouped bars (share of elements, count / n at
  the end, Fisher P in the heading of each pair); b = the tRNA isotype bars, c = the tree, no panels e / f.
  d = a REAL element drawn to scale (real_unit_map; shuai 2026-11-25: the schematic's positions were not precise, "可以找一个真实的例子"):
  fig3_panel_d_example_features.csv / _meta.csv of bench/fig3_cpr_data.py --only-example (R01379); without these tables the
  not-to-scale schematic of sections is drawn.
--layout elem_top (shuai 2026-12-05: "把d放在a，a 放在b。把b放进附件") = fig3_cpr_lsr_dominance_elem_top.pdf / .png, 183 x 167 mm:
  the panels of merged in another order, a = the real element at full width on top (merged's d), b = the four shares (merged's a;
  source data fig3_panel_b_shares.csv), c = the tree with its keys in the left column under b. The tRNA isotype bars (merged's b)
  are not in this figure (bench/plot_fig_cpr_lsr_profile.py --panels supp draws them as its panel a; in no paper figure since 2026-12-18).
  Fewer words than merged (the same day: "文字注释太多了，减少。可以适当放进caption"): real_unit_map(lean=True), and the test of the tree
  (changes observed / expected, P) is printed for the caption instead of drawn.
  Source data fig3_panel_a_merged.csv (one row per bar). Same tables as sections; the P of the first trait (on the plotted
  counts) and of the LOOT trait are computed here (Fisher, two-sided). Nothing else is written (no table copies).
--layout single = the one-page Figure 3 below (a-d), output fig3_cpr_indels.pdf / .png, unchanged.

  a  share of the LSR elements at a tRNA 3' end, CPR against the other bacteria (point + Wilson 95 % interval, the
     mark of Figure 2 c / e; Fisher P); under it the tRNA isotypes used by the CPR LSR elements
  b  tree of the LSRs of the indels of all habitats (>= 500 bp, the events of Figure 2; 95 % representatives,
     catalytic domain, FastTree, midpoint root): branches coloured where every descendant is CPR, inner ring = host
     group, outer ring = integration site
  c  the elements found at one tRNA gene, tRNA-Glu(TTC) of a Saccharibacteria genome, as a schematic in the style of
     the walks of Figure 1: one row per observed arrangement, fixed-size boxes (not to scale), the LSR gene of every
     module at its end next to the tRNA, the tRNA with its 5' and 3' end, a triangle for every copy of the tRNA 3' end
     (shuai 2026-11-13: first "去除 panel d", then "怎么没有放 synteny 示意图？风格参考 figure 1")
  d  what the elements carry (--e-onto cargo, the default since 2026-11-15, shuai: "放进 paper_final 里的 Figure 3").
     The earlier forms, in the earlier layout (a, b large, d beside c): --e-onto cog = enrichment of the genes on the CPR
     indels by COG category (gene families; a filled dot = both tests agree; shuai 2026-11-13: "暂时把 panel d 换成 COG 的
     结果"), --e-onto kegg_brite = the KEGG BRITE terms.
     cargo (2026-11-15; shuai: "这个图很重要，可以多加点信息，画大一点。a 和 b 可以画 compact 一点。而且图里，看不出
     汞抗性是在矿山富集的"): its own layout, a and b compact in the first row, c in the second, d over the full width.
     d left = what the elements carry, a volcano plot for the LSR elements and one for the transposase-only elements
     (shuai 2026-11-15: "这个图应该换成差异基因表达那种图"): a point = a GO term (eggNOG-mapper + InterPro2GO + the best
     foldseek hit; merA = KOfam K00520), x = log2 (elements with a gene of the term / elements expected at random positions
     of the same genomes, windows of as many consecutive genes; an element = record sides of one gene-family content),
     y = -log10 P of that test, coloured = q < 0.05.
     d right = merA by habitat: share of the CPR genomes with the gene anywhere (bars with the counts; Fisher, mine against
     the rest). No intervals and no LSR element rows there (shuai 2026-11-15)
Style = Figure 2, bench/plot_indel_landscape.py (shuai 2026-11-13: "the style of figure 3 should align to figure 2"):
panel letters only, no panel titles (what a panel shows is in its axis labels and in the legend); a group = "name (n)"
on the y axis; an estimate = a point with a white edge on its interval; bars with a thin ink outline and the number at
the end; one colour = one thing (host group colours of Figure 2, LSR blue, one green for the tRNA).
Not a panel (shuai 2026-11-13, "similar to figure 2 d"): the recombinase classes per host group; the numbers are
printed and stay in fig3_panel_a.csv. The gene map of the tRNA-Glu site to scale is the supplementary figure.
An indel = an event of Figure 2 (INS / DEL side >= 500 bp with a mobility gene inside, a REP = an INS + a DEL).
Usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_fig3_cpr.py [--fig-dir DIR] [--repo-copy bench/figures/fig3_cpr_indels]
"""
import argparse, math, os, re, shutil, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.legend_handler import HandlerTuple  # noqa: E402
from matplotlib.patches import FancyArrow, FancyBboxPatch, Patch, Polygon, Rectangle, Wedge  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from release_stats import GROUP_COLORS, HAB_COLORS  # noqa: E402
import paper_fonts as PF  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--fig-dir", default="/groups/banfield/projects/multienv/findel/bench/figures/fig3_cpr_indels")
ap.add_argument("--repo-copy", default="")
ap.add_argument("--e-set", default="all", help="record set of the enrichment panel (all, LSR, recombinase, DDE_IS)")
ap.add_argument("--e-onto", default="cargo", choices=["cargo", "cog", "kegg_brite"],
                help="panel d: an ontology of the enrichment, or cargo = the share of LSR / transposase-only elements with a "
                     "restriction-modification, antiviral or mercury gene against the genome expectation")
ap.add_argument("--tree-nwk", default="", help="supp_tree layout: the tree file (default fig3_lsr_tree.rooted.nwk); the tips drawn are "
                "then the rows of the tip table that are in it; internal labels SH-aLRT/UFBoot get a dot at UFBoot >= 95 and SH-aLRT >= 80")
ap.add_argument("--host-label", action="append", default=[], metavar="GROUP=LABEL",
                help="tree legend (host ring): the label of a host group of the tip table instead of the general one, for a tree in which "
                     "the group is a few tips that can be named (shuai 2026-12-24, Supplement 4: 'archaea (other)' = one Methanosarcina "
                     "tip, 'mixed' = two clusters of CPR and Syntrophorhabdaceae LSRs); mathtext allowed, the count is appended")
ap.add_argument("--tag", default="", help="suffix of the output file name (fig3_cpr_indels<tag>.pdf, fig3_cpr_lsr_dominance<tag>.pdf)")
ap.add_argument("--mark-ir-clade", action="store_true",
                help="--layout elem_top (shuai 2026-12-21, after a co-author's comment that the 'one clade' of the text cannot be found in the figure): "
                     "the tree marks ONE clade, the one whose membership agrees best with the repeat state (plot_lsr_ir_tree.best_ir_clade): its branches "
                     "purple, an arc outside ring 5 and a label; the 15 pure clades are no longer coloured. Source data: column in_ir_clade of "
                     "fig3_panel_c_ir_tips.csv, fig3_panel_c_ir_clade.csv")
ap.add_argument("--layout", default="sections", choices=["sections", "single", "supp_tree", "merged", "elem_top"],
                help="sections = Figure A, LSRs dominate in CPR (default); single = the earlier one-page Figure 3 (a-d); "
                     "supp_tree = the LSR tree of all habitats alone (supplementary figure, panel c until 2026-11-19); "
                     "merged = the comparisons of a, b, e, f of sections drawn as one panel a (a-d; Figure 3 until 2026-12-05); "
                     "elem_top = Figure 3 since 2026-12-05: a = the real element (merged's d), b = the shares (merged's a), c = the tree")
ap.add_argument("--ir-tree", default="/groups/banfield/projects/multienv/findel/bench/figures/lsr_ir_tree_2026-11-19/source_data",
                help="panel c of the sections layout: the source data folder of bench/plot_lsr_ir_tree.py")
ap.add_argument("--no-shares", action="store_true",
                help="elem_top only (shuai 2026-12-09: Figure 3 without panel b): the four shares are not drawn, the tree is panel b, drawn "
                     "at 90 mm with its keys left of it on a shorter page; the table of the shares is still written and printed (the numbers are quoted in the text)")
ap.add_argument("--loot-summary", default="/home/shuaiw/Finddel/bench/figures/paper_final_v2/fig_loot/source_data/supp_loot_a_summary.csv",
                help="panel d of the sections layout (the LOOT figure's panel a table)")
a = ap.parse_args()
D = a.fig_dir
sys.setrecursionlimit(100000)
PF.use_paper_font()                                  # Arial, every text 7 pt (panel letters 9 pt bold), since 2026-12-09
plt.rcParams.update({"axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "axes.spines.top": False,
                     "axes.spines.right": False})
MM = 1 / 25.4
CARGO = a.e_onto == "cargo"                          # the layout with a full-width panel d (a, b compact; shuai 2026-11-15)
ETOP = 72.0 if CARGO else 99.0                       # mm from the top: where the second row (c, d) starts
CH = 41.0 if CARGO else 46.0                         # mm, height of the module schematic (panel c)
DTOP, DH = ETOP + 3 + CH + 2, 61.0                   # mm: top and height of the third row (panel d of the cargo layout)
FE = f"{D}/fig3_panel_e_enrichment.csv"
erows = None
if os.path.exists(FE):
    _e = pd.read_csv(FE)
    _e = _e[(_e.set == a.e_set) & (_e.ontology == a.e_onto)]
    esig = _e[_e.q_A < 0.05].sort_values("log2_fold_A", ascending=False)
    erows = esig if len(esig) else _e.sort_values("p_A").head(8)
EH = max(10.0, (5.6 if len(erows) <= 5 else 3.3) * len(erows)) if erows is not None else 20.0
# the page holds the term panel with its x label and key as well (13 COG rows on release 2026-11-16 ran off a page
# sized for panel c alone)
W, H = 183.0, (DTOP + DH) if CARGO else max(ETOP + 3 + CH + 3, ETOP + 3 + EH + 13)      # mm
SEC_H = 186.0                                          # mm, height of the sections layout (128 until 2026-11-20; 161 before the schematic d)
if a.layout == "sections":
    W, H = 183.0, SEC_H
if a.layout == "supp_tree":
    W, H = 120.0, 139.0                                # 131 until 2026-12-05: the fifth legend line ("mixed") was cut by the page bottom
if a.layout == "merged":
    W, H = 183.0, 191.4
if a.layout == "elem_top":
    W, H = 183.0, 173.5                                # the element (55) + the row of the shares and the tree (fan 104 mm)
    if a.no_shares:
        H = 159.5                                      # no shares panel: the fan is 90 mm, its keys stand left of it
INK, MUTED, GRID = "#222222", "#666666", "#DDDDDD"
MOB_COL = {"LSR": "#0072B2", "tyrosine_recombinase": "#E69F00", "small_serine_recombinase": "#56B4E9"}   # Figure 2
MOB_LABEL = {"LSR": "large serine recombinase (LSR)", "tyrosine_recombinase": "tyrosine recombinase",
             "small_serine_recombinase": "small serine recombinase"}
GROUPS = ["CPR", "DPANN", "bacteria (other)", "archaea (other)"]
GROUP_LABEL = {"CPR": "CPR", "DPANN": "DPANN", "bacteria (other)": "other bacteria", "archaea (other)": "other archaea",
               "mixed": "mixed"}
GCOL = {**GROUP_COLORS, "mixed": "#000000"}
SITE_COL = {"tRNA 3' end": "#117733", "inside a gene": "#CC79A7", "intergenic": "#D4D4D4"}
TRNA_C = "#117733"
ONTO_LABEL = {"cog": "COG categories", "kegg_brite": "KEGG BRITE"}
# COG categories, short forms for the axis (the full names are in the source data)
COG_SHORT = {"Replication, recombination and repair": "Replication, recombination, repair",
             "Translation, ribosomal structure and biogenesis": "Translation, ribosome",
             "Cell wall/membrane/envelope biogenesis": "Cell wall, membrane, envelope",
             "Intracellular trafficking, secretion": "Trafficking, secretion",
             "Posttranslational modification, protein turnover, chaperones": "Protein turnover, chaperones",
             "Secondary metabolites biosynthesis, transport and catabolism": "Secondary metabolites",
             "Cell cycle control, cell division": "Cell cycle, division"}
MODC = {"A": "#F4C9A6", "B": "#B9DDF1", "C": "#C6E6B3", "D": "#E6C4E2"}      # the bands of the gene map, one step darker


def box(l, b, w, h):
    """axes rectangle from mm (origin top left)"""
    return [l / W, 1 - (b + h) / H, w / W, h / H]


def panel(fig, letter, x, y):
    fig.text(x / W, 1 - y / H, letter, fontsize=PF.LETTER_PT, fontweight="bold", va="top", ha="left", color=INK)


def dot(ax, x, y, lo, hi, color, filled=True):
    """the mark of Figure 2 c / e (plot_indel_landscape.dots): a point with a white edge on its interval"""
    ax.plot([lo, hi], [y, y], color=color, lw=1.4, solid_capstyle="round", zorder=2)
    ax.plot(x, y, "o", ms=4.2, mfc=color if filled else "white", mec="white" if filled else color, mew=0.6 if filled else 0.9, zorder=3)


def pval(p):
    if p >= 0.01:
        return f"P = {p:.2f}"
    m, e = f"{p:.0e}".split("e")
    return f"P = {m} x 10$^{{{int(e)}}}$"


def two_unit_schematic(ax, hmm):
    """Panel d of the sections layout (shuai 2026-11-20: "加一个panel，示意这种inverted repeat，两个unit的结构 ... tRNA的位置需要
    小心调整"): the layout of a CPR LSR element with the two inverted repeats, not to scale, no data. ax spans the page
    width, hmm = its height in mm; coordinates in mm. What is drawn is what was measured on the elements with a called
    repeat of the LSR unit (docstring of bench/plot_lsr_hairpin_model.py, its panel a; reports
    lsr_inverted_junction_2026-11-16.md, lsr_stop_vs_tRNA_2026-11-19.tsv):
      element = s . cargo unit . rc(s) | rc(e) . LSR unit . e ; the two inner copies abut (gap 0 bp in 62 of 68);
      the outer copy of each repeat starts at the element boundary (offset 0 in 74 / 74 and 71 / 71);
      the LSR unit is the one next to the tRNA, and the LSR gene reads from the internal site toward the tRNA (74 / 74);
      the outer copy of the LSR unit's repeat is the 3' end of the LSR coding sequence (65 / 74), the inner copy lies
      before the start codon (73 / 74): the gene is drawn from after the inner copy THROUGH the outer copy;
      the tRNA: the element end sits at the tRNA 3' end (71 / 74), so the tRNA gene touches the element with its 3' end
      and reads toward the element, antisense to the LSR gene (60 / 60); no host DNA lies between the two.
    Not drawn (they are in the hairpin figure): the 2-10 bp core shared by the two element ends (= the last bases of
    the tRNA), and the LSR reading frame running on past the element end into the tRNA.
    Colours of this figure: LSR gene = the LSR blue of a, tRNA = the green of b, repeats = the purple of the tree (the
    pair of the LSR unit filled, the pair of the cargo unit light), cargo genes grey."""
    ax.set_xlim(0, W); ax.set_ylim(hmm, 0); ax.axis("off")
    LSRC, REPC, REPL = MOB_COL["LSR"], "#7B3294", "#D9C2EA"
    y, hg, ht = 12.6, 2.3, 2.7                           # the track, half height of a gene and of a repeat mark
    x0, xL, xI, xR, x1 = 12.0, 36.0, 92.0, 140.0, 172.0  # flank start, element start, internal site, element end, flank end
    tw, rw = 9.0, 8.0                                    # drawn length of the tRNA and of a repeat copy
    ax.plot([x0, x1], [y, y], color="#8A8A8A", lw=0.9, zorder=1, solid_capstyle="butt")

    def tri(xb, xt, fc):                                 # a repeat copy: base at xb, tip at xt
        ax.add_patch(Polygon([(xb, y - ht), (xb, y + ht), (xt, y)], closed=True, fc=fc, ec=REPC, lw=0.5, zorder=5, alpha=0.92))
    # cargo unit: s, the cargo genes, rc(s)
    ax.add_patch(FancyBboxPatch((xL + rw + 3, y - hg), xI - xL - 2 * rw - 6, 2 * hg, boxstyle="square,pad=0", fc="#DDDDDD", ec=INK, lw=0.4, zorder=3))
    ax.text((xL + xI) / 2, y, "cargo genes", ha="center", va="center", fontsize=PF.TEXT_PT, color=INK, zorder=6)
    tri(xL, xL + rw, REPL); tri(xI, xI - rw, REPL)
    # LSR unit: rc(e), the LSR gene from after the inner copy through the outer copy to the element end, e
    g0, tip = xI + rw + 3, 3.0
    ax.add_patch(Polygon([(g0, y - hg), (xR - tip, y - hg), (xR, y), (xR - tip, y + hg), (g0, y + hg)], closed=True, fc=LSRC, ec=INK, lw=0.4, zorder=3))
    ax.text((g0 + xR - rw) / 2, y, "LSR", ha="center", va="center", fontsize=PF.TEXT_PT, color="white", fontweight="bold", zorder=6)
    tri(xI, xI + rw, REPC); tri(xR, xR - rw, REPC)
    # the tRNA: its 3' end at the element end, the gene reads toward the element
    ax.add_patch(Polygon([(xR, y), (xR + 1.6, y - hg), (xR + tw, y - hg), (xR + tw, y + hg), (xR + 1.6, y + hg)], closed=True, fc=TRNA_C, ec=INK, lw=0.4, zorder=4))
    ax.text(xR + tw / 2 + 0.6, y - hg - 1.0, "tRNA", ha="center", va="bottom", fontsize=PF.TEXT_PT, color=INK)
    ax.text(xR + 1.7, y + hg + 0.9, "3'", ha="center", va="top", fontsize=PF.TEXT_PT, color=MUTED)
    ax.text(xR + tw - 0.4, y + hg + 0.9, "5'", ha="center", va="top", fontsize=PF.TEXT_PT, color=MUTED)
    # the element boundaries and the units
    for x in (xL, xR):
        ax.plot([x, x], [y - 6.3, y + 3.3], color=INK, lw=0.7, ls=(0, (3, 2)), zorder=7)
    ax.plot([xI, xI], [y - 6.9, y + 3.3], color=INK, lw=0.5, ls=(0, (1, 1.5)), zorder=7)
    for xa, xb, lab in ((xL, xI, "cargo unit"), (xI, xR, "LSR unit")):
        ax.plot([xa + 0.5, xa + 0.5, xb - 0.5, xb - 0.5], [y - 5.0, y - 6.3, y - 6.3, y - 5.0], color=INK, lw=0.5, solid_joinstyle="miter")
        ax.text((xa + xb) / 2, y - 7.0, lab, ha="center", va="bottom", fontsize=PF.TEXT_PT, color=INK)
    for xa, xb, lab in ((xL, xI, "inverted repeat of the cargo unit"), (xI, xR, "inverted repeat of the LSR unit")):
        ya = y + ht + 1.3
        ax.plot([xa + rw / 2, xa + rw / 2, xb - rw / 2, xb - rw / 2], [ya, ya + 1.2, ya + 1.2, ya], color=REPC, lw=0.5, solid_joinstyle="miter")
        ax.text((xa + xb) / 2, ya + 1.8, lab, ha="center", va="top", fontsize=PF.TEXT_PT, color=REPC)
    ax.text((x0 + xL) / 2, y - hg - 1.0, "host", ha="center", va="bottom", fontsize=PF.TEXT_PT, color=MUTED)
    ax.text((xR + tw + x1) / 2, y - hg - 1.0, "host", ha="center", va="bottom", fontsize=PF.TEXT_PT, color=MUTED)
    ax.text(xI, y - 7.3, "internal site", ha="center", va="bottom", fontsize=PF.TEXT_PT, color=MUTED)
    ax.text(x1 + 1.0, y + 7.0, "not to scale", ha="right", va="top", fontsize=PF.TEXT_PT, color=MUTED, style="italic")


def real_unit_map(ax, hmm, FE, M, A=None, lean=False):
    """Panel d of the merged layout: one real CPR LSR element with the two inverted repeats and how it sits in the tRNA
    (shuai 2026-11-25: "d图明显有问题，位置不精确，可以找一个真实的例子"; then "并不能显示完整的插入机制 ... 仔细检查，并且美化这个panel").
    FE, M, A = fig3_panel_d_example_features.csv / _meta.csv / _att.csv of bench/fig3_cpr_data.py --only-example (element
    coordinates of Finddel's record, 1 = its first base; every position measured on the genome, see that function).
    Three tiers, the conventions of bench/plot_lsr_hairpin_model.py panel a (shuai 2026-11-19):
      1 the genome WITHOUT the element (the empty site, read-supported): host | att core | rest of the tRNA; the insertion
        site is the dashed line after the core, inside the tRNA; dotted lines lead to the two element boundaries below
      2 the genome WITH the element, to scale (one linear scale; forward-strand genes in the upper lane, reverse-strand
        genes in the lower lane). The boundaries are the RIGHTMOST of the equivalent placements (the core is the same
        at both ends, so both boundaries can sit anywhere within one core length; Finddel's record is the leftmost): the
        core copy next to the cargo unit stays with the host flank, the element ends with the core copy that completes
        the tRNA, so the tRNA reaches into the element by the core. The part of the LSR reading frame beyond the element
        is hatched. Under the genes one row per repeat, each copy at its full length WITH the core; the inner copies of
        the two repeats share the core at the internal site.
      3 the four att sites at base resolution, aligned on the core: empty site = host | core | tRNA; element start = host
        | core | element; element end = element | core | tRNA; internal site on the other strand = element end | core |
        element start (the two element ends joined at the core). Arms tinted by what they are.
    THE CORE IS ENLARGED in tiers 1 and 2 (shuai 2026-11-25: "overlap的比例可以稍微改一下，显示更清楚"): 7 bp are 0.15 mm at this
    scale, every core is drawn CWD mm wide, right-anchored at its boundary (centred on the internal site), and the
    figure says so. Nothing else is off scale. Colours: LSR gene = the LSR orange of the gene maps
    (bench/cpr_gene_map_common.py; shuai: "应该和其他基因图一致，橘黄色"), core = the yellow of the hairpin figure, repeats =
    the purple of tree c (LSR unit dark, cargo unit light), tRNA = the green of panel b.
    lean=True (layout elem_top; shuai 2026-12-05: "文字注释太多了，减少。可以适当放进caption"): the same drawing with fewer words. Left to the
    caption: the title, the boundary convention, the heading and the two notes of the sequences, the hatch of the LSR reading frame,
    the identity of the repeats, "drawn enlarged", the "host" marks and the att names; the labels that stay are short. The three
    tiers stand 3.2 mm higher and the sequences closer under the map (no title line, no note line, no heading)."""
    ax.set_xlim(0, W); ax.set_ylim(hmm, 0); ax.axis("off")
    from cpr_gene_map_common import CCOL, LSR as GM_LSR    # the function-class colours of the CPR gene maps
    LSRC, REPC, REPL, CORE, CORET = GM_LSR[1], "#7B3294", "#D9C2EA", "#111111", "white"
    # core = black (2026-11-25): the yellow of the hairpin figure is the "regulation" class of the gene maps, and the
    # cargo genes are coloured by that palette since shuai's "1 2 3 都改" (cargo by function, labels in one row, short title)
    HOSTF, HOSTE, CARGO, TAIL = "#F6F6F6", "#9A9A9A", "#DDDDDD", "#F9D9BF"
    n, fl, core = int(M.element_len), int(M.flank_drawn), int(M.att_core_measured_bp)
    bL, bR = int(M.rightmost_start), int(M.rightmost_end) + 1      # first base of the element / first base after it (rightmost placement)
    site = int(M.internal_site_after)                             # the inverted core = site - core + 1 .. site
    xa, xb = 14.0, 172.0
    k = (xb - xa) / (n + 2 * fl)                           # mm per bp
    X = lambda pos: xa + (pos - (1 - fl)) * k              # noqa: E731  tier 2: left edge of base pos
    CWD = 1.0                                              # drawn width of a core, mm
    xi = (X(site - core + 1) + X(site + 1)) / 2            # the internal site = the middle of the inverted core
    xins = (X(bL) + X(bR)) / 2                             # tier 1: the insertion site, above the middle of the element
    XL = lambda pos: xins - CWD + (pos - 1) * k            # noqa: E731  tier 1, host before the core (pos <= 0)
    XR = lambda pos: xins + (pos - bR) * k                 # noqa: E731  tier 1, from the first base after the core on
    ye, he = 9.4, 1.5                                      # tier 1: the track, half height of a gene
    yb, yp, ym, hg = 22.4, 27.8, 32.0, 1.8                 # tier 2: unit brackets, forward lane, reverse lane, half height of a gene
    yr, hr, dr = 36.2, 1.0, 3.3                            # repeat rows: the cargo unit's pair at yr, the LSR unit's at yr + dr
    if lean:                                               # no title line over tier 1
        ye, yb, yp, ym, yr = ye - 3.2, yb - 3.2, yp - 3.2 + 2.6, ym - 3.2 + 2.6, yr - 3.2 + 2.6      # 7 pt: the gene labels need 2.6 mm more between bracket and lane
    fs = PF.TEXT_PT
    old_hatch = plt.rcParams["hatch.linewidth"]
    plt.rcParams["hatch.linewidth"] = 0.5

    def shape(x0, x1, strand, yc, hh, fc, ec, z=3, lw=0.4, tip=True, **kw):
        t = min(1.3, 0.45 * (x1 - x0)) if tip else 0.0
        if strand == "+" and tip:
            pts = [(x0, yc - hh), (x1 - t, yc - hh), (x1, yc), (x1 - t, yc + hh), (x0, yc + hh)]
        elif strand == "-" and tip:
            pts = [(x1, yc - hh), (x0 + t, yc - hh), (x0, yc), (x0 + t, yc + hh), (x1, yc + hh)]
        else:
            pts = [(x0, yc - hh), (x1, yc - hh), (x1, yc + hh), (x0, yc + hh)]
        pg = Polygon(pts, closed=True, fc=fc, ec=ec, lw=lw, zorder=z, joinstyle="miter", **kw)
        ax.add_patch(pg)
        return pg

    def part(pg, x0, x1, yc, hh, **kw):                    # the same outline again, only between x0 and x1 (core, host-encoded tail)
        q = Polygon(pg.get_xy(), closed=True, joinstyle="miter", **kw)
        ax.add_patch(q)
        q.set_clip_path(Rectangle((x0, yc - hh - 1), x1 - x0, 2 * hh + 2, transform=ax.transData))

    def corebox(x0, x1, yc, hh, z=6):
        ax.add_patch(Rectangle((x0, yc - hh), x1 - x0, 2 * hh, fc=CORE, ec=CORE, lw=0.3, zorder=z))
    G = FE[FE.feature.isin(["host gene", "cargo gene", "LSR gene", "tRNA"])]
    T = FE[FE.feature == "tRNA"].iloc[0]

    # ---- tier 1: the empty site
    ax.plot([XL(1 - fl), XR(n + fl + 1)], [ye, ye], color="#8A8A8A", lw=0.7, zorder=1, solid_capstyle="butt")
    for g in G[G.feature == "host gene"].itertuples():
        if g.end <= 0:
            x0, x1 = XL(max(g.start, 1 - fl)), XL(g.end + 1)
        else:
            x0, x1 = XR(g.start), XR(min(g.end, n + fl) + 1)
        shape(x0, x1, g.strand, ye, he, HOSTF, HOSTE, tip=not (g.start < 1 - fl or g.end > n + fl))
    pg = shape(xins - CWD, XR(T.end + 1), T.strand, ye, he, TRNA_C, INK, z=4)
    part(pg, xins - CWD, xins, ye, he, fc=CORE, ec=INK, lw=0.4, zorder=5)
    ax.plot([xins, xins], [ye - he - 1.6, ye + he + 0.7], color=INK, lw=0.7, ls=(0, (3, 2)), zorder=7)
    ax.text(xins - 0.8, ye - he - 0.5, "insertion site", ha="right", va="bottom", fontsize=fs, color=INK)
    # lean: the tRNA name bold in the tRNA colour, as the tRNA labels of Figures 4 and 5 (shuai 2026-12-17: one text style over the main figures)
    ax.text(xins + 0.8, ye - he - 0.5, T.label, ha="left", va="bottom", fontsize=fs, color=TRNA_C, fontweight="bold" if lean else "normal")
    r_e = M.reads_empty_site if pd.notna(M.reads_empty_site) else M.reads_without_the_element
    if not lean:                                           # lean: the two read counts are in the caption (shuai 2026-12-10: "删除这个")
        ax.text(xa, ye, f"without the element (empty site): {int(r_e)} reads", ha="left", va="center", fontsize=PF.TEXT_PT, color=INK)
    ax.add_patch(Polygon([(xins, ye + he + 0.9), (X(bL), yb - 2.6), (X(bR), yb - 2.6)], closed=True, fc="#F4F4F4", ec="none", zorder=0))
    for xt in (X(bL), X(bR)):                              # the insertion site opens into the two element boundaries
        ax.plot([xins, xt], [ye + he + 0.9, yb - 2.6], color="#8A8A8A", lw=0.4, ls=(0, (1, 1.2)), zorder=1)
    kx = XR(n + fl + 1) + 9.0                              # key and the two conventions, right of the empty site
    ky = ye - 3.0 if lean else ye                          # lean: no hatch line, the function classes follow the core line
    corebox(kx, kx + 2.2, ky if lean else ye - 1.5, 0.7)
    ax.text(kx + 3.0, ky if lean else ye - 1.5, f"att core, {core} bp" if lean else f"att core, {core} bp (drawn enlarged)", ha="left", va="center", fontsize=PF.TEXT_PT, color=INK)
    if not lean:
        ax.add_patch(Rectangle((kx, ye + 0.2), 2.2, 1.4, fc=TAIL, ec=LSRC, lw=0.3, hatch="//////"))
        ax.text(kx + 3.0, ye + 0.9, "LSR reading frame past the element end", ha="left", va="center", fontsize=PF.TEXT_PT, color=INK)
    CG = FE[FE.feature == "cargo gene"]
    fcl = [c for c in CCOL if "function_class" in FE and (CG.function_class == c).any()]
    for q, c in enumerate(fcl):                            # the function classes of the cargo genes present
        ax.add_patch(Rectangle((kx, ky + 2.5 + 3.0 * q), 2.2, 1.4, fc=CCOL[c], ec=INK, lw=0.3))
        ax.text(kx + 3.0, ky + 3.2 + 3.0 * q, c.split(" (")[0], ha="left", va="center", fontsize=PF.TEXT_PT, color=INK)

    # ---- tier 2: the genome with the element, to scale
    rw = [M.reads_through_the_element, M.reads_across_the_start_only, M.reads_across_the_end_only]
    if not lean and all(pd.notna(v) for v in rw):
        ax.text(xa, yb - 5.2, f"with the element: {int(sum(rw))} reads", ha="left", va="center", fontsize=PF.TEXT_PT, color=INK)
    ax.plot([xa, xb], [(yp + ym) / 2] * 2, color="#8A8A8A", lw=0.7, zorder=1, solid_capstyle="butt")
    glab = []                                              # the cargo gene labels: one row above the lane, spread when they touch
    for g in G.itertuples():
        yc = yp if g.strand == "+" else ym
        x0, x1 = X(max(g.start, 1 - fl)), X(min(g.end, n + fl) + 1)
        whole = not (g.start < 1 - fl or g.end > n + fl)
        if g.feature == "LSR gene":
            pg = shape(x0, x1, g.strand, yc, hg, LSRC, INK)
            if g.end >= bR:                                # the reading frame beyond the element: host-encoded, hatched
                part(pg, X(bR), x1 + 1, yc, hg, fc=TAIL, ec=LSRC, lw=0.0, hatch="//////", zorder=3.5)
                part(pg, X(bR), x1 + 1, yc, hg, fc="none", ec=INK, lw=0.4, zorder=3.6)
            ax.text((x0 + X(bR)) / 2, yc, "LSR", ha="center", va="center", fontsize=PF.TEXT_PT, color="white", fontweight="bold", zorder=6)
        elif g.feature == "tRNA":
            pg = shape(X(bR) - CWD, x1, g.strand, yc, hg, TRNA_C, INK, z=4)
            part(pg, X(bR) - CWD, X(bR), yc, hg, fc=CORE, ec=INK, lw=0.4, zorder=5)
            ax.text(x1 + 0.9, yc, g.label, ha="left", va="center", fontsize=fs, color=TRNA_C, zorder=6, fontweight="bold" if lean else "normal")
        elif g.feature == "cargo gene":
            fcl_ = getattr(g, "function_class", "")
            shape(x0, x1, g.strand, yc, hg, CCOL.get(fcl_ if isinstance(fcl_, str) else "", CARGO), INK)
            if isinstance(g.label, str) and g.label:
                # the name DRAWN (the source data keep g.label): the ArsR long form ran over the element boundary at 7 pt; the two mer genes
                # as gene names alone, lower-case first letter and italic (shuai 2026-12-10: "merC merA 首字母小写，并且斜体", then "只留 merA，去掉
                # mercuric reductase"). ArsR regulator and peroxiredoxin are protein families (Pfam HTH_5, AhpC-TSA), not genes: upright.
                glab.append([(x0 + x1) / 2, {"ArsR-type regulator": "ArsR regulator", "mercuric reductase MerA": r"$\mathit{merA}$",
                                             "MerC": r"$\mathit{merC}$"}.get(g.label, g.label), yc])
        else:
            shape(x0, x1, g.strand, yc, hg, HOSTF, HOSTE, tip=whole)
    glab.sort()
    rend = ax.figure.canvas.get_renderer()
    tx = [ax.text(xc_, yp - hg - 0.6, t, ha="center", va="bottom", fontsize=fs, color=INK, zorder=6) for xc_, t, _ in glab]
    wd = [t.get_window_extent(rend).width / ax.figure.dpi * 25.4 for t in tx]      # rendered width, mm
    for _ in range(50):                                    # push neighbours apart until 1.5 mm lie between them
        for q in range(len(glab) - 1):
            ov = (glab[q][0] + wd[q] / 2 + 1.5) - (glab[q + 1][0] - wd[q + 1] / 2)
            if ov > 0.01:
                glab[q][0] -= ov / 2; glab[q + 1][0] += ov / 2
    for t, (xc_, _, _) in zip(tx, glab):
        t.set_x(xc_)
    # the repeats, each copy at its full length with the core; drawn extent = true extent, stretched to the enlarged core
    R = FE[FE.feature == "repeat copy"]
    WC = FE[FE.feature == "repeat copy with the core"]
    CX = {"start": (X(bL) - CWD, X(bL)), "site": (xi - CWD / 2, xi + CWD / 2), "end": (X(bR) - CWD, X(bR))}   # the three cores as drawn

    def cores_of(q):
        o = []
        if q.start <= 1 and q.end >= core:
            o.append(CX["start"])
        if q.start <= site - core + 1 and q.end >= site:
            o.append(CX["site"])
        if q.start <= n + 1 and q.end >= n + core:
            o.append(CX["end"])
        return o
    for lv, (unit, fc) in enumerate((("cargo unit", REPL), ("LSR unit", REPC))):
        c = WC[WC.name.str.startswith(unit)] if WC.name.str.startswith(unit).any() else R[R.name.str.startswith(unit)]
        c = c.sort_values("start")
        yy = yr + dr * lv
        ext = []
        for q in c.itertuples():
            cs = cores_of(q)
            x0 = min([X(max(q.start, bL if q.start <= 1 else q.start))] + [v[0] for v in cs])
            x1 = max([X(min(q.end, site - core if False else q.end) + 1)] + [v[1] for v in cs]) if not (q.end == site) else cs[-1][1]
            if q.start == site - core + 1:
                x0 = cs[0][0]
            shape(x0, x1, q.strand, yy, hr, fc, REPC, z=5, lw=0.5)
            for c0, c1 in cs:
                corebox(c0, c1, yy, hr)
            ext.append((x0, x1))
        ax.plot([ext[0][1], ext[1][0]], [yy, yy], color=REPC, lw=0.5, zorder=2)                         # the pair
        lab = f"inverted repeat of the {unit}: 2 x {int(c.repeat_bp.iloc[0])} bp, {c.identity_measured.iloc[0]:.0f} % identical"
        if lean:
            lab = f"inverted repeat, 2 x {int(c.repeat_bp.iloc[0])} bp"
        if len(lab) * 1.25 < ext[1][0] - ext[0][1] - 3:     # between the two copies when it fits, else left of the pair (that row is free there)
            ax.text((ext[0][1] + ext[1][0]) / 2, yy, lab, ha="center", va="center", fontsize=PF.TEXT_PT, color=REPC, zorder=3, bbox=dict(fc="white", ec="none", pad=0.6))
        else:
            ax.text(ext[0][0] - 1.0, yy, lab, ha="right", va="center", fontsize=PF.TEXT_PT, color=REPC, zorder=3, bbox=dict(fc="white", ec="none", pad=0.6))
    # units, boundaries, internal site
    # lean (shuai 2026-12-10: "不要叫cargo unit，叫block 1 block 2"): the two units are named block 1 (cargo) and block 2 (LSR) on the figure
    for xl, xr, nm, bp in ((X(bL), xi, "block 1" if lean else "cargo unit", site - bL + 1), (xi, X(bR), "block 2" if lean else "LSR unit", bR - 1 - site)):
        ax.plot([xl + 0.4, xl + 0.4, xr - 0.4, xr - 0.4], [yb + 1.0, yb, yb, yb + 1.0], color=INK, lw=0.5, solid_joinstyle="miter")
        ax.text((xl + xr) / 2, yb - 0.6, f"{nm}, {bp / 1000:.1f} kb", ha="center", va="bottom", fontsize=PF.TEXT_PT, color=INK)
    yend = yr + dr + hr + 0.7
    for xt in (X(bL), X(bR)):
        ax.plot([xt, xt], [yb - 2.6, yend], color=INK, lw=0.6, ls=(0, (3, 2)), zorder=7)
    ax.plot([xi, xi], [yb - 0.6, yend], color=INK, lw=0.5, ls=(0, (1, 1.5)), zorder=7)
    ax.text(xi, yb - 3.1, "internal site", ha="center", va="bottom", fontsize=PF.TEXT_PT, color=INK if lean else MUTED)   # lean: ink, as "insertion site"
    if not lean:
        for xc in ((xa + X(bL)) / 2, (X(bR) + xb) / 2):
            ax.text(xc, yr + dr / 2, "host", ha="center", va="center", fontsize=PF.TEXT_PT, color=MUTED)
        ax.text(xa, yend + 1.5, "element boundaries: the rightmost of the equivalent placements", ha="left", va="center", fontsize=PF.TEXT_PT, color=MUTED)
    if not lean:                                           # lean: no scale bar (shuai 2026-12-10); the unit lengths over the brackets give the scale
        sb = 500
        ax.plot([xb - sb * k, xb], [yend] * 2, color=INK, lw=0.9, solid_capstyle="butt")
        ax.text(xb - sb * k / 2, yend - 0.5, f"{sb} bp", ha="center", va="bottom", fontsize=PF.TEXT_PT, color=INK)
    if not lean:
        ax.text(xa - 5.5, 1.2, f"A CPR LSR element at {M.tRNA}, to scale", ha="left", va="top", fontsize=PF.TEXT_PT, color=INK)
    plt.rcParams["hatch.linewidth"] = old_hatch
    if A is None:
        return
    # ---- tier 3: the att sites at base resolution, aligned on the core
    fq = PF.TEXT_PT
    cw = 2.0                                               # one column per base, mm (Arial G at 7 pt is 1.9 mm); no monospace font: one centred character per column
    TINT = {"host": ("#E6E6E6", INK), "tRNA": ("#BFE3C9", INK), "element start": (REPL, INK), "element end": (REPC, "white")}
    NAME = {"empty site": "empty site (attB)", "element start": "element start (attL)", "element end": "element end (attR)",
            "internal site": "internal site, other strand"}
    if lean:                                               # shuai 2026-12-10: "element" reads "InDel" (written "indel" since 2026-12-18, shuai: "InDel改为indel") in the row names and in the key of the tints
        NAME = {k_: k_.replace("element", "indel") for k_ in NAME}
    y0, dy, hrow = yend + (5.0 if lean else 7.8), 3.1, 1.35
    na = len(A.left_seq.iloc[0])
    xs = 64.0                                              # left edge of the alignment
    gap = 0.5
    xc0 = xs + na * cw + gap                               # left edge of the core column
    if not lean:
        ax.text(xa, y0 - 3.1, "The four sites at the bases, aligned on the core", ha="left", va="center", fontsize=PF.TEXT_PT, color=INK)
        ax.text(xc0 + core * cw / 2, y0 - hrow - 0.5, "att core", ha="center", va="bottom", fontsize=PF.TEXT_PT, color=INK)
    for i, r in enumerate(A.itertuples()):
        y = y0 + i * dy
        ax.text(xs - 1.5, y, NAME.get(r.site, r.label), ha="right", va="center", fontsize=PF.TEXT_PT, color=INK)
        for seq, x0_, kind in ((r.left_seq, xs, r.left_kind), (r.core_seq, xc0, "core"), (r.right_seq, xc0 + core * cw + gap, r.right_kind)):
            fc, tc = (CORE, CORET) if kind == "core" else TINT[kind]
            ax.add_patch(Rectangle((x0_, y - hrow), len(seq) * cw, 2 * hrow, fc=fc, ec=INK if kind == "core" else "none", lw=0.3, zorder=2))
            for j, ch in enumerate(seq):
                ax.text(x0_ + (j + 0.5) * cw, y + 0.05, ch, ha="center", va="center", fontsize=fq, color=tc,
                        fontweight="bold" if kind == "core" else "normal", zorder=3)
        if pd.notna(r.trna_first_core_base) and str(r.trna_first_core_base) != "":      # the tRNA reaches into the core
            t0 = int(float(r.trna_first_core_base))
            ax.plot([xc0 + t0 * cw, xc0 + core * cw], [y + hrow - 0.2] * 2, color="#5FD08A", lw=1.0, solid_capstyle="butt", zorder=4)   # inside the core box
        xe_ = xc0 + core * cw + gap + len(r.right_seq) * cw + 1.5
        has_t = pd.notna(r.trna_first_core_base) and str(r.trna_first_core_base) != ""
        note = ""
        if r.site == "empty site" and has_t:               # how much of the core is tRNA
            nt = core - int(float(r.trna_first_core_base))
            note = f"green line: the last {nt} bases of the tRNA are in the core"
        elif r.site == "internal site":
            note = "= the two element ends joined at the core"
        if not lean:
            ax.text(xe_, y, note, ha="left", va="center", fontsize=PF.TEXT_PT, color=MUTED)
    yl = y0 + len(A) * dy + 0.5                            # the key of the tints, one line under the alignment
    xk = xs
    for lab, kind in ((("host", "host"), ("tRNA", "tRNA"), ("indel start", "element start"), ("indel end", "element end")) if lean else
                      (("host", "host"), ("tRNA, 3' end", "tRNA"),
                       ("element start (cargo-unit repeat)", "element start"), ("element end (LSR-unit repeat)", "element end"))):
        ax.add_patch(Rectangle((xk, yl - 0.75), 2.2, 1.5, fc=TINT[kind][0], ec="none"))
        ax.text(xk + 2.9, yl, lab, ha="left", va="center", fontsize=PF.TEXT_PT, color=INK)
        xk += 2.9 + len(lab) * 1.3 + 3.5


def draw_tree(fig, axbox, letter, letter_xy, legend_xy):
    """The LSR tree with its two rings and the two legends (host, integration site); returns (tips, is_cpr). Shared by
    both layouts; legend_xy = [(x, y) of the host legend, (x, y) of the site legend] in mm from the top left."""
    tips = pd.read_csv(f"{D}/fig3_lsr_tree_tips.csv").fillna("")
    treefile = a.tree_nwk or f"{D}/fig3_lsr_tree.rooted.nwk"
    tips = tips[tips.in_tree == 1].set_index("tip") if not a.tree_nwk else tips.set_index("tip")

    def parse(t):
        pos = 0

        def node():
            nonlocal pos
            ch = []
            if t[pos] == "(":
                pos += 1
                while True:
                    ch.append(node())
                    if t[pos] == ",":
                        pos += 1
                        continue
                    if t[pos] == ")":
                        pos += 1
                        break
            m = re.match(r"('[^']*'|[^,():;]*)", t[pos:])
            name = m.group(1).strip("'")
            pos += m.end()
            ln = 0.0
            if pos < len(t) and t[pos] == ":":
                m = re.match(r":([0-9.eE+-]+)", t[pos:])
                ln = float(m.group(1))
                pos += m.end()
            return dict(ch=ch, name=name, len=ln)
        return node()

    root = parse(open(treefile).read().strip())
    if a.tree_nwk:                                     # the tips drawn = the tip table's rows that are in this tree
        leaves = set()
        stack = [root]
        while stack:
            n = stack.pop()
            stack.extend(n["ch"]) if n["ch"] else leaves.add(n["name"])
        tips = tips.loc[[t for t in tips.index if t in leaves]]
    is_cpr = tips.host_group == "CPR"
    SPAN, START = 350.0, 95.0

    def prep(n, r0):
        n["r"] = r0 + n["len"]
        if not n["ch"]:
            n["tips"] = [n["name"]]
        else:
            for c in n["ch"]:
                prep(c, n["r"])
            n["ch"].sort(key=lambda c: len(c["tips"]))               # ladderize
            n["tips"] = [t for c in n["ch"] for t in c["tips"]]
        n["cpr"] = all(is_cpr[t] for t in n["tips"])

    root["len"] = 0.0
    prep(root, 0.0)
    order = root["tips"]
    assert set(order) == set(tips.index), "tree tips and the tip table differ"
    step = SPAN / len(order)
    ang = {t: START - (i + 0.5) * step for i, t in enumerate(order)}
    rm, tipr = [0.0], {}

    def place(n):
        if not n["ch"]:
            n["a"] = ang[n["name"]]; tipr[n["name"]] = n["r"]
            rm[0] = max(rm[0], n["r"])
        else:
            for c in n["ch"]:
                place(c)
            n["a"] = sum(c["a"] for c in n["ch"]) / len(n["ch"])

    place(root)
    rmax = rm[0]
    ax = fig.add_axes(axbox); panel(fig, letter, *letter_xy)
    ax.set_aspect("equal"); ax.axis("off")
    xy = lambda r, an: (r * math.cos(math.radians(an)), r * math.sin(math.radians(an)))  # noqa: E731
    CPRC, OTHC = GROUP_COLORS["CPR"], "#3A3A3A"

    def draw(n):
        for c in n["ch"]:
            (x0, y0), (x1, y1) = xy(n["r"], c["a"]), xy(c["r"], c["a"])
            ax.plot([x0, x1], [y0, y1], color=CPRC if c["cpr"] else OTHC, lw=0.55, solid_capstyle="round", zorder=3 if c["cpr"] else 2)
            draw(c)
        if n["ch"]:
            a0, a1 = min(c["a"] for c in n["ch"]), max(c["a"] for c in n["ch"])
            pts = [xy(n["r"], a0 + (a1 - a0) * k / 40) for k in range(41)]
            ax.plot([p[0] for p in pts], [p[1] for p in pts], color=CPRC if n["cpr"] else OTHC, lw=0.55, zorder=3 if n["cpr"] else 2)

    draw(root)
    sup = []                                           # internal nodes with IQ-TREE labels "SH-aLRT/UFBoot": UFBoot >= 95 and SH >= 80

    def strong(n):
        m = re.fullmatch(r"([0-9.]+)/([0-9.]+)", n["name"]) if n["ch"] else None
        if m and float(m.group(2)) >= 95 and float(m.group(1)) >= 80 and n is not root:
            sup.append(xy(n["r"], (min(c["a"] for c in n["ch"]) + max(c["a"] for c in n["ch"])) / 2))
        for c in n["ch"]:
            strong(c)

    strong(root)
    if sup:
        ax.scatter([p[0] for p in sup], [p[1] for p in sup], s=1.1 ** 2 * 0.785, color="#555555", lw=0, zorder=5)
    r1, w = rmax * 1.03, rmax * 0.07
    for t in order:
        an = ang[t]
        (x0, y0), (x1, y1) = xy(tipr[t], an), xy(r1, an)
        ax.plot([x0, x1], [y0, y1], color="#F3D9C8" if is_cpr[t] else "#ECECEC", lw=0.3, zorder=1)
        ax.add_patch(Wedge((0, 0), r1 + w, an - step / 2, an + step / 2, width=w, color=GCOL[tips.host_group[t]], lw=0))
        ax.add_patch(Wedge((0, 0), r1 + 2.15 * w, an - step / 2, an + step / 2, width=w, color=SITE_COL[tips.site_type[t]], lw=0))
    lim = r1 + 2.3 * w
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.plot([-lim * 0.98, -lim * 0.98 + 0.5], [-lim * 0.97, -lim * 0.97], color=INK, lw=0.8)
    ax.text(-lim * 0.98 + 0.55, -lim * 0.97, "0.5", ha="left", va="center", fontsize=PF.TEXT_PT)
    hg = [g for g in GROUPS + ["mixed"] if (tips.host_group == g).any()]
    lab = {**GROUP_LABEL, **dict(x.split("=", 1) for x in a.host_label)}
    assert set(lab) == set(GROUP_LABEL), f"--host-label: unknown host group in {a.host_label}"
    h1 = [Patch(color=GCOL[g], label=f"{lab[g]} ({int((tips.host_group == g).sum())})") for g in hg]
    h2 = [Patch(color=SITE_COL[k], label=f"{k} ({int((tips.site_type == k).sum())})") for k in SITE_COL]
    kw = dict(frameon=False, handlelength=0.9, handletextpad=0.4, labelspacing=0.25, borderaxespad=0.0, title_fontsize=PF.TEXT_PT,
             fontsize=PF.TEXT_PT, alignment="left")                     # the legend of Figure 2 b
    (LX, LY), (LX2, LY2) = legend_xy
    fig.legend(handles=h1, title="host (inner ring)", loc="upper left", bbox_to_anchor=(LX / W, 1 - LY / H), **kw)
    fig.legend(handles=h2, title="integration site (outer ring)", loc="upper left", bbox_to_anchor=(LX2 / W, 1 - LY2 / H), **kw)
    if sup:
        fig.legend(handles=[Line2D([], [], marker="o", ls="", color="#555555", markersize=1.1 * 1.2, markeredgewidth=0,
                                   label="UFBoot \u2265 95 and SH-aLRT \u2265 80")],
                   loc="upper left", bbox_to_anchor=(DOT_XY[0] / W, 1 - DOT_XY[1] / H), **kw)
    return tips, is_cpr

DOT_XY = (2.0, 2.0)                                     # mm from the top left: the support-dot legend (supp_tree, IQ-TREE labels), in the empty page corner

# ================================================================================================ layout "supp_tree"
# The LSR tree of all habitats (panel c of the sections layout until 2026-11-19), alone, as a supplementary figure.
if a.layout == "supp_tree":
    fig = plt.figure(figsize=(W * MM, H * MM))
    tips, is_cpr = draw_tree(fig, box(2, 2, 116, 116), "", (1, 1.5), [(14, 119), (66, 119)])
    for ext in ("pdf", "png"):
        PF.assert_text_sizes(fig); fig.savefig(f"{D}/fig3_supp4_lsr_tree_all_habitats{a.tag}.{ext}", dpi=600)
    plt.close(fig)
    if a.repo_copy:
        os.makedirs(a.repo_copy, exist_ok=True)
        for ext in ("pdf", "png"):
            shutil.copy(f"{D}/fig3_supp4_lsr_tree_all_habitats{a.tag}.{ext}", a.repo_copy)
    print("figure:", f"{D}/fig3_supp4_lsr_tree_all_habitats{a.tag}.pdf", f"{D}/fig3_supp4_lsr_tree_all_habitats{a.tag}.png")
    print(f"{len(tips)} tips;", tips.host_group.value_counts().to_dict(), tips.site_type.value_counts().to_dict(),
          "CPR tips at a tRNA 3' end:", int(((tips.host_group == 'CPR') & (tips.site_type == "tRNA 3' end")).sum()), "of", int(is_cpr.sum()))
    sys.exit(0)

# ================================================================================================= layout "sections"
# Figure A, "LSRs dominate in CPR, and the CPR LSR elements are special" (2026-11-18). Left column a, b (the share at a
# tRNA 3' end + the tRNA isotypes); right the LSR tree c; under both the row d (LOOT RNA), e (the inverted repeats
# per host group). Until 2026-11-20 d stood under b on a page of 128 mm; with e the two "found in CPR only" panels form
# one row at the same x scale and bar pitch, and a, b take the height of the tree and its legends.
if a.layout == "sections":
    fig = plt.figure(figsize=(W * MM, H * MM))
    T = pd.read_csv(f"{D}/fig3_tests.tsv", sep="\t").set_index("test")
    LX0, LXW = 29.0, 36.0                                  # mm: left edge and width of the axes of the left column
    SY = 129.0                                             # mm: top of the schematic d (under the left column and the tree's legends)
    DY = 154.0                                             # mm: top of the row e, f
    RP = 3.2                                               # mm per bar of e and f
    ptxt = lambda x, y, p, what: fig.text(x / W, 1 - y / H, f"{what}: {pval(p)}", fontsize=PF.TEXT_PT, ha="left", va="top", color=INK)  # noqa: E731

    # ---------------------------------------------------------------------------------------------- a
    SEC = ["CPR", "bacteria (other)", "DPANN", "archaea (other)"]
    pa = pd.read_csv(f"{D}/fig3_panel_a.csv").set_index("host_group").reindex(SEC)
    panel(fig, "a", 1, 1.5)
    hl = [Patch(fc=MOB_COL[k], ec=INK, lw=0.3, label={"LSR": "LSR"}.get(k, MOB_LABEL[k])) for k in MOB_COL]
    fig.legend(handles=hl, loc="upper left", bbox_to_anchor=(7 / W, 1 - 1.0 / H), ncol=3, frameon=False, handlelength=0.9,
               handletextpad=0.4, columnspacing=1.0, borderaxespad=0.0, fontsize=PF.TEXT_PT)
    t = T.loc["LSR among the LSR + tyrosine recombinase elements"]
    ptxt(LX0, 5.8, t.p_fisher_two_sided, "CPR vs other bacteria, LSR among LSR + tyrosine")
    ax = fig.add_axes(box(LX0, 10, LXW, 20))
    for y, g in enumerate(SEC):
        n = pa.loc[g, "elements"]
        left = 0.0
        for k in MOB_COL:
            v = pa.loc[g, k]
            wv = 100 * v / n
            if wv > 0:
                ax.barh(y, wv, left=left, height=0.72, color=MOB_COL[k], edgecolor=INK, linewidth=0.3)
                if wv >= 9:
                    ax.text(left + wv / 2, y, str(int(v)), ha="center", va="center", fontsize=PF.TEXT_PT,
                            color="white" if k == "LSR" else INK)
            left += wv
    ax.set_yticks(range(len(SEC))); ax.set_yticklabels([f"{GROUP_LABEL[g]} ({int(pa.loc[g, 'elements'])})" for g in SEC])
    ax.set_ylim(len(SEC) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100]); ax.tick_params(axis="x", pad=1.5)
    ax.set_xlabel("integrase-carrying elements (%)")

    # ---------------------------------------------------------------------------------------------- b
    pb = pd.read_csv(f"{D}/fig3_panel_b.csv")
    panel(fig, "b", 1, 39.0)
    TRNA_TEST = "LSR elements at a tRNA 3' end"
    t = T.loc[TRNA_TEST]
    ptxt(LX0, 42.0, t.p_fisher_two_sided, "CPR vs other bacteria")
    ax = fig.add_axes(box(LX0, 46, LXW, 10))
    BARS = [("CPR", "CPR"), ("bacteria (other)", "other bacteria")]
    labs = []
    for y, (g, lab) in enumerate(BARS):
        r = pb[(pb.host_group == g) & (pb.mobility_gene == "LSR")].iloc[0]
        dot(ax, 100 * r.share, y, 100 * r.ci_lo, 100 * r.ci_hi, GROUP_COLORS[g])
        labs.append(f"{lab} ({r.elements})")
    ax.set_yticks(range(len(BARS))); ax.set_yticklabels(labs); ax.set_ylim(len(BARS) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100]); ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
    ax.set_xlabel("LSR elements at a tRNA 3' end (%)")
    # the isotypes per tRNA gene: elements at the isotype / mean number of tRNA genes of the isotype in a dereplicated CPR
    # genome. Isotypes with >= 3 elements; all the others (those without an element too) pooled in one grey bar =
    # their elements / their genes per genome (every isotype stays in fig3_panel_b_trna_norm.csv)
    iso = pd.read_csv(f"{D}/fig3_panel_b_trna_norm.csv")
    NT = pd.read_csv(f"{D}/fig3_panel_b_trna_norm_tests.tsv", sep="\t").iloc[0]
    big, small = iso[iso.elements >= 3].sort_values("elements_per_tRNA_gene", ascending=False), iso[iso.elements < 3]
    names = [f"tRNA-{r.isotype} ({r.elements})" for r in big.itertuples()] + [f"{len(small)} other isotypes ({int(small.elements.sum())})"]
    vals = list(big.elements_per_tRNA_gene) + [small.elements.sum() / small.mean_tRNA_genes_per_genome.sum()]
    cols = [TRNA_C] * len(big) + ["#BDBDBD"]
    ax = fig.add_axes(box(LX0, 68, LXW, 2.8 * len(names)))
    yy = np.arange(len(names))
    ax.barh(yy, vals, height=0.66, color=cols, edgecolor=INK, linewidth=0.3, zorder=2)
    for yi, v in zip(yy, vals):
        ax.text(v + max(vals) * 0.03, yi, f"{v:.1f}", va="center", ha="left", fontsize=PF.TEXT_PT, color=INK)
    # no line for an even use of every tRNA gene (drawn first, removed at shuai's word 2026-11-19: "去掉这个虚线吧"); the
    # value, 4.9 elements per gene, and the test stay in fig3_panel_b_trna_norm_tests.tsv
    even = NT.elements_per_tRNA_gene_even_use
    ax.set_yticks(yy); ax.set_yticklabels(names); ax.set_ylim(len(names) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, max(vals) * 1.2); ax.tick_params(axis="x", pad=1.5)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5, integer=True))
    ax.set_xlabel("CPR LSR elements per tRNA gene")

    # ---------------------------------------------------------------------------------------------- c
    # the LSR tree of the CPR LSR elements with the inverted-repeat layout (bench/plot_lsr_ir_tree.py; the tree of all
    # habitats that stood here is --layout supp_tree)
    import plot_lsr_ir_tree as irt  # noqa: E402
    for f in ("lsr_tree.rooted.nwk", "tips.csv", "tip_annotations.csv", "tip_repeats.csv", "pure_clades.csv", "tests.csv", "annotation_tests.csv"):
        shutil.copy(f"{a.ir_tree}/{f}", f"{D}/fig3_panel_c_ir_{f}")
    # the tree in the palette of this figure (shuai 2026-11-19: "给树换一套色，统一颜色"; one colour = one thing): the blue,
    # the two oranges and the green of the standalone tree are LSR / tyrosine recombinase / CPR / tRNA in a, b, d. Inverted
    # repeat purple (dot of a hand-corrected call too), LOOT RNA its red, T4SS genes black to grey, the classes five hues
    # that are none of the above (pairwise CIELAB distance >= 30 among them and to every other colour of the figure)
    # ring 3 (lineage) takes its colours from bench/cpr_names.py (ggKbase groups, 2026-12-18), not from this palette
    TREE_PAL = dict(ir="#7B3294", hand="#7B3294", loot="#B2182B")
    # rings 1 and 2 (shuai 2026-11-19: "加两个 ring，一个是 LSR 是否有 inverted repeat，一个是 cargo 是否有 inverted repeat，颜色显示
    # repeat 长度"): the repeat of the LSR unit and of the cargo unit, coloured by its length (six steps), in place of the one ring
    # "with / without inverted repeat" (a tip is "with" when either ring is coloured)
    P = irt.new_tree_parts(a.ir_tree, TREE_PAL, repeat_rings=True)
    P["tips"].to_csv(f"{D}/fig3_panel_c_ir_tips.csv", index=False)   # the copy of tips.csv above + the ggKbase lineage columns (2026-12-18)
    # the tips are elements of this figure (shuai 2026-11-20: the tree on the 271 elements of a, b, d, e): the tree was built
    # from the release's 274 representative CPR LSR records, the three that are not in the figure have no tip, and the
    # elements of the figure without a tip have no full-length LSR gene inside (fig3_panel_c_ir_elements.csv of
    # bench/fig3_cpr_data.py --only-tree-set lists them)
    _el = pd.read_csv(f"{D}/fig3_elements.csv", low_memory=False)
    CPR_LSR = set(_el[(_el.host_group == "CPR") & (_el.mobility_gene == "LSR")].element)
    _stray = sorted(set(P["repeats"].element) - CPR_LSR)
    assert not _stray, f"tips of panel c that are not CPR LSR elements of the figure: {_stray}"
    panel(fig, "c", 75, 1.5)
    irt.draw_fan(fig.add_axes(box(79, 2, 104, 104)), P["t"], P["rings"], P["pure_tips"], P["hand_tips"], corner_room=False, scale_fs=PF.TEXT_PT,
                 scale_beside=True, ircol=P["ircol"], hand_col=P["hand_col"])
    kw = dict(frameon=False, handlelength=0.9, handletextpad=0.4, labelspacing=0.25, borderaxespad=0.0, title_fontsize=PF.TEXT_PT,
              fontsize=PF.TEXT_PT, alignment="left", loc="upper left")
    # the rings from the inside: 1 repeat of the LSR unit, 2 repeat of the cargo unit, 3 class of the host, 4 T4SS genes in
    # the element, 5 LOOT RNA in the element
    fig.text(80.3 / W, 1 - 108.6 / H, "ring 1: repeat of the LSR unit\nring 2: repeat of the cargo unit", fontsize=PF.TEXT_PT,
             ha="left", va="top", color=INK, linespacing=1.15)
    cax = fig.add_axes(box(80.3, 113.9, 24, 1.5))
    # six steps of repeat length (the first and the last open), the boundaries at the ticks
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=P["rep_norm"], cmap=P["rep_cmap"]), cax=cax, orientation="horizontal", spacing="uniform")
    cb.set_ticks(P["rep_bounds"]); cb.set_ticklabels([str(v) for v in P["rep_bounds"]]); cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=PF.TEXT_PT, length=1.5, width=0.4, pad=1); cb.outline.set_linewidth(0.3)
    fig.text((80.3 + 24 + 1.0) / W, 1 - (113.9 + 0.75) / H, "bp", fontsize=PF.TEXT_PT, ha="left", va="center", color=INK)
    for title, hh, lx, ly in ((None, P["h_ir"], 79.5, 119.3), ("ring 3: lineage", P["h_class"], 109.8, 108), ("ring 4: T4SS genes", P["h_t4ss"], 130.8, 108),
                              ("ring 5: LOOT RNA", P["h_loot"], 154.5, 108)):
        fig.legend(handles=hh, title=title, bbox_to_anchor=(lx / W, 1 - ly / H), **kw)
    IT = P["T"]
    fig.text(155.3 / W, 1 - 118.0 / H, f"repeats on the tree:\n{IT['fitch_steps_observed']} changes, "
             f"{float(IT['fitch_steps_null_mean']):.0f} expected,\n{pval(float(IT['P']))}", fontsize=PF.TEXT_PT, ha="left", va="top", color=INK, linespacing=1.15)

    # ---------------------------------------------------------------------------------------------- d
    # schematic of the two units and their inverted repeats (no data)
    two_unit_schematic(fig.add_axes(box(0, SY, W, DY - SY)), DY - SY)
    panel(fig, "d", 1, SY)

    # ---------------------------------------------------------------------------------------------- f
    # LOOT RNA (the panel "layout of the tRNA-site LSR elements" that stood here was removed, shuai 2026-11-18)
    FX = 93.0
    panel(fig, "f", FX, DY)
    lo = pd.read_csv(a.loot_summary)
    lo = lo[lo.block == "elements"].reset_index(drop=True)
    shutil.copy(a.loot_summary, f"{D}/fig3_panel_e_loot.csv")
    ax = fig.add_axes(box(141, DY + 5, 30, RP * len(lo)))
    for y, r in enumerate(lo.itertuples()):
        ax.barh(y, 100 * r.share, height=0.66, color=GROUP_COLORS[r.host_group], edgecolor=INK, linewidth=0.3)
        ax.text(100 * r.share + 0.7, y, f"{int(r.with_loot)} / {int(r.n)}", va="center", ha="left", fontsize=PF.TEXT_PT, color=INK)
    kind = {"LSR": "LSR", "DDE_IS_transposase": "transposase-only"}
    ax.set_yticks(range(len(lo)))
    ax.set_yticklabels([f"{GROUP_LABEL[r.host_group]} {kind[r.mobility_gene]} elements ({int(r.n)})" for r in lo.itertuples()])
    ax.set_ylim(len(lo) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 30); ax.set_xticks([0, 10, 20, 30]); ax.tick_params(axis="x", pad=1.5)
    ax.set_xlabel("elements with a LOOT RNA (%)")

    # ---------------------------------------------------------------------------------------------- e
    # the two inverted repeats of tree c (LSR unit + cargo unit) outside CPR: the LSR elements and the other elements of
    # every host group, the same elements as a, b, d (shuai 2026-11-20)
    EX = 1.0
    panel(fig, "e", EX, DY)
    ir = pd.read_csv(f"{D}/fig3_panel_e_inverted_repeat.csv").set_index(["set", "host_group"])
    IRT = pd.read_csv(f"{D}/fig3_panel_e_inverted_repeat_tests.tsv", sep="\t").set_index("test")
    ptxt(EX + 6, DY + 0.9, IRT.loc["LSR elements with the two inverted repeats"].p_fisher_two_sided, "CPR vs other bacteria, LSR elements")
    EROWS = [("LSR elements", "CPR"), ("LSR elements", "bacteria (other)"), ("other elements", "CPR"), ("other elements", "bacteria (other)"),
             ("other elements", "DPANN"), ("other elements", "archaea (other)")]
    ekind = {"LSR elements": "LSR", "other elements": "non-LSR"}
    ax = fig.add_axes(box(49, DY + 5, 30, RP * len(EROWS)))
    for y, k in enumerate(EROWS):
        r = ir.loc[k]
        ax.barh(y, 100 * r.share, height=0.66, color=GROUP_COLORS[k[1]], edgecolor=INK, linewidth=0.3)
        ax.text(100 * r.share + 0.7, y, f"{int(r.two_inverted_repeats)} / {int(r.elements):,}", va="center", ha="left", fontsize=PF.TEXT_PT, color=INK)
    ax.set_yticks(range(len(EROWS)))
    ax.set_yticklabels([f"{GROUP_LABEL[g]} {ekind[s]} elements ({int(ir.loc[(s, g), 'elements']):,})" for s, g in EROWS])
    ax.set_ylim(len(EROWS) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 30); ax.set_xticks([0, 10, 20, 30]); ax.tick_params(axis="x", pad=1.5)
    ax.set_xlabel("elements with both inverted repeats (%)")

    for ext in ("pdf", "png"):
        fig.savefig(f"{D}/fig3_cpr_lsr_dominance{a.tag}.{ext}", dpi=600)
    plt.close(fig)
    if a.repo_copy:
        os.makedirs(a.repo_copy, exist_ok=True)
        for ext in ("pdf", "png"):
            shutil.copy(f"{D}/fig3_cpr_lsr_dominance{a.tag}.{ext}", a.repo_copy)
    print("figure:", f"{D}/fig3_cpr_lsr_dominance{a.tag}.pdf", f"{D}/fig3_cpr_lsr_dominance{a.tag}.png")
    print("a: LSR / tyrosine / small serine of elements:", "; ".join(
        f"{GROUP_LABEL[g]} " + " / ".join(str(int(pa.loc[g, c])) for c in MOB_COL) + f" of {int(pa.loc[g, 'elements'])}" for g in SEC),
        "| P(LSR among LSR + tyrosine) =", f"{T.loc['LSR among the LSR + tyrosine recombinase elements'].p_fisher_two_sided:.3g}")
    print("b: at a tRNA 3' end:", "; ".join(f"{GROUP_LABEL[r.host_group]} {r.mobility_gene} {r.at_trna_3prime_end}/{r.elements}" for r in pb.itertuples()
                                           if r.mobility_gene == "LSR"), "| P =", f"{T.loc[TRNA_TEST].p_fisher_two_sided:.3g}")
    print("b, per tRNA gene:", "; ".join(f"{n} {v:.2f}" for n, v in zip(names, vals)), f"| every tRNA gene used alike = {even:.2f};",
          f"{int(NT.genomes)} dereplicated CPR genomes, {NT.mean_tRNA_genes_per_genome:.1f} tRNA genes per genome, P = {NT.p_multinomial:.2g}")
    rp = P["repeats"]
    print("c, rings 1 and 2:", int(rp.lsr_repeat_bp.notna().sum()), "tips with a repeat of the LSR unit,", int(rp.cargo_repeat_bp.notna().sum()),
          "with a repeat of the cargo unit; layouts", rp.layout.value_counts().to_dict())
    print("c:", len(P["repeats"]), "tips, all among the", len(CPR_LSR), "CPR LSR elements of the figure;", len(CPR_LSR) - len(P["repeats"]),
          "elements have no full-length LSR gene inside and no tip")
    print("c:", IT["n_tips"], "tips;", IT["n_with_ir"], "with the inverted repeat,", IT["n_without_ir"], "without; Fitch steps",
          IT["fitch_steps_observed"], "vs", IT["fitch_steps_null_mean"], "P =", IT["P"], "|",
          "; ".join(f"{k}: {r.with_ir} with vs {r.without_ir} without, P = {float(r.fisher_two_sided_P):.2g}" for k, r in P["AT"].iterrows() if r.with_ir))
    print("f:", "; ".join(f"{r.group} {int(r.with_loot)}/{int(r.n)}" for r in lo.itertuples()))
    print("e, with both inverted repeats:", "; ".join(f"{GROUP_LABEL[g]} {ekind[s]} {int(ir.loc[(s, g), 'two_inverted_repeats'])}/{int(ir.loc[(s, g), 'elements'])}"
                                                      for s, g in EROWS),
          "| P(CPR vs other bacteria, LSR elements) =", f"{IRT.loc['LSR elements with the two inverted repeats'].p_fisher_two_sided:.3g}")
    sys.exit(0)


# ================================================================================================== layout "merged"
# Preview (shuai 2026-11-25): a, b, e, f of "sections" as one comparison panel a (four traits, CPR against the other bacteria),
# b = the tRNA isotypes, c = the tree, d = the schematic.
if a.layout in ("merged", "elem_top"):
    # elem_top (shuai 2026-12-05: "把d放在a，a 放在b。把b放进附件"): the same panels in another order, a = the real element at full width
    # on top (merged's d), b = the four shares (merged's a), c = the tree; the tRNA isotypes (merged's b) are not drawn here (they are
    # panel a of bench/plot_fig_cpr_lsr_profile.py --panels supp; in no paper figure since 2026-12-18) and the tree's keys stand in the left
    # column under b instead of under the tree. merged itself is unchanged.
    ET = a.layout == "elem_top"
    NS = ET and a.no_shares                                # Figure 3 since 2026-12-09: a = the element, b = the tree (no shares panel)
    # no shares (shuai 2026-12-22: "panel number太靠边缘了，浪费空间"): the drawing spans 9.5 to 173.7 mm of the 183 mm page, the letters stood alone at 1 mm.
    # The two empty side strips are cut off the saved page (CUT_L, CUT_R mm) and the letters stand 1 mm inside the new left edge, next to the
    # drawing; nothing of the drawing moves or changes size. 7.0 and 7.5 mm as whole pixels of the 600 dpi png (165 and 177), so that the png is
    # the uncut one without its strips, pixel for pixel (the letters apart).
    CUT_L, CUT_R = (165 * 25.4 / 600, 177 * 25.4 / 600) if NS else (0.0, 0.0)
    assert ET or not a.no_shares, "--no-shares belongs to --layout elem_top"
    from scipy.stats import fisher_exact
    fig = plt.figure(figsize=(W * MM, H * MM))
    T = pd.read_csv(f"{D}/fig3_tests.tsv", sep="\t").set_index("test")
    IRT = pd.read_csv(f"{D}/fig3_panel_e_inverted_repeat_tests.tsv", sep="\t").set_index("test")
    LX0, LXW = (4.0, 48.0) if ET else (24.0, 34.0)         # mm: left edge and width of the axes of the shares (elem_top: no row labels, wider bars)
    SY, SH = (1.0, 59.0) if ET else (129.0, 62.4)          # mm: top and height of the real element, to scale (panel d; elem_top: panel a, fewer words)
    Y2 = SY + SH + 5.0                                     # elem_top: top of the row b | c under the element

    def wilson(k, n, z=1.959964):
        ph = k / n
        d = 1 + z * z / n
        c = (ph + z * z / (2 * n)) / d
        h = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / d
        return max(0.0, c - h), min(1.0, c + h)

    # ---- the eight bars: (trait, host group, count, n, source table)
    pa = pd.read_csv(f"{D}/fig3_panel_a.csv").set_index("host_group")
    pb = pd.read_csv(f"{D}/fig3_panel_b.csv")
    ir = pd.read_csv(f"{D}/fig3_panel_e_inverted_repeat.csv").set_index(["set", "host_group"])
    lo = pd.read_csv(a.loot_summary)
    lo = lo[(lo.block == "elements") & (lo.mobility_gene == "LSR")].set_index("host_group")
    GB = [("CPR", "CPR"), ("bacteria (other)", "other bacteria")]
    rows = []
    for g, _ in GB:
        # elem_top says "recombinase-carrying" (shuai 2026-12-05): the denominator is the elements with an LSR, a tyrosine or a small serine recombinase
        rows.append(("LSR among recombinase-carrying elements" if ET else "LSR among integrase-carrying elements", g, int(pa.loc[g, "LSR"]),
                     int(pa.loc[g, "elements"]), "fig3_panel_a.csv"))
    for g, _ in GB:
        r = pb[(pb.host_group == g) & (pb.mobility_gene == "LSR")].iloc[0]
        rows.append(("LSR elements at a tRNA 3' end", g, int(r.at_trna_3prime_end), int(r.elements), "fig3_panel_b.csv"))
    for g, _ in GB:
        rows.append(("LSR elements with both inverted repeats", g, int(ir.loc[("LSR elements", g), "two_inverted_repeats"]),
                     int(ir.loc[("LSR elements", g), "elements"]), "fig3_panel_e_inverted_repeat.csv"))
    for g, _ in GB:
        rows.append(("LSR elements with a LOOT RNA", g, int(lo.loc[g, "with_loot"]), int(lo.loc[g, "n"]), "supp_loot_a_summary.csv (block elements)"))
    TRAITS = list(dict.fromkeys(r[0] for r in rows))
    cnt = {(r[0], r[1]): (r[2], r[3]) for r in rows}
    # Fisher P of CPR against the other bacteria, always on the two plotted bars: traits 2 and 3 as printed by sections
    # (their tests are on these counts); traits 1 and 4 computed here from the counts. Trait 1 is NOT the fig3_tests.tsv
    # row of sections' panel a, which is LSR among LSR + tyrosine (358 / 367 vs 769 / 2,823): the bars here are LSR among
    # all integrase-carrying elements (small serine recombinases in the denominator, 358 / 381 vs 769 / 2,936).
    HERE = "computed here, scipy fisher_exact two-sided on the counts"
    PV = {TRAITS[1]: (T.loc["LSR elements at a tRNA 3' end"].p_fisher_two_sided, "fig3_tests.tsv"),
          TRAITS[2]: (IRT.loc["LSR elements with the two inverted repeats"].p_fisher_two_sided, "fig3_panel_e_inverted_repeat_tests.tsv")}
    for tr in (TRAITS[0], TRAITS[3]):
        (k1, n1), (k2, n2) = cnt[(tr, "CPR")], cnt[(tr, "bacteria (other)")]
        PV[tr] = (fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])[1], HERE)
    out = []
    for r in rows:
        lo_, hi_ = wilson(r[2], r[3])
        out.append(dict(trait=r[0], host_group=r[1], count=r[2], n=r[3], share=r[2] / r[3], ci_lo=lo_, ci_hi=hi_,
                        fisher_p=PV[r[0]][0], source_table=r[4], p_source=PV[r[0]][1]))
    SHARES = f"{D}/fig3_panel_b_shares.csv" if ET else f"{D}/fig3_panel_a_merged.csv"
    pd.DataFrame(out).to_csv(SHARES, index=False)

    if not NS:
        panel(fig, "b" if ET else "a", 1, Y2 if ET else 1.5)
        PITCH = 3
        UH = 3.9                                               # mm per y unit
        top = Y2 + 3.5 if ET else 5.0
        ax = fig.add_axes(box(LX0, top, LXW, UH * (PITCH * len(TRAITS) - 0.4 + 0.2)))
        ytick, ylab = [], []
        for i, tr in enumerate(TRAITS):
            for j, (g, lab) in enumerate(GB):
                y = PITCH * i + j
                k, n = cnt[(tr, g)]
                ax.barh(y, 100 * k / n, height=0.78, color=GROUP_COLORS[g], edgecolor=INK, linewidth=0.3, zorder=2)
                ax.text(100 * k / n + 1.2, y, f"{k:,} / {n:,}", va="center", ha="left", fontsize=PF.TEXT_PT, color=INK)
                ytick.append(y); ylab.append(lab)
            yh = PITCH * i - 0.95
            ax.text(((LX0 if ET else 7) - LX0) / LXW, yh, tr, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=PF.TEXT_PT, color=INK, clip_on=False)
            ax.text(((73 if ET else 70) - LX0) / LXW, yh, pval(PV[tr][0]), transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=PF.TEXT_PT,
                    color=INK, clip_on=False)
        ax.set_yticks(ytick); ax.set_yticklabels(ylab); ax.tick_params(axis="y", length=0, pad=2)
        if ET:
            # shuai 2026-12-05 ("怎么优化一下panel b的显示"): the two groups are named ONCE, in a key (the colours of the bars), instead of on each of
            # the eight rows; the room of the row labels goes to the bars (44 mm for 100 %, 34 before)
            from matplotlib.patches import Patch
            ax.set_yticks([])
            ax.legend(handles=[Patch(fc=GROUP_COLORS[g], ec=INK, lw=0.3, label=lab) for g, lab in GB], loc="lower right", bbox_to_anchor=(1.0, 0.0),
                      frameon=False, fontsize=PF.TEXT_PT, handlelength=1.0, handleheight=0.8, handletextpad=0.5, labelspacing=0.3, borderaxespad=0.3)
        ax.spines["left"].set_visible(False)                   # the trait headings start left of the axes and would cross it
        ax.set_ylim(PITCH * (len(TRAITS) - 1) + 1.5, -1.6)
        ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100]); ax.tick_params(axis="x", pad=1.5)
        ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
        ax.set_xlabel("elements (%)")
    a_bottom = Y2 if NS else top + UH * (PITCH * len(TRAITS) - 0.4 + 0.2)        # no shares: the keys are placed beside the tree (below)

    # ---- b: the isotypes per tRNA gene (unchanged)
    if not ET:
        BY = a_bottom + 11.0
        panel(fig, "b", 1, BY)
        iso = pd.read_csv(f"{D}/fig3_panel_b_trna_norm.csv")
        NT = pd.read_csv(f"{D}/fig3_panel_b_trna_norm_tests.tsv", sep="\t").iloc[0]
        big, small = iso[iso.elements >= 3].sort_values("elements_per_tRNA_gene", ascending=False), iso[iso.elements < 3]
        names = [f"tRNA-{r.isotype} ({r.elements})" for r in big.itertuples()] + [f"{len(small)} other isotypes ({int(small.elements.sum())})"]
        vals = list(big.elements_per_tRNA_gene) + [small.elements.sum() / small.mean_tRNA_genes_per_genome.sum()]
        cols = [TRNA_C] * len(big) + ["#BDBDBD"]
        ax = fig.add_axes(box(LX0 + 5, BY + 2, LXW - 5, 2.8 * len(names)))
        yy = np.arange(len(names))
        ax.barh(yy, vals, height=0.66, color=cols, edgecolor=INK, linewidth=0.3, zorder=2)
        for yi, v in zip(yy, vals):
            ax.text(v + max(vals) * 0.03, yi, f"{v:.1f}", va="center", ha="left", fontsize=PF.TEXT_PT, color=INK)
        ax.set_yticks(yy); ax.set_yticklabels(names); ax.set_ylim(len(names) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
        ax.set_xlim(0, max(vals) * 1.2); ax.tick_params(axis="x", pad=1.5)
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5, integer=True))
        ax.set_xlabel("CPR LSR elements per tRNA gene")

    # ---- c: the tree, exactly as in sections (no table copies written)
    import plot_lsr_ir_tree as irt  # noqa: E402
    # ring 3 (lineage) takes its colours from bench/cpr_names.py (ggKbase groups, 2026-12-18), not from this palette
    TREE_PAL = dict(ir="#7B3294", hand="#7B3294", loot="#B2182B")
    P = irt.new_tree_parts(a.ir_tree, TREE_PAL, repeat_rings=True)
    # source data of ring 3: tips.csv of the tree folder + the ggKbase lineage columns (ggkbase_broad_group = the genome's real group, lineage_drawn = what ring 3 shows;
    # tax_class stays = the GTDB class; the old class_group column is replaced by lineage_drawn)
    MARK = a.mark_ir_clade
    assert not MARK or ET, "--mark-ir-clade belongs to --layout elem_top"
    if MARK:                                               # source data of the marked clade: one column of the tip table, one row of numbers
        P["tips"] = P["tips"].assign(in_ir_clade=P["tips"].protein.isin(P["clade_tips"]).astype(int))
        pd.DataFrame([P["clade_stats"]]).to_csv(f"{D}/fig3_panel_c_ir_clade.csv", index=False)
    P["tips"].to_csv(f"{D}/fig3_panel_c_ir_tips.csv", index=False)
    _el = pd.read_csv(f"{D}/fig3_elements.csv", low_memory=False)
    CPR_LSR = set(_el[(_el.host_group == "CPR") & (_el.mobility_gene == "LSR")].element)
    _stray = sorted(set(P["repeats"].element) - CPR_LSR)
    assert not _stray, f"tips of panel c that are not CPR LSR elements of the figure: {_stray}"
    TY = Y2 if ET else 1.5                                 # top of the tree's row
    panel(fig, "b", 1 + CUT_L, TY) if NS else panel(fig, "c", 75, TY)   # no shares: the letter stands over the keys, which are part of the panel
    # elem_top (shuai 2026-12-05: "删去hand corrected 标注"): no dot at the three hand-checked tips and no key line for it; their repeat
    # states in rings 1 and 2 are unchanged (column hand_corrected of fig3_panel_c_ir_tips.csv)
    if ET:
        P["h_ir"] = [h for h in P["h_ir"] if h.get_label() != "hand-corrected call"]
        # shuai 2026-12-10 ("把两个环对调，ring 1 对 block 1"): ring 1 (innermost) = the repeat of block 1 (the cargo unit), ring 2 = that of block 2 (the LSR unit)
        P["rings"] = [P["rings"][1], P["rings"][0]] + P["rings"][2:]
    # no shares (shuai 2026-12-09: "把树缩小，整页变矮，图例放树左边"): a 90 mm fan, the keys left of it at mid height, the pair centred on the page
    FANX, FAN = (86.0, 90.0) if NS else (79.0, 104.0)
    # the marked clade stands at the left of the fan, its arc centred at 196.6 degrees: where the FastTree tree of 2026-12-21 happened to put it (tips
    # 126 to 241 of 336, counted from 0 degrees) and where its label and the keys were placed. The IQ-TREE tree (2026-12-22) lists the same 116 tips 62
    # degrees earlier, so the fan is turned.
    CLADE_MID = 180.0 * (126 + 241) / 336
    arc = irt.draw_fan(fig.add_axes(box(FANX, TY + 0.5, FAN, FAN)), P["t"], P["rings"], P["pure_tips"], set() if ET else P["hand_tips"], corner_room=False, scale_fs=PF.TEXT_PT,
                       scale_beside=True, ircol=P["ircol"], hand_col=P["hand_col"], clade_tips=P["clade_tips"] if MARK else None,
                       clade_mid=CLADE_MID if MARK else None)
    if MARK:
        # the label of the marked clade: its upper right corner 1.5 mm outside the arc at 225 degrees (lower left of the fan, the free corner between
        # the keys and the scale bar); every other point of the text is then farther from the centre than that corner.
        CS, LAB_A = P["clade_stats"], 225.0
        assert arc["a0"] <= LAB_A <= arc["a1"], f"the label of the clade stands at {LAB_A:g} degrees, the clade spans {arc['a0']:.0f} to {arc['a1']:.0f}"
        rl = arc["r"] / arc["lim"] * FAN / 2 + 1.5         # mm from the centre of the fan
        lx, ly = FANX + FAN / 2 + rl * math.cos(math.radians(LAB_A)), TY + 0.5 + FAN / 2 - rl * math.sin(math.radians(LAB_A))
        fig.text(lx / W, 1 - ly / H, "inverted repeat clade", fontsize=PF.TEXT_PT, ha="right", va="top", color=P["ircol"])   # the name alone (shuai 2026-12-21:
        # "no need so detail"; a second line "107 of 113 LSRs with a repeat" stood here; the numbers are in fig3_panel_c_ir_clade.csv and the caption)
        for h in P["h_ir"]:
            if h.get_label() == "branches of pure clades":
                h.set_label("branches of the inverted repeat clade")
        print("b, the marked clade:", CS)
    kw = dict(frameon=False, handlelength=0.9, handletextpad=0.4, labelspacing=0.25, borderaxespad=0.0, title_fontsize=PF.TEXT_PT,
              fontsize=PF.TEXT_PT, alignment="left", loc="upper left")
    # the keys of the tree: (x, y) in mm of every block. merged: under the tree; elem_top: three columns in the left column under b
    if ET:
        KY = a_bottom + 11.5                               # 7 pt: two rows of keys under b (rings, colour bar, repeat key | class; T4SS | LOOT)
        KX = 0.0
        if NS:                                             # the block of keys is 38 mm high: centred on the fan, 8 mm from the page edge
            KX, KY = 8.0, TY + 0.5 + FAN / 2 - 20.5        # 41 mm since the third key line of 2026-12-17
        # 2026-12-17: the right column 4 mm further right, the ring 1 / ring 2 line is 42.7 mm wide since it names the inverted repeat length
        # shuai 2026-12-17 ("图中标注 含 LSR 基因的是 block 2"): a third line under the two ring lines says which block is block 2, so the colour bar and
        # the keys under it stand one text line (2.9 mm) lower
        KP = dict(rings=(KX + 1.5, KY + 0.6), cbar=(KX + 1.5, KY + 10.7), ir=(KX + 1.0, KY + 16.4), cls=(KX + 48.0, KY - 4.5), t4ss=(KX + 1.0, KY + 25.4),
                  loot=(KX + 44.0, KY + 25.4), test=(KX + 3.8, KY + 21.5))
    else:
        KP = dict(rings=(80.3, 108.6), cbar=(80.3, 113.9), ir=(79.5, 119.3), cls=(109.8, 108), t4ss=(130.8, 108), loot=(154.5, 108),
                  test=(155.3, 118.0))
    # shuai 2026-12-21 ("简化下这个注释，比如 inverted repeat length of block 1 (ring 1) and block 2 (ring2; with LSR)"): elem_top says it in two lines
    # (they were three: "ring 1: inverted repeat length of block 1 / ring 2: ... of block 2 / block 2: the block with the LSR gene"). The two lines stand
    # where the second and third stood (RING_DY = one text line), directly over the colour bar, so that nothing else of the keys moves
    RING_DY = 2.9 if ET else 0.0
    fig.text(KP["rings"][0] / W, 1 - (KP["rings"][1] + RING_DY) / H,
             "inverted repeat length of block 1 (ring 1)\nand block 2 (ring 2; with LSR)" if ET else "ring 1: repeat of the LSR unit\nring 2: repeat of the cargo unit", fontsize=PF.TEXT_PT,
             ha="left", va="top", color=INK, linespacing=1.15)
    CBW = 36.0 if ET else 24.0                          # mm; 7 pt tick labels need 6 mm per bin
    cax = fig.add_axes(box(KP["cbar"][0], KP["cbar"][1], CBW, 1.5))
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=P["rep_norm"], cmap=P["rep_cmap"]), cax=cax, orientation="horizontal", spacing="uniform")
    cb.set_ticks(P["rep_bounds"]); cb.set_ticklabels([str(v) for v in P["rep_bounds"]]); cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=PF.TEXT_PT, length=1.5, width=0.4, pad=1); cb.outline.set_linewidth(0.3)
    fig.text((KP["cbar"][0] + CBW + 1.0) / W, 1 - (KP["cbar"][1] + 0.75) / H, "bp", fontsize=PF.TEXT_PT, ha="left", va="center", color=INK)
    # shuai 2026-12-17 ("CPR的class改为lineage", "for ring 1 and ring 2, we should use inverted repeat length"): in the elem_top layout ring 3 is
    # titled "lineage" (the names were GTDB classes until 2026-12-17, ggKbase groups since 2026-12-18) and the key of rings 1 and 2 says "inverted repeat" in full
    if ET:
        for h in P["h_ir"]:
            if h.get_label() == "no repeat":
                h.set_label("no inverted repeat")
    # shuai 2026-12-18 ("全都换成ggkbase name"): ring 3 = the ggKbase broad group of the genome (cpr_names.shown: the shown groups, else "other CPR"), no longer
    # its GTDB class. The key grows from 6 to up to 9 entries: one column (two columns are 48 mm wide and run into the fan), set 4.5 mm higher
    # (KY - 4.5) so that its last entry clears the title of the ring 5 key below it; no panel, tree or other key moves
    for title, hh, (lx, ly) in ((None, P["h_ir"], KP["ir"]), ("ring 3: lineage", P["h_class"], KP["cls"]), ("ring 4: T4SS genes", P["h_t4ss"], KP["t4ss"]),
                                ("ring 5: LOOT RNA", P["h_loot"], KP["loot"])):
        fig.legend(handles=hh, title=title, bbox_to_anchor=(lx / W, 1 - ly / H), **kw)
    IT = P["T"]
    if ET:                                                 # the test goes to the caption (printed at the end)
        print(f"{'b' if NS else 'c'}, for the caption: repeats on the tree, {IT['fitch_steps_observed']} changes, {float(IT['fitch_steps_null_mean']):.1f} expected, P = {float(IT['P']):.2g}")
    else:
        fig.text(KP["test"][0] / W, 1 - KP["test"][1] / H, f"repeats on the tree:\n{IT['fitch_steps_observed']} changes, "
                 f"{float(IT['fitch_steps_null_mean']):.0f} expected,\n{pval(float(IT['P']))}", fontsize=PF.TEXT_PT, ha="left", va="top", color=INK, linespacing=1.15)

    # ---- d
    # a real element drawn to scale (bench/fig3_cpr_data.py --only-example); the not-to-scale schematic only when no example was built
    if os.path.exists(f"{D}/fig3_panel_d_example_features.csv"):
        jf = f"{D}/fig3_panel_d_example_att.csv"
        real_unit_map(fig.add_axes(box(0, SY, W, SH)), SH, pd.read_csv(f"{D}/fig3_panel_d_example_features.csv"),
                      pd.read_csv(f"{D}/fig3_panel_d_example_meta.csv").iloc[0], pd.read_csv(jf) if os.path.exists(jf) else None, lean=ET)
        print("d: real element", f"{D}/fig3_panel_d_example_features.csv", f"{D}/fig3_panel_d_example_meta.csv")
    else:
        two_unit_schematic(fig.add_axes(box(0, SY, W, SH)), SH)
        print("d: NO example table in --fig-dir, the not-to-scale schematic is drawn")
    panel(fig, "a" if ET else "d", 1 + CUT_L, SY)

    PF.assert_text_sizes(fig)
    STEM = f"{D}/fig3_cpr_lsr_dominance_{a.layout}{'_no_shares' if NS else ''}"
    from matplotlib.transforms import Bbox
    page = Bbox([[CUT_L * MM, 0], [(W - CUT_R) * MM, H * MM]])     # inches; the whole page without the cut strips
    for ext in ("pdf", "png"):
        fig.savefig(f"{STEM}.{ext}", dpi=600, bbox_inches=page if NS else None)
    plt.close(fig)
    print("figure:", f"{STEM}.pdf", f"{STEM}.png", f"({W - CUT_L - CUT_R:.1f} x {H:.1f} mm)" if ET else f"({W:.0f} x {H:.0f} mm)")
    print("source data:", SHARES)
    for r in out:
        print(f"{'not drawn' if NS else 'b' if ET else 'a'}: {r['trait']} | {GROUP_LABEL[r['host_group']]} {r['count']:,} / {r['n']:,} = {100 * r['share']:.1f} % "
              f"(Wilson {100 * r['ci_lo']:.1f}-{100 * r['ci_hi']:.1f}) | P = {r['fisher_p']:.3g} ({r['p_source']})")
    if not ET:
        print("b: left-column bottom (mm):", BY + 2 + 2.8 * len(names) + 8, "; a bottom:", a_bottom)
    sys.exit(0)




fig = plt.figure(figsize=(W * MM, H * MM))
T = pd.read_csv(f"{D}/fig3_tests.tsv", sep="\t").set_index("test")

# ------------------------------------------------------------------------------------------------- a
# The recombinase classes per host group are NOT a panel (shuai 2026-11-13: "panel a is kind of similar to figure 2 d",
# then "go" on dropping it): the text cites Figure 2d; the counts and the test stay in fig3_panel_a.csv / fig3_tests.tsv.
pa = pd.read_csv(f"{D}/fig3_panel_a.csv").set_index("host_group").reindex(GROUPS)
pb = pd.read_csv(f"{D}/fig3_panel_b.csv")
XA, WA = (24.0, 26.0) if CARGO else (27.0, 30.0)     # mm: left edge and width shared by the two axes of panel a
ax = fig.add_axes(box(XA, 6, WA, 7) if CARGO else box(XA, 7, WA, 9)); panel(fig, "a", 1, 1.5)
# two rows (shuai 2026-11-13: "为啥要单独把 DPANN 拿出来", then "a 只画 LSR 的，同时加上 p 就好了"): the LSR elements of CPR
# against the LSR elements of the other bacteria. DPANN and the other archaea have no LSR element; their rows and the
# tyrosine recombinase elements stay in fig3_panel_b.csv.
BARS = [("CPR", "CPR"), ("bacteria (other)", "other bacteria")]
labs = []
for y, (g, lab) in enumerate(BARS):
    r = pb[(pb.host_group == g) & (pb.mobility_gene == "LSR")].iloc[0]
    dot(ax, 100 * r.share, y, 100 * r.ci_lo, 100 * r.ci_hi, GROUP_COLORS[g])
    labs.append(f"{lab} ({r.elements})")
t = T.loc["LSR elements at a tRNA 3' end"]
ax.plot([103, 105, 105, 103], [0, 0, 1, 1], color=INK, lw=0.6, clip_on=False)
ax.text(107, 0.5, pval(t.p_fisher_two_sided), ha="left", va="center", fontsize=PF.TEXT_PT, color=INK)
ax.set_yticks(range(len(BARS))); ax.set_yticklabels(labs); ax.set_ylim(len(BARS) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100]); ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
ax.set_xlabel("LSR elements at a tRNA 3' end (%)")
# the tRNA isotypes of the CPR LSR elements at a tRNA (bars of Figure 2 a)
iso = pd.read_csv(f"{D}/fig3_panel_b_trna.csv")
iso = iso[iso.isotype != "Undet"].reset_index(drop=True)
ax = fig.add_axes(box(XA, 25, WA, 38) if CARGO else box(XA, 29, WA, 46))
yy = np.arange(len(iso))
ax.barh(yy, iso.elements, height=0.66, color=TRNA_C, edgecolor=INK, linewidth=0.3)
for yi, n in zip(yy, iso.elements):
    ax.text(n + iso.elements.max() * 0.03, yi, str(n), va="center", ha="left", fontsize=PF.TEXT_PT, color=INK)
ax.set_yticks(yy); ax.set_yticklabels("tRNA-" + iso.isotype); ax.set_ylim(len(iso) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
ax.set_xlim(0, iso.elements.max() * 1.25); ax.tick_params(axis="x", pad=1.5)
# ticks from the data (0 / 5 / 10 / 15 were written for the 14 elements of the first release; 44 on 2026-11-16)
ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4, integer=True))
ax.set_xlabel("CPR LSR elements at the tRNA")

# ------------------------------------------------------------------------------------------------- b: the LSR tree
tips, is_cpr = draw_tree(fig, box(66, 1.5, 69, 69) if CARGO else box(89, 3, 93, 93), "b", (63 if CARGO else 84, 1.5),
                         [(139, 22) if CARGO else (62, 65), (139, 34) if CARGO else (62, 77)])

# ------------------------------------------------------------------------------------------------- c: the modules
# shuai 2026-11-13: "figure 3，怎么没有放 synteny 示意图？风格参考 figure 1": the schematic of the tRNA-Glu(TTC) site in the
# style of the walks of Figure 1 (bench/plot_fig1.py panel d): one row per observed arrangement, every part a rounded
# box of fixed size (NOT to scale; tint fill, outline in the hue), the total length at the right. A module box holds
# its LSR gene at the end next to the tRNA, pointing 5' -> 3'; the tRNA box carries its 5' and 3' end; a triangle = a
# copy of the tRNA 3' end at the far end of a module. The gene map to scale is the supplementary figure.
md = pd.read_csv(f"{D}/fig3_panel_d_modules.csv")
# one colour = one thing over the figure: the tRNA in the green of panel a and of the tree's outer ring; module C in
# olive, not in the pink that is "inside a gene" in the tree
SEGC = {"host": ("#EDEDED", "#8C8C8C"), "tRNA": ("#D5E8DA", TRNA_C), "A": ("#FBE8C2", "#E69F00"), "B": ("#E3D9F0", "#7E57A5"),
        "C": ("#ECEDCB", "#8A8A2B"), "D": ("#DCEAF7", "#56B4E9")}
CW = 112.0                                            # mm, width of the schematic
CWA = 181.0 if CARGO else CW                          # the axes: the key sits to the right of the rows in the cargo layout
ax = fig.add_axes(box(1, ETOP + 3, CWA, CH)); panel(fig, "c", 1, ETOP)
ax.set_xlim(0, CWA); ax.set_ylim(CH, 0); ax.axis("off")
ROW, BH, X0 = 6.3, 4.3, 19.0
WH, WT, WM, GAP = 10.0, 15.0, 24.0, 0.7              # widths: host, tRNA, module; gap between boxes


def sbox(x, y, w, key, text="", **kw):
    fc, ec = SEGC[key]
    ax.add_patch(FancyBboxPatch((x, y - BH / 2), w, BH, boxstyle="round,pad=0,rounding_size=0.5", fc=fc, ec=ec, lw=0.7, zorder=2))
    if text:
        ax.text(x + w / 2, y, text, ha="center", va="center", fontsize=PF.TEXT_PT, color=INK, zorder=3, **kw)


nrow = int(md.row.max()) + 1
for k in range(nrow):
    x = md[md.row == k]
    mods = x[x.feature == "module"].sort_values("start_kb")
    y = 5.5 + k * ROW
    ax.text(X0 - 2.0, y, " + ".join(mods.name) if len(mods) else "empty site", ha="right", va="center", fontsize=PF.TEXT_PT, color=INK)
    cx = X0
    sbox(cx, y, WH, "host", "host"); cx += WH + GAP
    sbox(cx, y, WT, "tRNA", "tRNA-Glu")
    if k == 0:
        ax.text(cx + 0.3, y - BH / 2 - 0.5, "5'", ha="left", va="bottom", fontsize=PF.TEXT_PT, color=SEGC["tRNA"][1])
        ax.text(cx + WT - 0.3, y - BH / 2 - 0.5, "3'", ha="right", va="bottom", fontsize=PF.TEXT_PT, color=SEGC["tRNA"][1])
    cx += WT + GAP
    for m in mods.itertuples():
        sbox(cx, y, WM, m.name)
        # the LSR gene of the module: at the end next to the tRNA, its 3' end towards the tRNA
        ax.add_patch(Polygon([(cx + 9.2, y - 1.35), (cx + 2.4, y - 1.35), (cx + 0.9, y), (cx + 2.4, y + 1.35), (cx + 9.2, y + 1.35)],
                             closed=True, fc=MOB_COL["LSR"], ec="none", zorder=4))
        ax.text(cx + 5.5, y, "LSR", ha="center", va="center", fontsize=PF.TEXT_PT, fontweight="bold", color="white", zorder=5)
        ax.text(cx + 16.3, y, m.name, ha="center", va="center", fontsize=PF.TEXT_PT, fontweight="bold", color=INK, zorder=3)
        ax.plot(cx + WM + GAP / 2, y - BH / 2 - 0.75, marker="v", ms=2.6, color=SEGC["tRNA"][1], mec="none", zorder=5)
        cx += WM + GAP
    sbox(cx, y, WH, "host", "host"); cx += WH
    if len(mods):
        ax.text(cx + 2.0, y, f"{mods.length_bp.sum() / 1000:.1f} kb", ha="left", va="center", fontsize=PF.TEXT_PT, color=MUTED)
# the key: under the rows, or (cargo layout) to the right of them
(kx1, ky1), (kx2, ky2) = ((128.0, 5.5 + 2 * ROW), (128.0, 5.5 + 3 * ROW)) if CARGO else ((X0, 5.5 + nrow * ROW - 1.2), (X0 + 34.0, 5.5 + nrow * ROW - 1.2))
ax.plot(kx1 + (3.6 if CARGO else 1.2), ky1, marker="v", ms=2.6, color=SEGC["tRNA"][1], mec="none")
ax.text(kx1 + 2.8 + (4.4 if CARGO else 0), ky1, "copy of the tRNA 3' end", ha="left", va="center", fontsize=PF.TEXT_PT, color=MUTED)
ax.add_patch(Polygon([(kx2 + 6.0, ky2 - 1.0), (kx2 + 2.2, ky2 - 1.0), (kx2 + 1.2, ky2), (kx2 + 2.2, ky2 + 1.0), (kx2 + 6.0, ky2 + 1.0)],
                     closed=True, fc=MOB_COL["LSR"], ec="none"))
ax.text(kx2 + 7.2, ky2, "large serine recombinase gene, 5' to 3'", ha="left", va="center", fontsize=PF.TEXT_PT, color=MUTED)

# ------------------------------------------------------------------------------------------------- e: KEGG BRITE
panel(fig, "d", 1, DTOP) if CARGO else panel(fig, "d", 119, ETOP)
if CARGO:
    # left: what the elements carry, as a volcano plot per kind of element (shuai 2026-11-15: "这个图应该换成差异基因表达那种图").
    # A point = a GO term (biological process, molecular function; merA = a KO); x = log2 of the elements with a gene of the
    # term over the number expected when every element is a window of as many consecutive genes at a random position of its
    # genome; y = -log10 P of that test; coloured = q < 0.05. Points above the y range sit on the top edge as triangles.
    vo = pd.read_csv(f"{D}/fig3_panel_e_volcano.csv").fillna({"label": ""})
    cg = pd.read_csv(f"{D}/fig3_panel_e_cargo.csv")
    YMAX, XL = 56.0, (-6.0, 4.6)
    VSET = [("LSR", MOB_COL["LSR"], "LSR elements", 13.0, {"translation": (-5.8, 34.0, "left"), "biosynthetic process": (-5.8, 54.0, "left")}),
            ("DDE_IS", "#3A3A3A", "transposase-only elements", 84.0,
             {"transposition": (4.5, 50.5, "right"), "translation": (-5.8, 45.0, "left")})]
    for sname, col, title, x0, inside in VSET:
        v = vo[vo.set == sname].copy()
        v["y"] = -np.log10(v.p_position.clip(lower=1e-300))
        ax = fig.add_axes(box(x0, DTOP + 7, 33, 39))
        over = v.y > YMAX
        for m, sig, c, z in ((~over & (v.significant == 0), 0, "#D4D4D4", 2), (~over & (v.significant == 1), 1, col, 3)):
            ax.plot(v.log2_fold[m], v.y[m], "o", ms=1.9, mfc=c, mec="none", zorder=z, alpha=1.0 if sig == 0 else 0.75)
        ax.plot(v.log2_fold[over], np.full(over.sum(), YMAX), "^", ms=2.6, mfc=col, mec="none", zorder=3, clip_on=False)
        ax.axvline(0, color=INK, lw=0.5, zorder=1)
        ax.set_xlim(*XL); ax.set_ylim(0, YMAX); ax.set_xticks([-6, -4, -2, 0, 2, 4]); ax.set_yticks([0, 10, 20, 30, 40, 50])
        ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)
        n = int(cg[cg.set == sname].elements.iloc[0])
        ax.text(0.0, 1.035, f"{title} ({n})", transform=ax.transAxes, ha="left", va="bottom", fontsize=PF.TEXT_PT, fontweight="bold", color=col)
        if sname == "LSR":
            ax.set_ylabel("$-$log$_{10}$ P")
        # the two sides of 0 (shuai 2026-11-15)
        ax.text(0.0, -0.165, "\u2190 depleted", transform=ax.transAxes, ha="left", va="top", fontsize=PF.TEXT_PT, color=MUTED)
        ax.text(1.0, -0.165, "enriched \u2192", transform=ax.transAxes, ha="right", va="top", fontsize=PF.TEXT_PT, color=MUTED)
        # the named functions: a larger point, the name (elements with such a gene) in a column right of the axes; the
        # depleted and the off-range ones are named inside
        lab = v[(v.label != "") & ((v.significant == 1) | (sname == "LSR"))].copy()
        lab["text"] = [f"{r.label} ({int(r.elements_with)})" for r in lab.itertuples()]
        col_r = lab[(lab.log2_fold > 0)].sort_values("y", ascending=False)
        yl = None
        for r in col_r.itertuples():
            yl = min(r.y, YMAX - 2) if yl is None else min(r.y, yl - 4.6)
            ax.plot(r.log2_fold, min(r.y, YMAX), "o", ms=4.2, mfc=col, mec="white", mew=0.6, zorder=5)
            ax.annotate(r.text, xy=(r.log2_fold, min(r.y, YMAX)), xytext=(XL[1] + 0.9, yl), ha="left", va="center", fontsize=PF.TEXT_PT, color=INK,
                        annotation_clip=False, arrowprops=dict(arrowstyle="-", lw=0.4, color=MUTED, shrinkA=1, shrinkB=2.2))
        for nm, (tx, ty, ha) in inside.items():
            r = v[v.name == nm].sort_values("y", ascending=False).iloc[0]
            ax.plot(r.log2_fold, min(r.y, YMAX), "o" if r.y <= YMAX else "^", ms=4.2, mfc=col, mec="white", mew=0.6, zorder=5, clip_on=False)
            ax.annotate(f"{nm} ({int(r.elements_with)})", xy=(r.log2_fold, min(r.y, YMAX)), xytext=(tx, ty), ha=ha, va="center", fontsize=PF.TEXT_PT,
                        color=INK, arrowprops=dict(arrowstyle="-", lw=0.4, color=MUTED, shrinkA=1, shrinkB=2.2))
    fig.text((13 + 117) / 2 / W, 1 - (DTOP + 57.5) / H, "elements with a gene of the function, log2 (observed / expected at random positions of the same genomes)",
             ha="center", va="center", fontsize=PF.TEXT_PT, color=INK)
    n_hab = pd.read_csv(f"{D}/fig3_panel_e_cargo_habitat.csv").query("unit == 'CPR genomes'").habitat.nunique()
    LEG_Y = 36 + 2.2 * (max(n_hab, 4) - 4)   # under the merA bars, which grow with the habitats
    mk = lambda c, m="o": plt.Line2D([], [], marker=m, ls="", ms=3, mfc=c, mec="none")   # noqa: E731
    fig.legend([(mk(MOB_COL["LSR"]), mk("#3A3A3A")), mk("#D4D4D4"), mk("#3A3A3A", "^")],
               ["a GO term, q < 0.05", "a GO term, not significant", "P below the range of the axis"],
               handler_map={tuple: HandlerTuple(ndivide=None, pad=0.3)}, frameon=False, loc="upper left",
               bbox_to_anchor=(121 / W, 1 - (DTOP + LEG_Y) / H), handletextpad=0.4, labelspacing=0.25, borderaxespad=0.0)
    # right: mercuric reductase by habitat, the CPR genomes with the gene anywhere in the genome. Bars with the count, no
    # interval, and no LSR element rows (shuai 2026-11-15: "去除置信区间，太误导性了。去掉这个 LSR 的图": 0 of 2 genomes drew an
    # interval up to 66 %); the element rows stay in fig3_panel_e_cargo_habitat.csv
    hb = pd.read_csv(f"{D}/fig3_panel_e_cargo_habitat.csv")
    ht = pd.read_csv(f"{D}/fig3_panel_e_cargo_tests.tsv", sep="\t")
    hg = hb[hb.unit == "CPR genomes"].set_index("habitat")
    # mine first (the tested habitat), then the others by their number of CPR genomes (release 2026-11-16: seven habitats)
    HAB = ["mine"] + [h for h in hg.sort_values("n", ascending=False).index if h != "mine"]
    hg = hg.reindex(HAB)
    ax = fig.add_axes(box(139, DTOP + 6, 24, 15 + 2.2 * (max(len(HAB), 4) - 4)))
    yy = np.arange(len(HAB))
    ax.barh(yy, 100 * hg.share, height=0.66, color=[HAB_COLORS[h] for h in HAB], edgecolor=INK, linewidth=0.3)
    for yi, r in zip(yy, hg.itertuples()):
        ax.text(100 * r.share + 1.5, yi, f"{int(r.with_merA)} / {int(r.n)}", ha="left", va="center", fontsize=PF.TEXT_PT, color=INK)
    # the test: mine against the other habitats together (a bracket from the mine row to the bar over the others)
    mid_o = (1 + len(HAB) - 1) / 2
    ax.plot([60, 62, 62, 60], [0, 0, mid_o, mid_o], color=INK, lw=0.6, clip_on=False)
    ax.plot([60, 60], [0.75, len(HAB) - 0.75], color=INK, lw=0.6, clip_on=False)
    ax.text(64, mid_o / 2, pval(ht[ht.test.str.startswith("CPR genomes")].p_fisher_two_sided.iloc[0]), ha="left", va="center", fontsize=PF.TEXT_PT, color=INK)
    ax.set_yticks(yy); ax.set_yticklabels(HAB); ax.set_ylim(len(HAB) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 50); ax.set_xticks([0, 25, 50]); ax.tick_params(axis="x", pad=1.5)
    ax.set_xlabel("CPR genomes with a mercuric\nreductase gene, merA (%)", loc="right")
elif erows is not None:
    rows, sig = erows, esig
    # the mark of Figure 2 c / e, one colour (the genes are those of CPR indels; the side of 0 says enriched / depleted):
    # a term = "name (indel gene families with it)"; filled = both tests agree, open = the family test only
    ax = fig.add_axes(box(155, ETOP + 8, 22, EH) if len(rows) <= 5 else box(161, ETOP + 3, 18, EH))
    yy = np.arange(len(rows))
    for yi, r in zip(yy, rows.itertuples()):
        dot(ax, r.log2_fold_A, yi, 0, r.log2_fold_A, GROUP_COLORS["CPR"], filled=r.robust == 1)
    ax.axvline(0, color=INK, lw=0.5, zorder=1)
    ax.set_yticks(yy); ax.set_ylim(len(rows) - 0.4, -0.6)
    short = lambda n: COG_SHORT.get(n, n).replace(" transport and metabolism", " metabolism")  # noqa: E731
    ax.set_yticklabels([short(re.sub(r" \[BR:.*\]$", "", str(r.name_))) + f" ({r.indel_families_with_term})"
                        for r in rows.rename(columns={"name": "name_"}).itertuples()])
    ax.tick_params(axis="y", length=0); ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
    m = max(2, math.ceil(np.abs(rows.log2_fold_A).max() + 0.3)); ax.set_xlim(-m, m)
    ax.set_xticks([t for t in range(-8, 9, 2 if m <= 5 else 4) if abs(t) <= m])
    ax.set_xlabel(f"log2 fold on CPR indels\n({ONTO_LABEL[a.e_onto]})" + ("" if len(sig) else "\nno term with q < 0.05"), loc="right")
    if (rows.robust != 1).any():
        hl = [plt.Line2D([], [], marker="o", ls="", ms=4.2, mfc=GROUP_COLORS["CPR"], mec="white", mew=0.6, label="both tests"),
              plt.Line2D([], [], marker="o", ls="", ms=4.2, mfc="white", mec=GROUP_COLORS["CPR"], mew=0.9, label="family test only")]
        fig.legend(handles=hl, frameon=False, loc="upper left", bbox_to_anchor=(121 / W, 1 - (ETOP + 3 + EH + 2.5) / H),
                   handletextpad=0.0, labelspacing=0.2, borderaxespad=0.0)
else:
    fig.text(0.5, 1 - (ETOP + 17) / H, "KEGG BRITE enrichment: KOfam still running", ha="center", va="center", color=MUTED, fontsize=PF.TEXT_PT)

for ext in ("pdf", "png"):
    fig.savefig(f"{D}/fig3_cpr_indels{a.tag}.{ext}", dpi=300)
plt.close(fig)
if a.repo_copy:
    os.makedirs(a.repo_copy, exist_ok=True)
    for ext in ("pdf", "png"):
        shutil.copy(f"{D}/fig3_cpr_indels{a.tag}.{ext}", a.repo_copy)
print("figure:", f"{D}/fig3_cpr_indels{a.tag}.pdf", f"{D}/fig3_cpr_indels{a.tag}.png")
print("not a panel (text, with Figure 2d): recombinase of the elements:", "; ".join(f"{GROUP_LABEL[g]} " + " / ".join(str(int(pa.loc[g, c])) for c in MOB_COL) + f" of {int(pa.loc[g, 'elements'])}" for g in GROUPS),
      "(LSR / tyrosine / small serine)")
print("a: at a tRNA 3' end:", "; ".join(f"{GROUP_LABEL[r.host_group]} {r.mobility_gene} {r.at_trna_3prime_end}/{r.elements}" for r in pb.itertuples()))
if CARGO:
    print("d:", "; ".join(f"{r.set} {r.function} {r.elements_with}/{r.elements} expected {r.expected_elements:.1f} P {r.p_position:.1g}" for r in cg.itertuples()))
    print("d, volcano:", "; ".join(f"{k}: {len(x)} terms, {int(x.significant.sum())} with q < 0.05, {int((-np.log10(x.p_position.clip(lower=1e-300)) > YMAX).sum())} above the y range" for k, x in vo.groupby("set")))
    print("d, merA by habitat (drawn: the CPR genomes):", "; ".join(f"{r.unit} {r.habitat} {r.with_merA}/{r.n}" for r in hb.itertuples()), "|",
          "; ".join(f"{r.test}: P = {r.p_fisher_two_sided:.2g}" for r in ht.itertuples()))
print(f"b: {len(tips)} tips;", tips.host_group.value_counts().to_dict(), tips.site_type.value_counts().to_dict(),
      "CPR tips at a tRNA 3' end:", int(((tips.host_group == 'CPR') & (tips.site_type == "tRNA 3' end")).sum()), "of", int(is_cpr.sum()))
