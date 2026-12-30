#!/usr/bin/env python
"""The combined figure "indel landscape of the circular complete genomes" (shuai 2026-11-13).

An indel of this figure = an insertion or a deletion with a mobility gene inside (serine / tyrosine recombinase or
DDE / IS transposase); a REP record is an insertion and a deletion; the events without a mobility gene are in no panel
(shuai 2026-11-13; bench/indel_landscape_data.py makes the counts, this script only draws them).

  a  metagenomes, circular complete prokaryote genomes and their complete indels per habitat (no phage genomes)
  b  length of the non-redundant elements, stacked by the mobility gene inside (bench/indel_mobility_gene_data.py)
  c  indel density across phyla at equal depth: the depth regression's indels per Mb at the reference depth with the
     bootstrap 95 % interval (--cd all, the default). --cd recombinase: the same for the indels with a recombinase
     inside; --cd counts: indels with a recombinase per genome, genomes with depth >= --min-depth, zeros at 0, bar = mean
  d  the mobility gene inside the non-redundant elements of each phylum (colours of b, phyla in the order of c;
     the number at the right = elements of the phylum)
  e  as c, across habitats
plus two supplementary figures: indel_landscape_genome_length (indel density against genome length, no relation) and
indel_landscape_depth. With --detail also indel_landscape_detail (all indels with the per-genome points, the
unadjusted values, the two controls, the indel size by finddel annotate class); not a paper figure. indel_landscape_depth (how depth is handled: the depth curve, the fit per depth stratum,
what is left of the depth trend, raw vs adjusted group values).

Reads only the files bench/indel_landscape_data.py wrote into --fig-dir (source data: indel_landscape_source_data.csv,
one row per genome; panel_a_samples.csv, one row per metagenome; panel_b_events.csv, one row per indel). Density
panels: a point = one genome, its indels per Mb scaled to the reference depth with the depth curve of the regression;
black diamond = the model's value of the group at the reference depth with the bootstrap 95 % interval; grey ring =
the unadjusted pooled value.
--layout showcase (shuai 2026-11-25): the main Figure 2 of bench/figures/paper_final_v2 with `--tag _ge3genes --min-genes 3` (Fig2_showcase_indel_landscape_ge3genes;
the unfiltered Fig2_showcase_indel_landscape was removed from the paper folder 2026-12-13; the
default layout above is the former main; its paper copy Fig2_habitat_layout_indel_landscape was removed 2026-12-13), indel_landscape_showcase. a = the indel sites of two curated
Saccharibacteria genomes over the 30 RES metagenomes (the tracks of bench/plot_rice_sacchari_indels.py, --showcase-genomes),
b, c, d = the panels c, d, b above; the habitat panels a and e are not in it. Only that figure is drawn.
Since 2026-12-08 (shuai: "这个图的注释文字大小不统一，统一起来。尽量大一些。另外 panel b的layout参考 figure 1，加上阴影") every
text of the showcase figure is FS_SHOW = 7 pt (only the panel letters stay 9 pt bold), and panel b is laid out as Figure 1
(bench/plot_fig0_indels_ge3genes_by_lineage.py): a light band under every second lineage, the lineage names without the
genome number, the genomes in a column at the right, no y axis line, the legend inside the panel. A lineage row is
ROW_MM = 3.05 mm (2.07 mm before: 7 pt names would touch), so the lower row of panels is 85 mm high for 28 lineages.
--grid (shuai 2026-12-09, with --layout showcase --min-genes N): the lower panels in two rows of two. Row 1: the indels with >= N
genes per Mb whatever they carry (Figure 1 until then; response "indels with >= N genes" of model_estimates_all_indels.tsv, D+P) with the
key of both rate panels, and the indels with a recombinase and >= N genes; row 2: the recombinase shares with their own lineage names and
genomes column (they follow the order of the recombinase panel, which is no longer beside them) and the gene numbers. --no-maps: the same
without the genome maps, the four panels are a-d (the main figure since 2026-12-09). --maps-only: the genome maps alone, without a
letter (the supplementary figure they became that day).
--genes-first (shuai 2026-12-21: "换一下c和d的顺序", with --grid): row 2 in the other order, c = the gene numbers at the left, d = the
recombinase shares (names, genomes column, bars) at the right; each panel moves as a block and keeps its size, row 1 is untouched. The
source data keep their file names (indel_landscape_showcase<tag>_panel_c_elements.csv = the shares, now panel d; panel_b_gene_bins<tag>.csv
= the gene numbers, now panel c). The main figure since that day.
--min-genes N (shuai 2026-11-27, only with --layout showcase; default 0 = the figure as it was, nothing changes): the showcase
figure restricted to elements with at least N genes (n_genes_in = genes >= 50 % inside the element, as in
bench/indel_mobility_gene_data.py). Draw it with --tag _geNgenes so that every output carries the tag. a: only the sites whose
inserted or removed side (>= 500 bp) has >= N genes (gene counts: bench/sacchari_site_genes.py, --showcase-genes); b: the model
estimates of the response "indels with a recombinase and >= N genes" (bench/indel_landscape_all_indels.py --min-genes N,
model_estimates_geNgenes.tsv); c: non-redundant elements of the lineage with a recombinase / all non-redundant elements.
With a recombinase (shuai 2026-12-28, the rule of bench/element_filter.py, 3,500 elements at N = 3): the elements whose
representative (element_rep == 1) has >= N genes, counted in a lineage through their events with n_genes_in >= N there
(PASS first, then the longest gives the class). Until that day: every element with an event of >= N genes (3,507; 7 more
in five lineages of other bacteria). All elements (a table column, not drawn): the elements with an event of >= N genes,
as before, because an element without a mobility gene has no stored representative; d: the gene-count histogram of the elements (element_rep == 1)
with a recombinase and >= N genes (the bins below N are not drawn).

--layout all_indels (shuai 2026-11-25): indel_landscape_all_indels, the lineage panel (c) for ALL indels, with or without a
mobility gene, and for the indels with >= 3 genes; estimates of bench/indel_landscape_all_indels.py. Only that figure is drawn.
--layout habitat_summary (shuai 2026-12-04: "这个作为一个单独的附图"): indel_landscape_habitat_summary, panel a of the default
layout alone (metagenomes, circular complete genomes of the survey set = depth >= 5x since 2026-12-22, indels with a mobility
gene and with a recombinase per habitat), the
same four columns at the same width, taller (one habitat every 2.6 mm, a light band under every second one), without the panel
letter; source data panel_a_habitats.csv / panel_a_samples.csv. Only that figure is drawn; panel a of the other layouts is unchanged.
With --min-genes N --tag _geNgenes (shuai 2026-12-28: the study only looks at indels with >= 3 genes) the two indel columns count
the events of panel_b_events.csv with n_genes_in >= N (events, not elements); the metagenome and genome columns, the habitats and
their order stay. Without the filter the same counting must reproduce the two columns of panel_a_habitats.csv and
panel_a_samples.csv (asserted). Source data then: panel_a_habitats_geNgenes.csv / panel_a_samples_geNgenes.csv.
Usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_indel_landscape.py [--fig-dir DIR] [--repo-copy bench/figures/indel_landscape]
"""
import argparse, os, shutil, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from release_stats import GROUP_COLORS, HAB_COLORS  # noqa: E402  (one palette for the habitats / host groups)
from plot_run2_elements import CLASS_COLORS  # noqa: E402
import element_filter  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--fig-dir", default="/groups/banfield/projects/multienv/findel/bench/figures/indel_landscape")
ap.add_argument("--repo-copy", default="")
ap.add_argument("--cd", default="all", choices=["all", "recombinase", "counts"],
                help="main panels c, d: all = all indels per Mb at the reference depth (depth regression; the original "
                     "panels, restored 2026-11-13 on shuai's word); recombinase = the same for the indels with a "
                     "recombinase inside; counts = indels with a recombinase per genome, genomes with depth >= "
                     "--min-depth, zeros included, no depth correction")
ap.add_argument("--min-depth", type=float, default=20, help="'enough depth' of --cd counts")
ap.add_argument("--with-transposase", action="store_true",
                help="the main figure as it was until 2026-11-18: panels b, d with the transposase-only elements, panel c = every indel "
                     "with a mobility gene. Default since shuai 2026-11-19 ('remove the transposases in figure 2 b c', 'also panel d', "
                     "'use this new version as the main fig'): b and d = the elements with a recombinase, c = the indels with a "
                     "recombinase (the response of --cd recombinase); panels a and e count every indel with a mobility gene")
ap.add_argument("--tag", default="", help="suffix of the main figure's file name; with a tag only the main figure is drawn "
                                          "and no other output of the folder is rewritten")
ap.add_argument("--detail", action="store_true", help="also draw indel_landscape_detail (per-genome points, the "
                "unadjusted values, the controls, indel size by finddel annotate class); no longer a paper figure")
ap.add_argument("--b-unit", default="elements", choices=["elements", "records"],
                help="panel b counts non-redundant elements (sequence clusters, one record each) or every indel")
ap.add_argument("--layout", default="landscape", choices=["landscape", "showcase", "all_indels", "habitat_summary"],
                help="showcase = panel a the Saccharibacteria genome maps, b-d the panels c, d, b of the landscape figure; "
                     "all_indels = the lineage panel for all indels and for those with >= 3 genes (model_estimates_all_indels.tsv)")
ap.add_argument("--all-model", default="D+P", choices=["D+P", "D+H+P"], help="--layout all_indels: depth + lineage, or with the habitat too")
ap.add_argument("--min-genes", type=int, default=0,
                help="--layout showcase: only elements with at least this many genes; --layout habitat_summary: only indels "
                     "with at least this many genes (see the docstring); 0 = all, as before")
ap.add_argument("--showcase-genes", default="",
                help="--min-genes: the per-site gene counts of panel a (bench/sacchari_site_genes.py); default <fig-dir>/sacchari_site_genes_ge<N>genes.csv")
ap.add_argument("--showcase-genomes", default="Sacchari_8,Sacchari_B", help="--layout showcase: the tracks of panel a")
ap.add_argument("--a-all-sites", action="store_true",
                help="--layout showcase with --min-genes: panel a keeps every site of the two genomes, whatever its gene count "
                     "(shuai 2026-11-27: the genome maps show all indels; only panels b-d are restricted)")
ap.add_argument("--compact-a", action="store_true",
                help="--layout showcase: panel a without the empty rows (shuai 2026-11-27): lane pitch 0.12, a track only as high "
                     "as its lanes, the genus under the genome name instead of a heading line over the track")
ap.add_argument("--grid", action="store_true",
                help="--layout showcase with --min-genes N (shuai 2026-12-09, after his collage): the lower panels in two rows of two. Row 1: the "
                     "indels with >= N genes per Mb, whatever they carry (Figure 1 until then, bench/plot_fig0_indels_ge3genes_by_lineage.py; "
                     "response 'indels with >= N genes' of model_estimates_all_indels.tsv), and the indels with a recombinase and >= N genes; "
                     "row 2: the recombinase shares with their own lineage names and genomes column, and the gene numbers")
ap.add_argument("--no-maps", action="store_true", help="--grid without the genome maps of panel a: the four lower panels are a-d")
ap.add_argument("--genes-first", action="store_true",
                help="--grid: the second row in the other order (shuai 2026-12-21: '换一下c和d的顺序'): the gene numbers at the left (c with --no-maps), "
                     "the recombinase shares with their lineage names and genomes column at the right (d). Each panel keeps its size.")
ap.add_argument("--compact", action="store_true",
                help="--grid (shuai 2026-12-11: 'make this plot compact'): the same four panels on less paper. A lineage row every "
                     "COMPACT_ROW_MM instead of ROW_MM (7 pt names still clear each other), the panel letter level with the 'genomes' header "
                     "instead of a line over it, and no more room under a row than its axis title takes; output name + '_compact'")
ap.add_argument("--maps-only", action="store_true",
                help="--layout showcase: only the genome maps of panel a, without a letter (shuai 2026-12-09: 'panel a作为附图'), "
                     "indel_landscape_showcase<tag>_maps; the same drawing and the same site table as the panel")
ap.add_argument("--showcase-csv", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures", "paper_final_v2", "fig2_indel_landscape", "rice_sacchari_indels",
                                                       "rice_sacchari_indels_population30_source_data.csv"),
                help="--layout showcase: the population sites table of bench/plot_rice_sacchari_indels.py --build --population")
a = ap.parse_args()
a.no_transposase = not a.with_transposase
assert a.min_genes == 0 or (a.layout == "showcase" and a.no_transposase) or a.layout == "habitat_summary", \
    "--min-genes is for --layout showcase or habitat_summary"
assert not (a.layout == "habitat_summary" and a.min_genes) or a.tag, "--layout habitat_summary --min-genes needs --tag (_geNgenes)"
MING = a.min_genes
D = a.fig_dir
SHOW = a.layout == "showcase"
G22 = a.grid
assert not G22 or (SHOW and MING), "--grid is for --layout showcase --min-genes N"
assert not a.no_maps or G22, "--no-maps is for --grid"
assert not a.compact or G22, "--compact is for --grid"
assert not a.maps_only or (SHOW and not a.no_maps), "--maps-only is for --layout showcase, without --no-maps"
assert not a.genes_first or G22, "--genes-first is for --grid"
FS_SHOW, ROW_MM = 7, 3.05      # the showcase figure: ONE font size (pt) for every text but the panel letters; mm per lineage row
COMPACT_ROW_MM = 2.6           # --compact: a 7 pt line of Arial is 2.3 mm from ascender to descender, so two names stay 0.3 mm apart
LET_DY = 0.20                  # inches from the top of a panel's axes to the foot of its letter (--compact: 0.09)
plt.rcParams.update({"font.size": 6.5, "axes.titlesize": 7, "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6,
                     "legend.fontsize": 6, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "axes.spines.top": False, "axes.spines.right": False})
if SHOW:
    plt.rcParams.update({k: FS_SHOW for k in ("font.size", "axes.titlesize", "axes.labelsize", "xtick.labelsize", "ytick.labelsize",
                                              "legend.fontsize", "legend.title_fontsize")})
MM = 1 / 25.4
INK, MUTED, GRID = "#222222", "#666666", "#DDDDDD"
REF = 30
MIN_N = 5          # --cd counts: groups with at least this many genomes of enough depth
MIN_HAB = 10       # main figure, panel e: habitats with fewer genomes are not drawn (shuai 2026-11-17); they stay in panel a
CLASS_ORDER = ["IS_transposon", "integrative_element", "prophage", "phage_satellite", "ICE_conjugative", "plasmid",
               "defense_island", "other_accessory", "unclassified", "not annotated"]
CLASS_LABEL = {"IS_transposon": "IS / transposon", "integrative_element": "integrative element", "prophage": "prophage",
               "phage_satellite": "phage satellite", "ICE_conjugative": "ICE / conjugative", "plasmid": "plasmid",
               "defense_island": "defense island", "other_accessory": "other accessory", "unclassified": "unclassified",
               "not annotated": "not annotated"}
CLASS_COL = {**CLASS_COLORS, "not annotated": "#FFFFFF"}
# the mobility gene inside an element: names, order and colours of bench/plot_cpr_indel_stats_slide.py
MOB = ["LSR", "tyrosine_recombinase", "small_serine_recombinase", "DDE_IS_transposase"]   # no "none": not counted
MOB_COL = {"LSR": "#0072B2", "tyrosine_recombinase": "#E69F00", "small_serine_recombinase": "#56B4E9",
           "DDE_IS_transposase": "#8C8C8C", "none": "#D4D4D4"}
MOB_LABEL = {"LSR": "large serine recombinase", "tyrosine_recombinase": "tyrosine recombinase",
             "small_serine_recombinase": "small serine recombinase", "DDE_IS_transposase": "transposase only",
             "none": "no recombinase / transposase"}
GROUPS = ["CPR", "DPANN", "bacteria (other)", "archaea (other)"]
GROUP_LABEL = {"CPR": "CPR", "DPANN": "DPANN", "bacteria (other)": "other bacteria", "archaea (other)": "other archaea"}

g_all = pd.read_csv(f"{D}/indel_landscape_source_data.csv", dtype={"sample": str})
# The models are fitted on one genome per strain cluster (bench/indel_landscape_data.py --clusters; shuai 2026-11-18):
# g = the genomes of the models, in every plot of a model value or of a per-genome value; g_all = every survey genome
# (panel d: the elements of all genomes of a group; panels a and b come from their own tables).
g = g_all[g_all.is_representative == 1] if "is_representative" in g_all else g_all
ha = pd.read_csv(f"{D}/panel_a_habitats.csv")
ev = pd.read_csv(f"{D}/panel_b_events.csv", dtype={"sample": str}, low_memory=False)
assert set(ev.mobility_gene) <= set(MOB), "panel_b_events.csv holds events without a mobility gene"
est_all = pd.read_csv(f"{D}/model_estimates.tsv", sep="\t")
est = est_all[est_all.response == "indels with a mobility gene"]      # main, detail and depth figures
est_rec = est_all[est_all.response == "indels with a recombinase"]    # --cd recombinase
fit = pd.read_csv(f"{D}/model_fit.tsv", sep="\t")
curve = pd.read_csv(f"{D}/depth_curve.csv")
diag = pd.read_csv(f"{D}/depth_diagnostics.tsv", sep="\t")
form = fit[fit.table == "model"].term.iloc[0]
fit = fit[~fit.model.astype(str).str.startswith("recombinase")]       # the all-indel models, for the detail figure


def panel(ax, letter, dx=-0.02):
    if SHOW:        # in inches, not in fractions of an axes: dx = the letter's left edge from the axes' left edge, 0.20 in over its top
        bb, (fw, fh) = ax.get_position(), fig.get_size_inches()
        fig.text(bb.x0 + LET_DX[letter] / fw, bb.y1 + LET_DY / fh, letter, fontsize=9, fontweight="bold", va="bottom", ha="left", color=INK)
        return
    ax.text(dx, 1.06, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="right", color=INK)


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(f"{D}/{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    if a.repo_copy:
        os.makedirs(a.repo_copy, exist_ok=True)
        for ext in ("pdf", "png"):
            shutil.copy(f"{D}/{name}.{ext}", a.repo_copy)
    print("figure:", f"{D}/{name}.pdf", f"{D}/{name}.png")


def pval(p):
    return f"P = {p:.2f}" if p >= 0.01 else f"P = {p:.0e}".replace("e-0", "e-")


def density_axis(ax, top=400):
    ax.set_yscale("symlog", linthresh=1, linscale=0.6)
    ax.set_ylim(-0.08, top)
    ax.set_yticks([0, 1, 10, 100]); ax.set_yticklabels(["0", "1", "10", "100"])
    ax.set_yticks([0.5] + [k * 10 ** e for e in (0, 1) for k in range(2, 10)] + [200, 300], minor=True)
    ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)


def groups(ax, model, factor, colors, label):
    """One box per level (per-genome density at the reference depth), the model estimate and the raw pooled value."""
    e = est[(est.model == model) & (est.factor == factor) & (est.level != "other")].sort_values("est_per_mb", ascending=False)
    col = "habitat" if factor == "habitat" else "phylum_model"
    rng = np.random.default_rng(0)
    for i, r in enumerate(e.itertuples()):
        d = g.loc[g[col] == r.level, "adj_per_mb"].values
        c = colors(r)
        bp = ax.boxplot([d], positions=[i], widths=0.62, showfliers=False, patch_artist=True, zorder=2,
                        medianprops=dict(color=INK, lw=0.9), boxprops=dict(lw=0.5), whiskerprops=dict(lw=0.5),
                        capprops=dict(lw=0.5))
        bp["boxes"][0].set_facecolor(c); bp["boxes"][0].set_alpha(0.55)
        ax.scatter(i - 0.05 + rng.uniform(-0.22, 0.22, len(d)), d, s=1.6, color=INK, alpha=0.3, lw=0, zorder=3)
        ax.plot([i + 0.42] * 2, [r.ci_lo, r.ci_hi], color=INK, lw=0.8, zorder=4)
        ax.plot(i + 0.42, r.est_per_mb, "D", ms=3.2, mfc=INK if r.ci_unit == "samples" else "white", mec=INK, mew=0.7, zorder=5)
        ax.plot(i + 0.42, r.raw_pooled_per_mb, "o", ms=3.0, mfc="none", mec="#999999", mew=0.8, zorder=4)
    ax.set_xticks(range(len(e)))
    ax.set_xticklabels([label(r) for r in e.itertuples()], rotation=40, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.7, len(e) - 0.2)
    density_axis(ax)
    ax.set_ylabel(f"complete indels per Mb at {REF}x")
    return e


def marker_legend(ax, extra=(), **kw):
    h = [plt.Line2D([], [], marker="D", ls="", ms=3.2, mfc=INK, mec=INK, label=f"model, {REF}x (95 % interval)"),
         plt.Line2D([], [], marker="o", ls="", ms=3.0, mfc="none", mec="#999999", mew=0.8, label="pooled, not adjusted")]
    ax.legend(handles=list(extra) + h, frameon=False, handlelength=1.0, handletextpad=0.4, borderaxespad=0.1,
              labelspacing=0.3, **kw)


# =========================================================================================== main figure
# shuai 2026-11-13: "太复杂了，我们想展示在文章主图上": one mark per group. Habitats only (the two controls are in the
# detail figure), one number per bar, and for the density panels only the model's value at the reference depth with its
# interval; the per-genome points, the unadjusted values and the "< 3 metagenomes" flag are in indel_landscape_detail.
def dots(ax, model, factor, color, min_genomes=0, recombinase=False, clip_outlier=False, tab=None, what=None, bands=None):
    # --cd all: every indel (the original panels); --cd recombinase (or recombinase=True): only the indels with a recombinase inside.
    # Linear x axis from 0 (shuai 2026-11-19: "in panel c and e, do not show the log scale"); its end = the largest interval end.
    # bands = x (axes fraction) of the genomes column: the layout of Figure 1 (plot_fig0_indels_ge3genes_by_lineage.py), a light
    # band under every second row, the names without the genome number, the genomes right-aligned at x, no y axis line.
    if tab is None:         # (tab, what given: another response in the columns of model_estimates.tsv)
        tab, what = (est, "indels") if a.cd == "all" and not recombinase else (est_rec, "indels with a recombinase")
    e = tab[(tab.model == model) & (tab.factor == factor) & (tab.level != "other")].sort_values("est_per_mb", ascending=False)
    e = e[e.genomes >= min_genomes]
    y = np.arange(len(e))
    # clip_outlier (panel c since the groups of >= 5 genomes, 2026-11-20): Micrarchaeota (5 genomes, 5 indels with a recombinase)
    # has an interval of 0 to 28 while every other row ends below 9, and an axis to 30 leaves the other rows unreadable.
    # When ONE interval end is more than twice the next, the axis ends at the next one and that interval runs off the axis
    # with an arrow head and its end written; estimate and interval are in model_estimates.tsv as fitted.
    hi = np.sort(e.ci_hi.dropna().values)[::-1]
    xmax = float(np.ceil(hi[0] * 1.03))
    if clip_outlier and len(hi) > 1 and hi[0] > 2 * hi[1]:
        xmax = float(np.ceil(hi[1] * 1.03))
    assert e.est_per_mb.max() < xmax, "an estimate beyond the clipped axis"
    for yi, r in zip(y, e.itertuples()):
        ax.plot([r.ci_lo, min(r.ci_hi, xmax)], [yi, yi], color=color(r), lw=1.4, solid_capstyle="round", zorder=2)
        ax.plot(r.est_per_mb, yi, "o", ms=4.2, color=color(r), mec="white", mew=0.6, zorder=3)
        if r.ci_hi > xmax:
            ax.plot(xmax, yi, ">", ms=3.4, color=color(r), mew=0, zorder=3, clip_on=False)
            ax.text(xmax, yi - 0.52, f"to {r.ci_hi:.0f}", ha="right", va="center", fontsize=FS_SHOW if SHOW else 5, color=color(r), clip_on=False)
            print(f"{factor}: the interval of {r.level} ({r.ci_lo:.2f} to {r.ci_hi:.2f}) runs off the axis (end {xmax:g})")
    ax.set_xlim(0, xmax)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4, integer=True))
    ax.set_yticks(y); ax.set_yticklabels([f"{r.level} ({r.genomes})" for r in e.itertuples()])
    if factor == "phylum":                # the CPR rows are classes (shuai 2026-11-17), the others phyla: marked on the labels
        for lab, r in zip(ax.get_yticklabels(), e.itertuples()):
            if r.host_group == "CPR":
                lab.set_color(GROUP_COLORS["CPR"]); lab.set_fontweight("bold")
    if bands:
        tr = ax.get_yaxis_transform()
        ax.set_yticks([]); ax.spines["left"].set_visible(False)
        for yi in y[::2]:
            ax.axhspan(yi - 0.5, yi + 0.5, color="#F2F2F2", lw=0, zorder=0)
        for yi, r in zip(y, e.itertuples()):
            cpr = r.host_group == "CPR"
            ax.text(-0.025, yi, r.level, transform=tr, ha="right", va="center", fontweight="bold" if cpr else "normal",
                    color=GROUP_COLORS["CPR"] if cpr else INK)
            ax.text(bands, yi, f"{r.genomes:,}", transform=tr, ha="right", va="center", color=INK)
        ax.text(bands, -0.68, "genomes", transform=tr, ha="right", va="bottom", color=INK)      # (grey in Figure 1; here every text is in one ink)
    ax.set_ylim(len(e) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
    xl = f"{what} per Mb at {REF}x depth" if what == "indels" or "\n" in what else f"{what}\nper Mb at {REF}x depth"
    ax.set_xlabel(xl.replace("\n", " ") if a.compact else xl)      # --compact: one line (it may run past the axis ends, under the names)
    return e


def counts(ax, key, color, hg=None, min_n=MIN_N):
    """shuai 2026-11-13: "only show the recombinase indel number", "it is just counting": one point per genome with enough
    depth (>= --min-depth) = its number of indels with a recombinase inside, the genomes without one at 0; the black
    bar is the mean per genome. Groups with >= MIN_N such genomes, sorted by the mean."""
    d = g[g.depth_used >= a.min_depth]
    t = d.groupby(key).n_recombinase.agg(["size", "mean"])
    t = t[(t["size"] >= min_n) & (t.index != "other")].sort_values("mean", ascending=False)
    rng = np.random.default_rng(0)
    for i, k in enumerate(t.index):
        v = d.loc[d[key] == k, "n_recombinase"].values
        c = color(k, d[d[key] == k])
        ax.scatter(v, i + rng.uniform(-0.3, 0.3, len(v)), s=4, color=c, alpha=0.55, lw=0, zorder=2)
        ax.plot([t.loc[k, "mean"]] * 2, [i - 0.38, i + 0.38], color=INK, lw=1.3, zorder=3)
    ax.set_xscale("symlog", linthresh=1, linscale=0.5); ax.set_xlim(-0.25, 40)
    ax.set_xticks([0, 1, 2, 5, 10, 20]); ax.set_xticklabels(["0", "1", "2", "5", "10", "20"]); ax.minorticks_off()
    ax.set_yticks(range(len(t))); ax.set_yticklabels([f"{k} ({n})" for k, n in zip(t.index, t["size"])])
    ax.set_ylim(len(t) - 0.4, -0.6); ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
    ax.set_xlabel("indels with a recombinase per genome")
    return t, d


if a.layout == "all_indels":
    # the lineage panel of the main figure for two more responses: every complete indel, and those with >= 3 genes
    ex = pd.read_csv(f"{D}/model_estimates_all_indels.tsv", sep="\t")
    resp = list(dict.fromkeys(ex.response))
    nrow = ex[(ex.model == a.all_model) & (ex.level != "other")].level.nunique()
    H = 28 + 2.15 * nrow                                              # mm: legend + rows + x label
    fig = plt.figure(figsize=(183 * MM, H * MM))
    for k, r in enumerate(resp):
        ax = fig.add_axes([0.165 + 0.50 * k, 13 / H, 0.30, 2.15 * nrow / H]); panel(ax, "ab"[k], dx=-0.50)
        e = dots(ax, a.all_model, "phylum", lambda r: GROUP_COLORS[r.host_group], clip_outlier=True, tab=ex[ex.response == r],
                 what=r.replace(">=", "\u2265"))
        print(r, "|", "; ".join(f"{x.level} {x.est_per_mb:.2f} [{x.ci_lo:.2f}-{x.ci_hi:.2f}]" for x in e.itertuples()))
    fig.legend(handles=[plt.Line2D([], [], marker="o", ls="", ms=4.2, color=GROUP_COLORS[k], mec="white", mew=0.6,
                                     label="CPR (lineages)" if k == "CPR" else GROUP_LABEL[k]) for k in GROUPS],
               frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1 - 1.5 / H), ncol=4, handletextpad=0.0, columnspacing=1.2)
    save(fig, "indel_landscape_all_indels" + ("" if a.all_model == "D+P" else "_habitat_adjusted") + a.tag)
    sys.exit(0)
fig = plt.figure(figsize=(183 * MM, 128 * MM))
BOX = {"genes": dict(left=0.645, right=0.985, top=0.94, bottom=0.60), "lineage": dict(left=0.155, right=0.365, top=0.47, bottom=0.085),
       "share": dict(left=0.385, right=0.625, top=0.47, bottom=0.085)}       # the panels in figure fractions
LET = {"genes": "b", "lineage": "c", "share": "d"}
GROUP_LEGEND_XY = (0.105, 0.474)
BANDS = None                                # the showcase layout: panel b as Figure 1 (see dots)
if SHOW:
    # a = the genome maps, drawn by plot_rice_sacchari_indels.plot in inches (0.95 in per track unit, labels laid out for
    # a 7.2 in figure), so the figure height follows from the tracks; under it one row: lineages, recombinase share, genes
    import plot_rice_sacchari_indels as rsi  # noqa: E402
    assert a.cd != "counts", "the showcase layout draws the model panel (--cd all / recombinase)"
    # the lineage rows of panel b (the same selection as dots() below): the lower panels are ROW_MM high per row
    show_tab = pd.read_csv(f"{D}/model_estimates_ge{MING}genes.tsv", sep="\t") if MING else (est_rec if a.no_transposase or a.cd == "recombinase" else est)
    n_lin = int(((show_tab.model == "D+P") & (show_tab.factor == "phylum") & (show_tab.level != "other")).sum())
    A_HEAD, A_FOOT, LOW_TOP, LOW, LOW_BOT = 0.06, 0.90, 0.42, ROW_MM * n_lin * MM, 0.50      # inches
    if a.compact:       # the letter beside the 'genomes' header (they never share an x range), the foot = tick labels + a two-line axis title
        LOW_TOP, LOW, LOW_BOT, LET_DY = 0.27, COMPACT_ROW_MM * n_lin * MM, 0.34, 0.09      # (0.34 in = tick labels + a ONE-line axis title)
    # shuai 2026-12-08 ("调整b c d layout，太多空白了", after the number column of c went): the three panels share the width
    # without the 25 mm gap between c and d, and d is as high as b and c (it was 0.84 of them, with nothing under it)
    GENES_H = LOW
    XB, XC, XD, GENOMES_X = (0.98, 2.50), (2.98, 4.48), (5.06, 7.10), 0.26      # inches: the axes of b, c, d; genomes column right of b
    LET_DX = {"b": 0.059 - XB[0], "c": -0.14, "d": -0.44}                    # (b starts under the a of the genome maps)
    LET = {"lineage": "b", "share": "c", "genes": "d"}
    NROW = 1
    if G22:
        # two rows of two: XA2, XB = the two rate panels (names left of the axes, the genomes column 0.26 in right of it), XC = the share bars
        # (names ending at NAME_X and the genomes at GEN_X, left of the bars), XD = the gene numbers
        XA2, XB, XC, XD, NAME_X, GEN_X = (1.00, 3.02), (4.62, 6.64), (1.44, 3.28), (4.22, 7.10), 0.95, 1.32
        assert abs((XA2[1] - XA2[0]) - (XB[1] - XB[0])) < 1e-9
        NROW = 2
        LET = dict(zip(("any", "lineage", "share", "genes"), "abcd" if a.no_maps else "bcde"))
        if a.compact:       # the share bars run up to the y axis title of the gene numbers (0.5 in were empty between them)
            XC = (XC[0], 3.52)
        SHARE_LET_X = 0.059                 # left edge of the letter of the share panel, inches from the page's left
        if a.genes_first:   # the second row in the other order: each panel moves as a block (axes, names, genomes column) and keeps its width.
            # The gene numbers start where their letter stands over the a of the first row (0.059 in); the share bars end at the right
            # margin (7.10 in, where the gene numbers ended) and their letter stands under the b of the first row (3.62 in).
            dx_share = 7.10 - XC[1]
            XC, NAME_X, GEN_X, SHARE_LET_X = (XC[0] + dx_share, 7.10), NAME_X + dx_share, GEN_X + dx_share, 3.62
            XD = (0.059 + 0.44, 0.059 + 0.44 + XD[1] - XD[0])
            LET = dict(zip(("any", "lineage", "genes", "share"), "abcd" if a.no_maps else "bcde"))
        LET_DX = {LET["any"]: 0.059 - XA2[0], LET["lineage"]: 3.62 - XB[0], LET["share"]: SHARE_LET_X - XC[0], LET["genes"]: -0.44}
    geo = {}

    def make_ax(h):
        geo["H"] = A_HEAD + h + A_FOOT + (0 if a.maps_only else NROW * (LOW_TOP + LOW + LOW_BOT))
        fig.set_size_inches(7.2, geo["H"])
        return fig.add_axes([0.125, 1 - (A_HEAD + h) / geo["H"], 0.865, h / geo["H"]])

    a_csv = a.showcase_csv
    if MING and not a.a_all_sites:        # panel a: the sites with >= N genes on the inserted or the removed side (a REP stays on either side)
        gt = pd.read_csv(a.showcase_genes or f"{D}/sacchari_site_genes_ge{MING}genes.csv").set_index(["genome_name", "record_id"])
        st = pd.read_csv(a.showcase_csv, dtype=str, keep_default_na=False)
        st = st[st.genome_name.isin(a.showcase_genomes.split(","))].reset_index(drop=True)
        for c in ("n_genes_inserted", "n_genes_removed", "n_genes_site"):
            st[c] = [gt.loc[(r.genome_name, r.record_id), c] for r in st.itertuples()]
        st["n_genes_inserted"], st["n_genes_removed"] = st.n_genes_inserted.fillna("").astype(str).str.replace(r"\.0$", "", regex=True), st.n_genes_removed.fillna("").astype(str).str.replace(r"\.0$", "", regex=True)
        st["kept_ge_min_genes"] = (st.n_genes_site.astype(int) >= MING).astype(int)
        st.to_csv(f"{D}/indel_landscape_showcase{a.tag}_panel_a_all_sites.csv", index=False)
        import tempfile
        a_csv = os.path.join(tempfile.mkdtemp(), "showcase_sites_ge_min_genes.csv")
        st[st.kept_ge_min_genes == 1].to_csv(a_csv, index=False)
        print("panel a sites before / after the filter:", {gn: (int((st.genome_name == gn).sum()), int(((st.genome_name == gn) & (st.kept_ge_min_genes == 1)).sum())) for gn in a.showcase_genomes.split(",")})
    if a.no_maps:                              # no panel a: the page is the two rows; Arial as rsi.plot sets it
        import paper_fonts as PF  # noqa: E402
        import glob
        for f in sorted(glob.glob(PF.ARIAL_GLOB)):
            matplotlib.font_manager.fontManager.addfont(f)
        plt.rcParams.update({"font.family": PF.FAMILY})
        geo["H"] = NROW * (LOW_TOP + LOW + LOW_BOT)
        fig.set_size_inches(7.2, geo["H"])
        show_rows = []
    else:
        show_frac, show_rows = rsi.plot(a_csv, True, "", paper=True,
                                        embed=dict(genomes=a.showcase_genomes.split(","), make_ax=make_ax, letter="" if a.maps_only else "a",
                                                   compact=a.compact_a, fs=FS_SHOW))
    if a.maps_only:                            # the supplementary figure: the maps alone
        save(fig, "indel_landscape_showcase" + a.tag + "_maps")
        pd.DataFrame(show_rows).to_csv(f"{D}/indel_landscape_showcase{a.tag}_panel_a_sites.csv", index=False)
        print("source data:", f"{D}/indel_landscape_showcase{a.tag}_panel_a_sites.csv")
        sys.exit(0)
    plt.rcParams["font.size"] = FS_SHOW       # (rsi.plot sets its own 6.5)
    t, b0 = (LOW_BOT + LOW) / geo["H"], LOW_BOT / geo["H"]
    BOX = {"lineage": dict(left=XB[0] / 7.2, right=XB[1] / 7.2, top=t, bottom=b0), "share": dict(left=XC[0] / 7.2, right=XC[1] / 7.2, top=t, bottom=b0),
           "genes": dict(left=XD[0] / 7.2, right=XD[1] / 7.2, top=t, bottom=t - GENES_H / geo["H"])}
    BANDS = 1 + GENOMES_X / (XB[1] - XB[0])
    if G22:                                    # the two rate panels one row higher
        up = (LOW_TOP + LOW + LOW_BOT) / geo["H"]
        BOX["lineage"].update(top=t + up, bottom=b0 + up)
        BOX["any"] = dict(left=XA2[0] / 7.2, right=XA2[1] / 7.2, top=t + up, bottom=b0 + up)
    GENES_HEAD = 1.38                         # panel d: the legend (4 lines of 7 pt) over the bars and the median note
    if a.compact:       # the legend ends left of the highest bar (11-15 genes) and stands over bars a third lower: no band kept free for it
        GENES_HEAD = 1.14
hab = ha[ha.role == "habitat"].sort_values("prokaryote_genomes", ascending=False).reset_index(drop=True)
y = np.arange(len(hab))
cols = [HAB_COLORS[h] for h in hab.habitat]
gsa = fig.add_gridspec(1, 4, left=0.125, right=0.55, top=0.94, bottom=0.60, wspace=0.16)
PANEL_A = (("metagenomes", None, "metagenomes"),      # no phage (shuai 2026-11-13)
           ("prokaryote_genomes", None, "circular complete\ngenomes"),
           ("indels_prokaryote", None, "indels with a\nmobility gene"),
           ("indels_recombinase", None, "indels with\na recombinase"))
if a.layout == "habitat_summary":
    # The habitat panel as its own supplementary figure (shuai 2026-12-04: "图美化一下，扩大点高度"): the four columns of
    # panel a at the same width, one row every 2.6 mm (1.7 mm in the panel, where the habitat names touch), a light band
    # under every second habitat to follow a row across the columns, thousands separators on the axes.
    plt.close(fig)
    # The two indel columns counted from the events themselves, as panel_a() of bench/indel_landscape_data.py counts them
    # (per sample, every counted event outside the phage genomes; a habitat = the habitat of its samples in
    # panel_a_samples.csv). With no filter this has to give the columns of the two tables back; then the filter is applied.
    ps = pd.read_csv(f"{D}/panel_a_samples.csv", dtype={"sample": str})
    pe = ev[ev.set != "phage"]
    assert set(pe["sample"]) <= set(ps["sample"]), "events of a sample that panel_a_samples.csv does not hold"

    def indel_columns(n):
        x = pe[pe.n_genes_in >= n] if n > 0 else pe
        s = ps.copy()
        for col, y in (("indels_prokaryote", x), ("indels_recombinase", x[x.mobility_gene.isin([m for m in MOB if m != "DDE_IS_transposase"])])):
            s[col] = s["sample"].map(y.groupby("sample").size()).fillna(0).astype(int)
        h = s.groupby(["role", "habitat"])[["indels_prokaryote", "indels_recombinase"]].sum()
        return s, h.reindex(pd.MultiIndex.from_frame(ha[["role", "habitat"]]))
    s0, h0 = indel_columns(0)
    for col in ("indels_prokaryote", "indels_recombinase"):
        assert (s0[col] == ps[col]).all(), f"{col}: the events do not reproduce panel_a_samples.csv"
        assert (h0[col].to_numpy() == ha[col].to_numpy()).all(), f"{col}: the events do not reproduce panel_a_habitats.csv"
    if MING:
        sn, hn = indel_columns(MING)
        for col in ("indels_prokaryote", "indels_recombinase"):
            ps[col] = sn[col]
            ha[col] = hn[col].to_numpy()
            hab[col] = hab.habitat.map(ha[ha.role == "habitat"].set_index("habitat")[col]).astype(int)
        keep = ["role", "habitat", "metagenomes", "prokaryote_genomes", "prokaryote_genomes_ge5x", "indels_prokaryote", "indels_recombinase"]
        ha[keep].assign(min_genes=MING).to_csv(f"{D}/panel_a_habitats{a.tag}.csv", index=False)
        ps[["role", "habitat", "sample"] + keep[3:]].assign(min_genes=MING).to_csv(f"{D}/panel_a_samples{a.tag}.csv", index=False)
        print("source data:", f"{D}/panel_a_habitats{a.tag}.csv", f"{D}/panel_a_samples{a.tag}.csv")
    # 2026-12-22 (shuai: "redraw Figure S6 on the survey set"): the genome column counts the survey genomes (depth >= 5x,
    # prokaryote_genomes_ge5x), the set the two indel columns have always counted (indel_landscape_data.py keeps only the
    # events of the genomes in_stats) and the set of the text; it counted every complete genome before, two more (1,928
    # against 1,926: one soil and one activated sludge genome below 5x). Panel a of the other layouts is not changed.
    SUMMARY = tuple((("prokaryote_genomes_ge5x", e, xl) if m == "prokaryote_genomes" else (m, e, xl)) for m, e, xl in PANEL_A)
    hab = hab.sort_values("prokaryote_genomes_ge5x", ascending=False, kind="stable").reset_index(drop=True)
    cols = [HAB_COLORS[h] for h in hab.habitat]
    ROW, AW, LEFT, RIGHT, TOP, BOT = 2.6, 78.0, 27.0, 3.0, 2.0, 11.0                # mm
    FW, FH = LEFT + AW + RIGHT, TOP + ROW * len(hab) + BOT
    fig = plt.figure(figsize=(FW * MM, FH * MM))
    gsh = fig.add_gridspec(1, 4, left=LEFT / FW, right=(LEFT + AW) / FW, top=1 - TOP / FH, bottom=BOT / FH, wspace=0.16)
    for k, (main, _, xl) in enumerate(SUMMARY):
        ax = fig.add_subplot(gsh[0, k])
        v = hab[main].values
        for yi in y[1::2]:
            ax.axhspan(yi - 0.5, yi + 0.5, color="#F3F3F3", lw=0, zorder=0)
        ax.barh(y, v, height=0.68, color=cols, edgecolor=INK, linewidth=0.3, zorder=2)
        for yi, t in zip(y, v):
            ax.text(t + v.max() * 0.03, yi, f"{t:,}", va="center", ha="left", color=INK, fontsize=5.8, zorder=3)
        ax.set_xlim(0, v.max() * 1.58); ax.set_ylim(len(hab) - 0.5, -0.5)   # room for the longest value label inside the band
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(2, integer=True))
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, _: f"{int(x):,}"))
        ax.set_xlabel(xl, labelpad=2.5); ax.tick_params(axis="x", pad=1.5, length=2.2); ax.tick_params(axis="y", length=0, pad=3)
        ax.set_yticks(y); ax.set_yticklabels(hab.habitat if k == 0 else [], fontsize=6.5)
    save(fig, "indel_landscape_habitat_summary" + a.tag)
    print(f"habitat summary ({FW:g} x {FH:g} mm before the tight crop):", int(hab.metagenomes.sum()), "metagenomes,", len(hab), "habitats,",
          f"{int(hab.prokaryote_genomes_ge5x.sum()):,} genomes (depth >= 5x; {int(hab.prokaryote_genomes.sum()):,} at any depth),",
          f"{int(hab.indels_prokaryote.sum()):,} indels with a mobility gene,",
          f"{int(hab.indels_recombinase.sum()):,} with a recombinase" + (f"; both indel counts: >= {MING} genes" if MING else ""))
    sys.exit(0)
for k, (main, extra, xl) in enumerate(() if SHOW else PANEL_A):      # the showcase layout has no habitat panel
    ax = fig.add_subplot(gsa[0, k])
    v = hab[main].values
    tot = v + hab[extra].values if extra else v
    ax.barh(y, v, height=0.66, color=cols, edgecolor=INK, linewidth=0.3)
    if extra:
        ax.barh(y, tot - v, left=v, height=0.66, color="white", edgecolor=INK, linewidth=0.3, hatch="//////")
    for yi, t in zip(y, tot):
        ax.text(t + tot.max() * 0.03, yi, f"{t:,}", va="center", ha="left", color=INK, fontsize=5.5)
    ax.set_xlim(0, tot.max() * 1.5); ax.set_ylim(len(hab) - 0.4, -0.6)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(2, integer=True))
    ax.set_xlabel(xl); ax.tick_params(axis="x", pad=1.5); ax.tick_params(axis="y", length=0)
    ax.set_yticks(y); ax.set_yticklabels(hab.habitat if k == 0 else [])
    if k == 0:
        panel(ax, "a", dx=-0.85)

# b: number of genes in the non-redundant elements, stacked by the mobility gene inside (shuai 2026-11-17: "put it in fig 2
# panel b, and retain the original length one as supp"; before: the element length, now the supplementary figure
# indel_landscape_element_length drawn below). Gene numbers in named bins of equal drawn width: no bar's height depends on
# a bin width.
GENE_BINS = [(1, 1), (2, 2), (3, 3), (4, 4), (5, 5), (6, 7), (8, 10), (11, 15), (16, 20), (21, 30), (31, 50), (51, 100), (101, 10 ** 6)]
assert all(not (lo < MING <= hi) for lo, hi in GENE_BINS), "--min-genes cuts a gene bin"
GENE_BINS = [b for b in GENE_BINS if b[1] >= MING]                                  # --min-genes: the bins below it are not drawn
GENE_LAB = [str(lo) if lo == hi else (f"{lo}-{hi}" if hi < 10 ** 6 else f">{lo - 1}") for lo, hi in GENE_BINS]
ax = fig.add_subplot(fig.add_gridspec(1, 1, **BOX["genes"])[0, 0]); panel(ax, LET["genes"], dx=-0.14)
sv = ev[ev.set == "survey"]
el_all = sv[sv.element_rep == 1] if a.b_unit == "elements" else sv                  # every element: the supplementary length figure
MOB_B = [c for c in MOB if not (a.no_transposase and c == "DDE_IS_transposase")]      # default: the elements with a recombinase only
kept = element_filter.representatives(sv, MING)                                     # --min-genes: the rule of bench/element_filter.py
el = kept[kept.element_rep == 1] if a.b_unit == "elements" else kept
el = el[el.mobility_gene.isin(MOB_B)]
xb, bottom, gene_rows = np.arange(len(GENE_BINS)), np.zeros(len(GENE_BINS)), []
for c in MOB_B[::-1]:
    v = el.loc[el.mobility_gene == c, "n_genes_in"]
    h = np.array([((v >= lo) & (v <= hi)).sum() for lo, hi in GENE_BINS])
    assert h.sum() == len(v), c
    ax.bar(xb, h, width=0.88, bottom=bottom, color=MOB_COL[c], edgecolor="white", linewidth=0.25,      # showcase: the name alone
           label=MOB_LABEL[c] if SHOW else f"{MOB_LABEL[c]} ({len(v):,}; median {v.median():g})")       # (shuai 2026-12-08: "d legend 不需要数目和median")
    bottom += h
    gene_rows += [dict(mobility_gene=c, genes_in_element=l, elements=int(k)) for l, k in zip(GENE_LAB, h)]
pd.DataFrame(gene_rows).to_csv(f"{D}/panel_b_gene_bins{a.tag}.csv", index=False)
gmed = float(el.n_genes_in.median())
gmi = next(i for i, (lo, hi) in enumerate(GENE_BINS) if lo <= gmed <= hi)
HEAD_F = (GENES_HEAD if SHOW else 1.45) if a.no_transposase else 1.04      # y axis end / highest bar: room for the legend over the bars
ax.axvline(gmi, ymax=1.10 / HEAD_F if a.no_transposase else 1.0, color=INK, lw=0.7, ls=(0, (3, 2)), zorder=0)   # ends under the legend
ax.text(gmi + 0.15, bottom.max() * (1.09 if a.no_transposase else 1.02), f"median {gmed:g} genes", ha="left", va="top", color=INK)
# (the legend starts right of the median line)
ax.set_ylim(0, bottom.max() * HEAD_F); ax.set_xlim(-0.7, len(GENE_BINS) - 0.3)
ax.set_xticks(xb); ax.set_xticklabels(GENE_LAB, fontsize=FS_SHOW if SHOW else 5.4, rotation=45 if SHOW else 40, ha="right", rotation_mode="anchor")
ax.tick_params(axis="x", length=0, pad=2)
ax.set_xlabel("genes in the element"); ax.set_ylabel("elements" if a.b_unit == "elements" else "indels")
hd, lb = ax.get_legend_handles_labels()
ax.legend(hd[::-1], lb[::-1], frameon=False, handlelength=0.9,      # without the transposase peak at 1 to 2 genes the left is free
          **(dict(loc="upper left", bbox_to_anchor=(0.0, 1.0)) if a.no_transposase else dict(loc="upper right", bbox_to_anchor=(1.035, 0.86))),
          handletextpad=0.4, labelspacing=0.25, borderaxespad=0.0,
          title="recombinase type ({}, {})".format(*sorted((LET["share"], LET["genes"]))) if SHOW else "mobility gene inside (elements; median)",      # (shuai 2026-12-08: "改为 recombinase type"; "这个legend 是 c d共享的，图里明确一下": the colours of the share panel too)
          title_fontsize=FS_SHOW if SHOW else 5.6, fontsize=FS_SHOW if SHOW else 5.6, alignment="left")

GROUP_HANDLES = [plt.Line2D([], [], marker="o", ls="", ms=4.2, color=GROUP_COLORS[k], mec="white", mew=0.6,
                            label="CPR (lineages)" if k == "CPR" else GROUP_LABEL[k]) for k in GROUPS]
SHOW_LEGEND = dict(handles=GROUP_HANDLES + [plt.Line2D([], [], color="#444444", lw=1.4, marker="o", ms=4.2, mfc="#444444", mec="white", mew=0.6,
                                                       label=f"point: estimate\nline: 95 % CI")],
                   frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.0), handlelength=1.3, handletextpad=0.4, labelspacing=0.3,
                   borderaxespad=0.25, alignment="left")
if G22:
    # the first panel of the grid (Figure 1 until 2026-12-09): the indels with >= N genes, with or without a recombinase; the same
    # model set and model form (D+P) as the panel right of it, its own order of the lineages. The key of both panels stands here.
    ax = fig.add_subplot(fig.add_gridspec(1, 1, **BOX["any"])[0, 0]); panel(ax, LET["any"])
    ex = pd.read_csv(f"{D}/model_estimates_all_indels.tsv", sep="\t")
    ex = ex[ex.response == f"indels with >= {MING} genes"]
    assert len(ex), f"model_estimates_all_indels.tsv has no response 'indels with >= {MING} genes'"
    e0 = dots(ax, "D+P", "phylum", lambda r: GROUP_COLORS[r.host_group], clip_outlier=True, tab=ex, what=f"indels with \u2265 {MING} genes", bands=BANDS)
    assert len(e0) == n_lin, "the two rate panels differ in their lineages"
    ax.legend(**SHOW_LEGEND)
ax = fig.add_subplot(fig.add_gridspec(1, 1, **BOX["lineage"])[0, 0]); panel(ax, LET["lineage"], dx=-0.73)
if a.cd == "counts":
    t1, dcd = counts(ax, "phylum_model", lambda k, x: GROUP_COLORS[x.host_group.mode().iloc[0]])
else:
    if MING:        # the response "indels with a recombinase and >= N genes" (bench/indel_landscape_all_indels.py --min-genes N)
        est_ge = pd.read_csv(f"{D}/model_estimates_ge{MING}genes.tsv", sep="\t")
        e1 = dots(ax, "D+P", "phylum", lambda r: GROUP_COLORS[r.host_group], clip_outlier=True, tab=est_ge,
                  what=f"indels with a recombinase\nand \u2265 {MING} genes", bands=BANDS)
    else:
        e1 = dots(ax, "D+P", "phylum", lambda r: GROUP_COLORS[r.host_group], recombinase=a.no_transposase, clip_outlier=True, bands=BANDS)
if SHOW:        # as in Figure 1: inside the panel, under the high rows (the lower rows end left of it), with the mark's meaning
    assert len(e1) == n_lin, "the lower panels were sized for another number of lineages"
    if not G22:                                # (the grid: one key, in the panel left of this one)
        ax.legend(**SHOW_LEGEND)
else:
    fig.legend(handles=GROUP_HANDLES, frameon=False, loc="lower left", bbox_to_anchor=GROUP_LEGEND_XY, ncol=2,
               handletextpad=0.0, columnspacing=0.5, labelspacing=0.2, borderaxespad=0.0)      # the host groups of c

# genome length is not in the main figure (shuai 2026-11-13: no relation, "可以去掉"); it is a supplementary figure

# d: the mobility gene inside the non-redundant elements of each phylum (shuai 2026-11-13: "放进 figure 2"), the phyla of
# c in the same order; an element = one record per sequence cluster WITHIN the phylum (PASS first, then the longest)
ax = fig.add_subplot(fig.add_gridspec(1, 1, **BOX["share"])[0, 0]); panel(ax, LET["share"], dx=-0.02)
phy_order = list(t1.index) if a.cd == "counts" else list(e1.level)
# --min-genes: the elements whose representative has >= N genes (bench/element_filter.py), their events with >= N genes
pe = element_filter.representatives(sv, MING)
pe = pe.merge(g_all[["genome_id", "phylum_model"]], on="genome_id")
pe = pe.assign(p=pe["filter"].ne("PASS")).sort_values(["phylum_model", "element", "p", "element_bp"],
                                                       ascending=[True, True, True, False]).drop_duplicates(["phylum_model", "element"])
mp = pe.groupby(["phylum_model", "mobility_gene"]).size().unstack(fill_value=0).reindex(index=phy_order, columns=MOB_B, fill_value=0)   # MOB_B = MOB, or without the transposase-only elements (--no-transposase)
yy, left, nn = np.arange(len(mp)), np.zeros(len(mp)), mp.sum(1).values
assert (nn > 0).all(), "a group of panel c without any element of panel d"
for c in MOB_B:
    w = 100 * mp[c].values / nn
    ax.barh(yy, w, left=left, height=0.72, color=MOB_COL[c], edgecolor="white", linewidth=0.3)
    left += w
tot = nn
if SHOW:
    # shuai 2026-11-25 ("174/256, 256 should be the total number"): beside the elements with a recombinase, every
    # non-redundant element of the lineage = all its complete indels >= 500 bp (events_before_filter.csv: with a
    # recombinase, a transposase only or no mobility gene), one per sequence cluster within the lineage as the numerator
    bf = pd.read_csv(f"{D}/events_before_filter.csv", dtype={"sample": str}, low_memory=False)
    bf = bf[bf.set == "survey"].merge(g_all[["genome_id", "phylum_model"]], on="genome_id")
    assert bf.event_bp.min() >= 500 and bf.element.notna().all()
    if MING:      # an element without a mobility gene has no stored representative (element_rep is of the counted events): the
        bf = bf[bf.n_genes_in >= MING]      # total is the elements with an event of >= N genes (not drawn; a table column)
    tot = bf.drop_duplicates(["phylum_model", "element"]).groupby("phylum_model").size().reindex(phy_order).values
    assert (tot >= nn).all(), "fewer elements than elements with a recombinase"
    share = mp.assign(elements_with_recombinase=nn, all_elements=tot)
    share.index.name = "lineage"
    share.to_csv(f"{D}/indel_landscape_showcase{a.tag}_panel_c_elements.csv")
    # (until 2026-12-08 the two numbers stood right of every bar under the header "with a recombinase / all elements"; shuai:
    # "c 去除这个注释". They are in the table written above, columns elements_with_recombinase and all_elements.)
for yi, k, t in () if SHOW else zip(yy, nn, tot):
    ax.text(101.5, yi, f"{k:,}", va="center", ha="left", fontsize=5.5, color=INK)
if G22:          # the shares stand under the first rate panel, not beside their own: the lineage names and the genomes once more, left of the bars
    tr, wd = ax.get_yaxis_transform(), XC[1] - XC[0]
    for yi, r in zip(yy, e1.itertuples()):
        cpr = r.host_group == "CPR"
        ax.text((NAME_X - XC[0]) / wd, yi, r.level, transform=tr, ha="right", va="center", fontweight="bold" if cpr else "normal",
                color=GROUP_COLORS["CPR"] if cpr else INK)
        ax.text((GEN_X - XC[0]) / wd, yi, f"{r.genomes:,}", transform=tr, ha="right", va="center", color=INK)
    ax.text((GEN_X - XC[0]) / wd, -0.68, "genomes", transform=tr, ha="right", va="bottom", color=INK)
ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100]); ax.set_ylim(len(mp) - 0.4, -0.6)
ax.set_yticks(yy); ax.set_yticklabels([]); ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlabel("elements by recombinase inside (%)" if a.no_transposase else "elements by mobility gene inside (%)")

if SHOW:                                     # no habitat panel; the figure is saved at the size the tracks of a gave it
    save(fig, "indel_landscape_showcase" + a.tag + ("_grid" if G22 else "") + ("_nomaps" if a.no_maps else "") + ("_compact" if a.compact else ""))
    if G22:
        print("grid:", LET, "| the first rate panel: model_estimates_all_indels.tsv, response", f"'indels with >= {MING} genes', D+P |",
              "; ".join(f"{x.level} {x.est_per_mb:.2f} [{x.ci_lo:.2f}-{x.ci_hi:.2f}] n={x.genomes}" for x in e0.itertuples()))
        print("genomes that differ between the two rate panels:", {x.level: (int(x.genomes), int(e1.set_index("level").genomes[x.level]))
                                                                      for x in e0.itertuples() if x.genomes != e1.set_index("level").genomes[x.level]})
    if a.no_maps:
        sys.exit(0)
    pd.DataFrame(show_rows).to_csv(f"{D}/indel_landscape_showcase{a.tag}_panel_a_sites.csv", index=False)
    print("source data: a", f"{D}/indel_landscape_showcase{a.tag}_panel_a_sites.csv", "| b", f"model_estimates{'_ge%dgenes' % MING if MING else ''}.tsv", "| c",
          f"{D}/indel_landscape_showcase{a.tag}_panel_c_elements.csv (from panel_b_events.csv, events_before_filter.csv) | d panel_b_gene_bins{a.tag}.csv")
    sys.exit(0)
ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.805, right=0.985, top=0.47, bottom=0.085)[0, 0]); panel(ax, "e", dx=-0.80)
if a.cd == "counts":
    t3, _ = counts(ax, "habitat", lambda k, x: HAB_COLORS[k], min_n=MIN_HAB)
else:
    e3 = dots(ax, "D+H", "habitat", lambda r: HAB_COLORS[r.level], min_genomes=MIN_HAB)
# the panels are laid out in figure fractions: the figure grows with the number of rows of a (habitats) and c / d (phyla)
# so that a row keeps its height (21 habitats / 24 phyla fit 128 mm; 25 habitats / 28 phyla of release 2026-11-24 overlapped).
fig.set_size_inches(183 * MM, 128 * MM * max(1.0, len(hab) / 21, len(mp) / 24))
save(fig, "indel_landscape" + a.tag)
if a.tag:                                    # a preview: nothing else of the folder is redrawn
    print("b:", {c: int((el.mobility_gene == c).sum()) for c in MOB_B}, "| median genes", float(el.n_genes_in.median()))
    print("c:", "; ".join(f"{r.level} {r.est_per_mb:.2f} [{r.ci_lo:.2f}-{r.ci_hi:.2f}]" for r in e1.itertuples()))
    print("d:", "; ".join(f"{k} " + " / ".join(str(int(mp.loc[k, c])) for c in MOB_B) for k in mp.index), "| columns:", MOB_B)
    sys.exit(0)

# ================================================= supplementary: length of the non-redundant elements (panel b until
# 2026-11-17), stacked by the mobility gene inside
fig = plt.figure(figsize=(89 * MM, 62 * MM))
ax = fig.add_axes([0.14, 0.17, 0.84, 0.79])
edges = np.logspace(np.log10(500), 5, 36)
bottom = np.zeros(len(edges) - 1)
for c in MOB[::-1]:
    h = np.histogram(el_all.loc[el_all.mobility_gene == c, "element_bp"], edges)[0]
    ax.bar(edges[:-1], h, width=np.diff(edges), bottom=bottom, align="edge", color=MOB_COL[c], edgecolor="white",
           linewidth=0.25, label=f"{MOB_LABEL[c]} ({int(h.sum()):,})")
    bottom += h
med = float(el_all.element_bp.median())
ax.axvline(med, color=INK, lw=0.7, ls=(0, (3, 2)))
ax.set_ylim(0, bottom.max() * 1.32)             # head room: the legend sits above the bars
ax.text(med * 1.08, bottom.max() * 1.31, f"median {med / 1000:.1f} kb", ha="left", va="top", color=INK)
ax.set_xscale("log"); ax.set_xlim(500, 1e5)
ax.set_xticks([500, 1000, 2000, 5000, 10000, 20000, 50000, 100000])
ax.set_xticklabels(["0.5", "1", "2", "5", "10", "20", "50", "100"]); ax.minorticks_off()
ax.set_xlabel("element length (kb)"); ax.set_ylabel("elements" if a.b_unit == "elements" else "indels")
hd, lb = ax.get_legend_handles_labels()
ax.legend(hd[::-1], lb[::-1], frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.91), handlelength=0.9,
          handletextpad=0.4, labelspacing=0.25, borderaxespad=0.0, title="mobility gene inside the element",
          title_fontsize=5.6, fontsize=5.6, alignment="left")
save(fig, "indel_landscape_element_length")

# =========================================================== supplementary: indel density against genome length
# shuai 2026-11-13: "只画 genome length 的 correlation 就好了，其他的似乎无必要": this single panel replaces the detail
# figure as the supplementary figure (the detail figure is still drawn with --detail)
sp = fit[(fit.table == "spearman_length") & (fit.model == "depth-adjusted") & (fit.term == "all")].iloc[0]
lc = fit[(fit.table == "length_coef") & (fit.model == "D+H+P+L")].iloc[0]
fig = plt.figure(figsize=(89 * MM, 78 * MM))
ax = fig.add_axes([0.16, 0.15, 0.81, 0.74])
for k in ["bacteria (other)", "archaea (other)", "DPANN", "CPR"]:
    x = g[g.host_group == k]
    ax.scatter(x.genome_length / 1e6, x.adj_per_mb, s=5, color=GROUP_COLORS[k], alpha=0.6, lw=0.2, edgecolor="white",
               label=f"{GROUP_LABEL[k]} ({len(x)})", zorder=3)
ax.set_xscale("log"); ax.set_xticks([0.5, 1, 2, 5, 10]); ax.set_xticklabels(["0.5", "1", "2", "5", "10"]); ax.minorticks_off()
density_axis(ax, top=4000)          # head room for the legend
ax.set_xlabel("genome length (Mb)"); ax.set_ylabel(f"indels per Mb at {REF}x depth")
ax.legend(frameon=False, loc="upper right", ncol=2, handlelength=0.8, handletextpad=0.3, borderaxespad=0.0,
          labelspacing=0.25, columnspacing=0.8, markerscale=1.3)
ax.set_title(f"Spearman rho = {sp.rho:.2f}, {pval(sp.p)} ({len(g):,} genomes)", loc="left", color=INK)
save(fig, "indel_landscape_genome_length")

# ================================================================================ detail figure (only with --detail)
if a.detail:
    fig = plt.figure(figsize=(183 * MM, 205 * MM))
    top, mid, bot = (0.965, 0.735), (0.615, 0.405), (0.265, 0.065)

    # ---- a: the dataset per habitat
    gsa = fig.add_gridspec(1, 3, left=0.155, right=0.60, top=top[0], bottom=top[1], wspace=0.14)
    hab = ha[ha.role == "habitat"].sort_values("prokaryote_genomes", ascending=False)
    ctl = ha[ha.role == "control"].sort_values("prokaryote_genomes", ascending=False)
    rows = pd.concat([hab, ctl]).reset_index(drop=True)
    y = np.r_[np.arange(len(hab)), len(hab) + 0.6 + np.arange(len(ctl))]
    cols = [HAB_COLORS[h] for h in rows.habitat]
    specs = [("metagenomes", None, "metagenomes"),
             ("prokaryote_genomes", None, "circular complete\ngenomes"),
             ("indels_prokaryote", None, "complete indels")]
    for k, (main, extra, xl) in enumerate(specs):
        ax = fig.add_subplot(gsa[0, k])
        v = rows[main].values
        ax.barh(y, v, height=0.66, color=cols, edgecolor=INK, linewidth=0.3)
        tot = v.copy()
        if extra:
            x2 = rows[extra].values
            ax.barh(y, x2, left=v, height=0.66, color="white", edgecolor=INK, linewidth=0.3, hatch="//////")
            tot = v + x2
        xmax = tot.max()
        for yi, m, t in zip(y, v, tot):
            lab = f"{m:,}" + (f" + {t - m:,}" if extra and t > m else "")
            ax.text(t + xmax * 0.03, yi, lab, va="center", ha="left", color=INK, fontsize=5.5)
        ax.set_xlim(0, xmax * (2.05 if extra else 1.35)); ax.set_ylim(y.max() + 0.6, -0.6)
        ax.set_xlabel(xl); ax.tick_params(axis="x", pad=1.5)
        ax.set_yticks(y)
        if k == 0:
            ax.set_yticklabels(rows.habitat)
            panel(ax, "a", dx=-0.85)
        else:
            ax.set_yticklabels([])
        ax.tick_params(axis="y", length=0)
        ax.axhline(len(hab) - 0.2, color=GRID, lw=0.6)
    fig.text(0.155, top[0] + 0.0075, f"{int(hab.metagenomes.sum())} metagenomes of {len(hab)} habitats, two controls",
             fontsize=7, color=INK, va="bottom")

    # ---- b: indel length by mobility class
    ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.775, right=0.985, top=top[0], bottom=top[1])[0, 0]); panel(ax, "b", dx=-0.72)
    sv = ev[ev.set == "survey"]
    present = [c for c in CLASS_ORDER if (sv.sv_class == c).any()]
    edges = np.logspace(np.log10(500), 5, 33)
    mids = np.sqrt(edges[:-1] * edges[1:])
    for i, c in enumerate(present):
        x = sv.loc[sv.sv_class == c, "event_bp"].values
        h = np.histogram(x, edges)[0].astype(float)
        h = h / h.max() * 0.86
        ax.fill_between(mids, i - h, i, step="mid", color=CLASS_COL[c], edgecolor=INK, linewidth=0.4, zorder=3 + i,
                        hatch="//////" if c == "not annotated" else None)
        ax.plot(np.median(x), i + 0.16, "^", ms=2.6, color=INK, mew=0, zorder=20)
    ax.set_xscale("log"); ax.set_xlim(500, 1e5)
    ax.set_xticks([500, 1000, 2000, 5000, 10000, 20000, 50000, 100000])
    ax.set_xticklabels(["0.5", "1", "2", "5", "10", "20", "50", "100"]); ax.minorticks_off()
    ax.set_ylim(len(present) - 0.5, -1.05)
    ax.set_yticks(range(len(present)))
    ax.set_yticklabels([f"{CLASS_LABEL[c]} ({(sv.sv_class == c).sum():,})" for c in present])
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("indel size (kb)")
    ax.set_title(f"Size of {len(sv):,} indels by element class", loc="left", color=INK)

    # ---- c: phyla
    ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.075, right=0.985, top=mid[0], bottom=mid[1])[0, 0]); panel(ax, "c", dx=-0.035)
    e = groups(ax, "D+P", "phylum", lambda r: GROUP_COLORS[r.host_group], lambda r: f"{r.level} ({r.genomes})")
    hg = [plt.Rectangle((0, 0), 1, 1, fc=GROUP_COLORS[k], alpha=0.55, ec=INK, lw=0.4, label=GROUP_LABEL[k])
          for k in GROUPS if k in set(e.host_group)]
    marker_legend(ax, extra=hg, loc="upper right", ncol=2, columnspacing=1.2)
    lr = fit[(fit.table == "lr_test") & (fit.term == "phylum | depth")].iloc[0]
    ax.set_title(f"Phyla at equal depth ({len(e)} phyla with >= 10 genomes; phylum term {pval(lr.p)})", loc="left", color=INK)

    # ---- d: genome length
    ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.075, right=0.40, top=bot[0], bottom=bot[1])[0, 0]); panel(ax, "d", dx=-0.13)
    for k in ["bacteria (other)", "archaea (other)", "DPANN", "CPR"]:
        x = g[g.host_group == k]
        ax.scatter(x.genome_length / 1e6, x.adj_per_mb, s=5, color=GROUP_COLORS[k], alpha=0.6, lw=0.2, edgecolor="white",
                   label=f"{GROUP_LABEL[k]} ({len(x)})", zorder=3)
    ax.set_xscale("log"); ax.set_xticks([0.5, 1, 2, 5, 10]); ax.set_xticklabels(["0.5", "1", "2", "5", "10"]); ax.minorticks_off()
    density_axis(ax, top=4000)          # head room for the legend
    ax.set_xlabel("genome length (Mb)"); ax.set_ylabel(f"complete indels per Mb at {REF}x")
    sp = fit[(fit.table == "spearman_length") & (fit.model == "depth-adjusted") & (fit.term == "all")].iloc[0]
    lc = fit[(fit.table == "length_coef") & (fit.model == "D+H+P+L")].iloc[0]
    ax.legend(frameon=False, loc="upper right", ncol=2, handlelength=0.8, handletextpad=0.3, borderaxespad=0.0,
              labelspacing=0.25, columnspacing=0.8, markerscale=1.3)
    ax.set_title(f"Genome length: Spearman rho = {sp.rho:.2f} ({pval(sp.p)})", loc="left", color=INK, pad=11)
    ax.text(0, 1.012, f"length exponent given habitat and phylum {lc.coef:.2f} ({lc.ci_lo:.2f} to {lc.ci_hi:.2f})",
            transform=ax.transAxes, ha="left", va="bottom", color=MUTED, fontsize=5.5)

    # ---- e: habitats
    ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.50, right=0.985, top=bot[0], bottom=bot[1])[0, 0]); panel(ax, "e", dx=-0.075)
    e2 = groups(ax, "D+H", "habitat", lambda r: HAB_COLORS[r.level],
                lambda r: f"{r.level} ({r.genomes})")
    marker_legend(ax, extra=[plt.Line2D([], [], marker="D", ls="", ms=3.2, mfc="white", mec=INK, mew=0.7,
                                        label="model, < 3 metagenomes")], loc="upper right")
    lr = fit[(fit.table == "lr_test") & (fit.term == "habitat | depth")].iloc[0]
    ax.set_title(f"Habitats at equal depth (habitat term {pval(lr.p)})", loc="left", color=INK)
    save(fig, "indel_landscape_detail")

# ===================================================================================== supplementary: depth
fig = plt.figure(figsize=(183 * MM, 150 * MM))
gs = fig.add_gridspec(1, 3, left=0.07, right=0.985, top=0.94, bottom=0.62, wspace=0.42)
gsb = fig.add_gridspec(1, 3, left=0.07, right=0.985, top=0.46, bottom=0.17, wspace=0.30, width_ratios=[0.95, 1.5, 1.5])

ax = fig.add_subplot(gs[0, 0]); panel(ax, "a", dx=-0.14)        # the depth curve
ax.fill_between(curve.depth, curve.ci_lo, curve.ci_hi, color="#0072B2", alpha=0.2, lw=0)
ax.plot(curve.depth, curve.relative_to_ref, color="#0072B2", lw=1.2)
ax.axhline(1, color=GRID, lw=0.5); ax.axvline(REF, color=GRID, lw=0.5)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xticks([5, 10, 20, 50, 100, 300]); ax.set_xticklabels(["5", "10", "20", "50", "100", "300"]); ax.minorticks_off()
ax.set_yticks([0.1, 0.2, 0.5, 1, 2, 5]); ax.set_yticklabels(["0.1", "0.2", "0.5", "1", "2", "5"])
ax.set_xlabel("read depth of the genome (x)"); ax.set_ylabel(f"indels found relative to {REF}x")
ax.set_title(f"Depth curve of the model ({form})", loc="left", color=INK)

ax = fig.add_subplot(gs[0, 1]); panel(ax, "b", dx=-0.14)        # raw density vs depth
z = g[g.n_indel > 0]
ax.scatter(g.depth_used, g.indel_per_mb, s=3, color="#999999", alpha=0.5, lw=0)
ax.set_xscale("log"); density_axis(ax)
ax.set_xticks([5, 10, 20, 50, 100, 300]); ax.set_xticklabels(["5", "10", "20", "50", "100", "300"]); ax.minorticks_off()
r0 = diag[(diag.check == "spearman_depth_raw") & (diag.group == "all: survey")].rho.iloc[0]
ax.set_xlabel("read depth of the genome (x)"); ax.set_ylabel("complete indels per Mb, as observed")
ax.set_title(f"Observed: Spearman rho = {r0:.2f}", loc="left", color=INK)

ax = fig.add_subplot(gs[0, 2]); panel(ax, "c", dx=-0.14)        # adjusted density vs depth
ax.scatter(g.depth_used, g.adj_per_mb, s=3, color="#0072B2", alpha=0.5, lw=0)
ax.set_xscale("log"); density_axis(ax)
ax.set_xticks([5, 10, 20, 50, 100, 300]); ax.set_xticklabels(["5", "10", "20", "50", "100", "300"]); ax.minorticks_off()
r1 = diag[(diag.check == "spearman_depth_depth-adjusted") & (diag.group == "all: survey")]
ax.set_xlabel("read depth of the genome (x)"); ax.set_ylabel(f"complete indels per Mb at {REF}x")
ax.set_title(f"Adjusted: rho = {r1.rho.iloc[0]:.2f} ({r1.rho_genomes_with_event.iloc[0]:.2f} without zeros)",
             loc="left", color=INK)

ax = fig.add_subplot(gsb[0, 0]); panel(ax, "d", dx=-0.14)        # fit per depth stratum
o = diag[(diag.check == "observed_vs_predicted") & (diag.depth_form == form)]
x = np.arange(len(o))
ax.bar(x - 0.19, o.pct_with_event_observed, 0.36, color="#999999", edgecolor="white", linewidth=0.6, label="observed")
ax.bar(x + 0.19, o.pct_with_event_predicted, 0.36, color="#0072B2", edgecolor="white", linewidth=0.6, label="model")
ax.set_xticks(x); ax.set_xticklabels([f"{b}\n({n})" for b, n in zip(o.group.str.replace("x", ""), o.genomes)], fontsize=4.6)
ax.set_ylim(0, 100); ax.set_xlabel("read depth stratum (genomes)"); ax.set_ylabel("genomes with >= 1 indel (%)")
ax.legend(frameon=False, loc="upper left", handlelength=1.0)
ax.set_title("Fit per depth stratum", loc="left", color=INK)

for k, (model, factor, title) in enumerate((("D+H", "habitat", "Habitats"), ("D+P", "phylum", "Phyla"))):
    ax = fig.add_subplot(gsb[0, k + 1]); panel(ax, "ef"[k], dx=-0.12 if k == 0 else -0.08)   # raw pooled vs the model at the reference depth
    e = est[(est.model == model) & (est.factor == factor) & (est.level != "other")].sort_values("est_per_mb", ascending=False)
    x = np.arange(len(e))
    for xi, r in zip(x, e.itertuples()):
        ax.plot([xi, xi], [r.raw_pooled_per_mb, r.est_per_mb], color=GRID, lw=1.2, zorder=1)
    ax.plot(x, e.raw_pooled_per_mb, "o", ms=3.4, mfc="white", mec="#999999", mew=0.8, label="pooled, not adjusted")
    ax.plot(x, e.est_per_mb, "D", ms=3.2, color=INK, label=f"model, {REF}x")
    ax.set_yscale("log"); ax.set_yticks([0.3, 1, 3, 10, 30]); ax.set_yticklabels(["0.3", "1", "3", "10", "30"]); ax.minorticks_off()
    ax.set_xticks(x); ax.set_xticklabels([f"{l} ({d:.0f}x)" for l, d in zip(e.level, e.median_depth)], rotation=90, ha="center", fontsize=5)   # vertical: one label per ~2 mm for the 25-30 groups of release 2026-11-24
    ax.set_ylabel("complete indels per Mb"); ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
    if k == 0:
        ax.legend(frameon=False, loc="upper right", handlelength=1.0)
    ax.set_title(f"{title}, before and after (median depth)", loc="left", color=INK, fontsize=6.5)
save(fig, "indel_landscape_depth")

# ---- key numbers
print("source data:", f"{D}/indel_landscape_source_data.csv, panel_a_samples.csv, panel_b_events.csv")
print(f"a: {int(hab.metagenomes.sum())} metagenomes, {len(hab)} habitats, {int(hab.prokaryote_genomes.sum()):,} circular "
      f"complete prokaryote genomes, {int(hab.indels_prokaryote.sum()):,} indels with a mobility gene (REP = INS + DEL; phage genomes not shown), "
      f"{int(hab.indels_recombinase.sum()):,} with a serine / tyrosine recombinase inside: "
      + ", ".join(f"{r.habitat} {r.indels_recombinase} ({100 * r.indels_recombinase / r.indels_prokaryote:.0f} %)" for r in hab.itertuples()))
print(f"b: {len(el):,} {a.b_unit} of {len(ev[ev.set == 'survey']):,} indels; median {el.element_bp.median():,.0f} bp; "
      f">= 5 kb {(el.element_bp >= 5000).sum():,} ({100 * (el.element_bp >= 5000).mean():.0f} %), >= 10 kb "
      f"{(el.element_bp >= 10000).sum():,} ({100 * (el.element_bp >= 10000).mean():.0f} %), longest {el.element_bp.max() / 1000:.0f} kb; "
      + ", ".join(f"{MOB_LABEL[c]} {(el.mobility_gene == c).sum():,} (median {el.loc[el.mobility_gene == c, 'element_bp'].median() / 1000:.1f} kb)" for c in MOB_B))
if a.detail:
    print("detail b: median size (bp) by finddel annotate class:", ", ".join(f"{c} {np.median(sv.loc[sv.sv_class == c, 'event_bp']):,.0f} (n {(sv.sv_class == c).sum():,})" for c in present))
print("d: % of the phylum's non-redundant elements (" + " / ".join(MOB_LABEL[c] for c in MOB_B) + "; n): "
      + "; ".join(f"{k} " + " / ".join(f"{100 * v / r.sum():.0f}" for v in r.values) + f" ({int(r.sum())})" for k, r in mp.iterrows()))
if a.cd == "counts":
    print(f"c, e: genomes with depth >= {a.min_depth:g}x: {len(dcd):,} of {len(g):,}, {int((dcd.n_recombinase > 0).sum())} with >= 1 "
          f"indel with a recombinase, {int((dcd.n_recombinase == 0).sum())} with none (shown at 0); mean per genome {dcd.n_recombinase.mean():.2f}")
    print("c: mean per genome by phylum (genomes):", ", ".join(f"{k} {r['mean']:.1f} ({int(r['size'])})" for k, r in t1.iterrows()))
    print("e: mean per genome by habitat (genomes):", ", ".join(f"{k} {r['mean']:.1f} ({int(r['size'])})" for k, r in t3.iterrows()))
else:
    print(f"c ({a.cd}): per Mb at {REF}x, {int(e1.genomes.sum())} genomes of the shown phyla ({int(e1.genomes_with_event.sum())} with one): "
          + ", ".join(f"{r.level} {r.est_per_mb:.2f} [{r.ci_lo:.2f}-{r.ci_hi:.2f}]" for r in e1.itertuples()))
    print(f"e: the same per habitat, {int(e3.genomes.sum())} genomes ({int(e3.genomes_with_event.sum())} with one): "
          + ", ".join(f"{r.level} {r.est_per_mb:.2f} [{r.ci_lo:.2f}-{r.ci_hi:.2f}]" for r in e3.itertuples()))
if a.detail:
    print(f"detail c: all indels per Mb at {REF}x, top phyla:", ", ".join(f"{r.level} {r.est_per_mb:.1f} [{r.ci_lo:.1f}-{r.ci_hi:.1f}]" for r in est[(est.model == 'D+P') & (est.level != 'other')].sort_values('est_per_mb', ascending=False).head(5).itertuples()))
print(f"genome length (supplementary): Spearman length vs adjusted density rho {sp.rho:.3f} (p {sp.p:.3g}); length exponent given habitat + phylum {lc.coef:.2f} [{lc.ci_lo:.2f}, {lc.ci_hi:.2f}]")
if a.detail:
    print(f"detail e: all indels per Mb at {REF}x:", ", ".join(f"{r.level} {r.est_per_mb:.1f} [{r.ci_lo:.1f}-{r.ci_hi:.1f}]" for r in e2.itertuples()))
