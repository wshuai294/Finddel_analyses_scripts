#!/usr/bin/env python
"""Style since 2026-12-09: every text 7 pt, Arial (bench/paper_fonts.py), panel letters 9 pt bold; page height re-laid out.

Figure 2 - supplement 4: where the InDels of Figure 2 sit in the genome: at a tRNA gene, between genes, or inside a
protein gene and where along it (shuai 2026-11-15: "画出在基因间区 tRNA，基因中间不同位置的比例"; no random
expectation, no bar of the InDels without a mobility gene).

Unit = an InDel of Figure 2: an insertion or a deletion of 500 bp to 100 kb of the survey set (circular complete
prokaryote genomes, depth >= 5x; a REP = its inserted side + its removed side) with a mobility gene inside
(`counted` = 1 in source_data/events_before_filter.csv, bench/indel_landscape_data.py). The site is read on the EMPTY
allele (left flank + right flank, the element taken out), from the records.tsv of the Figure 2 mobility-gene run
(release/indel_mobility_gene_2026-11-13_sides: bench/release_ie_context.py with REP_SIDES=both, release_ie_trna.py,
release_ie_classify.py; one row per record side):
  tRNA_junction_class       tRNAscan-SE (-B / -A) on +-300 bp around the junction, the junction placed against the tRNA
                            gene with the direct repeat of the junction (att core) taken into account
  gene_covering_junction    pyrodigal (meta) on 5 kb + 5 kb of flank: the protein gene that covers the junction, its
                            length and the nt from its start codon
Site class, in this order:
  tRNA gene, 3' end         tRNA_junction_class = 3prime_end_of_tRNA (the att site of most integrases)
  tRNA gene, other part     anticodon_loop_region, tRNA_3prime_half_internal, tRNA_5prime_half
  gene, first 10 % / middle / last 10 %     a protein gene covers the junction; position = nt from the start codon /
                            gene length
  between genes             none of these (a junction up to 100 bp beside a tRNA gene counts here)
a  share of the site classes: all InDels, and per mobility gene inside (Figure 2 class).
b  position of the junction along the gene (deciles, start to stop codon) for the InDels inside a protein gene, per
   mobility gene with >= MIN_B such InDels; dashed = an even spread.

Output in --out-dir: Fig2_supp4_site_location.pdf / .png, source_data/fig2_supp4_site_location.csv (one row per InDel),
source_data/fig2_supp4_site_location_summary.csv (the bars of a, and the deciles of b); with --data-copy the figure is
also copied there.
Usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_fig2_supp_site_location.py [--out-dir DIR]
"""
import argparse, os, shutil
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import sys  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper_fonts as PF  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = "/groups/banfield/projects/multienv/findel"
F2 = os.path.join(HERE, "figures", "paper_final", "fig2_indel_landscape")
ap = argparse.ArgumentParser()
ap.add_argument("--events", default=f"{F2}/source_data/events_before_filter.csv")
ap.add_argument("--sites", default=f"{ROOT}/release/indel_mobility_gene_2026-11-13_sides/records.tsv")
ap.add_argument("--out-dir", default=F2)
ap.add_argument("--data-copy", default=f"{ROOT}/bench/figures/indel_landscape", help="full-size copy of the figure ('' = none)")
a = ap.parse_args()

# the style of bench/plot_indel_landscape.py (Figure 2)
PF.use_paper_font()
plt.rcParams.update({"axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "axes.spines.top": False, "axes.spines.right": False})
MM = 1 / 25.4
INK = "#222222"
NAME = "Fig2_supp4_site_location"
END = 0.10          # the first / last share of a gene called its start-codon / stop-codon end
MIN_B = 30          # panel b draws a mobility gene with at least this many InDels inside a protein gene
SITE = [("tRNA gene, 3' end", "#D55E00"), ("tRNA gene, other part", "#CC79A7"), ("between genes", "#BBBBBB"),
        ("gene, first 10 %", "#56B4E9"), ("gene, middle", "#0072B2"), ("gene, last 10 %", "#E69F00")]
DARK = {"#D55E00", "#CC79A7", "#0072B2"}           # segments that carry a white number
# the mobility-gene colours of Figure 2 (bench/plot_indel_landscape.py MOB_COL)
MOB = [("DDE_IS_transposase", "DDE / IS transposase", "#009E73"), ("tyrosine_recombinase", "tyrosine recombinase", "#E69F00"),
       ("LSR", "large serine recombinase", "#0072B2"), ("small_serine_recombinase", "small serine recombinase", "#56B4E9")]
TRNA_IN = {"anticodon_loop_region", "tRNA_3prime_half_internal", "tRNA_5prime_half"}

# ---------------------------------------------------------------- the InDels and their site
ev = pd.read_csv(a.events, dtype={"sample": str}, low_memory=False)
ev = ev[(ev.set == "survey") & (ev.counted == 1)]
ie = pd.read_csv(a.sites, sep="\t", low_memory=False)[["record_uid", "side", "class_in_element", "tRNA", "tRNA_junction_class",
                                                        "junction_offset_from_tRNA_3prime_end", "gene_covering_junction"]]
d = ev.merge(ie, on=["record_uid", "side"], how="left", validate="one_to_one")
assert d.tRNA_junction_class.notna().all(), "an InDel of Figure 2 without a site annotation"
assert (d.mobility_gene == d.class_in_element).all(), "mobility gene of Figure 2 and of the site table differ"
g = d.gene_covering_junction.fillna("").str.extract(r"^([+-]),(\d+)aa,(\d+)nt_from_start_codon")
d["gene_strand"] = g[0]
d["gene_bp"] = pd.to_numeric(g[1]) * 3 + 3          # start codon to stop codon
d["nt_from_start_codon"] = pd.to_numeric(g[2])
d["rel_pos"] = (d.nt_from_start_codon / d.gene_bp).clip(0, 1)


def site(r):
    if r.tRNA_junction_class == "3prime_end_of_tRNA":
        return SITE[0][0]
    if r.tRNA_junction_class in TRNA_IN:
        return SITE[1][0]
    if np.isnan(r.rel_pos):
        return "between genes"
    return "gene, first 10 %" if r.rel_pos < END else "gene, last 10 %" if r.rel_pos > 1 - END else "gene, middle"


d["site"] = [site(r) for r in d.itertuples()]
os.makedirs(f"{a.out_dir}/source_data", exist_ok=True)
src = f"{a.out_dir}/source_data/{NAME.lower()}.csv"
d[["record_uid", "side", "dataset", "habitat", "sample", "genome_id", "host_group", "record_type", "type", "event_bp", "af", "mobility_gene",
   "tRNA", "tRNA_junction_class", "junction_offset_from_tRNA_3prime_end", "gene_covering_junction", "gene_strand", "gene_bp",
   "nt_from_start_codon", "rel_pos", "site"]].to_csv(src, index=False)

ROWS = [("all", "all InDels", d)] + [(k, lab, d[d.mobility_gene == k]) for k, lab, _ in MOB]
tab = []
for k, lab, x in ROWS:
    c = x.site.value_counts()
    ing = x[x.site.str.startswith("gene")]
    h = np.histogram(ing.rel_pos, bins=10, range=(0, 1))[0]
    tab.append(dict(mobility_gene=k, label=lab, indels=len(x), genomes=x.genome_id.nunique(),
                    **{f"n_{s}": int(c.get(s, 0)) for s, _ in SITE}, **{f"pct_{s}": round(100 * c.get(s, 0) / len(x), 2) for s, _ in SITE},
                    indels_in_gene=len(ing), **{f"in_gene_decile_{i + 1}": int(v) for i, v in enumerate(h)}))
sm = pd.DataFrame(tab)
sm.to_csv(f"{a.out_dir}/source_data/{NAME.lower()}_summary.csv", index=False)

# ---------------------------------------------------------------- the figure
fig = plt.figure(figsize=(183 * MM, 64 * MM))
ax = fig.add_axes([0.215, 15 / 64, 0.37, 34 / 64])
for i, r in sm.iterrows():
    left = 0.0
    for s, col in SITE:
        v = r[f"pct_{s}"]
        ax.barh(i, v, left=left, height=0.66, color=col, edgecolor="white", linewidth=0.5, label=s if i == 0 else None)
        if v >= 6:
            ax.text(left + v / 2, i, f"{v:.0f}", ha="center", va="center", color="white" if col in DARK else INK, fontsize=PF.TEXT_PT)
        left += v
ax.set_yticks(range(len(sm)))
ax.set_yticklabels([f"{r.label} ({r.indels:,})" for r in sm.itertuples()])
ax.get_yticklabels()[0].set_fontweight("bold")
ax.invert_yaxis()
ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100])
ax.set_xlabel("% of the InDels (junction on the empty allele)")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(-0.45, 1.05), ncol=3, handlelength=0.8, handletextpad=0.3, columnspacing=1.0,
          borderaxespad=0.0)
fig.text(0.008, 0.965, "a", fontsize=PF.LETTER_PT, fontweight="bold", va="top")

ax = fig.add_axes([0.695, 15 / 64, 0.285, 34 / 64])
x = np.arange(10) + 0.5
for k, lab, col in MOB:
    r = sm[sm.mobility_gene == k].iloc[0]
    if r.indels_in_gene < MIN_B:
        continue
    h = np.array([r[f"in_gene_decile_{i + 1}"] for i in range(10)])
    ax.plot(x, 100 * h / h.sum(), marker="o", ms=2.2, lw=0.9, color=col, label=f"{lab} ({r.indels_in_gene:,})")
ax.axhline(10, color=INK, lw=0.5, ls=(0, (3, 2)))
ax.set_xlim(0, 10); ax.set_ylim(0, 45)
ax.set_xticks([0, 5, 10]); ax.set_xticklabels(["start\ncodon", "middle", "stop\ncodon"])
ax.set_xlabel("junction along the gene (deciles)")
ax.set_ylabel("% of the InDels\ninside a gene")
ax.legend(frameon=False, loc="upper center", handlelength=1.2)
fig.text(0.615, 0.965, "b", fontsize=PF.LETTER_PT, fontweight="bold", va="top")
PF.assert_text_sizes(fig)
for ext in ("pdf", "png"):
    fig.savefig(f"{a.out_dir}/{NAME}.{ext}", dpi=300)
    if a.data_copy:
        os.makedirs(a.data_copy, exist_ok=True)
        shutil.copy(f"{a.out_dir}/{NAME}.{ext}", a.data_copy)
plt.close(fig)

print("figure:", f"{a.out_dir}/{NAME}.pdf", f"{a.out_dir}/{NAME}.png")
print("source data:", src, f"({len(d):,} InDels in {d.genome_id.nunique():,} genomes)", f"{a.out_dir}/source_data/{NAME.lower()}_summary.csv")
print(sm[["label", "indels", "indels_in_gene"] + [f"pct_{s}" for s, _ in SITE]].to_string(index=False))
