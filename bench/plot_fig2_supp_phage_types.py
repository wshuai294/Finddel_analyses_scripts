#!/usr/bin/env python
"""Figure 2 - supplement 3: the type of the long InDel records, prokaryote genomes against phage genomes
(shuai 2026-11-15: "virus 主要是 rep 而不是 ins del ... 生成一个附图，越简洁越好").

One panel, two stacked bars: the share of insertions, deletions and replacements (REP) among the complete records of
the circular complete prokaryote genomes and of the phage genomes. A record = one complete INS, DEL or REP with at
least one side >= 500 bp (<= 100 kb), AF < 1, genome depth >= 5x, with or without a mobility gene inside: the cut of
Figure 2 BEFORE its mobility-gene filter. A REP is ONE record here (the main figure splits it into its two sides).

Reads only events_before_filter.csv, the table bench/indel_landscape_data.py wrote for Figure 2 (one row per INS / DEL
side of a record). Written, not drawn: the 95 % interval of the REP share (genomes resampled, 2,000 resamples, seed 1),
the same for the records without a recombinase / transposase inside, and per habitat.

Output in --out-dir: Fig2_supp3_phage_types.pdf / .png, source_data/fig2_supp3_phage_types.csv (one row per record),
source_data/fig2_supp3_phage_types_summary.csv; with --data-copy the figure is also copied there.
Usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_fig2_supp_phage_types.py [--events CSV] [--out-dir DIR]
"""
import argparse, os, shutil, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from release_stats import TYPE_COLORS  # noqa: E402  (INS / DEL / REP colours of the release figures)

F2 = os.path.join(HERE, "figures", "paper_final", "fig2_indel_landscape")
ap = argparse.ArgumentParser()
ap.add_argument("--events", default=f"{F2}/source_data/events_before_filter.csv")
ap.add_argument("--out-dir", default=F2)
ap.add_argument("--data-copy", default="/groups/banfield/projects/multienv/findel/bench/figures/indel_landscape",
                help="full-size copy of the figure ('' = none)")
ap.add_argument("--resamples", type=int, default=2000)
a = ap.parse_args()

# the style of bench/plot_indel_landscape.py (Figure 2)
plt.rcParams.update({"font.size": 6.5, "axes.titlesize": 7, "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6,
                     "legend.fontsize": 6, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "axes.spines.top": False, "axes.spines.right": False})
MM = 1 / 25.4
INK = "#222222"
NAME = "Fig2_supp3_phage_types"
SETS = [("survey", "prokaryotes"), ("phage", "phages")]
TYPES = [("INS", "insertion"), ("DEL", "deletion"), ("REP", "replacement")]
MIN_LABEL = 8          # % of the bar below which a segment carries no number

# ---------------------------------------------------------------- records (the independent points)
ev = pd.read_csv(a.events, dtype={"sample": str}, low_memory=False)
ev = ev[ev.set.isin([s for s, _ in SETS])]
ev["mob"] = ev.mobility_gene.fillna("none").ne("none")
rec = ev.groupby("record_uid", sort=False).agg(
    set=("set", "first"), habitat=("habitat", "first"), sample=("sample", "first"), genome_id=("genome_id", "first"),
    host_group=("host_group", "first"), record_type=("record_type", "first"), filter=("filter", "first"), af=("af", "first"),
    sides_ge500=("side", "size"), largest_side_bp=("event_bp", "max"), mobility_gene_inside=("mob", "max")).reset_index()
rec["mobility_gene_inside"] = rec.mobility_gene_inside.astype(int)
assert set(rec.record_type) <= {t for t, _ in TYPES}
os.makedirs(f"{a.out_dir}/source_data", exist_ok=True)
src = f"{a.out_dir}/source_data/{NAME.lower()}.csv"
rec.to_csv(src, index=False)


def summary(x, group, subset, rng):
    """Type shares of the records x; the interval of the REP share resamples the genomes (records of one genome stay
    together)."""
    row = {"group": group, "subset": subset, "records": len(x), "genomes": x.genome_id.nunique()}
    for t, _ in TYPES:
        row[f"n_{t}"] = int((x.record_type == t).sum())
        row[f"pct_{t}"] = round(100 * row[f"n_{t}"] / len(x), 1)
    g = x.assign(rep=x.record_type.eq("REP")).groupby("genome_id").rep.agg(["sum", "size"]).to_numpy()
    b = g[rng.integers(0, len(g), (a.resamples, len(g)))]
    lo, hi = np.percentile(100 * b[:, :, 0].sum(axis=1) / b[:, :, 1].sum(axis=1), [2.5, 97.5])
    row["pct_REP_lo95"], row["pct_REP_hi95"] = round(lo, 1), round(hi, 1)
    return row


rng = np.random.default_rng(1)
rows = []
for s, lab in SETS:
    x = rec[rec.set == s]
    rows.append(summary(x, lab, "all records", rng))
    rows.append(summary(x[x.mobility_gene_inside == 0], lab, "no recombinase / transposase inside", rng))
    for h, y in x.groupby("habitat"):
        rows.append(summary(y, lab, f"habitat: {h}", rng))
        if s == "survey" and (y.mobility_gene_inside == 0).any():
            rows.append(summary(y[y.mobility_gene_inside == 0], lab, f"habitat: {h}, no recombinase / transposase inside", rng))
sm = pd.DataFrame(rows)
sm.to_csv(f"{a.out_dir}/source_data/{NAME.lower()}_summary.csv", index=False)

# ---------------------------------------------------------------- the figure
main = sm[sm.subset == "all records"].set_index("group")
fig = plt.figure(figsize=(89 * MM, 30 * MM))
ax = fig.add_axes([0.29, 0.30, 0.68, 0.42])
for i, (_, lab) in enumerate(SETS):
    left = 0.0
    for t, tl in TYPES:
        v = 100 * main.loc[lab, f"n_{t}"] / main.loc[lab, "records"]
        ax.barh(i, v, left=left, height=0.62, color=TYPE_COLORS[t], edgecolor="white", linewidth=0.6,
                label=tl if i == 0 else None)
        if v >= MIN_LABEL:
            ax.text(left + v / 2, i, f"{v:.0f} %", ha="center", va="center", color="white", fontsize=6)
        left += v
ax.set_yticks(range(len(SETS)))
ax.set_yticklabels([f"{lab} ({main.loc[lab, 'records']:,})" for _, lab in SETS])
ax.invert_yaxis()
ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100])
ax.set_xlabel("% of the long InDel records")
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(0, 1.02), ncol=3, handlelength=0.8, handletextpad=0.3,
          columnspacing=1.2, borderaxespad=0.0)
for ext in ("pdf", "png"):
    fig.savefig(f"{a.out_dir}/{NAME}.{ext}", dpi=300)
    if a.data_copy:
        os.makedirs(a.data_copy, exist_ok=True)
        shutil.copy(f"{a.out_dir}/{NAME}.{ext}", a.data_copy)
plt.close(fig)

print("figure:", f"{a.out_dir}/{NAME}.pdf", f"{a.out_dir}/{NAME}.png")
print("source data:", src, f"({len(rec):,} records)", f"{a.out_dir}/source_data/{NAME.lower()}_summary.csv")
show = sm[~sm.subset.str.startswith("habitat")]
for r in show.itertuples():
    print(f"{r.group}, {r.subset}: {r.records:,} records in {r.genomes:,} genomes; INS {r.pct_INS} %, DEL {r.pct_DEL} %, "
          f"REP {r.pct_REP} % ({r.pct_REP_lo95}-{r.pct_REP_hi95})")
