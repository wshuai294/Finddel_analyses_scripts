"""Complete insertions and deletions across the run2 habitats and phyla.

Contigs: a final VCF, a GTDB phylum, depth (depth_full of depth.tsv) >= 5x. Events (`figure_event_mask`, also used
by bench/annotate_run2_events.py): INS or DEL, complete (not BND, no LOWER_BOUND, not a DEL >= 100 kb;
bench/summarize_run2.is_complete), 500 bp < size < 100 kb (size = event_bp, the deleted length or the inserted
length), AF < 1 (shuai 2026-09-25: AF = 1 events removed; AF = 1 means SPANNING = 0, no read of the population
carries the assembly's allele). One point per contig, contigs without such an event count as 0.

  --build  reads <prefix>_per_contig.tsv / _events.tsv of bench/summarize_run2.py and the habitat table, writes the
           source data (one row per contig) into the figure folder
  (then)   plots from that source data only, habitat on the left, phylum on the right, each panel sorted by its own
           quantity: a/b complete INS + DEL per Mb (box, one point per contig; median, ties by mean), c/d % of contigs
           with >= 1 such event (bar; shuai 2026-09-25; the event-length panels of the same day were removed at his word)

  --susan  adds the susan metagenome (CoronaMine, habitat "mine") from results/susan_nc/phylum_r14c, run with the
           same code (07b27c8); its summary tables have no `complete` / `event_bp` columns, both are computed here
           with the same definition. susan2 (the same mine) is left out on purpose.

  --drop   samples left out of the figure (default: soil reduced to soil_1 and soil_s3_2, the two with the most
           contigs, from two sites; shuai 2026-09-24: "soil太多样本了，只选取两个")
  --drop-habitats  habitats left out of the figure (default: asthma_airway, shuai 2026-09-24)

usage: plot_run2_indels.py --out-dir DIR [--build SUMMARY_PREFIX --habitats CSV --susan DIR] [--drop S ...] [--min-contigs 20]
"""
from __future__ import annotations

import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

NAME = "run2_indels"
MIN_DEPTH, MIN_BP, MAX_BP, MAX_AF = 5, 500, 100000, 1.0
# Okabe-Ito
HAB_COLORS = {"soil": "#E69F00", "ocean": "#56B4E9", "cow_rumen": "#009E73", "cow_bioreactor": "#F0E442",
              "asthma_airway": "#0072B2", "infant_gut": "#D55E00", "mouse_gut": "#CC79A7",
              "sugarcane": "#999999", "mock_96plex": "#000000", "mine": "#882255", "adult_gut": "#CC6677"}
# run2/sample_count_summary.csv (read-only) calls every NANO sample infant_gut, but infant_13 is
# NANO_2_MAT1240037_2G1_pacbio, the mother's stool: habitat adult_gut in /home/shuaiw/MODIFI/assembly_pipe/prefix_table.tab
# (shuai 2026-09-25)
HABITAT_FIX = {"infant_13": "adult_gut"}


def load_susan(d: str):
    ct = pd.read_csv(os.path.join(d, "summary_per_contig.tsv"), sep="\t", dtype={"contig": str})
    ev = pd.read_csv(os.path.join(d, "summary_events.tsv"), sep="\t", dtype={"contig": str})
    ct["sample"] = ev["sample"] = "susan"
    ct["circular"] = ct.contig.str.endswith("_C")
    ev["event_bp"] = ev[["size", "ins_size"]].max(axis=1)
    ev["complete"] = ~(ev.type.eq("BND") | ev["filter"].fillna("").str.contains("LOWER_BOUND")
                       | (ev.type.eq("DEL") & (ev["size"] >= 100000)))
    return ct, ev


def figure_event_mask(ev: pd.DataFrame) -> pd.Series:
    """The figure's events: complete INS / DEL of MIN_BP to MAX_BP (both exclusive) with AF < MAX_AF."""
    return (ev.type.isin(["INS", "DEL"]) & ev.complete.astype(str).eq("True")
            & (ev.event_bp > MIN_BP) & (ev.event_bp < MAX_BP) & (ev.af < MAX_AF))


def build(prefix: str, habitats: str, out: str, susan: str | None) -> str:
    ct = pd.read_csv(f"{prefix}_per_contig.tsv", sep="\t", dtype={"contig": str})
    ev = pd.read_csv(f"{prefix}_events.tsv", sep="\t", dtype={"contig": str})
    hab = pd.read_csv(habitats).set_index("sample")["environment"]
    if susan:
        sct, sev = load_susan(susan)
        ct = pd.concat([ct, sct], ignore_index=True); ev = pd.concat([ev, sev], ignore_index=True)
        hab["susan"] = "mine"
    hab.update(pd.Series(HABITAT_FIX))
    ct = ct[ct.phylum.fillna("").str.len().gt(3) & (pd.to_numeric(ct.depth_full, errors="coerce") >= MIN_DEPTH)].copy()
    ev = ev[figure_event_mask(ev)]
    # per_contig already has INS / DEL columns (all records of that type), so the counts get their own names
    n = ev.groupby(["sample", "contig", "type"]).size().unstack(fill_value=0).add_prefix("n_")
    ct = ct.merge(n, left_on=["sample", "contig"], right_index=True, how="left")
    for t in ("n_INS", "n_DEL"):
        ct[t] = ct[t].fillna(0).astype(int) if t in ct else 0
    ct["n_indel"] = ct.n_INS + ct.n_DEL
    ct["indel_per_mb"] = (ct.n_indel / (ct.length / 1e6)).round(3)
    ct["habitat"] = ct["sample"].map(hab)
    # the samples were classified with two GTDB releases; Patescibacteria was renamed Patescibacteriota
    ct["phylum"] = ct.phylum.str.replace("p__", "", regex=False).replace({"Patescibacteria": "Patescibacteriota"})
    cols = ["habitat", "sample", "contig", "phylum", "length", "circular", "depth_full", "n_INS", "n_DEL", "n_indel",
            "indel_per_mb"]
    path = os.path.join(out, f"{NAME}_source_data.csv")
    ct[cols].to_csv(path, index=False)
    return path


def boxes(ax, df, key, colors, y, ylabel, linear=False):
    g = df.groupby(key)[y].agg(["median", "mean"])  # each panel sorted by its own quantity: median, ties by mean
    order = g.sort_values(["median", "mean"], ascending=False).index.tolist()
    data = [df.loc[df[key] == g, y].values for g in order]
    bp = ax.boxplot(data, widths=0.6, showfliers=False, patch_artist=True, medianprops=dict(color="black", lw=0.8),
                    boxprops=dict(lw=0.6), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
    for patch, g in zip(bp["boxes"], order):
        patch.set_facecolor(colors.get(g, "#bbbbbb")); patch.set_alpha(0.5)
    rng = np.random.default_rng(0)
    for i, d in enumerate(data, 1):
        ax.scatter(i + rng.uniform(-0.2, 0.2, len(d)), d, s=1.5, color="black", alpha=0.35, lw=0, zorder=3)
    if not linear:
        ax.set_yscale("symlog", linthresh=1)
    ax.set_xticks(range(1, len(order) + 1))
    ax.set_xticklabels([f"{g} ({len(d)})" for g, d in zip(order, data)], rotation=45, ha="right")
    ax.set_ylabel(ylabel)
    ax.spines[["top", "right"]].set_visible(False)


def bars(ax, df, key, colors, ylabel):
    g = df.assign(has=df.n_indel > 0).groupby(key).agg(pct=("has", "mean"), n=("has", "size"))
    g["pct"] *= 100
    g = g.sort_values(["pct", "n"], ascending=False)
    x = np.arange(1, len(g) + 1)
    ax.bar(x, g.pct, width=0.6, color=[colors.get(k, "#bbbbbb") for k in g.index], alpha=0.5, edgecolor="black", lw=0.6)
    for xi, v in zip(x, g.pct):
        ax.text(xi, v + 1.5, f"{v:.0f}", ha="center", va="bottom", fontsize=5)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{k} ({n})" for k, n in zip(g.index, g.n)], rotation=45, ha="right")
    ax.set_xlim(0.4, len(g) + 0.6)
    ax.set_ylim(0, 108); ax.set_yticks(range(0, 101, 20))
    ax.set_ylabel(ylabel)
    ax.spines[["top", "right"]].set_visible(False)


def plot(src: str, out: str, min_contigs: int, drop: list[str], drop_hab: list[str]):
    df = pd.read_csv(src)
    df = df[~df["sample"].isin(drop) & ~df.habitat.isin(drop_hab)]
    plt.rcParams.update({"font.size": 6, "axes.linewidth": 0.6, "pdf.fonttype": 42})
    ph_n = df.phylum.value_counts()
    ph_order = sorted(ph_n[ph_n >= min_contigs].index)
    ph = df[df.phylum.isin(ph_order)]
    # per-Mb densities (old panels b and d); the per-contig counts were dropped (shuai 2026-09-24: "a c没什么用");
    # row 2 added 2026-09-25 (shuai: "percentage of contigs with at one indel"; the size row was removed the same day)
    fig, axs = plt.subplots(2, 2, figsize=(183 / 25.4, 165 / 25.4), gridspec_kw=dict(width_ratios=[1, 3]))
    boxes(axs[0, 0], df, "habitat", HAB_COLORS, "indel_per_mb", "complete INS + DEL per Mb", linear=True)
    boxes(axs[0, 1], ph, "phylum", {}, "indel_per_mb", "complete INS + DEL per Mb", linear=True)
    bars(axs[1, 0], df, "habitat", HAB_COLORS, "contigs with >= 1 INS or DEL (%)")
    bars(axs[1, 1], ph, "phylum", {}, "contigs with >= 1 INS or DEL (%)")
    for ax, t in zip(axs.flat, "abcd"):
        ax.set_title(t, loc="left", fontweight="bold", fontsize=8)
    fig.suptitle(f"Contigs with a GTDB phylum and depth >= {MIN_DEPTH}x; complete insertions and deletions of "
                 f"{MIN_BP} bp to 100 kb with AF < 1 (phyla with >= {min_contigs} contigs)", fontsize=7)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, f"{NAME}.{ext}"), dpi=300)
    summ = []
    for key, d in (("habitat", df), ("phylum", df)):
        g = d.assign(has=d.n_indel > 0).groupby(key).agg(
            contigs=("contig", "size"), samples=("sample", "nunique"), indels=("n_indel", "sum"), INS=("n_INS", "sum"),
            DEL=("n_DEL", "sum"), pct_contigs_with_indel=("has", "mean"), median_per_contig=("n_indel", "median"),
            mean_per_contig=("n_indel", "mean"), median_per_mb=("indel_per_mb", "median"),
            mb=("length", lambda x: x.sum() / 1e6))
        g["pct_contigs_with_indel"] *= 100
        g = g.round(2).reset_index()
        g.insert(0, "group", key); g = g.rename(columns={key: "name"})
        g["shown"] = g.name.isin(ph_order) if key == "phylum" else True
        summ.append(g.sort_values("indels", ascending=False))
    s = pd.concat(summ)
    s.to_csv(os.path.join(out, f"{NAME}_summary.csv"), index=False)
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--build")
    ap.add_argument("--habitats", default="/home/shuaiw/borg/paper/run2/sample_count_summary.csv")
    ap.add_argument("--susan")
    ap.add_argument("--drop", nargs="*", default=["soil_2", "soil_s1_1", "soil_s1_2", "soil_s3_1", "soil_s4_1",
                                                  "soil_s4_2"])
    ap.add_argument("--drop-habitats", nargs="*", default=["asthma_airway"])
    ap.add_argument("--min-contigs", type=int, default=20)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    src = build(a.build, a.habitats, a.out_dir, a.susan) if a.build else os.path.join(a.out_dir, f"{NAME}_source_data.csv")
    s = plot(src, a.out_dir, a.min_contigs, a.drop, a.drop_habitats)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200); pd.set_option("display.max_columns", 30)
    print(s[s["shown"]].to_string(index=False))
    print(f"figure {a.out_dir}/{NAME}.pdf|.png, source data {src}, summary {a.out_dir}/{NAME}_summary.csv")


if __name__ == "__main__":
    main()
