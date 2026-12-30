"""What are the run2 figure events? Insertion / deletion split, sizes and annotation classes (combined figure).

Input: the output folder of bench/annotate_run2_events.py (sv_annotation.tsv, sv_annotation.profile.habitat.tsv)
and its dereplication (bench/drep_run2_events.py, drep_ani95_af85/members.tsv).

  a  INS and DEL counts, each split by where a mobility gene (transposase / integrase / recombinase, finddel.annotate
     MOBILITY_EDGE_BP = 500 bp) sits: at both ends, at one end, none at an end
  b  sequence length by annotation class (box + points, log axis), classes ordered by median length
  c  annotation classes per habitat, stacked to 100 %, the number of events (or elements) above each bar

--unit events    every annotated event (AF < 1 set of 2026-09-25: 8,579; before: 8,620)
--unit elements  one row per 95 % ANI / 85 % AF cluster, described by its representative (the longest sequence)

Source data: <name>_source_data.csv, one row per event / element (type, class, length, mobility edge, habitat,
phylum, cluster); plotted only from that file.

usage: plot_run2_elements.py --annot-dir DIR --out-dir DIR [--unit events|elements]
"""
from __future__ import annotations

import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

CLASSES = ["IS_transposon", "integrative_element", "ICE_conjugative", "phage_satellite", "prophage", "plasmid",
           "defense_island", "other_accessory", "unclassified"]
# Okabe-Ito
CLASS_COLORS = {"IS_transposon": "#E69F00", "integrative_element": "#0072B2", "ICE_conjugative": "#009E73",
                "phage_satellite": "#882255", "prophage": "#D55E00", "plasmid": "#CC79A7", "defense_island": "#56B4E9",
                "other_accessory": "#BBBBBB", "unclassified": "#555555"}
EDGE_ORDER = ["both ends", "one end", "none"]
EDGE_COLORS = {"both ends": "#0072B2", "one end": "#56B4E9", "none": "#DDDDDD"}


def build(annot: str, unit: str, out: str) -> str:
    full = pd.read_csv(os.path.join(annot, "sv_annotation.tsv"), sep="\t", usecols=["sv_id", "seq_len"])
    prof = pd.read_csv(os.path.join(annot, "sv_annotation.profile.habitat.tsv"), sep="\t")
    mem = pd.read_csv(os.path.join(annot, "drep_ani95_af85", "members.tsv"), sep="\t",
                      usecols=["representative", "fasta_id", "sv_id"])
    size = mem.groupby("representative").size().rename("cluster_size")
    d = prof.merge(full, on="sv_id").merge(mem, on="sv_id", how="left").merge(size, left_on="representative",
                                                                              right_index=True, how="left")
    edge = d.mobility_edge.fillna("").astype(str).str.replace(r"\(.*", "", regex=True)
    d["mobility_end"] = np.select([edge.eq("both"), edge.isin(["start", "end"])], ["both ends", "one end"], "none")
    if unit == "elements":
        d = d[d.fasta_id == d.representative]
    cols = ["sv_id", "svtype", "sv_class", "seq_len", "mobility_end", "habitat", "phylum", "sample",
            "representative", "cluster_size"]
    path = os.path.join(out, f"run2_{unit}_source_data.csv")
    d[cols].rename(columns={"svtype": "type", "sv_class": "class", "seq_len": "length_bp"}).to_csv(path, index=False)
    return path


def plot(src: str, unit: str, out: str):
    df = pd.read_csv(src)
    plt.rcParams.update({"font.size": 6, "axes.linewidth": 0.6, "pdf.fonttype": 42})
    fig = plt.figure(figsize=(183 / 25.4, 75 / 25.4), layout="constrained")
    gs = fig.add_gridspec(1, 3, width_ratios=[0.7, 2.0, 2.1])
    axa, axb, axc = (fig.add_subplot(gs[i]) for i in range(3))
    word = "events" if unit == "events" else "elements"

    # a: INS / DEL x mobility gene at an end
    t = pd.crosstab(df["type"], df.mobility_end).reindex(index=["INS", "DEL"], columns=EDGE_ORDER, fill_value=0)
    bottom = np.zeros(len(t))
    for e in EDGE_ORDER:
        axa.bar(t.index, t[e], bottom=bottom, color=EDGE_COLORS[e], edgecolor="black", lw=0.4, width=0.65, label=e)
        for i, (v, b) in enumerate(zip(t[e], bottom)):
            if v / t.sum(1).iloc[i] >= 0.08:
                axa.text(i, b + v / 2, f"{100 * v / t.sum(1).iloc[i]:.0f}%", ha="center", va="center", fontsize=5)
        bottom += t[e].values
    for i, n in enumerate(t.sum(1)):
        axa.text(i, n, f"{n:,}", ha="center", va="bottom", fontsize=5.5)
    axa.set_ylabel(f"{word}")
    axa.set_ylim(0, t.sum(1).max() * 1.12)
    axa.legend(title="mobility gene\nat an end", fontsize=5, title_fontsize=5, frameon=False,
               loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=1)
    axa.spines[["top", "right"]].set_visible(False)

    # b: length by class, ordered by median
    present = [c for c in CLASSES if (df["class"] == c).any()]
    order = sorted(present, key=lambda c: df.loc[df["class"] == c, "length_bp"].median())
    data = [df.loc[df["class"] == c, "length_bp"].values / 1000 for c in order]
    bp = axb.boxplot(data, vert=False, widths=0.6, showfliers=False, patch_artist=True,
                     medianprops=dict(color="black", lw=0.8), boxprops=dict(lw=0.5), whiskerprops=dict(lw=0.5),
                     capprops=dict(lw=0.5))
    for patch, c in zip(bp["boxes"], order):
        patch.set_facecolor(CLASS_COLORS[c]); patch.set_alpha(0.6)
    rng = np.random.default_rng(0)
    for i, v in enumerate(data, 1):
        axb.scatter(v, i + rng.uniform(-0.22, 0.22, len(v)), s=0.8, color="black", alpha=0.25, lw=0, zorder=3)
    axb.set_xscale("log")
    axb.set_yticks(range(1, len(order) + 1))
    axb.set_yticklabels([f"{c} ({len(v):,})" for c, v in zip(order, data)])
    axb.set_xlabel("length (kb)")
    axb.spines[["top", "right"]].set_visible(False)

    # c: classes per habitat, stacked to 100 %
    h = pd.crosstab(df.habitat, df["class"]).reindex(columns=present, fill_value=0)
    h = h.loc[h.sum(1).sort_values(ascending=False).index]
    frac = h.div(h.sum(1), axis=0) * 100
    left = np.zeros(len(frac))
    for c in present:
        axc.bar(range(len(frac)), frac[c], bottom=left, color=CLASS_COLORS[c], edgecolor="black", lw=0.3,
                width=0.75, label=c)
        left += frac[c].values
    for i, n in enumerate(h.sum(1)):
        axc.text(i, 101, f"{n:,}", ha="center", va="bottom", fontsize=5, rotation=90)
    axc.set_xticks(range(len(frac)))
    axc.set_xticklabels(frac.index, rotation=45, ha="right")
    axc.set_ylabel(f"% of {word}")
    axc.set_ylim(0, 118)
    axc.legend(fontsize=5, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    axc.spines[["top", "right"]].set_visible(False)

    for ax, t_ in zip((axa, axb, axc), "abc"):
        ax.set_title(t_, loc="left", fontweight="bold", fontsize=8)
    what = ("complete insertions and deletions of 500 bp to 100 kb with AF < 1" if unit == "events" else
            "elements after dereplication (95 % ANI, 85 % AF; one representative per cluster), events with AF < 1")
    fig.suptitle(f"run2 + susan, contigs with a GTDB phylum and depth >= 5x: {len(df):,} {what}", fontsize=7)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, f"run2_{unit}.{ext}"), dpi=300, bbox_inches="tight")
    print(f"figure {out}/run2_{unit}.pdf|.png, source data {src}")
    print(t.assign(total=t.sum(1)).to_string())
    print(pd.Series({c: f"n={len(v)} median {np.median(v):.2f} kb" for c, v in zip(order, data)}).to_string())
    print(frac.round(1).assign(n=h.sum(1)).to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annot-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--unit", choices=["events", "elements"], default="events")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    plot(build(a.annot_dir, a.unit, a.out_dir), a.unit, a.out_dir)


if __name__ == "__main__":
    main()
