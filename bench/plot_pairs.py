#!/usr/bin/env python
"""Isolate-pair benchmark figure (iso_pair_v1) from an eval dir written by bench/summarize_pairs.py.

Usage: python bench/plot_pairs.py <eval_dir> --out <dir>

Panels: (a) core recall vs allele fraction a at depth 30, (b) recall vs depth at a 0.3 (size classes >= 10 kb solid,
0.5-10 kb dashed; one colour per arm), (c) >= 10 kb recall by ANI bin (pooled over species) at a 0.3, depth 30 (+ pairs_fig_species.png), (d) precision
TP / (TP + FALSE) per arm and a (zones excluded), (e) called AF vs a (median, quartiles of the TP records) for Finddel and
sniffles2, (f) insert identity of Finddel TP insertions. Reads recall.tsv / precision.tsv / records.tsv /
insert_accuracy.tsv of the eval dir; writes pairs_fig.png / .pdf and one source-data TSV per panel (the raw points:
the per-stratum counts for a-d, one row per TP record for e, one row per insertion for f).
"""
from __future__ import annotations

import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import normalize_frame

ARMS = ["Finddel_strict", "Finddel_anyfilter", "sniffles2", "sniffles2_besteffort", "cuteSV", "SVIM"]
COL = {"Finddel_strict": "#D55E00", "Finddel_anyfilter": "#E69F00", "sniffles2": "#0072B2", "sniffles2_besteffort": "#56B4E9",
       "cuteSV": "#009E73", "SVIM": "#CC79A7"}


def sp_label(c: str) -> str:
    return SPECIES.get(c, r"$\it{%s}$" % c)


BIGS = [("ge10kb", "-", r"$\geq$10 kb"), ("lt10kb", "--", "0.5-10 kb")]
BINS = ["B1", "B2", "B3", "B4"]
BIN_LABEL = {"B1": ">= 99.9", "B2": "99.5-99.9", "B3": "99.0-99.5", "B4": "98-99"}
SP_ORDER = ["eco", "kpn", "sau", "cje"]
SPECIES = {"sau": r"$\it{S.\ aureus}$", "eco": r"$\it{E.\ coli}$", "cje": r"$\it{C.\ jejuni}$", "kpn": r"$\it{K.\ pneumoniae}$"}


def bar_panel(ax, d, bins, labels, rot=0):
    """Grouped bars: one group per ANI bin, one bar per arm present; d has arm, bin, recall."""
    arms = [x for x in ARMS if len(d) and (d.arm == x).any()]
    w = 0.8 / max(len(arms), 1)
    for i, arm in enumerate(arms):
        for k, b in enumerate(bins):
            g = d[(d.arm == arm) & (d.bin == b)]
            if len(g) and pd.notna(g.recall.iloc[0]):
                ax.bar(k + (i - (len(arms) - 1) / 2) * w, float(g.recall.iloc[0]), width=w, color=COL[arm])
    ax.set_xticks(range(len(bins))); ax.set_xticklabels(labels, fontsize=6, rotation=rot, ha="right" if rot else "center")
    ax.set_ylabel("core recall (TP)"); ax.set_ylim(0, 1.05)


def kv(label: str) -> dict:
    return dict(x.split("=", 1) for x in label.split("|"))


def sub(df: pd.DataFrame, kind: str) -> pd.DataFrame:
    d = df[df.stratum_kind == kind].copy()
    parts = pd.DataFrame([kv(s) for s in d.stratum], index=d.index) if len(d) else pd.DataFrame(index=d.index)
    return pd.concat([d, parts], axis=1)


def line_panel(ax, d, xcol, xlabel, fixed_label):
    for arm in ARMS:
        for big, ls, _ in BIGS:
            g = d[(d.arm == arm) & (d.big == big)].sort_values(xcol)
            if len(g):
                ax.plot(g[xcol].astype(float), g.recall, ls=ls, color=COL[arm], marker="o", ms=3, lw=1)
    ax.set_xlabel(xlabel); ax.set_ylabel("core recall (TP)"); ax.set_ylim(-0.03, 1.05); ax.set_title(fixed_label, fontsize=7)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("eval_dir"); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rd = lambda n: normalize_frame(pd.read_csv(os.path.join(a.eval_dir, n), sep="\t"))        # noqa: E731
    rc, pr, rec, ins = rd("recall.tsv"), rd("precision.tsv"), rd("records.tsv"), rd("insert_accuracy.tsv")
    plt.rcParams.update({"font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7, "legend.fontsize": 6, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axs = plt.subplots(2, 3, figsize=(183 / 25.4, 110 / 25.4))
    src = lambda n: os.path.join(a.out, n)                                    # noqa: E731

    # (a) recall vs a at depth 30
    d = sub(rc, "a_depth_x_big")
    da = d[d.depth.astype(float) == 30] if len(d) else d
    line_panel(axs[0, 0], da, "a", "allele fraction a", "(a) depth 30")
    da.to_csv(src("pairs_fig_a_source_data.tsv"), sep="\t", index=False)
    # (b) recall vs depth at a 0.3
    db = d[d.a.astype(float) == 0.3] if len(d) else d
    line_panel(axs[0, 1], db, "depth", "depth", "(b) a = 0.3")
    db.to_csv(src("pairs_fig_b_source_data.tsv"), sep="\t", index=False)
    # (c) >= 10 kb core recall by ANI bin, pooled over species (counts summed), a 0.3, depth 30
    dc = sub(rc, "a_depth_ani_species_x_big")
    if len(dc):
        dc = dc[(dc.a.astype(float) == 0.3) & (dc.depth.astype(float) == 30) & (dc.big == "ge10kb")]
    pooled = (dc.groupby(["arm", "bin"])[["n_core", "TP"]].sum().reset_index() if len(dc) else pd.DataFrame(columns=["arm", "bin", "n_core", "TP"]))
    pooled["recall"] = pooled.TP / pooled.n_core.where(pooled.n_core > 0)
    ax = axs[0, 2]
    bar_panel(ax, pooled, BINS, [BIN_LABEL[b] for b in BINS])
    ax.set_xlabel("ANI of host vs relative (%)"); ax.set_title("(c) >= 10 kb, a = 0.3, depth 30", fontsize=7)
    pooled.to_csv(src("pairs_fig_c_source_data.tsv"), sep="\t", index=False)
    # species figure: one subplot per species, bins on x, arms as bars, >= 10 kb only
    spp = [s for s in SP_ORDER if len(dc) and (dc.species == s).any()] + sorted(set(dc.species) - set(SP_ORDER)) if len(dc) else []
    if spp:
        f2, ax2 = plt.subplots(1, len(spp), figsize=(max(2.2 * len(spp), 4) * 1.0, 2.4), squeeze=False, sharey=True)
        for k, spc in enumerate(spp):
            g = dc[dc.species == spc]
            bins_s = [b for b in BINS if (g.bin == b).any()]
            bar_panel(ax2[0, k], g.rename(columns={}), bins_s, [BIN_LABEL[b] for b in bins_s], rot=30)
            ax2[0, k].set_title(sp_label(spc), fontsize=7)
            if k:
                ax2[0, k].set_ylabel("")
        f2.tight_layout()
        for ext in ("png", "pdf"):
            f2.savefig(src(f"pairs_fig_species.{ext}"), dpi=300)
        dc.to_csv(src("pairs_fig_species_source_data.tsv"), sep="\t", index=False)
    # (d) precision per arm per a (complete records, zones excluded)
    dd = pr[pr.stratum_kind == "a"].copy()
    ax = axs[1, 0]
    avals = sorted(dd.stratum.astype(float).unique()) if len(dd) else []
    arms_d = [x for x in ARMS if (dd.arm == x).any()]
    w = 0.8 / max(len(arms_d), 1)
    for i, arm in enumerate(arms_d):
        g = dd[dd.arm == arm]
        for k, av in enumerate(avals):
            r = g[g.stratum.astype(float) == av]
            if len(r) and pd.notna(r.precision.iloc[0]):
                ax.bar(k + (i - (len(arms_d) - 1) / 2) * w, r.precision.iloc[0], width=w, color=COL[arm], label=arm if k == 0 else None)
    ax.set_xticks(range(len(avals))); ax.set_xticklabels([str(v) for v in avals]); ax.set_xlabel("allele fraction a")
    ax.set_ylabel("precision TP / (TP + FALSE)"); ax.set_ylim(0, 1.05); ax.set_title("(d) complete records, zones excluded", fontsize=7)
    dd.to_csv(src("pairs_fig_d_source_data.tsv"), sep="\t", index=False)
    # (e) AF calibration (raw TP records)
    ax = axs[1, 1]
    te = rec[(rec["class"] == "TP") & rec.af.notna() & rec.arm.isin(["Finddel_strict", "Finddel_anyfilter", "sniffles2"])].copy()
    ax.plot([0, 1], [0, 1], color="0.7", lw=0.6)
    for arm, g0 in te.groupby("arm"):
        s = g0.groupby("a").af.agg(med="median", q1=lambda x: x.quantile(.25), q3=lambda x: x.quantile(.75)).reset_index().sort_values("a")
        ax.errorbar(s.a, s.med, yerr=[s.med - s.q1, s.q3 - s.med], color=COL[arm], marker="o", ms=3, lw=1, capsize=2, label=arm)
    ax.set_xlabel("allele fraction a"); ax.set_ylabel("called AF"); ax.set_title("(e) AF calibration (median, quartiles)", fontsize=7)
    te[["case", "arm", "id", "type", "size", "a", "depth", "af", "species", "bin"]].to_csv(src("pairs_fig_e_source_data.tsv"), sep="\t", index=False)
    # (f) insert identity of Finddel TP insertions
    ax = axs[1, 2]
    fi = ins[ins.arm.isin(["Finddel_strict", "Finddel_anyfilter"])]
    for arm, g in fi.groupby("arm"):
        ax.hist(g.identity, bins=np.linspace(0.9, 1.0, 21), color=COL[arm], alpha=0.6, label=arm)
    ax.set_xlabel("identity of inserted sequence to truth"); ax.set_ylabel("TP insertions"); ax.set_title("(f) Finddel insert accuracy", fontsize=7)
    fi.to_csv(src("pairs_fig_f_source_data.tsv"), sep="\t", index=False)

    # legend: arms (colour) and size class (line style)
    from matplotlib.lines import Line2D
    present = [x for x in ARMS if (rc.arm == x).any()]
    h = [Line2D([], [], color=COL[x], lw=1.5, label=x) for x in present] + [Line2D([], [], color="k", ls=ls, lw=1, label=lab) for _, ls, lab in BIGS]
    fig.legend(handles=h, loc="lower center", ncol=len(h), frameon=False, fontsize=6)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(src(f"pairs_fig.{ext}"), dpi=300)
    print(f"figure: {src('pairs_fig.png')} (+ .pdf); source data: {a.out}/pairs_fig_[a-f]_source_data.tsv")
    ov = rc[(rc.stratum_kind == "overall")][["arm", "n_core", "TP", "recall"]]
    print(ov.to_string(index=False))


if __name__ == "__main__":
    main()
