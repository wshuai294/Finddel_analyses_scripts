#!/usr/bin/env python
"""Figure of the strain-diversity grid (strain_v1). Run in env sv_bench after bench/summarize_strain.py.

  a  Finddel recall vs ANI bin of the relative, per r (G1: F1, bg0), both species: strict (solid, points) and lowid
     (dotted mean line: a truth event flagged LOW_IDENTITY counts as found); the four competitors (sniffles2,
     sniffles2 best-effort, cuteSV, SVIM; bench/run_strain_case.sh since 2026-10-12) as grey mean lines at r = 1 with
     the markers of bench/plot_grid.py
  b  precision vs ANI bin per r: host reading (background and strain_explained records left out; solid, points),
     the host reading on the lowid run with reference_difference records left out too (dotted mean line), and
     precision_strain995 (shuai's metric of 2026-10-11: a relative at >= 99.5 % ANI is the same strain, its real
     differences are correct calls; strict run; dash-dot mean line, '+' / 'x' points); the competitors'
     precision_strain995 as grey mean lines at r = 1
  c  relative-only records PASS vs LOW_IDENTITY vs bin (the strain / population boundary)
  d  recall by assembly form F1 / F2 / F3 and by arm (af 0.3 / 0.1 x mapping mode comp / nc; G2 + G3 + G4): one bar
     per arm and form (strict, mean over cases) with every case as a point; the donor_in_mixture split (insert also in
     a genome of the mixture / novel / DEL) stays in the source data (d_forms, columns af / mode); above F3 the
     unliftable truth events and the reference_difference records per case
  e  background-only records per case by host species and form (bg1 cases)
  f  extend wall time vs r (G1)

Step 1 writes one source-data CSV per panel into --out (one row per case, or per case x stratum: the raw values
behind every point and bar); step 2 draws the figure from those CSVs only (`--from-csv` redraws without the grid).

usage: plot_strain.py <outroot> --out /groups/banfield/projects/multienv/findel/bench/figures/strain_v1     |    plot_strain.py --from-csv /groups/banfield/projects/multienv/findel/bench/figures/strain_v1
"""
from __future__ import annotations

import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402

BINS = ["B1", "B2", "B3", "B4", "B5"]
BIN_LAB = {"B1": ">=99.9", "B2": "99.5-99.9", "B3": "99.0-99.5", "B4": "98.0-99.0", "B5": "<98.0"}
SPECIES = {"sau": r"$\it{S.\ aureus}$", "kpn": r"$\it{K.\ pneumoniae}$"}
MARK = {"sau": "o", "kpn": "s"}
R_COL = {0.3: "#56B4E9", 1.0: "#E69F00", 3.0: "#009E73"}      # Okabe-Ito
F_COL = {"PASS": "#0072B2", "LOW_IDENTITY": "#D55E00"}
DIM_COL = {"True": "#CC79A7", "False": "#0072B2", "none": "#999999"}
DIM_LAB = {"True": "insert in a mixture genome", "False": "novel insert", "none": "DEL"}
CALLERS = ["Finddel", "sniffles2", "sniffles2_besteffort", "cuteSV", "SVIM"]
C_MARK = {"Finddel": "o", "sniffles2": "s", "sniffles2_besteffort": "P", "cuteSV": "D", "SVIM": "^"}     # bench/plot_grid.py
C_GREY = {"sniffles2": "#4d4d4d", "sniffles2_besteffort": "#7f7f7f", "cuteSV": "#a6a6a6", "SVIM": "#262626"}


def caller_rows(S: pd.DataFrame) -> pd.DataFrame:
    """One row per case x caller with the recall / precision columns every caller has (Finddel's from its own columns,
    a competitor's from <caller>_recall / <caller>_precision_strict / <caller>_precision_strain995(_pass)); callers
    absent from the summary (a run made before they were added) have no rows."""
    keep = ["case", "species", "bin", "r", "seed", "form", "bg", "group"]
    rows = []
    for _, x in S.iterrows():
        rows.append(dict(**{k: x.get(k) for k in keep}, caller="Finddel", recall_strict=x.get("recall_strict"), recall_lowid=x.get("recall_lowid"),
                         precision_strict=x.get("precision_strict"), precision_strain995=x.get("precision_strain995"),
                         precision_strain995_pass=x.get("Finddel_precision_strain995_pass", np.nan)))
        for k in CALLERS[1:]:
            if f"{k}_recall" not in S.columns:
                continue
            rows.append(dict(**{c: x.get(c) for c in keep}, caller=k, recall_strict=x.get(f"{k}_recall"), recall_lowid=x.get(f"{k}_recall"),
                             precision_strict=x.get(f"{k}_precision_strict"), precision_strain995=x.get(f"{k}_precision_strain995", np.nan),
                             precision_strain995_pass=x.get(f"{k}_precision_strain995_pass", np.nan)))
    return pd.DataFrame(rows)


def build_sources(outroot: str, out: str) -> None:
    os.makedirs(out, exist_ok=True)
    S = naming.normalize_frame(pd.read_csv(os.path.join(outroot, "strain_summary.tsv"), sep="\t"))
    S["r"] = S["r"].astype(float)
    g1 = S[S.group.str.contains("G1") & (S.form == "F1") & (S.bg == 0)]
    keep = ["case", "species", "bin", "r", "seed"]
    g1[keep + ["recall_strict", "recall_lowid", "TP", "partial", "FN", "n_truth"]].to_csv(os.path.join(out, "strain_v1_a_recall_source_data.csv"), index=False)
    pcols = [c for c in ("precision_strict", "precision_lowid", "precision_nobg", "precision_host", "precision_host_lowid",
                         "precision_hostref", "precision_hostref_lowid", "precision_strain995", "precision_strain995_lowid",
                         "n_same_strain", "n_records") if c in g1.columns]
    g1[keep + pcols].to_csv(os.path.join(out, "strain_v1_b_precision_source_data.csv"), index=False)
    cr = caller_rows(g1)
    cr.to_csv(os.path.join(out, "strain_v1_ab_callers_source_data.csv"), index=False)
    c = g1[keep].copy()
    c["rel_only_PASS"] = g1.get("rel_only_explained_PASS", 0) + g1.get("rel_only_unexplained_PASS", 0)
    c["rel_only_LOW_IDENTITY"] = g1.get("rel_only_explained_LOW_IDENTITY", 0) + g1.get("rel_only_unexplained_LOW_IDENTITY", 0)
    c["rel_only_unexplained_PASS"] = g1.get("rel_only_unexplained_PASS", 0)
    c["rel_only_id_median"] = g1.get("rel_only_id_median")
    c.to_csv(os.path.join(out, "strain_v1_c_rel_only_source_data.csv"), index=False)
    g23 = S[S.group.str.contains("G2|G3|G4", regex=True)]
    rows = []
    for _, x in g23.iterrows():
        for k in ("True", "False", "none", "all"):
            rows.append(dict(case=x.case, species=x.species, bin=x.bin, form=x.form, bg=x.bg, seed=x.seed, af=x.get("af", 0.3),
                             mode=x.get("mode", "comp"), donor_in_mixture=k,
                             recall_strict=x.get(f"recall_strict_dim_{k}") if k != "all" else x.get("recall_strict"),
                             recall_lowid=x.get(f"recall_lowid_dim_{k}") if k != "all" else x.get("recall_lowid"),
                             precision_strain995=x.get("precision_strain995", np.nan),
                             n_unliftable=x.n_unliftable, unliftable_frac=x.n_unliftable / max(1, x.n_truth + x.n_unliftable),
                             n_reference_difference=x.get("n_reference_difference", np.nan), n_records=x.get("n_records", np.nan)))
    pd.DataFrame(rows).to_csv(os.path.join(out, "strain_v1_d_forms_source_data.csv"), index=False)
    e = S[S.bg == 1][["case", "species", "bin", "form", "seed", "n_bg_only", "n_bg_mixed"]]
    e.to_csv(os.path.join(out, "strain_v1_e_bg_only_source_data.csv"), index=False)
    g1[keep + ["extend_wall_s", "extend_rss_kb", "big-events_wall_s", "big-events_rss_kb"]].to_csv(os.path.join(out, "strain_v1_f_extend_source_data.csv"), index=False)


ISO_BINS = ["500-2k", "2k-10k", "10k-50k", ">50k"]          # evaluate.SIZE_BINS from the 500 bp floor up
FINDDEL_COL = "#0072B2"                                        # Okabe-Ito blue, Finddel's colour in every figure
ISO_FORMS = ["F1", "F3"]


def build_isolate_sources(outroot: str, out: str) -> bool:
    """strain_isolate_source_data.csv: one row per isolate event x caller (the lowid run = any FILTER) of the F1 / F3
    cases, from strain_isolate_truth.tsv (summarize_strain step 8); unliftable rows (caller `all`) kept for the
    counts. False when the run has no isolate table."""
    p = os.path.join(outroot, "strain_isolate_truth.tsv")
    if not os.path.exists(p):
        return False
    I = naming.normalize_frame(pd.read_csv(p, sep="\t", keep_default_na=False))
    I = I[I.run == "lowid"]
    # variant = the case suffix after the seed: plain (round-1 arm; F3 maps to the whole co-assembly), af0.1 and nc
    # (round-2 arms; F3 maps to the host contig alone, NONCOMP=1: the reads against the host contigs cut into genome.fa)
    I["variant"] = I.case.str.extract(r"_s\d+(.*)$")[0].str.lstrip("_").replace("", "plain")
    keep = ["case", "species", "bin", "r", "form", "bg", "seed", "af", "mode", "variant", "event_id", "relatives", "rel_bins", "rel_ani_min",
            "type", "size", "size_bin", "start", "lift_class", "caller", "status", "call_id", "call_filter"]
    I[[c for c in keep if c in I.columns]].to_csv(os.path.join(out, "strain_isolate_source_data.csv"), index=False)
    return True


def plot_isolate(out: str) -> None:
    """strain_isolate.pdf / .png: recall of the combined isolates' real InDels (>= 500 bp, any FILTER), one panel per
    species x form, bars per caller in fixed order; top row by relative ANI bin, bottom row by size; n per group.
    F3 shows the host-contig arms (variant af0.1 / nc) only: the plain F3 arm maps to the whole co-assembly, where
    the relative's reads go to their own bubble contig and every caller finds ~6 % (BENCH 2026-11-03)."""
    p = os.path.join(out, "strain_isolate_source_data.csv")
    if not os.path.exists(p):
        return
    plt.rcParams.update({"font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7, "legend.fontsize": 6, "xtick.labelsize": 6,
                         "ytick.labelsize": 6, "pdf.fonttype": 42})
    d = naming.normalize_frame(pd.read_csv(p, keep_default_na=False))
    d = d[(d.caller != "all") & d.form.isin(ISO_FORMS)]
    if "variant" in d.columns:
        d = d[(d.form != "F3") | (d.variant != "plain")]
    callers = [c for c in CALLERS if c in set(d.caller)]
    col = {c: (FINDDEL_COL if c == "Finddel" else C_GREY[c]) for c in callers}
    species = [sp for sp in ("sau", "kpn") if sp in set(d.species)]
    fig, ax = plt.subplots(2, len(species) * len(ISO_FORMS), figsize=(183 / 25.4, 100 / 25.4), squeeze=False)
    w = 0.8 / max(1, len(callers))
    shown = {}
    for j, (sp, form) in enumerate([(sp, f) for sp in species for f in ISO_FORMS]):
        g = d[(d.species == sp) & (d.form == form)]
        for i, (strat, cats) in enumerate((("rel_bins", None), ("size_bin", ISO_BINS))):
            axx = ax[i, j]
            if cats is None:
                cats = sorted(set(g[strat]), key=lambda s: (";" in s, s))
            for ci, c in enumerate(callers):
                gc = g[g.caller == c]
                xs, ys, ns = [], [], []
                for k, cat in enumerate(cats):
                    sub = gc[gc[strat] == cat]
                    if len(sub) == 0:
                        continue
                    xs.append(k + (ci - (len(callers) - 1) / 2) * w); ys.append((sub.status == "TP").mean()); ns.append(len(sub))
                axx.bar(xs, ys, width=w * 0.9, color=col[c], label=c if (c, i, j) not in shown else None, lw=0)
                shown[(c, i, j)] = 1
                if c == "Finddel":
                    for x, y, n in zip(xs, ys, ns):
                        axx.text(x, y + 0.02, f"n={n}", ha="center", va="bottom", fontsize=4.5, rotation=90)
            axx.set_xticks(range(len(cats)), cats, fontsize=5, rotation=45 if strat == "rel_bins" else 0)
            axx.set_ylim(0, 1.15); axx.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
            axx.set_title((f"{SPECIES[sp]} {form}" + (" (host ctg)" if form == "F3" else "")) if i == 0 else "", pad=2)
            axx.set_xlabel("relative ANI bin" if strat == "rel_bins" else "InDel size (bp)")
            axx.spines[["top", "right"]].set_visible(False)
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=len(callers), frameon=False, bbox_to_anchor=(0.5, 1.0))
    fig.supylabel("recall of the isolates' InDels (>= 500 bp, any FILTER)", fontsize=7)
    fig.text(0.5, 0.005, "ANI bins: " + ", ".join(f"{b} {BIN_LAB[b]} %" for b in BINS if b in BIN_LAB), ha="center", va="bottom", fontsize=5.5)
    fig.tight_layout(rect=(0.01, 0.025, 1, 0.95))
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, f"strain_isolate.{ext}"), dpi=300)
    plt.close(fig)
    pooled = (d.assign(tp=d.status == "TP").groupby(["species", "form", "caller"]).agg(n=("tp", "size"), recall=("tp", "mean")).round(3))
    print(f"figure {out}/strain_isolate.pdf|.png; source data {out}/strain_isolate_source_data.csv")
    print(pooled.to_string())


def _jit(n, w=0.08, seed=0):
    return np.random.default_rng(seed).uniform(-w, w, n)


def plot(out: str) -> None:
    plt.rcParams.update({"font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7, "legend.fontsize": 6, "xtick.labelsize": 6,
                         "ytick.labelsize": 6, "pdf.fonttype": 42})
    rd = lambda n: pd.read_csv(os.path.join(out, f"strain_v1_{n}_source_data.csv"))
    fig, ax = plt.subplots(2, 3, figsize=(183 / 25.4, 135 / 25.4))
    xb = {b: i for i, b in enumerate(BINS)}

    def by_bin(axx, df, col, title, ylab, col2=None, col3=None):
        for (sp, r), g in df.groupby(["species", "r"]):
            x = g.bin.map(xb).astype(float).values + {0.3: -0.2, 1.0: 0.0, 3.0: 0.2}.get(r, 0)
            axx.scatter(x + _jit(len(g)), g[col], marker=MARK[sp], s=12, facecolor="none" if sp == "kpn" else R_COL.get(r),
                        edgecolor=R_COL.get(r), lw=0.8)
            m = g.groupby("bin")[col].mean()
            axx.plot([xb[b] + {0.3: -0.2, 1.0: 0.0, 3.0: 0.2}.get(r, 0) for b in m.index], m.values, color=R_COL.get(r), lw=0.8,
                     ls="-" if sp == "sau" else "--")
            if col2 is not None and col2 in g.columns:
                m2 = g.groupby("bin")[col2].mean()
                axx.plot([xb[b] + {0.3: -0.2, 1.0: 0.0, 3.0: 0.2}.get(r, 0) for b in m2.index], m2.values, color=R_COL.get(r), lw=0.8,
                         ls=":", marker=MARK[sp], ms=2)
            if col3 is not None and col3 in g.columns:
                x3 = g.bin.map(xb).astype(float).values + {0.3: -0.2, 1.0: 0.0, 3.0: 0.2}.get(r, 0) + 0.07
                axx.scatter(x3 + _jit(len(g), 0.03, 1), g[col3], marker="+" if sp == "sau" else "x", s=10, color=R_COL.get(r), lw=0.6)
                m3 = g.groupby("bin")[col3].mean()
                axx.plot([xb[b] + {0.3: -0.2, 1.0: 0.0, 3.0: 0.2}.get(r, 0) + 0.07 for b in m3.index], m3.values,
                         color=R_COL.get(r), lw=0.8, ls="-.")
        axx.set_xticks(range(len(BINS)), [f"{b}\n{BIN_LAB[b]}" for b in BINS], fontsize=5)
        axx.set_xlabel("relative's ANI to the host (%)"); axx.set_ylabel(ylab); axx.set_title(title, loc="left")

    a = rd("a_recall")
    by_bin(ax[0, 0], a, "recall_strict", "a  recall (F1, no background)", "recall", "recall_lowid")
    ax[0, 0].set_ylim(-0.05, 1.05)
    b = rd("b_precision")
    by_bin(ax[0, 1], b, "precision_host", "b  precision (host reading; strain995)", "precision",
           "precision_hostref_lowid", "precision_strain995")
    ax[0, 1].set_ylim(-0.05, 1.05)

    def competitors(axx, cr, col):
        # the competitors at r = 1: one grey mean line per caller and species (marker = caller, dashed = kpn)
        for (k, sp), g in cr[(cr.caller != "Finddel") & (cr.r.astype(float) == 1.0)].groupby(["caller", "species"]):
            m = g.groupby("bin")[col].mean().dropna()
            if not len(m):
                continue
            axx.plot([xb[b_] + 0.33 for b_ in m.index], m.values, color=C_GREY.get(k, "grey"), lw=0.7, ls="-" if sp == "sau" else "--",
                     marker=C_MARK.get(k, "x"), ms=2.5, mfc=C_GREY.get(k, "grey") if sp == "sau" else "none", alpha=0.9)

    cpath = os.path.join(out, "strain_v1_ab_callers_source_data.csv")
    cr = naming.normalize_frame(pd.read_csv(cpath)) if os.path.exists(cpath) else pd.DataFrame(columns=["caller", "species", "bin", "r"])
    competitors(ax[0, 0], cr, "recall_strict")
    competitors(ax[0, 1], cr, "precision_strain995")
    h = [plt.Line2D([], [], color=R_COL[r], lw=1, label=f"r = {r:g}") for r in R_COL] + \
        [plt.Line2D([], [], marker=MARK[s], color="k", ls="-" if s == "sau" else "--", mfc="k" if s == "sau" else "none", lw=0.8,
                    ms=4, label=SPECIES[s]) for s in MARK] + \
        [plt.Line2D([], [], color="k", lw=0.8, ls="-", label="strict (a), host (b)"),
         plt.Line2D([], [], color="k", lw=0.8, ls=":", label="lowid (a), lowid host, ref. diff. out (b)"),
         plt.Line2D([], [], color="k", lw=0.8, ls="-.", marker="+", ms=4,
                    label="strain995 (b): ANI >= 99.5 = same strain")] + \
        [plt.Line2D([], [], color=C_GREY[k], lw=0.7, marker=C_MARK[k], ms=3, label=f"{k} (r = 1; b: strain995)")
         for k in CALLERS[1:] if k in set(cr.caller)]
    ax[0, 1].legend(handles=h, frameon=False, loc="upper left", bbox_to_anchor=(0, -0.3), ncol=2, fontsize=5)

    c = rd("c_rel_only")
    for k, (col, fc) in enumerate((("rel_only_PASS", "PASS"), ("rel_only_LOW_IDENTITY", "LOW_IDENTITY"))):
        for sp, g in c.groupby("species"):
            x = g.bin.map(xb).astype(float).values + (-0.15 if k == 0 else 0.15)
            ax[0, 2].scatter(x + _jit(len(g)), g[col], marker=MARK[sp], s=12, color=F_COL[fc], facecolor="none" if sp == "kpn" else F_COL[fc], lw=0.8)
    ax[0, 2].set_xticks(range(len(BINS)), [f"{b}\n{BIN_LAB[b]}" for b in BINS], fontsize=5)
    ax[0, 2].set_xlabel("relative's ANI to the host (%)"); ax[0, 2].set_ylabel("relative-only records per case")
    ax[0, 2].set_title("c  relative-only records: PASS vs LOW_ID.", loc="left")
    ax[0, 2].legend(handles=[plt.Line2D([], [], marker="o", ls="", color=F_COL[f], label=f) for f in F_COL], frameon=False)

    d = rd("d_forms")
    forms = ["F1", "F2", "F3"]
    if "af" not in d.columns:                    # a source table written before the arms existed
        d["af"], d["mode"] = 0.3, "comp"
    if "all" not in set(d.donor_in_mixture.astype(str)):
        d = d.copy(); d["donor_in_mixture"] = d["donor_in_mixture"].astype(str)
    dall = d[d.donor_in_mixture.astype(str) == "all"] if (d.donor_in_mixture.astype(str) == "all").any() else d
    arms = [(0.3, "comp"), (0.3, "nc"), (0.1, "comp"), (0.1, "nc")]
    arms = [a for a in arms if ((dall.af.astype(float) == a[0]) & (dall["mode"] == a[1])).any()]
    ARM_COL = {(0.3, "comp"): "#0072B2", (0.3, "nc"): "#56B4E9", (0.1, "comp"): "#D55E00", (0.1, "nc"): "#E69F00"}
    w = 0.8 / max(1, len(arms))
    for j, (af_, md) in enumerate(arms):
        g = dall[(dall.af.astype(float) == af_) & (dall["mode"] == md)]
        for i, f in enumerate(forms):
            v = g[g.form == f]["recall_strict"].dropna()
            if not len(v):
                continue
            x = i + (j - (len(arms) - 1) / 2) * w
            ax[1, 0].bar(x, v.mean(), width=w * 0.9, color=ARM_COL[(af_, md)], alpha=0.6, label=f"af {af_:g}, {md}" if i == 0 else None)
            for sp in MARK:
                vv = g[(g.form == f) & (g.species == sp)]["recall_strict"].dropna()
                ax[1, 0].scatter(x + _jit(len(vv), 0.03), vv, marker=MARK[sp], s=5, color="k", facecolor="none" if sp == "kpn" else "k", lw=0.5)
    f3 = dall[dall.form == "F3"].drop_duplicates("case")
    if len(f3):
        ax[1, 0].text(2, 1.06, f"unliftable {f3.n_unliftable.mean():.1f}/case\nref. diff. {f3.n_reference_difference.mean():.1f}/case",
                      ha="center", fontsize=5)
    ax[1, 0].set_xticks(range(3), forms); ax[1, 0].set_ylim(0, 1.2); ax[1, 0].set_ylabel("recall (strict)")
    ax[1, 0].set_title("d  recall by assembly form and arm (af, mapping mode)", loc="left")
    ax[1, 0].legend(frameon=False, loc="upper left", fontsize=5, ncol=2, bbox_to_anchor=(0, -0.12))

    e = rd("e_bg_only")
    for sp, g in e.groupby("species"):
        x = g.form.map({f: i for i, f in enumerate(forms)}).astype(float) + (-0.15 if sp == "sau" else 0.15)
        ax[1, 1].scatter(x + _jit(len(g)), g.n_bg_only, marker=MARK[sp], s=12, color="#009E73", facecolor="none" if sp == "kpn" else "#009E73", label=SPECIES[sp])
    ax[1, 1].set_xticks(range(3), forms); ax[1, 1].set_ylabel("background-only records per case")
    ax[1, 1].set_title("e  cross-species background records", loc="left"); ax[1, 1].legend(frameon=False)

    f = rd("f_extend")
    for (sp, bn), g in f.groupby(["species", "bin"]):
        col = plt.cm.viridis(BINS.index(bn) / 4) if bn in BINS else "k"
        ax[1, 2].scatter(g.r.astype(float) * np.exp(_jit(len(g), 0.06)), g.extend_wall_s, marker=MARK[sp], s=12, color=col,
                         facecolor="none" if sp == "kpn" else col, label=f"{bn}" if sp == "sau" else None)
    ax[1, 2].set_xscale("log"); ax[1, 2].set_xticks([0.3, 1, 3], ["0.3", "1", "3"])
    ax[1, 2].set_xlabel("relative depth / host depth (r)"); ax[1, 2].set_ylabel("extend wall (s)")
    ax[1, 2].set_title("f  extend wall time vs r", loc="left"); ax[1, 2].legend(frameon=False, ncol=2)
    for axx in ax.flat:
        axx.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out, f"strain_v1.{ext}"), dpi=300)
    print(f"figure {out}/strain_v1.pdf|.png; source data {out}/strain_v1_*_source_data.csv")
    print(a.groupby(["species", "bin", "r"])[["recall_strict", "recall_lowid"]].mean().round(3).to_string())
    print(b.groupby(["species", "bin", "r"])[[c for c in ("precision_host", "precision_hostref_lowid", "precision_strain995")
                                              if c in b.columns]].mean().round(3).to_string())
    if len(cr) and (cr.caller != "Finddel").any():
        print(cr[cr.r.astype(float) == 1.0].groupby(["caller", "species", "bin"])[["recall_strict", "precision_strain995", "precision_strain995_pass"]]
              .mean().round(3).to_string())
    if len(f3):
        print(f"F3: unliftable {f3.n_unliftable.mean():.2f} / case, reference_difference {f3.n_reference_difference.mean():.2f} / case")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outroot", nargs="?")
    ap.add_argument("--out", default="/groups/banfield/projects/multienv/findel/bench/figures/strain_v1")
    ap.add_argument("--from-csv", help="redraw from the source-data CSVs in this directory")
    a = ap.parse_args()
    if a.from_csv:
        plot(a.from_csv); plot_isolate(a.from_csv); return
    build_sources(a.outroot, a.out)
    build_isolate_sources(a.outroot, a.out)
    plot(a.out)
    plot_isolate(a.out)


if __name__ == "__main__":
    main()
