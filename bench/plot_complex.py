#!/usr/bin/env python3
"""One figure for the simulations of complex sites (shuai 2026-09-23: the repeat simulations and the overlapping
alleles, beside the event grid v4 which keeps its own figure, bench/plot_grid.py): the IS family and repeat seed
grids (bench/simulate_is_family.py), the overlap grid (two alleles sharing a breakpoint, a junction or an interval;
bench/simulate.py two-allele sites, one merged count) and the cluster grid (3-5 overlapping events in one region,
CLUSTER:k), every caller. Precision sits under each recall panel.

Usage (env sv_bench, which has matplotlib):
  python bench/plot_complex.py --isfam-dir <dir with is_family_matches.tsv> --repseed-dir <dir with repeat_seed_matches.tsv>
      --overlap-dir <dir with sj_matches.tsv> --cluster-dir <dir with cluster_matches.tsv> --out-dir /groups/banfield/projects/multienv/findel/bench/figures/complex_v1 [--run complex_v1]
Reads the bench/evaluate.py match and call tables of the four experiments, writes the raw source data
(<run>_source_data_events.csv: one row per truth event x caller; <run>_source_data_calls.csv: one row per call),
then draws the figure FROM those two files only. <run>_metrics.csv is the aggregated table shown in the panels.

Panels: (a) recall on the repeat simulations (IS family by type; repeat seed by set), (b) recall on overlapping
alleles (two alleles per site; 3-5 events per region), (c) precision_strict under (a), (d) precision_strict under (b).
"""
from __future__ import annotations

import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import normalize_frame

MM = 1 / 25.4
CALLERS = ["Finddel", "sniffles2", "sniffles2_besteffort", "cuteSV", "SVIM"]
LABEL = {"Finddel": "Finddel", "sniffles2": "sniffles2", "sniffles2_besteffort": "sniffles2 best-effort", "cuteSV": "cuteSV", "SVIM": "SVIM"}
COLOR = {"Finddel": "#D55E00", "sniffles2": "#0072B2", "sniffles2_besteffort": "#E69F00", "cuteSV": "#009E73", "SVIM": "#CC79A7"}
EXPERIMENTS = ["IS family", "repeat seed", "overlap", "cluster"]
EXP_LABEL = {"IS family": "IS family", "repeat seed": "repeat seed", "overlap": "two alleles\nper site", "cluster": "3-5 events\nper region"}
SITE_ORDER = ["SJR", "SJL", "DVI", "DVR", "DSS", "DSE", "DNS", "MINS"]
SITE_LABEL = {"SJR": "INS+REP\nR junction", "SJL": "INS+REP\nL junction", "DVI": "DEL+INS\nbreakpoint",
              "DVR": "DEL+REP\nsegment", "DSS": "DEL+DEL\nstart", "DSE": "DEL+DEL\nend", "DNS": "DEL+DEL\nnested",
              "MINS": "INS+INS\nposition"}
plt.rcParams.update({"font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7, "legend.fontsize": 6.5,
                     "xtick.labelsize": 6, "ytick.labelsize": 6.5, "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False})


def overlap_site_type(rows: pd.DataFrame) -> pd.Series:
    """The site type of every truth row of the overlap grid from the pair of truth rows of one site (sites are
    >= 60 kb apart, the two alleles of a site lie within its footprint): the same rule as sim/round15_sj/compare_sj.py."""
    out = pd.Series("", index=rows.index)
    for (case, caller), sub in rows.groupby(["case", "caller"]):
        sub = sub.sort_values(["start", "end"])
        sites, cur = [], []
        for i, r in sub.iterrows():
            if cur and int(r["start"]) - int(sub.loc[cur[-1], "start"]) > 30000:
                sites.append(cur); cur = []
            cur.append(i)
        if cur:
            sites.append(cur)
        for site in sites:
            if len(site) != 2:
                continue
            a, b = sub.loc[site[0]], sub.loc[site[1]]
            ta, tb = a["type"], b["type"]
            if {ta, tb} == {"INS", "REP"}:
                ins, rep = (a, b) if ta == "INS" else (b, a)
                st = "SJR" if int(ins["start"]) == int(rep["end"]) else "SJL"
            elif ta == "DEL" and tb == "DEL":
                st = "DSS" if int(a["start"]) == int(b["start"]) else "DSE" if int(a["end"]) == int(b["end"]) else "DNS"
            elif {ta, tb} == {"DEL", "INS"}:
                st = "DVI"
            elif {ta, tb} == {"DEL", "REP"}:
                st = "DVR"
            elif ta == "INS" and tb == "INS":
                st = "MINS"
            else:
                st = ta + "/" + tb
            out[site] = st
    return out


def build_source(a) -> tuple[pd.DataFrame, pd.DataFrame]:
    src = [("IS family", a.isfam_dir, "is_family"), ("repeat seed", a.repseed_dir, "repeat_seed"), ("overlap", a.overlap_dir, "sj"),
           ("cluster", a.cluster_dir, "cluster")]
    ev, calls = [], []
    for name, d, run in src:
        m = normalize_frame(pd.read_csv(os.path.join(d, f"{run}_matches.tsv"), sep="\t"))
        c = normalize_frame(pd.read_csv(os.path.join(d, f"{run}_calls.tsv"), sep="\t"))
        m.insert(0, "experiment", name); c.insert(0, "experiment", name)
        m["site_type"] = overlap_site_type(m) if name == "overlap" else ""
        ev.append(m[["experiment", "case", "set", "caller", "contig", "type", "start", "end", "size", "size_bin", "truth_af",
                     "af", "depth", "seed", "in_repeat", "site_type", "status", "call_id", "call_type", "call_size"]])
        calls.append(c[["experiment", "case", "set", "caller", "contig", "pos", "end", "type", "size", "has_size", "filter",
                        "support", "id", "status", "in_repeat"]])
    return pd.concat(ev, ignore_index=True), pd.concat(calls, ignore_index=True)


def recall(ev: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    g = ev.groupby(by + ["caller"])
    out = g["status"].agg(n_truth="size", TP=lambda s: int((s == "TP").sum()), partial=lambda s: int((s == "partial").sum())).reset_index()
    out["recall"] = out["TP"] / out["n_truth"]
    return out


def precision(calls: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    g = calls.groupby(by + ["caller"])
    out = g["status"].agg(n_calls="size", TP=lambda s: int((s == "TP").sum()), FP=lambda s: int((s == "FP").sum()),
                          mistyped=lambda s: int((s == "mistyped").sum()), duplicate=lambda s: int((s == "duplicate").sum()),
                          partial=lambda s: int((s == "partial").sum())).reset_index()
    out["wrong"] = out["FP"] + out["mistyped"] + out["duplicate"]
    out["precision_strict"] = out["TP"] / (out["TP"] + out["wrong"]).replace(0, np.nan)
    return out


def grouped_bars(ax, cats: list, table: pd.DataFrame, key: str, value: str, labels: dict | None = None, ylim=(0, 1.02)):
    w = 0.8 / len(CALLERS)
    x = np.arange(len(cats))
    for j, k in enumerate(CALLERS):
        sub = table[table.caller == k].set_index(key)
        vals = [sub[value].get(c, np.nan) for c in cats]
        ax.bar(x + (j - (len(CALLERS) - 1) / 2) * w, vals, w, color=COLOR[k], label=LABEL[k])
    ax.set_xticks(x); ax.set_xticklabels([labels.get(c, c) if labels else c for c in cats])
    ax.set_ylim(*ylim)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--isfam-dir", required=True)
    ap.add_argument("--repseed-dir", required=True); ap.add_argument("--overlap-dir", required=True); ap.add_argument("--cluster-dir", required=True)
    ap.add_argument("--out-dir", required=True); ap.add_argument("--run", default="complex_v1")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    ev, calls = build_source(a)
    ev_csv = os.path.join(a.out_dir, f"{a.run}_source_data_events.csv"); calls_csv = os.path.join(a.out_dir, f"{a.run}_source_data_calls.csv")
    ev.to_csv(ev_csv, index=False); calls.to_csv(calls_csv, index=False)
    # the figure is drawn from the written source data only
    ev = normalize_frame(pd.read_csv(ev_csv)); calls = normalize_frame(pd.read_csv(calls_csv))
    ev["site_type"] = ev["site_type"].fillna("")

    isf = recall(ev[ev.experiment == "IS family"], ["type"]); isf["stratum"] = "IS family " + isf["type"]
    rs = recall(ev[ev.experiment == "repeat seed"], ["set"]); rs["stratum"] = "repeat seed " + rs["set"]
    r_rep = pd.concat([isf, rs], ignore_index=True)
    r_site = recall(ev[(ev.experiment == "overlap") & (ev.site_type != "")], ["site_type"])   # kept in the metrics table
    p_exp = precision(calls, ["experiment"])
    r_exp = recall(ev, ["experiment"])
    metrics = pd.concat([r_rep.assign(panel="a"), r_exp.assign(panel="b (overlap, cluster)", stratum=r_exp["experiment"]),
                         p_exp.assign(panel="c,d", stratum=p_exp["experiment"]),
                         r_site.assign(panel="overlap by site type (not drawn)", stratum=r_site["site_type"])], ignore_index=True)
    metrics_csv = os.path.join(a.out_dir, f"{a.run}_metrics.csv"); metrics.to_csv(metrics_csv, index=False)

    fig, axes = plt.subplots(2, 2, figsize=(183 * MM, 100 * MM), gridspec_kw={"width_ratios": [1.5, 1]})
    (ax_a, ax_b), (ax_c, ax_d) = axes
    rep_cats = ["IS family DEL", "IS family INS", "repeat seed cargo", "repeat seed single"]
    grouped_bars(ax_a, rep_cats, r_rep, "stratum", "recall",
                 {"IS family DEL": "IS family\nDEL", "IS family INS": "IS family\nINS", "repeat seed cargo": "IS+cargo\nINS",
                  "repeat seed single": "single IS\ncopy"})
    ax_a.set_ylabel("recall"); ax_a.set_title("a  repeat simulations", loc="left")
    ov_cats = ["overlap", "cluster"]
    grouped_bars(ax_b, ov_cats, r_exp, "experiment", "recall", EXP_LABEL)
    ax_b.set_ylabel("recall"); ax_b.set_title("b  overlapping alleles", loc="left")
    grouped_bars(ax_c, ["IS family", "repeat seed"], p_exp, "experiment", "precision_strict", EXP_LABEL)
    ax_c.set_ylabel("precision (strict)"); ax_c.set_title("c  precision, every record counted", loc="left")
    grouped_bars(ax_d, ov_cats, p_exp, "experiment", "precision_strict", EXP_LABEL)
    ax_d.set_ylabel("precision (strict)"); ax_d.set_title("d  precision, every record counted", loc="left")
    for ax in axes.flat:
        ax.grid(axis="y", lw=0.3, alpha=0.4)
    handles, labels = ax_a.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    pdf = os.path.join(a.out_dir, f"{a.run}.pdf"); png = os.path.join(a.out_dir, f"{a.run}.png")
    fig.savefig(pdf); fig.savefig(png, dpi=300)
    print(f"figure: {pdf}\n        {png}\nsource data: {ev_csv}\n             {calls_csv}\naggregated: {metrics_csv}")
    print("\nrecall by experiment:")
    print(r_exp.pivot(index="experiment", columns="caller", values="recall").reindex(EXPERIMENTS)[CALLERS].round(3).to_string())
    print("\nprecision_strict by experiment:")
    print(p_exp.pivot(index="experiment", columns="caller", values="precision_strict").reindex(EXPERIMENTS)[CALLERS].round(3).to_string())
    print("\nwrong records by experiment:")
    print(p_exp.pivot(index="experiment", columns="caller", values="wrong").reindex(EXPERIMENTS)[CALLERS].to_string())
    print("\nrecall on the repeat simulations:")
    print(r_rep.pivot(index="stratum", columns="caller", values="recall")[CALLERS].round(3).to_string())
    print("\noverlap grid recall by site type:")
    print(r_site.pivot(index="site_type", columns="caller", values="recall").reindex(SITE_ORDER)[CALLERS].round(3).to_string())


if __name__ == "__main__":
    main()
