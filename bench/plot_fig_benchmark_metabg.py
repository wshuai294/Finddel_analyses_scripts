"""Isolate pairs inside a real metagenome (iso_pair_metabg_v1): three-panel figure, 183 x 50 mm.

  python bench/plot_fig_benchmark_metabg.py --build   # eval tables -> source_data/panel_{a,b,c}.csv
  python bench/plot_fig_benchmark_metabg.py           # source_data CSVs -> Fig_benchmark_metabg.pdf / .png
a: precision of the INS / DEL records per pair, without / with a background metagenome; b: recall of the core events
(same rows); c: record concordance of the 7 pairs whose species is absent from the background.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
HERE = os.path.dirname(os.path.abspath(__file__))
EVAL = "/groups/banfield/projects/multienv/findel/sim/iso_pair_metabg_v1/eval"
OUT = os.path.join(HERE, "figures/paper_final_v2/fig_benchmark_metabg")
COND = {"none": "no background", "pig_1": "+ pig gut", "humangut_2": "+ human gut"}
CCOL = {"none": "black", "pig_1": "#E69F00", "humangut_2": "#0072B2"}
TREES = ["pig_1", "humangut_2"]
LATIN = {"kpn": "K. pneumoniae", "sau": "S. aureus", "cje": "C. jejuni", "eco": "E. coli"}
SPORDER = ["kpn", "sau", "cje", "eco"]


def build(ev, out):
    os.makedirs(os.path.join(out, "source_data"), exist_ok=True)
    p = pd.read_csv(f"{ev}/paired.tsv", sep="\t")
    p = p[p.arm == "Finddel_anyfilter"]
    pairs = p.drop_duplicates("pair")[["pair", "species", "host", "rel", "table"]]
    pairs = pairs[pairs.table == "main"].reset_index(drop=True)  # the 7 pairs whose species is absent from the background
    assert len(pairs) == 7
    pairs["so"] = pairs.species.map(SPORDER.index)
    pairs = pairs.sort_values("so", kind="stable").drop(columns="so").reset_index(drop=True)  # table order inside a species
    n = pairs.groupby("species").cumcount() + 1
    cnt = pairs.groupby("species").species.transform("size")
    pairs["row_label"] = [LATIN[s] + (f" {k}" if c > 1 else "") for s, k, c in zip(pairs.species, n, cnt)]
    pairs["row"] = range(len(pairs))
    meta = ["row", "row_label", "pair", "species", "host", "rel", "table"]
    ra, rb = [], []
    for _, m in pairs.iterrows():
        g = p[p.pair == m.pair]
        assert set(g.tree) == set(TREES) and g.recall_ctrl.nunique() == 1 and g.TP_insdel_ctrl.nunique() == 1
        r0 = g.iloc[0]
        items = [("none", r0.TP_insdel_ctrl, r0.FALSE_insdel_ctrl, r0.precision_ins_del_ctrl, r0.recall_ctrl,
                  r0.TP_events_ctrl, r0.n_core_ctrl)]
        for t in TREES:
            r = g[g.tree == t].iloc[0]
            items.append((t, r.TP_insdel_bg, r.FALSE_insdel_bg, r.precision_ins_del_bg, r.recall_bg, r.TP_events_bg,
                          r.n_core_ctrl))
        for c, tp, fa, pr, rec, tpe, nc in items:
            prec = tp / (tp + fa)
            assert abs(prec - pr) < 1e-9, (m.pair, c)
            assert prec >= 0.90, (m.pair, c, prec)
            ra.append({**m[meta].to_dict(), "condition": COND[c], "background": c, "TP_insdel": int(tp),
                       "FALSE_insdel": int(fa), "precision": prec})
            rb.append({**m[meta].to_dict(), "condition": COND[c], "background": c, "TP_events": int(tpe),
                       "n_core": int(nc), "recall": rec})
    a, b = pd.DataFrame(ra), pd.DataFrame(rb)
    assert len(a) == len(b) == 21
    a.to_csv(f"{out}/source_data/panel_a.csv", index=False)
    b.to_csv(f"{out}/source_data/panel_b.csv", index=False)
    pa = a.groupby("background", sort=False)[["TP_insdel", "FALSE_insdel"]].sum().reset_index()
    pa["precision"] = pa.TP_insdel / (pa.TP_insdel + pa.FALSE_insdel)
    pb = b.groupby("background", sort=False)[["TP_events", "n_core"]].sum().reset_index()
    pb["recall"] = pb.TP_events / pb.n_core
    assert pa[["TP_insdel", "FALSE_insdel"]].values.tolist() == [[175, 2], [173, 2], [175, 2]], pa
    assert pb[["TP_events", "n_core"]].values.tolist() == [[252, 318], [250, 318], [252, 318]], pb
    pa.insert(1, "condition", pa.background.map(COND)); pb.insert(1, "condition", pb.background.map(COND))
    pa.to_csv(f"{out}/source_data/panel_a_pooled.csv", index=False)
    pb.to_csv(f"{out}/source_data/panel_b_pooled.csv", index=False)

    c = pd.read_csv(f"{ev}/record_concordance.tsv", sep="\t")
    c = c[c.pair != "TOTAL"].merge(pairs[meta], on="pair", how="left")
    c = c[c.table_x == "main"].rename(columns={"tree": "background", "table_x": "table"})
    c = c[["row", "row_label", "pair", "species", "host", "rel", "background", "table", "n_ctrl", "n_bg", "identical",
           "lost", "gained", "changed"]].sort_values(["background", "row"])
    assert len(c) == 14
    s = c.groupby("background")[["identical", "lost", "gained", "n_ctrl"]].sum()
    assert s.loc["pig_1"].tolist()[:3] == [573, 4, 9] and s.loc["humangut_2"].tolist()[:3] == [576, 1, 4], s
    assert (s.n_ctrl == 577).all(), s
    c.to_csv(f"{out}/source_data/panel_c.csv", index=False)
    print("records (species absent):", s.to_dict("index"))
    m7 = a[a.table == "main"]
    for cnd, g in m7.groupby("background"):
        gb = b[(b.table == "main") & (b.background == cnd)]
        print(f"pooled species-absent {COND[cnd]:14s} precision {g.TP_insdel.sum() / (g.TP_insdel.sum() + g.FALSE_insdel.sum()):.4f}"
              f" (TP {g.TP_insdel.sum()}, FALSE {g.FALSE_insdel.sum()}); recall {gb.TP_events.sum() / gb.n_core.sum():.4f}"
              f" ({gb.TP_events.sum()} / {gb.n_core.sum()})")


def draw(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import paper_fonts as PF
    PF.use_paper_font()
    lw = 0.6
    plt.rcParams.update({"axes.linewidth": lw, "xtick.major.width": lw, "ytick.major.width": lw,
                         "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.pad": 2, "ytick.major.pad": 2})
    sd = f"{out}/source_data"
    pa, pb = pd.read_csv(f"{sd}/panel_a_pooled.csv"), pd.read_csv(f"{sd}/panel_b_pooled.csv")
    a, b = pd.read_csv(f"{sd}/panel_a.csv"), pd.read_csv(f"{sd}/panel_b.csv")
    c = pd.read_csv(f"{sd}/panel_c.csv")
    W, H = 183.0, 48.0
    y0, h = 11.0, 29.0
    xs = [(12.0, 42.0), (68.0, 42.0), (128.0, 52.0)]
    fig = plt.figure(figsize=(W / 25.4, H / 25.4))
    axs = [fig.add_axes([x / W, y0 / H, w / W, h / H]) for x, w in xs]
    for ax in axs:
        ax.spines[["top", "right"]].set_visible(False)
    FILL = {"none": ("#BDBDBD", 1.0), "pig_1": ("#E69F00", 0.45), "humangut_2": ("#0072B2", 0.45)}
    order = ["none", "pig_1", "humangut_2"]
    xl = ["no\nbackground", "+ pig gut", "+ human gut"]
    offs = np.linspace(-0.2, 0.2, 7)
    for ax, pool, df, col, num, den, yl in ((axs[0], pa, a, "precision", "TP_insdel", None, "precision (INS / DEL records)"),
                                            (axs[1], pb, b, "recall", "TP_events", "n_core", "recall (core events)")):
        pool = pool.set_index("background").loc[order]
        for k, cnd in enumerate(order):
            colr, al = FILL[cnd]
            ax.bar(k, pool.loc[cnd, col], 0.62, color=colr, alpha=al, lw=0, zorder=1)
            n = int(pool.loc[cnd, num])
            d = n + int(pool.loc[cnd, "FALSE_insdel"]) if den is None else int(pool.loc[cnd, den])
            ax.text(k, pool.loc[cnd, col] + 0.17 if False else 1.08, f"{pool.loc[cnd, col]:.3f}\n{n} / {d}",
                    ha="center", va="bottom", linespacing=1.15)
        rows = list(df.row.drop_duplicates())
        for i, r in enumerate(rows):
            g = df[df.row == r].set_index("background").loc[order]
            xx = [k + offs[i] for k in range(3)]
            ax.plot(xx, g[col].values, color="#888888", lw=0.5, zorder=2)
            ax.scatter(xx, g[col].values, s=9, color="#333333", edgecolor="white", linewidth=0.3, zorder=3)
        ax.set_xticks(range(3))
        ax.set_xticklabels(xl)
        ax.set_xlim(-0.55, 2.55)
        ax.set_ylim(0, 1.34)
        ax.set_yticks([0, 0.5, 1.0])
        ax.set_yticklabels(["0", "0.5", "1.0"])
        ax.spines["left"].set_bounds(0, 1.0)
        ax.set_ylabel(yl, y=0.4)
    # c
    ax = axs[2]
    cc = c.groupby("background")[["identical", "lost", "gained", "n_ctrl"]].sum()
    assert (cc.n_ctrl == 577).all()
    tot = 577
    for k, t in enumerate(["pig_1", "humangut_2"]):
        y = 1 - k
        r = cc.loc[t]
        colr, al = FILL[t]
        ax.barh(y, tot, 0.35, color="#E6E6E6", lw=0, zorder=1)
        ax.barh(y, r.identical, 0.35, color=colr, alpha=al, lw=0, zorder=2)
        ax.text(0, y + 0.3, f"{int(r.identical)} of {tot} identical ({100 * r.identical / tot:.1f} %), "
                f"{int(r.lost)} lost, {int(r.gained)} gained", ha="left", va="bottom")
    ax.set_ylim(-0.5, 1.95)
    ax.set_yticks([1, 0])
    ax.set_yticklabels(["+ pig gut", "+ human gut"])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(0, tot)
    ax.set_xticks([0, 200, 400, 577])
    ax.set_xlabel("records of the run without background")
    for L, (x, w) in zip("abc", xs):
        fig.text((x - (11.0 if L != "c" else 11.0)) / W, 1 - 1.0 / H, L, fontsize=PF.LETTER_PT, fontweight="bold", va="top")
    PF.assert_text_sizes(fig)
    fig.savefig(f"{out}/Fig_benchmark_metabg.pdf")
    fig.savefig(f"{out}/Fig_benchmark_metabg.png", dpi=300)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--eval", default=EVAL)
    ap.add_argument("--out-dir", default=OUT)
    o = ap.parse_args()
    if o.build:
        build(o.eval, o.out_dir)
    else:
        draw(o.out_dir)
