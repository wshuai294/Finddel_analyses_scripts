#!/home/shuaiw/miniconda3/envs/methy/bin/python
"""Style since 2026-12-09: every text 7 pt, Arial (bench/paper_fonts.py), panel letters 9 pt bold; page height re-laid out.
--redraw-from DIR draws the figure from the existing estimates / source-data CSVs of DIR (no refit, no bootstrap, nothing validated or
recomputed; the row counts come from the same cheap table read) and copies those two CSVs unchanged into --out.

Figure 2, supplement: depth-adjusted InDel frequency of the CPR (Patescibacteriota) classes, with the class
Gracilibacteria split into its three GTDB orders (shuai 2026-11-26: "draw a supplementary figure, the CPR indel
frequency comparison, draw the three orders of Gracilibacteria separately").

Two panels, one row label set:
  a  InDels with a recombinase per Mb at 30x depth (response n_recombinase of indel_landscape_source_data.csv)
  b  all InDels per Mb at 30x depth (response n_all of all_indels_genome_counts.csv)
Model (the one of Figure 2 panel b): negative binomial, offset log(Mb), depth term of the response's chosen form
(AIC of the joint D+H+P model: model_fit.tsv / model_fit_all_indels.tsv), factor `ph` (CPR classes, phyla, "other");
model set = one genome per strain cluster (is_representative == 1); levels without any event of the response are left
out of the fit (the rule of bench/indel_landscape_data.py and bench/indel_landscape_all_indels.py), estimate 0, no
interval. Here the level Gracilibacteria is replaced by its three orders (column tax_order of the release's
genomes.tsv). Estimates = events per Mb at 30x; 95 % interval = 2.5 / 97.5 percentiles of the cluster bootstrap
(boot_indices, seed 1, --boot refits; a resample without the level is NaN, counted in boot_missing).
Validation (mandatory, asserted): the UNSPLIT D+P refit reproduces the published est_per_mb of model_estimates.tsv /
model_estimates_all_indels.tsv for the five CPR classes within 0.01. Likelihood ratio test split vs unsplit (df 2) =
"orders within Gracilibacteria". The order UBA1369 has one genome: open marker, no interval.
The reference row "Gracilibacteria, whole class" is the PUBLISHED D+P estimate and interval (grey).

Inputs (read only): --fig-dir (the run of the main figure), --release (genomes.tsv).
Outputs in --out, copied to --paper-copy (figure) and <paper-copy>/source_data/phylum_merged_2026-11-25/ (tables):
  Fig2_supp_cpr_gracilibacteria_orders.{pdf,png}, fig2_supp_cpr_gracilibacteria_orders_source_data.csv (one row per
  CPR genome), fig2_supp_cpr_gracilibacteria_orders_estimates.csv.
usage (env methy): OMP_NUM_THREADS=4 python bench/plot_fig2_supp_cpr_gracilibacteria_orders.py [--boot 1000]
"""
import argparse
import os
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from indel_landscape_data import FORMS, NB, REF_DEPTH, boot_indices, level_designs, level_estimates  # noqa: E402
from release_stats import GROUP_COLORS  # noqa: E402
import paper_fonts as PF  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--fig-dir", default=f"{F}/bench/figures/indel_landscape_2026-11-25", help="input only")
ap.add_argument("--release", default=f"{F}/release/complete_indels_2026-11-24")
ap.add_argument("--out", default=f"{F}/bench/figures/fig2_supp_cpr_gracilibacteria_orders_2026-11-26")
ap.add_argument("--paper-copy", default=f"{HERE}/figures/paper_final_v2/fig2_indel_landscape")
ap.add_argument("--boot", type=int, default=1000)
ap.add_argument("--redraw-from", default="", help="folder holding the two CSVs of an earlier run: draw only")
a = ap.parse_args()
D = a.fig_dir
os.makedirs(a.out, exist_ok=True)
GRACIL, CLASSES = "Gracilibacteria", ["Minisyncoccia", "Saccharimonadia", "Microgenomatia", "Patescibacteriia"]
ORDERS = ["Absconditabacterales", "BD1-5", "UBA1369"]
SPLIT = {o: f"{GRACIL}; {o}" for o in ORDERS}
INK, GRID, GREY = "#222222", "#E2E2E2", "#8C8C8C"
RESP = {"InDels with a recombinase": dict(col="n_recombinase", fit="model_fit.tsv", fitrow="recombinase D+H+P",
                                          est="model_estimates.tsv", seed=2),
        "all InDels": dict(col="n_all", fit="model_fit_all_indels.tsv", fitrow="D+H+P",
                           est="model_estimates_all_indels.tsv", seed=3)}
PF.use_paper_font()
plt.rcParams.update({"axes.linewidth": 0.5, "xtick.major.width": 0.5,
                     "axes.spines.top": False, "axes.spines.right": False})

# ------------------------------------------------------------------------------------------------ data
g = pd.read_csv(f"{D}/indel_landscape_source_data.csv", low_memory=False, dtype={"sample": str, "genome_id": str})
g = g[g.set == "survey"].copy()
cnt = pd.read_csv(f"{D}/all_indels_genome_counts.csv", dtype={"genome_id": str}).set_index("genome_id")
g["n_all"] = g.genome_id.map(cnt.n_all)
assert g.n_all.notna().all()
gen = pd.read_csv(f"{a.release}/genomes.tsv", sep="\t", dtype=str, usecols=["genome_id", "tax_order"]).drop_duplicates("genome_id")
g["tax_order"] = g.genome_id.map(gen.set_index("genome_id").tax_order)
g["ph"] = g.phylum_model
g["mb"] = g.genome_length / 1e6
g["lmb"], g["ld"] = np.log(g.mb), np.log(g.depth_used)
cprc = g[g.host_group == "CPR"]
gr = cprc[cprc.cpr_class == GRACIL]
assert set(gr.tax_order) == set(ORDERS), gr.tax_order.value_counts(dropna=False).to_dict()
print("Gracilibacteria genomes by order (all / representatives):",
      {o: (int((gr.tax_order == o).sum()), int(((gr.tax_order == o) & (gr.is_representative == 1)).sum())) for o in ORDERS})
g["ph_split"] = np.where(g.cpr_class.eq(GRACIL) & g.host_group.eq("CPR"), g.tax_order.map(SPLIT), g.ph)
rep = g[g.is_representative == 1].reset_index(drop=True)


def fit_response(name, spec):
    col = spec["col"]
    fit = pd.read_csv(f"{D}/{spec['fit']}", sep="\t")
    if "response" in fit:
        fit = fit[fit.response == name] if (fit.response == name).any() else fit
    fr = fit[(fit.table == "depth_form") & (fit.model == spec["fitrow"])]
    form = fr.sort_values("aic").term.iloc[0]
    term = FORMS[form]
    pub = pd.read_csv(f"{D}/{spec['est']}", sep="\t")
    pub = pub[(pub.response == name) & (pub.model == "D+P")].set_index("level")
    out = {}
    for tag, fac in (("unsplit", "ph"), ("split", "ph_split")):
        x = rep.assign(ph=rep[fac])
        zero = {f: sorted(z[z == 0].index) for f in ("habitat", "ph") for z in [x.groupby(f)[col].sum()]}
        sr = x[~x.habitat.isin(zero["habitat"]) & ~x.ph.isin(zero["ph"])].reset_index(drop=True)
        m = NB(f"{term} + C(ph)", sr, y=col)
        des = level_designs(m, sr, "ph")
        pt = level_estimates(m, des)
        out[tag] = dict(m=m, sr=sr, des=des, pt=pt, zero=zero, x=x)
    # validation of the unsplit refit against the published estimates
    u = out["unsplit"]
    d = {c: abs(u["pt"][c] - pub.est_per_mb[c]) for c in CLASSES + [GRACIL]}
    print(f"[{name}] depth form {form}; validation max |refit - published| over CPR classes = {max(d.values()):.4f}", d)
    assert max(d.values()) < 0.01, f"unsplit refit differs from the published estimates: {d}"
    # bootstrap of the split fit
    s_ = out["split"]
    rng, boot = np.random.default_rng(1), []
    for _ in range(a.boot):
        boot.append(level_estimates(s_["m"], s_["des"], s_["m"].refit(boot_indices(s_["sr"], rng))))
    s_["boot"] = pd.DataFrame(boot)
    lr = 2 * (s_["m"].llf - u["m"].llf)
    k = s_["m"].k - u["m"].k
    out["lr"] = (lr, k, float(chi2.sf(lr, k)))
    out["form"], out["pub"], out["maxdiff"] = form, pub, max(d.values())
    print(f"[{name}] orders within Gracilibacteria: LR chi2 = {lr:.2f}, df = {k}, P = {out['lr'][2]:.3g}")
    return out


R = {} if a.redraw_from else {n: fit_response(n, sp) for n, sp in RESP.items()}

# ------------------------------------------------------------------------------------------------ estimates table
LABEL = {**{c: c for c in CLASSES}, GRACIL: "Gracilibacteria, whole class", **{SPLIT[o]: o for o in ORDERS}}
ROWS = CLASSES + [GRACIL] + [SPLIT[o] for o in ORDERS]
rows = []
for name, spec in ([] if a.redraw_from else RESP.items()):
    col, r = spec["col"], R[name]
    for lv in ROWS:
        whole = lv == GRACIL
        src = r["unsplit"] if whole else r["split"]
        x = src["x"][src["x"]["ph" if whole else "ph_split"] == lv] if False else r["split" if not whole else "unsplit"]["x"]
        x = x[x["ph" if whole else "ph_split"] == lv]
        if whole:
            pv = r["pub"].loc[lv]
            est, lo, hi, miss = pv.est_per_mb, pv.ci_lo, pv.ci_hi, int(pv.boot_missing)
            fitname, note = "published unsplit D+P", "published estimate, not refitted"
        else:
            est = src["pt"].get(lv, 0.0)
            b = src["boot"][lv] if lv in src["boot"] else None
            if b is None:
                lo = hi = np.nan; miss = a.boot; note = "no event of this response: not estimable, est 0, no interval"
            else:
                lo, hi = np.nanpercentile(b, [2.5, 97.5]); miss = int(b.isna().sum()); note = ""
            fitname = "split D+P"
            if lv == SPLIT["UBA1369"]:
                lo = hi = np.nan
                note = "one genome: no interval (open marker)"
        pubest = r["pub"].est_per_mb.get(lv, np.nan) if lv in CLASSES else np.nan
        rows.append(dict(response=name, row=LABEL[lv], model_level=lv, fit=fitname, genomes=len(x), samples=x["sample"].nunique(),
                         habitats=x.habitat.nunique(), events=int(x[col].sum()), genomes_with_event=int((x[col] > 0).sum()),
                         median_depth=round(x.depth_used.median(), 1), raw_pooled_per_mb=round(x[col].sum() / x.mb.sum(), 3),
                         est_per_mb=round(float(est), 3), ci_lo=round(float(lo), 3) if np.isfinite(lo) else np.nan,
                         ci_hi=round(float(hi), 3) if np.isfinite(hi) else np.nan, boot_missing=miss,
                         published_est_per_mb=pubest, depth_form=r["form"], note=note,
                         lr_chi2=round(r["lr"][0], 3), lr_df=r["lr"][1], lr_p=r["lr"][2]))
est_path = f"{a.out}/fig2_supp_cpr_gracilibacteria_orders_estimates.csv"
if a.redraw_from:
    for t in ("source_data", "estimates"):
        shutil.copy(f"{a.redraw_from}/fig2_supp_cpr_gracilibacteria_orders_{t}.csv", a.out)
    est = pd.read_csv(est_path)
else:
    est = pd.DataFrame(rows)
    est.to_csv(est_path, index=False)

# ------------------------------------------------------------------------------------------------ source data (genomes)
if not a.redraw_from:
  sd = g[g.host_group == "CPR"].copy()
  lab = {c: c for c in CLASSES}
  sd["row_label"] = np.where(sd.cpr_class.eq(GRACIL), sd.tax_order, sd.cpr_class)
  sd["in_model_recombinase"] = ((sd.is_representative == 1) & ~sd.ph_split.isin(R["InDels with a recombinase"]["split"]["zero"]["ph"])).astype(int)
  sd["in_model_all"] = ((sd.is_representative == 1) & ~sd.ph_split.isin(R["all InDels"]["split"]["zero"]["ph"])).astype(int)
  sd = sd.rename(columns={"cpr_class": "cpr_class"})[["genome_id", "sample", "habitat", "cpr_class", "tax_order", "row_label", "genome_length",
                                                      "depth_used", "n_recombinase", "n_all", "cluster", "is_representative",
                                                      "in_model_recombinase", "in_model_all"]]
  sd.to_csv(f"{a.out}/fig2_supp_cpr_gracilibacteria_orders_source_data.csv", index=False)

# ------------------------------------------------------------------------------------------------ figure
nrep = {lv: int(((rep.ph_split == lv)).sum()) for lv in ROWS if lv != GRACIL}
nrep[GRACIL] = int((rep.ph == GRACIL).sum())
ylab = [f"{c} ({nrep[c]})" for c in CLASSES] + [f"Gracilibacteria, whole class ({nrep[GRACIL]})"] + \
       [f"   {o} ({nrep[SPLIT[o]]})" for o in ORDERS]
yy = np.arange(len(ROWS))
OR = GROUP_COLORS["CPR"]
fig = plt.figure(figsize=(142 / 25.4, 64 / 25.4))
axes = [fig.add_axes([0.285, 15 / 64, 0.30, 40 / 64]), fig.add_axes([0.675, 15 / 64, 0.30, 40 / 64])]
for ax, (name, letter, xl) in zip(axes, (("InDels with a recombinase", "a", "InDels with a recombinase\nper Mb at 30x depth"),
                                         ("all InDels", "b", "all InDels\nper Mb at 30x depth"))):
    e = est[est.response == name].set_index("model_level").loc[ROWS]
    xmax = np.nanmax(np.r_[e.ci_hi.values, e.est_per_mb.values]) * 1.06
    ax.axhspan(len(CLASSES) - 0.5, len(ROWS) - 0.5, color="#F3F3F3", zorder=0, lw=0)
    for yi, lv in zip(yy, ROWS):
        q = e.loc[lv]
        if lv == GRACIL:
            c, mk = GREY, "o"
        else:
            c, mk = OR, ("s" if lv in SPLIT.values() else "o")
        if np.isfinite(q.ci_lo):
            ax.plot([q.ci_lo, q.ci_hi], [yi, yi], color=c, lw=1.4, solid_capstyle="round", zorder=2)
        if lv == SPLIT["UBA1369"]:
            ax.plot(q.est_per_mb, yi, mk, ms=4.2, mfc="white", mec=c, mew=0.9, zorder=3)
        else:
            ax.plot(q.est_per_mb, yi, mk, ms=4.2 if mk == "o" else 3.8, color=c, mec="white", mew=0.6, zorder=3)
    ax.set_xlim(0, xmax)
    ax.set_yticks(yy)
    ax.set_yticklabels(ylab if ax is axes[0] else [])
    ax.set_ylim(len(ROWS) - 0.4, -0.6)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, lw=0.4)
    ax.set_axisbelow(True)
    ax.set_xlabel(xl)
    ax.text(-0.04 if ax is not axes[0] else -0.56, 1.03, letter, transform=ax.transAxes, fontsize=PF.LETTER_PT, fontweight="bold",
            va="bottom", ha="left", color=INK)
    if ax is axes[1]:
        ax.tick_params(axis="y", labelleft=False)
axes[1].text(0.99, 0.02, "open: one genome, no interval", transform=axes[1].transAxes, ha="right", va="bottom", fontsize=PF.TEXT_PT, color=INK)
PF.assert_text_sizes(fig)
base = f"{a.out}/Fig2_supp_cpr_gracilibacteria_orders"
for ext in ("pdf", "png"):
    fig.savefig(f"{base}.{ext}", dpi=300)

# ------------------------------------------------------------------------------------------------ copies + print
tabs = ("source_data", "estimates")
if a.paper_copy and not a.redraw_from and os.path.isdir(a.paper_copy):
    for ext in ("pdf", "png"):
        shutil.copy(f"{base}.{ext}", a.paper_copy)
    tdir = f"{a.paper_copy}/source_data/phylum_merged_2026-11-25"
    os.makedirs(tdir, exist_ok=True)
    for t in tabs:
        shutil.copy(f"{a.out}/fig2_supp_cpr_gracilibacteria_orders_{t}.csv", tdir)
print("figure:", f"{base}.png", f"{base}.pdf")
print("source data:", f"{a.out}/fig2_supp_cpr_gracilibacteria_orders_source_data.csv", est_path)
pd.set_option("display.width", 220)
print(est[["response", "row", "fit", "genomes", "events", "est_per_mb", "ci_lo", "ci_hi", "boot_missing", "published_est_per_mb"]].to_string(index=False))
for n in R:
    print(f"LR {n}: chi2 = {R[n]['lr'][0]:.2f}, df = {R[n]['lr'][1]}, P = {R[n]['lr'][2]:.3g}; "
          f"validation max abs diff = {R[n]['maxdiff']:.4f}")
for n in R:
    e = est[(est.response == n) & est.row.isin(CLASSES)]
    print(f"largest |split - published| over the four unsplit classes [{n}]: "
          f"{(e.est_per_mb - e.published_est_per_mb).abs().max():.3f}")
