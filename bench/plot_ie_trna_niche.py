#!/usr/bin/env python
"""Integrases of the complete InDels, CPR against the other host groups: which recombinase, where it integrates, and
what carries it (shuai 2026-11-11: "做个统计，计算 pvalue，并画在一张图上"; "这个也可以比较，比较长度").

Reads only <dir>/ie_trna_niche_source_data.csv (one row per non-redundant element >= 1 kb of the release, written by
bench/release_ie_classify.py; rules of the CPR pattern analysis applied to every host group). An element is
integrase-bearing when a gene inside it is a large serine recombinase (LSR), a tyrosine recombinase or a small serine
recombinase (class_in_element, first match in that order); tyrosine-class elements whose only proMGE subfamily is a
cellular one (Xer, Cyan, Arch1, Candidate) are left out.

Default figure (ie_trna_niche): a recombinase class of the integrase-bearing elements; b of the elements with an LSR, the fraction
at a tRNA 3' end (Wilson 95 % interval); c length of the LSR elements, CPR against the other bacteria (linear; line =
median, bar = quartiles). --all draws six panels
(ie_trna_niche_all): the same three plus the recombinase class of the elements at a tRNA 3' end, the carrier genes and
one point per phylum.
Tests, CPR against the other bacteria: Fisher's exact test (two-sided) on the elements, Mann-Whitney U for the length,
and for each a permutation of the host-group label over GENOMES (elements of one genome stay together; 100,000
permutations, 20,000 for the length), written to <dir>/ie_trna_niche_tests.tsv at >= 1 kb and >= 5 kb.

usage: python bench/plot_ie_trna_niche.py <dir> [<copy dir>] [--all]   (env sv_bench)
"""
import os
import shutil
import sys

import matplotlib
import numpy as np
import pandas as pd
from scipy import stats

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

OI = dict(orange="#E69F00", sky="#56B4E9", green="#009E73", yellow="#F0E442", blue="#0072B2", verm="#D55E00",
          purple="#CC79A7", black="#000000", grey="#999999", light="#DDDDDD")
CLS = ["LSR", "tyrosine_recombinase", "small_serine_recombinase", "DDE_IS_transposase", "none"]
CLAB = {"LSR": "large serine (LSR)", "tyrosine_recombinase": "tyrosine", "small_serine_recombinase": "small serine",
        "DDE_IS_transposase": "transposase only", "none": "no recombinase"}
CCOL = {"LSR": OI["blue"], "tyrosine_recombinase": OI["orange"], "small_serine_recombinase": OI["sky"],
        "DDE_IS_transposase": OI["grey"], "none": OI["light"]}
GRP = ["CPR", "bacteria (other)", "DPANN", "archaea (other)"]
GLAB = {"CPR": "CPR", "bacteria (other)": "other\nbacteria", "DPANN": "DPANN", "archaea (other)": "other\narchaea"}
GCOL = {"CPR": OI["verm"], "bacteria (other)": OI["black"], "DPANN": OI["purple"], "archaea (other)": OI["green"]}
CARR = ["phage_like", "conjugative", "virion_gene_only", "conjugation_gene_only", "neither"]
CARLAB = {"phage_like": "phage-like (>= 2 virion genes)", "conjugative": "conjugative module",
          "virion_gene_only": "one virion gene", "conjugation_gene_only": "one conjugation gene", "neither": "neither"}
CARCOL = {"phage_like": OI["green"], "conjugative": OI["purple"], "virion_gene_only": "#9FD8C5",
          "conjugation_gene_only": "#E8C3D6", "neither": OI["light"]}
INT = CLS[:3]
RNG = np.random.default_rng(1)


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return (c - h, c + h)


def perm_prop(d, ok, n_perm=100000):
    """Permutation of the CPR / other-bacteria label over genomes; statistic = difference of the pooled proportions."""
    g = d.assign(ok=ok.astype(int)).groupby("genome_id").agg(k=("ok", "sum"), n=("ok", "size"), cpr=("host_group", lambda s: s.iloc[0] == "CPR"))
    k, n, lab = g.k.to_numpy(float), g.n.to_numpy(float), g.cpr.to_numpy()
    def stat(m):
        a, b = (k * m).sum(-1) / np.maximum((n * m).sum(-1), 1), (k * ~m).sum(-1) / np.maximum((n * ~m).sum(-1), 1)
        return a - b
    obs = stat(lab[None, :])[0]
    hit, done = 0, 0
    while done < n_perm:
        m = RNG.permuted(np.tile(lab, (5000, 1)), axis=1)
        hit += int((np.abs(stat(m)) >= abs(obs) - 1e-12).sum()); done += 5000
    return obs, (hit + 1) / (done + 1), int(lab.sum()), int((~lab).sum())


def perm_median(d, col, n_perm=20000):
    gid, inv = np.unique(d.genome_id.to_numpy(), return_inverse=True)
    lab = d.groupby("genome_id").host_group.first().reindex(gid).eq("CPR").to_numpy()
    v = d[col].to_numpy(float)
    obs = np.median(v[lab[inv]]) - np.median(v[~lab[inv]])
    hit = 0
    for _ in range(n_perm):
        m = RNG.permutation(lab)[inv]
        hit += abs(np.median(v[m]) - np.median(v[~m])) >= abs(obs) - 1e-9
    return obs, (hit + 1) / (n_perm + 1)


def fmt_p(p):
    if p < 1e-4:
        m, e = f"{p:.1e}".split("e")
        return f"P = {m} x 10$^{{{int(e)}}}$"
    return f"P = {p:.2g}"


def tests(df, tag):
    cb = df[df.host_group.isin(["CPR", "bacteria (other)"])]
    out = []

    def two_by_two(name, d, ok, what):
        c, b = d.host_group == "CPR", d.host_group == "bacteria (other)"
        tab = [[int((ok & c).sum()), int((~ok & c).sum())], [int((ok & b).sum()), int((~ok & b).sum())]]
        odds, p = stats.fisher_exact(tab)
        diff, pp, gc, gb = perm_prop(d, ok)
        out.append(dict(set=tag, test=name, statistic=what, CPR=f"{tab[0][0]} / {sum(tab[0])}", other_bacteria=f"{tab[1][0]} / {sum(tab[1])}",
                        CPR_value=tab[0][0] / max(1, sum(tab[0])), other_bacteria_value=tab[1][0] / max(1, sum(tab[1])),
                        odds_ratio=odds, p_fisher_two_sided=p, p_genome_permutation=pp, genomes_CPR=gc, genomes_other_bacteria=gb))
        return p, pp

    lt = cb[cb.class_in_element.isin(["LSR", "tyrosine_recombinase"])]
    res = {}
    res["type"] = two_by_two("recombinase_type", lt, lt.class_in_element == "LSR", "LSR among LSR + tyrosine elements")
    lsr = cb[cb.class_in_element == "LSR"]
    res["lsr_trna"] = two_by_two("LSR_at_tRNA", lsr, lsr.at_trna, "LSR elements at a tRNA 3' end")
    tyr = cb[cb.class_in_element == "tyrosine_recombinase"]
    res["tyr_trna"] = two_by_two("tyrosine_at_tRNA", tyr, tyr.at_trna, "tyrosine-recombinase elements at a tRNA 3' end")
    tr = lt[lt.at_trna]
    res["trna_occ"] = two_by_two("tRNA_end_occupant", tr, tr.class_in_element == "LSR", "LSR among LSR + tyrosine elements at a tRNA 3' end")
    res["carrier"] = two_by_two("LSR_carrier_any", lsr, lsr.carrier != "neither", "LSR elements with a virion or conjugation gene")
    two_by_two("LSR_carrier_module", lsr, lsr.carrier.isin(["phage_like", "conjugative"]), "LSR elements phage-like or conjugative")
    a, b = lsr[lsr.host_group == "CPR"].length, lsr[lsr.host_group == "bacteria (other)"].length
    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    diff, pp = perm_median(lsr, "length")
    out.append(dict(set=tag, test="LSR_element_length", statistic="median length of LSR elements (bp), Mann-Whitney U",
                    CPR=f"median {a.median():.0f} (n {len(a)})", other_bacteria=f"median {b.median():.0f} (n {len(b)})",
                    CPR_value=a.median(), other_bacteria_value=b.median(), odds_ratio=u, p_fisher_two_sided=p, p_genome_permutation=pp,
                    genomes_CPR=lsr[lsr.host_group == "CPR"].genome_id.nunique(), genomes_other_bacteria=lsr[lsr.host_group == "bacteria (other)"].genome_id.nunique()))
    res["length"] = (p, pp)
    bt = cb[(cb.host_group == "bacteria (other)") & (cb.class_in_element == "tyrosine_recombinase")].length
    u2, p2 = stats.mannwhitneyu(a, bt, alternative="two-sided")
    out.append(dict(set=tag, test="CPR_LSR_vs_bacterial_tyrosine_length", statistic="median length (bp), CPR LSR elements against bacterial tyrosine elements, Mann-Whitney U",
                    CPR=f"median {a.median():.0f} (n {len(a)})", other_bacteria=f"median {bt.median():.0f} (n {len(bt)})",
                    CPR_value=a.median(), other_bacteria_value=bt.median(), odds_ratio=u2, p_fisher_two_sided=p2, p_genome_permutation=np.nan,
                    genomes_CPR="", genomes_other_bacteria=""))
    return out, res


def bracket(ax, x0, x1, text, y=1.1, h=0.02, ha="center"):
    """x in data units, y in axes fraction (works on a log axis)"""
    tr = ax.get_xaxis_transform()
    ax.plot([x0, x0, x1, x1], [y, y + h, y + h, y], lw=0.6, color="k", clip_on=False, transform=tr)
    ax.text((x0 + x1) / 2 if ha == "center" else x0 - 0.4, y + h * 1.4, text, ha=ha, va="bottom", fontsize=5.5, transform=tr)


def legend_below(ax, handles, ncol):
    ax.legend(handles=handles, frameon=False, fontsize=5.5, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=ncol,
              handlelength=1, columnspacing=0.8, handletextpad=0.4, borderaxespad=0)


TITLE = dict(loc="left", fontsize=7, fontweight="bold", pad=24)


def stacked(ax, df, groups, col, cats, colors, labels_x):
    for i, g in enumerate(groups):
        d = g if isinstance(g, pd.DataFrame) else df[df.host_group == g]
        n = len(d)
        bot = 0
        for c in cats:
            f = (d[col] == c).sum() / n if n else 0
            ax.bar(i, f, bottom=bot, color=colors[c], width=0.72, edgecolor="white", linewidth=0.3)
            if f >= 0.08:
                ax.text(i, bot + f / 2, f"{f * 100:.0f}%", ha="center", va="center", fontsize=5.5,
                        color="white" if colors[c] in (OI["blue"], OI["green"], OI["purple"], OI["grey"]) else "black")
            bot += f
        ax.text(i, 1.01, f"n = {n}", ha="center", va="bottom", fontsize=5.5)
    ax.set_xticks(range(len(groups))); ax.set_xticklabels(labels_x)
    ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "50", "100"])


def main(d, copy="", full=False):
    df = pd.read_csv(f"{d}/ie_trna_niche_source_data.csv", dtype={"promge_subfamilies_in": str}).fillna("")
    df["at_trna"] = df.tRNA_junction_class == "3prime_end_of_tRNA"
    df = df[df.cellular_tyrosine_only != 1]
    rows = []
    for tag, sub in ((">= 1 kb", df), (">= 5 kb", df[df.length >= 5000])):
        out, res = tests(sub, tag)
        rows += out
        if tag == ">= 1 kb":
            R = res
    T = pd.DataFrame(rows)
    T.to_csv(f"{d}/ie_trna_niche_tests.tsv", sep="\t", index=False, float_format="%.4g")

    plt.rcParams.update({"font.size": 6.5, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                         "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})
    if full:
        fig, axs = plt.subplots(2, 3, figsize=(183 / 25.4, 145 / 25.4))
        stem = "ie_trna_niche_all"
    else:                                        # shuai 2026-11-11: only the recombinase, the site and the length panels
        fig, axs = plt.subplots(1, 3, figsize=(183 / 25.4, 80 / 25.4))
        axs = np.array([[axs[0], axs[1], None], [axs[2], None, None]], dtype=object)
        stem = "ie_trna_niche"
    integ = df[df.class_in_element.isin(INT)]
    xl = [GLAB[g] for g in GRP]

    # a: recombinase class of integrase-bearing elements
    ax = axs[0, 0]
    stacked(ax, integ, GRP, "class_in_element", INT, CCOL, xl)
    ax.set_ylabel("integrase-bearing elements (%)")
    bracket(ax, 0, 1, fmt_p(R["type"][0]))
    legend_below(ax, [Patch(color=CCOL[c], label=CLAB[c]) for c in INT], 3)
    ax.set_title("a  Which recombinase", **TITLE)

    # b: of the elements with an LSR, the fraction integrated at a tRNA 3' end (shuai 2026-11-11: LSR only)
    ax = axs[0, 1]
    two = ["CPR", "bacteria (other)"]             # DPANN and the other archaea have no LSR element (panel a)
    for i, g in enumerate(two):
        s = integ[(integ.host_group == g) & (integ.class_in_element == "LSR")]
        n, k = len(s), int(s.at_trna.sum())
        lo, hi = wilson(k, n)
        ax.bar(i, k / n, width=0.6, color=CCOL["LSR"])
        ax.plot([i, i], [lo, hi], color="k", lw=0.7)
        ax.text(i, k / n / 2, f"{k / n * 100:.0f}%", ha="center", va="center", fontsize=5.5, color="white")
        ax.text(i, 1.01, f"{k} / {n}", ha="center", va="bottom", fontsize=5.5)
    ax.set_xticks(range(len(two))); ax.set_xticklabels([GLAB[g] for g in two]); ax.set_xlim(-0.7, 1.7)
    ax.set_ylim(0, 1.0); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "50", "100"])
    ax.set_ylabel("LSR elements at a tRNA 3' end (%)")
    bracket(ax, 0, 1, fmt_p(R["lsr_trna"][0]))
    ax.set_title("b  LSR elements at a tRNA 3' end", **TITLE)

    if full:
        # c: who occupies the tRNA 3' ends
        ax = axs[0, 2]
        stacked(ax, df[df.at_trna], GRP, "class_in_element", CLS, CCOL, xl)
        ax.set_ylabel("elements at a tRNA 3' end (%)")
        bracket(ax, 0, 1, "LSR vs tyrosine: " + fmt_p(R["trna_occ"][0]), ha="left")
        legend_below(ax, [Patch(color=CCOL[c], label={"LSR": "LSR", "DDE_IS_transposase": "transposase", "none": "none"}.get(c, CLAB[c])) for c in CLS], 3)
        ax.set_title("c  Who holds the tRNA 3' ends", **TITLE)

    # d: element length
    ax = axs[1, 0]
    sets = [("CPR", "LSR"), ("bacteria (other)", "LSR"), ("bacteria (other)", "tyrosine_recombinase"), ("DPANN", "tyrosine_recombinase"),
            ("archaea (other)", "tyrosine_recombinase")]
    slab = ["CPR\nLSR", "bacteria\nLSR", "bacteria\ntyrosine", "DPANN\ntyrosine", "archaea\ntyrosine"]
    lsets = sets if full else sets[:2]            # shuai 2026-11-11: the length panel keeps CPR LSR and bacteria LSR only
    for i, (g, c) in enumerate(lsets):
        v = integ[(integ.host_group == g) & (integ.class_in_element == c)].length.to_numpy() / 1000
        ax.scatter(i + RNG.uniform(-0.28, 0.28, len(v)), v, s=2.2, color=CCOL[c], alpha=0.55, linewidths=0, zorder=1)
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.plot([i - 0.33, i + 0.33], [med, med], color="k", lw=1.1, zorder=3)
        ax.plot([i, i], [q1, q3], color="k", lw=0.7, zorder=3)
        ax.text(i, 1.01, f"median {med:.1f} kb\nn = {len(v)}" if not full else f"{med:.1f} kb\nn = {len(v)}", ha="center", va="bottom",
                fontsize=5.5 if not full else 5.2, transform=ax.get_xaxis_transform())
    ax.set_ylim(0, 105); ax.set_yticks([0, 25, 50, 75, 100])           # linear (shuai 2026-11-11: no log, the length itself)
    if full:
        ax.set_xticks(range(len(sets))); ax.set_xticklabels(slab, fontsize=5.8)
        ax.set_ylabel("element length (kb)")
        ax.get_xticklabels()[0].set_color(GCOL["CPR"])
        bracket(ax, 0, 1, "LSR: " + fmt_p(R["length"][0]), y=1.17, ha="left")
    else:
        ax.set_xticks([0, 1]); ax.set_xticklabels([GLAB[g] for g, _ in lsets]); ax.set_xlim(-0.7, 1.7)
        ax.set_ylabel("LSR element length (kb)")
        bracket(ax, 0, 1, fmt_p(R["length"][0]), y=1.17)
    ax.set_title(("d  Element length" if full else "c  Length of the LSR elements"), **{**TITLE, "pad": 32})

    if full:
        # e: carrier
        ax = axs[1, 1]
        stacked(ax, integ, [integ[(integ.host_group == g) & (integ.class_in_element == c)] for g, c in sets], "carrier", CARR, CARCOL, slab)
        ax.set_xticklabels(slab, fontsize=5.8); ax.get_xticklabels()[0].set_color(GCOL["CPR"])
        ax.set_ylabel("elements (%)")
        bracket(ax, 0, 1, "virion or conjugation gene: " + fmt_p(R["carrier"][0]), ha="left")
        legend_below(ax, [Patch(color=CARCOL[c], label=CARLAB[c]) for c in CARR], 2)
        ax.set_title("e  What carries it", **{**TITLE, "pad": 32})

    if full:
        # f: one point per phylum
        ax = axs[1, 2]
        ph = []
        for p, s in integ[integ.tax_phylum != ""].groupby("tax_phylum"):
            lt = s[s.class_in_element.isin(["LSR", "tyrosine_recombinase"])]
            tr = lt[lt.at_trna]
            if len(lt) >= 10 and len(tr) >= 3:
                ph.append(dict(phylum=p, host_group=s.host_group.mode().iloc[0], n=len(lt), n_trna=len(tr),
                               lsr_share=(lt.class_in_element == "LSR").mean(), lsr_share_trna=(tr.class_in_element == "LSR").mean()))
        ph = pd.DataFrame(ph)
        ph.to_csv(f"{d}/ie_trna_niche_phylum_points.tsv", sep="\t", index=False, float_format="%.4g")
        ax.plot([0, 100], [0, 100], color=OI["light"], lw=0.6, zorder=1)
        for r in ph.itertuples():
            ax.scatter(r.lsr_share * 100, r.lsr_share_trna * 100, s=6 + 2.2 * np.sqrt(r.n), color=GCOL.get(r.host_group, OI["grey"]),
                       alpha=0.8, linewidths=0.3, edgecolors="white", zorder=3)
            if r.host_group == "CPR":
                ax.annotate("Patescibacteriota\n(CPR)", (r.lsr_share * 100, r.lsr_share_trna * 100), xytext=(-5, -2), textcoords="offset points",
                            fontsize=5.5, ha="right", va="top", color=GCOL["CPR"])
        ax.set_xlim(-5, 105); ax.set_ylim(-5, 105); ax.set_xticks([0, 25, 50, 75, 100]); ax.set_yticks([0, 25, 50, 75, 100])
        ax.set_xlabel("LSR among LSR + tyrosine elements (%)"); ax.set_ylabel("LSR among those at a tRNA 3' end (%)")
        ax.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=GCOL[g], markersize=3.5, label=GLAB[g].replace("\n", " ")) for g in GRP],
                  frameon=False, fontsize=5.5, loc="upper left", handletextpad=0.2, borderaxespad=0.2)
        ax.set_title(f"f  One point per phylum (n = {len(ph)})", **{**TITLE, "pad": 32})

    if full:
        fig.subplots_adjust(left=0.07, right=0.985, top=0.91, bottom=0.14, wspace=0.38, hspace=1.0)
    else:
        for ax in (axs[0, 0], axs[0, 1], axs[1, 0]):     # one title height for the three panels
            ax.set_title(ax.get_title(loc="left"), **{**TITLE, "pad": 40})
        fig.subplots_adjust(left=0.07, right=0.985, top=0.76, bottom=0.2, wspace=0.38)
    for ext in ("pdf", "png"):
        fig.savefig(f"{d}/{stem}.{ext}", dpi=300)
    if copy:
        os.makedirs(copy, exist_ok=True)
        for f in (f"{stem}.pdf", f"{stem}.png", "ie_trna_niche_source_data.csv", "ie_trna_niche_tests.tsv") + (("ie_trna_niche_phylum_points.tsv",) if full else ()):
            shutil.copy(f"{d}/{f}", f"{copy}/{f}")
    print("figure:", f"{d}/{stem}.pdf", f"{d}/{stem}.png")
    print("source data:", f"{d}/ie_trna_niche_source_data.csv", "(one row per element); tests:", f"{d}/ie_trna_niche_tests.tsv")
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
    print(T[["set", "test", "CPR", "other_bacteria", "odds_ratio", "p_fisher_two_sided", "p_genome_permutation"]].to_string(index=False))
    if full:
        print(ph.sort_values("n", ascending=False).to_string(index=False))


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--all"]
    main(args[0], args[1] if len(args) > 1 else "", full="--all" in sys.argv)
