#!/usr/bin/env python3
"""Step 5 of the giant-gene detectability round: how many of the expected IS sites inside giant genes would DETECTION alone remove?

Model: IS sites fall uniformly on the genome (null); a site inside a giant gene is reported with probability r_in, one outside with r_out
(recall measured by bench/run_giant_gene_is_sim.sh, `complete` sense). A reported site is then inside a giant gene with probability
p = f r_in / (f r_in + (1 - f) r_out), f = the giant-gene share of the genome's bp. Over the real transposase-only sites of each genome
(n_g reported sites): expected giant sites sum n_g p_g, and P(X <= observed) by the exact Poisson-binomial.
Usage: python bench/giant_gene_is_translate.py <outroot>/score/events.tsv [--observed 1] [--out FILE]   (env with pandas + scipy)
Real data: /groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-11-20/{sites.tsv,gene_size_classes.tsv}."""
import argparse
import sys

import numpy as np
import pandas as pd

REAL = "/groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-11-20/"


def pb_cdf(ps, k):
    dist = np.array([1.0])
    for p in ps:
        dist = np.convolve(dist, [1 - p, p])
    return dist[:k + 1].sum()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("events"); ap.add_argument("--observed", type=int, default=1); ap.add_argument("--out")
    a = ap.parse_args()
    ev = pd.read_csv(a.events, sep="\t")
    sites = pd.read_csv(REAL + "sites.tsv", sep="\t"); gc = pd.read_csv(REAL + "gene_size_classes.tsv", sep="\t").set_index("genome")
    ts = sites[sites.mob_class == "transposase_only"]
    n_g = ts.groupby("genome_id").size()
    f_g = pd.Series({g: gc.loc[g.replace("_C", "_C") if g in gc.index else g, "bp_frac_ge2000"] for g in n_g.index if g in gc.index})
    lines = [f"real transposase-only sites {int(n_g.sum())} in {len(n_g)} genomes; expected in giant genes at equal detection = {sum(n_g[g] * f_g[g] for g in f_g.index):.1f} (observed {a.observed})"]
    rec = ev.groupby(["genome", "stratum"]).complete.mean().unstack()
    lines.append("simulated recall (complete) giant / outside: " + ", ".join(f"{g}: {rec.loc[g, 'giant']:.3f} / {rec.loc[g, 'out']:.3f}" for g in rec.index))
    pool = ev.groupby("stratum").complete.mean()
    scen = {"equal detection (r_in = r_out)": lambda g: (1.0, 1.0),
            f"pooled simulated recall ({pool['giant']:.3f} / {pool['out']:.3f})": lambda g: (pool["giant"], pool["out"]),
            "per-backbone simulated recall (pooled where the genome was not simulated)": lambda g: (rec.loc[g, "giant"], rec.loc[g, "out"]) if g in rec.index else (pool["giant"], pool["out"])}
    worst = rec.apply(lambda r: r["giant"] / r["out"], axis=1).idxmin()
    scen[f"worst simulated backbone ({worst}) applied to every genome"] = lambda g: (rec.loc[worst, "giant"], rec.loc[worst, "out"])
    d30 = ev[ev.depth == 30] if (ev.depth == 30).any() else None
    for lab, fn in scen.items():
        ps = []
        for g in f_g.index:
            ri, ro = fn(g); f = f_g[g]
            ps += [f * ri / (f * ri + (1 - f) * ro)] * int(n_g[g])
        lines.append(f"{lab}: expected in giant {sum(ps):.1f} of {len(ps)}; P(X <= {a.observed}) = {pb_cdf(ps, a.observed):.2e}")
    # per genome: n reported sites, observed in giant genes (reference allele, >= 2,000 aa), expected at equal detection and with the simulated recall of that backbone
    lines.append("per genome (transposase-only sites; observed in giant ref allele; expected equal detection; expected with simulated recall; P(X <= observed) with simulated recall):")
    for g in f_g.index:
        ri, ro = (rec.loc[g, "giant"], rec.loc[g, "out"]) if g in rec.index else (pool["giant"], pool["out"])
        p = f_g[g] * ri / (f_g[g] * ri + (1 - f_g[g]) * ro)
        obs = int(ts[ts.genome_id == g].ref_ge2000.sum())
        lines.append(f"  {g}: n {int(n_g[g])}, giant bp share {f_g[g]:.3f}, observed {obs}, expected {n_g[g] * f_g[g]:.2f} -> {n_g[g] * p:.2f}"
                     f"{'' if g in rec.index else ' (pooled recall, genome not simulated)'}, P = {pb_cdf([p] * int(n_g[g]), obs):.3g}")
    # an extreme: every giant-gene site detected at the lowest recall measured on any gene
    for r_in in (0.5, 0.3, 0.1):
        ps = [f_g[g] * r_in / (f_g[g] * r_in + (1 - f_g[g]) * pool["out"]) for g in f_g.index for _ in range(int(n_g[g]))]
        lines.append(f"hypothetical r_in = {r_in} with r_out = {pool['out']:.3f}: expected {sum(ps):.1f}; P(X <= {a.observed}) = {pb_cdf(ps, a.observed):.2e}")
    # the r_in that would give P(X <= observed) = 0.05
    lo, hi = 0.0001, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        ps = [f_g[g] * mid / (f_g[g] * mid + (1 - f_g[g]) * pool["out"]) for g in f_g.index for _ in range(int(n_g[g]))]
        if pb_cdf(ps, a.observed) > 0.05:
            lo = mid
        else:
            hi = mid
    lines.append(f"inside recall at which {a.observed} of {int(n_g.sum())} stops being surprising (P = 0.05) with r_out = {pool['out']:.3f}: r_in = {lo:.3f}")
    print("\n".join(lines))
    if a.out:
        open(a.out, "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
