#!/usr/bin/env python3
"""Score bench/run_giant_gene_is_sim.sh: Finddel's recall for IS insertions / deletions inside giant genes against outside, by
backbone, seed, event type, AF; two senses; Fisher, a risk-difference interval, Mantel-Haenszel and a logistic model; precision
by stratum; the per-event table (source data of every number).

Usage: python bench/score_giant_gene_is.py <outroot> [--out DIR] [--no-eval]    (run in an env with pandas + scipy, e.g. sv_bench)
Writes <out>/ (default <outroot>/score): events.tsv (one row per truth event: stratum, gene, aa, type, af, status, sense flags),
recall_tables.txt, calls_by_stratum.tsv, tests.txt. bench/evaluate.py is run on every finished case first (--no-eval reuses its tables).

Senses of "found" (per truth event):
  complete_strict  evaluator TP: a Finddel INS / DEL record (PASS, LOWER_BOUND or WEAK_CLOSURE kept by the evaluator; LOWER_BOUND has no size
                   and is `partial`, never TP) of the right type, size ratio >= 0.7, both breakpoints within 50 bp
  complete         TP or `imprecise` with an INS / DEL / REP record of size ratio >= 0.7 (the right place and length, breakpoint off by > 50 bp
                   but within max(500, 10 %)): "a complete record >= 500 bp at the right place and of the right length"
  any_record       the evaluator saw ANY record at the event (TP / partial / imprecise / mistyped / duplicate) OR the raw VCF holds a record of ANY
                   FILTER with POS or END within 200 bp of a breakpoint (DEL: start - 1 and end; INS: start)
"""
from __future__ import annotations

import argparse
import itertools
import math
import os
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import optimize, stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def parse_vcf(path):
    rows = []
    if not os.path.exists(path):
        return rows
    for l in open(path):
        if l.startswith("#"):
            continue
        f = l.rstrip("\n").split("\t")
        info = dict(x.split("=", 1) if "=" in x else (x, "1") for x in f[7].split(";"))
        pos = int(f[1])
        end = int(info["END"]) if "END" in info else pos
        rows.append(dict(chrom=f[0], pos=pos, end=end, id=f[2], filter=f[6], svtype=info.get("SVTYPE", "?"),
                         svlen=abs(int(info["SVLEN"])) if "SVLEN" in info else 0, info=info))
    return rows


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)


def newcombe(k1, n1, k2, n2):
    """Newcombe hybrid score interval of p1 - p2."""
    l1, u1 = wilson(k1, n1); l2, u2 = wilson(k2, n2)
    p1, p2 = k1 / n1, k2 / n2
    return (p1 - p2 - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2), p1 - p2 + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2))


def mantel_haenszel_rd(tables):
    """tables: [(k_in, n_in, k_out, n_out)] per stratum -> MH common risk difference of in - out with the Greenland-Robins variance."""
    num = den = 0.0
    for k1, n1, k0, n0 in tables:
        n = n1 + n0
        if n == 0:
            continue
        w = n1 * n0 / n
        num += w * (k1 / n1 - k0 / n0 if n1 and n0 else 0); den += w
    rd = num / den
    # Greenland-Robins variance
    v_num = 0.0
    for k1, n1, k0, n0 in tables:
        n = n1 + n0
        if n1 == 0 or n0 == 0:
            continue
        v_num += (k1 * (n1 - k1) * n0 ** 3 + k0 * (n0 - k0) * n1 ** 3) / (n1 * n0 * n * n)
    se = math.sqrt(v_num) / den
    return rd, (rd - 1.96 * se, rd + 1.96 * se)


def mantel_haenszel_or(tables):
    R = S = 0.0; P = Q = PR = PS_QR = QS = 0.0
    for k1, n1, k0, n0 in tables:
        n = n1 + n0
        if n == 0:
            continue
        a, b, c, d = k1, n1 - k1, k0, n0 - k0
        r, s = a * d / n, b * c / n
        R += r; S += s
        p, q = (a + d) / n, (b + c) / n
        PR += p * r; PS_QR += p * s + q * r; QS += q * s
    if R == 0 or S == 0:
        return float("nan"), (float("nan"), float("nan"))
    orr = R / S
    se = math.sqrt(PR / (2 * R * R) + PS_QR / (2 * R * S) + QS / (2 * S * S))
    return orr, (math.exp(math.log(orr) - 1.96 * se), math.exp(math.log(orr) + 1.96 * se))


def logistic(df, y, x_cols, cat_cols):
    """Logistic regression (Newton, ridge 1e-6): y ~ giant + cat dummies + numeric; returns coef, se of the first column (giant)."""
    X = [np.ones(len(df)), df["giant"].astype(float).values]
    names = ["const", "giant"]
    for c in cat_cols:
        lv = sorted(df[c].astype(str).unique())[1:]
        for v in lv:
            X.append((df[c].astype(str) == v).astype(float).values); names.append(f"{c}={v}")
    for c in x_cols:
        X.append(df[c].astype(float).values); names.append(c)
    X = np.column_stack(X); yv = df[y].astype(float).values
    beta = np.zeros(X.shape[1])
    for _ in range(100):
        eta = X @ beta; p = 1 / (1 + np.exp(-eta)); W = p * (1 - p)
        H = X.T @ (X * W[:, None]) + 1e-6 * np.eye(X.shape[1])
        g = X.T @ (yv - p)
        step = np.linalg.solve(H, g); beta += step
        if np.max(np.abs(step)) < 1e-8:
            break
    cov = np.linalg.inv(H)
    return beta[1], math.sqrt(cov[1, 1]), dict(zip(names, beta))


def power_two_prop(p_out, delta, n1, n0, nsim=4000, seed=1):
    rng = np.random.default_rng(seed)
    p1 = max(0.0, min(1.0, p_out - delta)); hits = 0
    for _ in range(nsim):
        a = rng.binomial(n1, p1); b = rng.binomial(n0, p_out)
        t = [[a, n1 - a], [b, n0 - b]]
        if stats.fisher_exact(t)[1] < 0.05:
            hits += 1
    return hits / nsim


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outroot"); ap.add_argument("--out"); ap.add_argument("--no-eval", action="store_true")
    ap.add_argument("--any-tol", type=int, default=200)
    ap.add_argument("--exclude", default="", help="skip case directories containing this text (e.g. _d30_: the same events as the d92 case at another depth)")
    ap.add_argument("--only", default="", help="keep only case directories containing one of these comma-separated texts")
    a = ap.parse_args()
    root = a.outroot.rstrip("/"); out = a.out or os.path.join(root, "score"); os.makedirs(out, exist_ok=True)
    cases = sorted(d for d in os.listdir(root) if os.path.exists(naming.find_vcf(os.path.join(root, d, "sim"))) and os.path.exists(os.path.join(root, d, "truth.tsv")))
    if a.exclude:
        cases = [c for c in cases if a.exclude not in c]
    if a.only:
        cases = [c for c in cases if any(t in c for t in a.only.split(","))]
    ev_dir = os.path.join(root, "eval" if not (a.exclude or a.only) else "eval_" + (a.only or "no" + a.exclude).replace(",", "_").strip("_"))
    if not a.no_eval:
        man = os.path.join(ev_dir, "manifest.tsv"); os.makedirs(ev_dir, exist_ok=True)
        with open(man, "w") as fh:
            fh.write("case_dir\tset\taf\tdepth\tseed\tevents\tref\trepeats\tfragments\tforeign_depth\n")
            for c in cases:
                p = c.split("_")
                fh.write(f"{root}/{c}\tgiant_is\tcells\t{p[-2][1:]}\t{p[-1][1:]}\tIS\t{root}/{c}/ref.fa\t{root}/{c}/repeats.tsv\t1\t20\n")
        r = subprocess.run([sys.executable, os.path.join(HERE, "evaluate.py"), "--manifest", man, "--run", "giant_is", "--out-dir", ev_dir],
                           capture_output=True, text=True)
        open(os.path.join(ev_dir, "evaluate.log"), "w").write(r.stdout + r.stderr)
        if r.returncode:
            sys.exit("evaluate failed: " + r.stderr[-800:])
    matches = naming.normalize_frame(pd.read_csv(os.path.join(ev_dir, "giant_is_matches.tsv"), sep="\t"))
    calls = naming.normalize_frame(pd.read_csv(os.path.join(ev_dir, "giant_is_calls.tsv"), sep="\t"))
    matches = matches[matches.caller == "Finddel"]; calls = calls[calls.caller == "Finddel"]

    ev_rows, call_rows = [], []
    for c in cases:
        tr = pd.read_csv(os.path.join(root, c, "truth.tsv"), sep="\t", dtype={"cells": str})
        genome = c.split("_d")[0]; depth = int(c.split("_d")[1].split("_")[0]); seed = int(c.split("_s")[-1])
        m = matches[matches.case == c]
        vcf = parse_vcf(naming.find_vcf(os.path.join(root, c, "sim")))
        # giant genes in the new reference's coordinates
        ins_added = sorted(zip(tr[tr.ev_kind == "is_del"].orig_pos, tr[tr.ev_kind == "is_del"]["size"]))
        shift = lambda p: p + sum(n for q, n in ins_added if q < p)
        gg = pd.read_csv(os.path.join(root, c, "giant_genes.tsv"), sep="\t", header=0, usecols=[0, 1, 2, 3, 4])
        giant_ref = [(r.gid, shift(r.start - 1) + 1, shift(r.end), r.aa) for r in gg.itertuples()]
        for r in tr.itertuples():
            mm = m[(m.type == r.type) & (m.start == r.start) & (m.end == r.end)]
            status = mm.status.iloc[0] if len(mm) else "NA"
            ratio = float(mm.size_ratio.iloc[0]) if len(mm) and pd.notna(mm.size_ratio.iloc[0]) else float("nan")
            ctype = mm.call_type.iloc[0] if len(mm) else ""
            bps = [r.start] if r.type == "INS" else [r.start - 1, r.end]
            raw = [v for v in vcf if any(abs(v["pos"] - b) <= a.any_tol or abs(v["end"] - b) <= a.any_tol for b in bps)]
            seen_eval = status in ("TP", "partial", "imprecise", "mistyped", "duplicate")
            ev_rows.append(dict(case=c, genome=genome, depth=depth, seed=seed, type=r.type, start=r.start, end=r.end, size=r.size, family=r.family,
                                af=r.af, ncells=len(str(r.cells).split(",")), stratum=r.stratum, gene=r.gene, gene_aa=r.gene_aa, gene_len=r.gene_len,
                                rel_pos=r.rel_pos, status=status, call_id=(mm.call_id.iloc[0] if len(mm) else ""), call_type=ctype, size_ratio=ratio,
                                complete_strict=int(status == "TP"),
                                complete=int(status == "TP" or (status == "imprecise" and ctype in ("INS", "DEL", "REP") and ratio >= 0.7)),
                                any_record=int(seen_eval or len(raw) > 0),
                                raw_records=";".join(f"{v['svtype']}@{v['pos']}-{v['end']}:{v['filter']}" for v in raw)))
        for r in calls[calls.case == c].itertuples():
            ins = [g for g in giant_ref if g[1] <= r.pos <= g[2] or g[1] <= r.end <= g[2]]
            call_rows.append(dict(case=c, genome=genome, pos=r.pos, end=r.end, type=r.type, size=r.size, filter=r.filter, status=r.status,
                                  in_giant=int(bool(ins)), gene=(ins[0][0] if ins else ""), gene_aa=(ins[0][3] if ins else 0)))
    ev = pd.DataFrame(ev_rows); cl = pd.DataFrame(call_rows)
    ev["giant"] = (ev.stratum == "giant").astype(int)
    ev["lt"] = ev.gene_aa.where(ev.giant == 1, 0)
    ev.to_csv(os.path.join(out, "events.tsv"), sep="\t", index=False); cl.to_csv(os.path.join(out, "calls_by_stratum.tsv"), sep="\t", index=False)

    L = []
    P = lambda s="": L.append(s)
    senses = ["complete_strict", "complete", "any_record"]
    levels = [("giant >= 2,000 aa", lambda d: d.giant == 1), ("giant >= 5,000 aa", lambda d: (d.giant == 1) & (d.gene_aa >= 5000)),
              ("giant >= 10,000 aa", lambda d: (d.giant == 1) & (d.gene_aa >= 10000))]
    P(f"cases {len(cases)}: {', '.join(cases)}")
    P(f"truth events {len(ev)}: giant {int(ev.giant.sum())}, outside {int((1 - ev.giant).sum())}; by type {ev.groupby(['stratum', 'type']).size().to_dict()}")
    outside = ev[ev.giant == 0]

    def row(label, d_in, d_out, sense):
        k1, n1, k0, n0 = int(d_in[sense].sum()), len(d_in), int(d_out[sense].sum()), len(d_out)
        if n1 == 0 or n0 == 0:
            return f"{label:34s} n/a"
        lo, hi = newcombe(k1, n1, k0, n0); pv = stats.fisher_exact([[k1, n1 - k1], [k0, n0 - k0]])[1]
        w1 = wilson(k1, n1)
        return (f"{label:34s} in {k1:3d}/{n1:3d} = {k1 / n1:.3f} [{w1[0]:.2f},{w1[1]:.2f}]  out {k0:3d}/{n0:3d} = {k0 / n0:.3f}  "
                f"diff {k1 / n1 - k0 / n0:+.3f} [{lo:+.3f},{hi:+.3f}]  Fisher P={pv:.3g}")
    for sense in senses:
        P(); P(f"=== recall, sense {sense} (pooled) ===")
        for lab, f in levels:
            P(row(lab + " vs outside", ev[f(ev)], outside, sense))
        for t in ("INS", "DEL"):
            P(row(f"giant {t} vs outside {t}", ev[(ev.giant == 1) & (ev.type == t)], outside[outside.type == t], sense))
        P("-- by backbone / depth --")
        for g, d in ev.groupby(["genome", "depth"]):
            P(row(f"{g[0]} d{g[1]}", d[d.giant == 1], d[d.giant == 0], sense))
        P("-- by case --")
        for c_, d in ev.groupby("case"):
            P(row(c_, d[d.giant == 1], d[d.giant == 0], sense))
        P("-- by AF (carrier cells / 10) --")
        for af, d in ev.groupby("af"):
            P(row(f"AF {af:.1f}", d[d.giant == 1], d[d.giant == 0], sense))
        tabs = [(int(d[(d.giant == 1)][sense].sum()), int((d.giant == 1).sum()), int(d[d.giant == 0][sense].sum()), int((d.giant == 0).sum())) for _, d in ev.groupby("case")]
        rd, (lo, hi) = mantel_haenszel_rd(tabs); orr, (olo, ohi) = mantel_haenszel_or(tabs)
        P(f"Mantel-Haenszel over cases: common risk difference (giant - outside) {rd:+.3f} [{lo:+.3f},{hi:+.3f}], odds ratio {orr:.2f} [{olo:.2f},{ohi:.2f}]")
        tabs_t = [(int(d[(d.giant == 1)][sense].sum()), int((d.giant == 1).sum()), int(d[d.giant == 0][sense].sum()), int((d.giant == 0).sum()))
                  for _, d in ev.groupby(["case", "type"])]
        rd, (lo, hi) = mantel_haenszel_rd(tabs_t); orr, (olo, ohi) = mantel_haenszel_or(tabs_t)
        P(f"Mantel-Haenszel over case x type: risk difference {rd:+.3f} [{lo:+.3f},{hi:+.3f}], odds ratio {orr:.2f} [{olo:.2f},{ohi:.2f}]")
        if 0 < ev[sense].mean() < 1:
            try:
                b, se, co = logistic(ev, sense, ["af"], ["case", "type"])
                P(f"logistic (giant + case + type + AF): giant coefficient {b:+.3f} (SE {se:.3f}) -> OR {math.exp(b):.2f} [{math.exp(b - 1.96 * se):.2f},{math.exp(b + 1.96 * se):.2f}], AF coef per +0.1 AF {co['af'] / 10:+.2f} (log odds)")
            except (OverflowError, np.linalg.LinAlgError, ValueError):
                P("logistic: not estimable (separation: a stratum without a miss)")
        # cluster bootstrap over genes (giant events) and cases x events (outside): the giant events of one gene are not independent
        rng = np.random.default_rng(7); gi = ev[ev.giant == 1]; genes = gi.groupby(["case", "gene"])[sense].agg(["sum", "count"]).reset_index()
        bs = []
        for _ in range(4000):
            s_ = genes.sample(len(genes), replace=True, random_state=int(rng.integers(1 << 30)))
            o_ = outside[sense].values[rng.integers(0, len(outside), len(outside))]
            bs.append(s_["sum"].sum() / s_["count"].sum() - o_.mean())
        P(f"gene-cluster bootstrap (resampling giant genes, outside events): risk difference {gi[sense].mean() - outside[sense].mean():+.3f}, 95 % [{np.percentile(bs, 2.5):+.3f},{np.percentile(bs, 97.5):+.3f}]")
        P("-- giant events by gene --")
        for (c_, g_), d in gi.groupby(["case", "gene"]):
            P(f"  {c_} {g_} ({int(d.gene_aa.iloc[0])} aa): {int(d[sense].sum())}/{len(d)}")
    # power
    P(); P("=== power ===")
    for sense in senses:
        p0 = outside[sense].mean()
        n1, n0 = int((ev.giant == 1).sum()), len(outside)
        pw = power_two_prop(p0, 0.15, n1, n0) if 0.15 < p0 else float("nan")
        # smallest delta with power >= 0.8
        md = next((d / 100 for d in range(2, 100) if d / 100 < p0 and power_two_prop(p0, d / 100, n1, n0, nsim=600) >= 0.8), float("nan"))
        P(f"{sense}: outside recall {p0:.3f}, n giant {n1}, n outside {n0}; power of Fisher P < 0.05 for a 15 pp lower recall inside = {pw:.2f}; smallest difference with power >= 0.8: {md:.2f}")
    # precision by stratum
    P(); P("=== Finddel records (evaluator-kept) by place: inside a giant gene / outside ===")
    for g, d in cl.groupby("in_giant"):
        P(f"{'inside giant genes' if g else 'outside giant genes'}: {len(d)} records, status {d.status.value_counts().to_dict()}")
    gen_bp = {}
    for c in cases:
        gg = pd.read_csv(os.path.join(root, c, "giant_genes.tsv"), sep="\t", usecols=[0, 1, 2, 3, 4])
        gen_bp[c] = (int((gg.end - gg.start + 1).sum()), len(open(os.path.join(root, c, "ref.fa")).read()))
    gb = sum(v[0] for v in gen_bp.values()); tb = sum(v[1] for v in gen_bp.values())
    P(f"giant-gene bp {gb} of {tb} (backbones, before the inserted copies)")
    fpm = cl[cl.status.isin(["FP", "mistyped", "imprecise", "duplicate"])]
    P(f"false-type records (FP + mistyped + imprecise + duplicate): inside giant {int(fpm.in_giant.sum())} ({fpm.in_giant.sum() / gb * 1e6:.1f} per Mb), "
      f"outside {int((1 - fpm.in_giant).sum())} ({(1 - fpm.in_giant).sum() / (tb - gb) * 1e6:.1f} per Mb)")
    pure = cl[cl.status == "FP"]
    P(f"pure FP records (no truth breakpoint near): inside giant {int(pure.in_giant.sum())}, outside {int((1 - pure.in_giant).sum())}")
    tp_in = int(((cl.status == "TP") & (cl.in_giant == 1)).sum()); tp_out = int(((cl.status == "TP") & (cl.in_giant == 0)).sum())
    n_in = int((cl.in_giant == 1).sum()); n_out = int((cl.in_giant == 0).sum())
    P(f"record-level precision (TP records / all kept records): inside giant {tp_in}/{n_in} = {tp_in / max(1, n_in):.3f}, outside {tp_out}/{n_out} = {tp_out / max(1, n_out):.3f}")
    open(os.path.join(out, "recall_tables.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
