"""What did Finddel find on the curated CPR round? Summary tables of one run of scripts/curated_submit.sh (shuai
2026-11-06: six curated Saccharibacteria genomes x 30 RES metagenomes, own-pool arm and cross-sample arm).

Walks <run>/<genome_id>/<sample>/<sample>.findel.vcf (the contract of scripts/run_curated_finddel_slurm.sh and
bench/run_contig.sh), joins the pair's depth from depth.tsv and the genome length from $C/genomes.tsv, and applies the
"complete element" definition of bench/summarize_batch.py (not BND, no LOWER_BOUND, not a DEL >= 100 kb); the record
reader is summarize_batch.read_vcf, plus INFO CROSS_SAMPLE (the cross-sample arm: foreign reads that contributed,
their samples, own / foreign reads crossing the meeting window).

Writes under <out> (default $C/summary/<run tag>/):
  events_<arm>.tsv      one row per VCF record (genome_id, sample, id, pos, type, size, filter, support, af, complete, cross_sample)
  per_pair_<arm>.tsv    one row per (genome, sample) with a VCF: depth, records by type, complete, >= 10 kb, lower bounds,
                        BNDs, LOW_IDENTITY records, cross-sample records (xs arm), complete per Mb
  matrix_<arm>.tsv      genome x sample: complete events (+ a depth matrix, matrix_depth.tsv)
  xs_vs_own.tsv         (with --xs) every complete record of the cross-sample arm whose CROSS_SAMPLE names foreign reads,
                        with the own arm's record at the same site (same genome, sample, type, POS within 1 kb) and its
                        FILTER: `closed_by_xs` when the own arm has no complete record there
and prints a digest per genome and per arm.

usage: curated_cpr_summary.py <own run dir> [--xs <xs run dir>] [--curated <C>] [-o <out dir>]
"""
from __future__ import annotations

import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from summarize_batch import event_size, info, is_complete, read_vcf  # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf

C_DEFAULT = "/groups/banfield/projects/multienv/findel/curated_cpr"
TYPES = ["INS", "DEL", "REP", "DUP", "INV", "BND"]


def read_arm(run: str, genomes: pd.DataFrame, samples: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(events, per_pair) of one arm."""
    ev_rows, pair_rows = [], []
    for _, g in genomes.iterrows():
        for s in samples:
            d = os.path.join(run, g.genome_id, s)
            vcf = find_vcf(os.path.join(d, s))
            if not os.path.exists(vcf):
                continue
            ev = read_vcf(vcf, g.genome_id)
            for line in open(vcf):          # CROSS_SAMPLE is not in read_vcf's row
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                e = next((e for e in ev if e["id"] == f[2]), None)
                if e is not None:
                    e["cross_sample"] = info(f[7], "CROSS_SAMPLE")
                    e["sample"] = s
                    e["complete"] = is_complete(e)
                    e["event_bp"] = event_size(e)
            ev_rows += ev
            depth_full = depth_used = ""
            dp = os.path.join(d, "depth.tsv")
            if os.path.exists(dp):
                t = pd.read_csv(dp, sep="\t")
                depth_full, depth_used = t.depth_full.iloc[0], t.depth_used.iloc[0]
            comp = [e for e in ev if e["complete"]]
            row = dict(genome_id=g.genome_id, sample=s, length=int(g.length), depth_full=depth_full, depth_used=depth_used,
                       records=len(ev), **{"pass": sum(1 for e in ev if e["filter"] == "PASS")})
            for t_ in TYPES:
                row[t_] = sum(1 for e in ev if e["type"] == t_)
            row["complete"] = len(comp)
            row["complete_ge10kb"] = sum(1 for e in comp if e["event_bp"] >= 10000)
            row["lower_bound"] = sum(1 for e in ev if "LOWER_BOUND" in e["filter"])
            row["low_identity"] = sum(1 for e in ev if "LOW_IDENTITY" in e["filter"])
            xs = [e for e in ev if e["cross_sample"] and e["cross_sample"].split(",")[0] not in ("", ".", "0")]
            row["cross_sample_records"] = len(xs)
            row["cross_sample_complete"] = sum(1 for e in xs if e["complete"])
            row["complete_per_mb"] = round(len(comp) / (int(g.length) / 1e6), 2)
            pair_rows.append(row)
    ev_cols = ["genome_id", "sample", "id", "pos", "type", "size", "ins_size", "event_bp", "complete", "filter", "support", "af",
               "spanning", "id_median", "cross_sample"]
    ev_df = pd.DataFrame(ev_rows)
    ev_df = ev_df[[c for c in ev_cols if c in ev_df.columns]] if len(ev_df) else pd.DataFrame(columns=ev_cols)
    return ev_df, pd.DataFrame(pair_rows)


def xs_vs_own(xs_ev: pd.DataFrame, own_ev: pd.DataFrame) -> pd.DataFrame:
    rows = []
    foreign = xs_ev[xs_ev.cross_sample.astype(str).str.split(",").str[0].isin(["", ".", "0", "nan"]) == False]
    for _, e in foreign.iterrows():
        o = own_ev[(own_ev.genome_id == e.genome_id) & (own_ev["sample"] == e["sample"]) & ((own_ev.pos - e.pos).abs() <= 1000)]
        same = o[o.type == e.type]
        own_rec = same.iloc[0] if len(same) else (o.iloc[0] if len(o) else None)
        if own_rec is None:
            status = "closed_by_xs" if e.complete else "new_in_xs"
        elif e.complete and not own_rec.complete:
            status = "closed_by_xs"
        elif e.complete and own_rec.complete:
            status = "complete_in_both"
        else:
            status = "open_in_both"
        rows.append(dict(genome_id=e.genome_id, sample=e["sample"], xs_id=e.id, pos=e.pos, xs_type=e.type, xs_size=e.event_bp,
                         xs_filter=e["filter"], xs_complete=e.complete, cross_sample=e.cross_sample,
                         own_id=own_rec.id if own_rec is not None else "", own_type=own_rec.type if own_rec is not None else "",
                         own_size=own_rec.event_bp if own_rec is not None else "", own_filter=own_rec["filter"] if own_rec is not None else "",
                         status=status))
    return pd.DataFrame(rows)


def digest(name: str, pairs: pd.DataFrame, genomes: pd.DataFrame, n_samples: int) -> None:
    print(f"\n== {name}: {len(pairs)} / {len(genomes) * n_samples} pairs with a VCF, {int(pairs.records.sum())} records, "
          f"complete {int(pairs.complete.sum())} (>= 10 kb {int(pairs.complete_ge10kb.sum())}), lower bounds {int(pairs.lower_bound.sum())}, "
          f"BND {int(pairs.BND.sum())}, cross-sample records {int(pairs.cross_sample_records.sum())}")
    for gid, g in pairs.groupby("genome_id"):
        d = pd.to_numeric(g.depth_used, errors="coerce")
        print(f"  {gid}: {len(g)} samples, depth median {d.median():.1f} (max {d.max():.1f}), records {int(g.records.sum())}, "
              f"complete {int(g.complete.sum())} (>= 10 kb {int(g.complete_ge10kb.sum())}; per Mb median {g.complete_per_mb.median():.1f}), "
              f"lower bounds {int(g.lower_bound.sum())}, BND {int(g.BND.sum())}, LOW_IDENTITY {int(g.low_identity.sum())}, "
              f"cross-sample {int(g.cross_sample_records.sum())}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("own", help="the own-pool run dir")
    ap.add_argument("--xs", help="the cross-sample run dir")
    ap.add_argument("--curated", default=C_DEFAULT)
    ap.add_argument("-o", "--out")
    a = ap.parse_args()
    out = a.out or os.path.join(a.curated, "summary", os.path.basename(a.own.rstrip("/")))
    os.makedirs(out, exist_ok=True)
    genomes = pd.read_csv(os.path.join(a.curated, "genomes.tsv"), sep="\t", dtype=str)
    samples = pd.read_csv(os.path.join(a.curated, "samples.tsv"), sep="\t", dtype=str)["sample"].tolist()
    arms = {"own": a.own}
    if a.xs:
        arms["xs"] = a.xs
    evs = {}
    for arm, run in arms.items():
        ev, pairs = read_arm(run, genomes, samples)
        evs[arm] = ev
        ev.to_csv(os.path.join(out, f"events_{arm}.tsv"), sep="\t", index=False)
        pairs.to_csv(os.path.join(out, f"per_pair_{arm}.tsv"), sep="\t", index=False)
        if len(pairs):
            pairs.pivot(index="genome_id", columns="sample", values="complete").to_csv(os.path.join(out, f"matrix_{arm}.tsv"), sep="\t")
            if arm == "own":
                pairs.pivot(index="genome_id", columns="sample", values="depth_used").to_csv(os.path.join(out, "matrix_depth.tsv"), sep="\t")
            digest(f"{arm} ({run})", pairs, genomes, len(samples))
    if "xs" in evs and len(evs["xs"]) and len(evs["own"]):
        x = xs_vs_own(evs["xs"], evs["own"])
        x.to_csv(os.path.join(out, "xs_vs_own.tsv"), sep="\t", index=False)
        print(f"\n== cross-sample arm: {len(x)} records with foreign reads; " + ", ".join(f"{k} {v}" for k, v in x.status.value_counts().items())
              if len(x) else "\n== cross-sample arm: no record used foreign reads")
    print(f"\ntables in {out}")


if __name__ == "__main__":
    main()
