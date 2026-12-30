#!/usr/bin/env python
"""Combined-isolate truth of a strain_v1 mixture: the host's real differences to the relative isolates it is mixed with.

shuai, 2026-11-03: the strain benchmark asks whether the InDels between the combined isolates are FOUND, not whether
a record is "strain-level right" (the same_strain / strain_explained readings around the 0.995 identity cutoff stay
in strain_summary.tsv, they are no longer the question). The truth here is derived from the assemblies, never from
reads: for every relative k of the mixture, build_strain_case.py's rel_diff_<k>.tsv (paftools call on the asm5
alignment of the relative's assembly to host_win) completed by summarize_strain.relative_diffs (asm10 indels;
rel_diff2_<k>.tsv, cached), of which only the INS / DEL rows of kind indel_asm5 / indel_asm10 with size >= MIN_SIZE
(500 bp, the long-InDel bar shuai chose) are events. Alignment ends, strand switches and unaligned blocks are not
events (they are breakpoints of larger rearrangements and have no size).

Collapsing: the asm5 and asm10 passes report one event twice, and two relatives sharing an ancestral difference
report it once each; rows of one type on one contig whose starts lie within SAME_POS (50 bp) and whose sizes agree
within SAME_SIZE (10 %) are one event. The event keeps the first row's coordinates (asm5 before asm10, relative 1
before relative 2) and names every relative that carries it: `relatives` (rel<k>; ...), `rel_bins` (their ANI bins
B1..B5, ';'-joined in bin order), `rel_ani_min`, `n_rel`. `af` is the carriers' share of the mixture's reads
(sources.tsv rows of the carrying relatives / all rows): evaluate.py's truth_af, an informational stratum.

Files written beside the mixture's rel_diff tables (cached; delete to rebuild):
  isolate_truth.tsv      host_win coordinates (1-based closed; INS start = end = the base before), evaluate.py-ready:
                         contig start end type size seq(empty) af event_id relatives rel_bins rel_ani_min n_rel kind
  isolate_truth_lift.tsv the same rows + lift_* columns of build_strain_case.lift_truth (lift.paf, the F3
                         co-assembly), when the mixture has a co-assembly
  isolate_truth_f3.tsv   the liftable rows in co-assembly coordinates (build_strain_case.truth_in_lift_coords), the
                         truth of the F3 case; unliftable / absent rows are counted beside recall, never as FN
F2 has no isolate truth: the relative's own assembly is in --ref, its reads map there, the difference is no InDel.

usage: isolate_truth.py <mixture_dir> <outroot>      (prints the table; summarize_strain.py calls build_isolate_truth)
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import pandas as pd

BENCH = Path(__file__).resolve().parent
sys.path.insert(0, str(BENCH))
import build_strain_case as bsc  # noqa: E402
import evaluate as evaluate_mod  # noqa: E402

MIN_SIZE = 500
KINDS = ("indel_asm5", "indel_asm10")
SAME_POS = 50
SAME_SIZE = 0.1
TRUTH_COLS = ["contig", "start", "end", "type", "size", "seq", "af", "event_id", "relatives", "rel_bins", "rel_ani_min", "n_rel", "kind"]
ISO_FILES = {"F1": "isolate_truth.tsv", "F3": "isolate_truth_f3.tsv"}     # the truth file of each scored form


def event_rows(diffs: pd.DataFrame, k: int, min_size: int = MIN_SIZE) -> list[dict]:
    """The INS / DEL rows of one relative's completed difference table that are events (kind, size)."""
    d = diffs[(diffs["type"].isin(("INS", "DEL"))) & (diffs["kind"].isin(KINDS)) & (diffs["size"] >= min_size)]
    return [dict(contig=str(r.contig), start=int(r.start), end=int(r.end), type=str(r.type), size=int(r["size"]), kind=str(r.kind), rel=f"rel{k}")
            for _, r in d.iterrows()]


def same_event(a: dict, b: dict, pos_tol: int = SAME_POS, size_tol: float = SAME_SIZE) -> bool:
    return (a["contig"] == b["contig"] and a["type"] == b["type"] and abs(a["start"] - b["start"]) <= pos_tol
            and min(a["size"], b["size"]) >= (1 - size_tol) * max(a["size"], b["size"]))


def collapse(rows: list[dict], pos_tol: int = SAME_POS, size_tol: float = SAME_SIZE) -> list[dict]:
    """Rows in input order (asm5 before asm10, relative 1 before relative 2): a row that is the same event as one
    already kept joins it (its relative added, its kind appended when new); the kept row's coordinates stand."""
    kept: list[dict] = []
    for r in rows:
        for e in kept:
            if same_event(e, r, pos_tol, size_tol):
                e["rels"].add(r["rel"])
                if r["kind"] not in e["kinds"]:
                    e["kinds"].append(r["kind"])
                break
        else:
            kept.append(dict(r, rels={r["rel"]}, kinds=[r["kind"]]))
    return kept


def read_share(mixd: str) -> dict[str, float]:
    """{'rel<k>': its share of the mixture's reads} from sources.tsv (one row per read)."""
    p = os.path.join(mixd, "sources.tsv")
    if not os.path.exists(p):
        return {}
    src = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, usecols=["read", "role"])
    n = len(src)
    pre = src.loc[src.role == "rel", "read"].map(bsc.role_of)
    return {k: v / n for k, v in pre.value_counts().items()}


def relative_tables(mixd: str, outroot: str, threads: int = 4) -> dict[int, pd.DataFrame]:
    """{k: rel_diff2_<k> table} of the mixture (summarize_strain.relative_diffs; the assembly for an uncached table
    through README rel<k>_isolate and the species manifest, as summarize_strain.mixture_diffs does)."""
    import summarize_strain as ss
    import glob
    paths = sorted(glob.glob(os.path.join(mixd, "rel_diff_[0-9]*.tsv")))
    if not paths:
        return {}
    rd = pd.read_csv(os.path.join(mixd, "README.tsv"), sep="\t", dtype=str).set_index("key")["value"]
    man = bsc.load_manifest(rd["species"], outroot)
    out = {}
    for p in paths:
        k = int(os.path.basename(p)[len("rel_diff_"):-len(".tsv")])
        asm = man.loc[man.isolate == rd[f"rel{k}_isolate"], "assembly"].iloc[0]
        out[k] = ss.relative_diffs(mixd, k, asm, threads)
    return out


def truth_from_tables(tables: dict[int, pd.DataFrame], rel_src: dict, share: dict, min_size: int = MIN_SIZE) -> pd.DataFrame:
    """The collapsed events of every relative as an evaluate.py truth table (host_win coordinates)."""
    rows = []
    for k in sorted(tables):
        rows += event_rows(tables[k], k, min_size)
    rows.sort(key=lambda r: (r["contig"], r["start"], r["kind"] != "indel_asm5", r["rel"]))
    out = []
    for i, e in enumerate(collapse(rows), 1):
        rels = sorted(e["rels"], key=lambda s: int(s[3:]))
        bins = sorted({rel_src[r][0] for r in rels if r in rel_src})
        anis = [rel_src[r][1] for r in rels if r in rel_src]
        out.append(dict(contig=e["contig"], start=e["start"], end=e["end"], type=e["type"], size=e["size"], seq="",
                        af=round(sum(share.get(r, 0.0) for r in rels), 4), event_id=f"iso_{i}", relatives=";".join(rels),
                        rel_bins=";".join(bins), rel_ani_min=min(anis) if anis else float("nan"), n_rel=len(rels), kind=";".join(e["kinds"])))
    return pd.DataFrame(out, columns=TRUTH_COLS)


def build_isolate_truth(mixd: str, outroot: str, threads: int = 4, min_size: int = MIN_SIZE) -> pd.DataFrame:
    """isolate_truth.tsv of a mixture (cached), plus isolate_truth_lift.tsv / isolate_truth_f3.tsv when lift.paf exists."""
    import summarize_strain as ss
    path = os.path.join(mixd, "isolate_truth.tsv")
    if os.path.exists(path):
        t = pd.read_csv(path, sep="\t", keep_default_na=False)
    else:
        t = truth_from_tables(relative_tables(mixd, outroot, threads), ss.relative_sources(mixd), read_share(mixd), min_size)
        t.to_csv(path + ".tmp", sep="\t", index=False)
        os.replace(path + ".tmp", path)
    lp = os.path.join(mixd, "lift.paf")
    f3 = os.path.join(mixd, "isolate_truth_f3.tsv")
    if os.path.exists(lp) and not os.path.exists(f3):
        tl = bsc.lift_truth(t, bsc.read_paf(lp))
        tl.to_csv(os.path.join(mixd, "isolate_truth_lift.tsv"), sep="\t", index=False)
        bsc.truth_in_lift_coords(tl).to_csv(f3 + ".tmp", sep="\t", index=False)
        os.replace(f3 + ".tmp", f3)
    return t


def size_bin(n: int) -> str:
    return evaluate_mod.size_bin(n)


def pooled_table(T: pd.DataFrame, run: str = "lowid") -> pd.DataFrame:
    """strain_isolate_truth.tsv rows (one per event x caller x run) -> species x rel_bins x form x size_bin x caller:
    n_truth, TP, imprecise, partial, mistyped, FN, recall (TP / n), recall_seen ((TP + imprecise + partial) / n); a
    mistyped record (evaluate: a call at the place with another type) is not "seen". Unliftable / absent rows (caller
    `all`) are counted as n_unliftable of the stratum and are in no denominator."""
    t = T[(T.run == run) & (T.caller != "all")]
    keys = ["species", "rel_bins", "form", "size_bin", "caller"]
    out = []
    for key, g in t.groupby(keys):
        n = len(g)
        tp, imp, pa = int((g.status == "TP").sum()), int((g.status == "imprecise").sum()), int((g.status == "partial").sum())
        mis = int((g.status == "mistyped").sum())
        out.append(dict(zip(keys, key), n_truth=n, TP=tp, imprecise=imp, partial=pa, mistyped=mis, FN=n - tp - imp - pa - mis,
                        recall=round(tp / n, 4) if n else float("nan"), recall_seen=round((tp + imp + pa) / n, 4) if n else float("nan")))
    df = pd.DataFrame(out)
    unl = T[(T.caller == "all") & (T.run == run)].groupby(["species", "rel_bins", "form", "size_bin"]).size().rename("n_unliftable").reset_index()
    if len(df) and len(unl):
        df = df.merge(unl, on=["species", "rel_bins", "form", "size_bin"], how="left")
        df["n_unliftable"] = df["n_unliftable"].fillna(0).astype(int)
    elif len(df):
        df["n_unliftable"] = 0
    if len(df):
        df["_s"] = df.size_bin.map(lambda s: next((i for i, (lo, hi, lab) in enumerate(evaluate_mod.SIZE_BINS) if lab == s), 99))
        df = df.sort_values(["species", "form", "rel_bins", "_s", "caller"]).drop(columns="_s").reset_index(drop=True)
    return df


def main():
    mixd, outroot = sys.argv[1], sys.argv[2]
    t = build_isolate_truth(mixd, outroot)
    pd.set_option("display.width", 250)
    print(t.to_string(index=False))


if __name__ == "__main__":
    main()
