#!/usr/bin/env python
"""Source data of the resource figure from the rows bench/resource_time.sh wrote (controlled run, shuai 2026-12-19).

Reads <res>/rows_pairs, rows_pool, rows_map, rows_run (one TSV per SLURM job, one row per timed command), the
isolate-pair manifest, <res>/select/manifest.tsv and samples.tsv, and writes into <out>/source_data:

  fig_resources_source_data_pairs_stages.csv   one row per case and timed command (6 Finddel stages, 4 competitor arms)
  fig_resources_source_data_ab.csv             panels a, b: one row per case and group (mapping, Finddel, Sniffles2,
                                               Sniffles2 mosaic, cuteSV, SVIM)
  fig_resources_source_data_real_steps.csv     one row per step on the real metagenomes (pool index of a sample,
                                               mapping of a genome, Finddel run of a genome); `used` = no for the
                                               steps of a sample left out of the statistics (EXCLUDED_SAMPLES)
  fig_resources_source_data_cd.csv             panels c, d: one row per sample = the pool index of the sample plus the
                                               mapping and the Finddel run of its timed genomes (CPU time summed,
                                               memory = the largest of the steps)

Rules, the same for every row:
  wall_s      GNU time's elapsed time of the command;
  cpu_s       user + system CPU time of the command and every descendant it waited for;
  peak_gb     the peak memory of the whole process tree: max(tree_peak_bytes, max_rss_kb * 1024) / 1e9, the job
              cgroup's anon + shmem + pagetables above the value before the command, and never below the largest
              single process (a peak shorter than the sampling interval can be missed);
  a command that ran more than once (a resubmitted task) counts with its LAST row of exit status 0.
Finddel on a pair case = signals + big-events + extend + refine + vcf (wall and CPU summed, memory = the largest of
the five; big-events builds the pool index of the case's reads); `map` is the mapping every tool needs (finddel map
writes the BAM the competitors read too).

Usage: python bench/resources_collect.py --res <res> --pair-manifest <tree>/manifest.tsv --out <figure folder>
"""
import argparse
import glob
import os
import re

import numpy as np
import pandas as pd

FINDDEL_STAGES = ["signals", "big-events", "extend", "refine", "vcf"]
GROUP = {"map": "mapping", "sniffles2": "Sniffles2", "sniffles2_besteffort": "Sniffles2 mosaic", "cutesv": "cuteSV",
         "svim": "SVIM", **{s: "Finddel" for s in FINDDEL_STAGES}}
NUMERIC = ["start_epoch", "end_epoch", "exit", "wall_s", "user_s", "sys_s", "max_rss_kb", "tree_peak_bytes", "peak_anon",
           "peak_shmem", "peak_pagetables", "base_bytes", "n_samples", "cpus", "job", "array_job", "array_task"]
GROUP_ORDER = ["mapping", "Finddel", "Sniffles2", "Sniffles2 mosaic", "cuteSV", "SVIM"]


def read_rows(folder):
    files = sorted(glob.glob(f"{folder}/*.tsv"))
    assert files, f"no rows under {folder}"
    d = pd.concat([pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False).assign(row_file=os.path.basename(f))
                   for f in files], ignore_index=True)
    for c in NUMERIC:                                    # "NA" (no job cgroup, no array) becomes NaN
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d.rename(columns={"host": "host_node"})          # the node; `host` is an isolate in the pair manifest
    d["cpu_s"] = d["user_s"] + d["sys_s"]
    tree = d["tree_peak_bytes"].fillna(0)
    d["max_rss_gb"] = d["max_rss_kb"] * 1024 / 1e9
    d["tree_gb"] = d["tree_peak_bytes"] / 1e9
    d["peak_gb"] = pd.concat([tree, d["max_rss_kb"] * 1024], axis=1).max(axis=1) / 1e9
    return d


# Samples measured but left out of the statistics and of panels c, d (their rows stay in the steps table, used = no).
EXCLUDED_SAMPLES = {
    "cheese_2": "shuai 2026-12-20; the smallest sample with the largest CPU time (86.8 h), its mappings cost 0.9 to "
                "11.4 CPU h per genome, cause not established",
}


def tidy(d):
    """Integers as integers, seconds to 0.01, GB and hours to 0.0001 (the tables are read by people too)."""
    d = d.copy()
    for c in ("job", "array_task", "cpus", "genome_length", "pool_reads", "n_commands", "seed", "depth", "n_genomes"):
        if c in d:
            d[c] = d[c].astype("Int64")
    for c in d.columns:
        if c in ("wall_s", "cpu_s"):
            d[c] = d[c].round(2)
        elif c in ("max_rss_gb", "tree_gb", "pool_gb", "index_gb") or c.startswith(("peak_gb", "cpu_h", "wall_h")):
            d[c] = d[c].round(4)
    return d


def last_good(d, keys):
    """The last exit-0 row of every (keys); the failed and the superseded rows are reported."""
    d = d.sort_values("start_epoch")
    bad = d[d["exit"] != 0]
    if len(bad):
        print(f"  {len(bad)} row(s) with a non-zero exit status (not used):")
        print(bad[keys + ["exit", "job", "host_node"]].to_string(index=False))
    good = d[d["exit"] == 0]
    n = len(good)
    good = good.drop_duplicates(keys, keep="last")
    if len(good) < n:
        print(f"  {n - len(good)} earlier row(s) of a command that ran again (not used)")
    return good


def pairs(res, manifest, out):
    man = pd.read_csv(manifest, sep="\t")
    d = read_rows(f"{res}/rows_pairs")
    d["case_dir"] = d["time_file"].map(os.path.dirname)
    d = last_good(d, ["case_dir", "label"])
    d = d.merge(man[["species", "host", "rel", "ani", "af", "depth", "seed", "case_dir"]], on="case_dir", how="left")
    assert d["species"].notna().all(), "a row of a case that is not in the manifest"
    d["case"] = d["host"] + "__" + d["rel"] + "/af" + d["af"].astype(str) + "_s" + d["seed"].astype(str)
    d["group"] = d["label"].map(GROUP)
    assert d["group"].notna().all(), sorted(d.loc[d["group"].isna(), "label"].unique())
    n = d.groupby("case")["label"].nunique()
    short = n[n < 10]
    if len(short):
        print(f"  {len(short)} case(s) without all 10 commands: {short.to_dict()}")
    cols = ["case", "species", "host", "rel", "ani", "af", "depth", "seed", "label", "group", "wall_s", "cpu_s", "peak_gb",
            "max_rss_gb", "tree_gb", "cpus", "host_node", "job", "array_task"]
    tidy(d.sort_values(["case", "start_epoch"])).to_csv(f"{out}/fig_resources_source_data_pairs_stages.csv", index=False,
                                                    columns=cols)
    g = (d.groupby(["case", "species", "af", "seed", "group"], as_index=False)
          .agg(wall_s=("wall_s", "sum"), cpu_s=("cpu_s", "sum"), peak_gb=("peak_gb", "max"), n_commands=("label", "size"),
               cpus=("cpus", "first")))
    full = g[(g["group"] != "Finddel") | (g["n_commands"] == len(FINDDEL_STAGES))]
    full = full.assign(order=full["group"].map(GROUP_ORDER.index)).sort_values(["order", "case"]).drop(columns="order")
    tidy(full).to_csv(f"{out}/fig_resources_source_data_ab.csv", index=False)
    print(f"pairs: {d['case'].nunique()} cases, {len(d)} commands -> {len(full)} points (panels a, b)")
    s = full.groupby("group").agg(n=("wall_s", "size"), wall_median=("wall_s", "median"), wall_max=("wall_s", "max"),
                                  cpu_median=("cpu_s", "median"), peak_median=("peak_gb", "median"),
                                  peak_max=("peak_gb", "max")).reindex(GROUP_ORDER)
    print(s.round(2).to_string())
    return full


def real(res, out):
    man = pd.read_csv(f"{res}/select/manifest.tsv", sep="\t")
    sam = pd.read_csv(f"{res}/select/samples.tsv", sep="\t").set_index("sample")
    rows = []
    p = read_rows(f"{res}/rows_pool")
    p = p[p["label"] == "pool"].copy()
    p["sample"] = p["command"].str.extract(r"/pools/([^/]+)/pool")[0]
    assert p["sample"].notna().all()
    p = last_good(p, ["sample"]).assign(step="pool index", genome_id="")
    rows.append(p)
    for label, step, folder in (("map", "mapping", "rows_map"), ("run", "Finddel run", "rows_run")):
        d = read_rows(f"{res}/{folder}")
        d = d[d["label"] == label].copy()
        d["genome_id"] = man["genome_id"].reindex(d["array_task"].astype(int) - 1).values
        named = d["command"].str.extract(r"/([^/ ]+)\.fa ")[0]          # --ref <dir>/<genome_id>.fa: the task's own genome
        assert (named == d["genome_id"]).all(), "array task and command name different genomes"
        d = last_good(d, ["genome_id"]).assign(step=step)
        d["sample"] = d["genome_id"].map(man.set_index("genome_id")["sample"])
        rows.append(d)
    d = pd.concat(rows, ignore_index=True)
    d["pool_reads"] = d["sample"].map(sam["pool_reads"])
    d["pool_gb"] = d["sample"].map(sam["pool_bases"]) / 1e9
    d["index_gb"] = d["sample"].map(sam["index_bytes"]) / 1e9
    d["habitat"] = d["sample"].map(sam["habitat"])
    gm = man.set_index("genome_id")
    d["genome_length"] = d["genome_id"].map(gm["length"])
    d["depth_est"] = d["genome_id"].map(gm["depth_est"])
    cols = ["step", "sample", "habitat", "genome_id", "genome_length", "depth_est", "pool_reads", "pool_gb", "index_gb",
            "wall_s", "cpu_s", "peak_gb", "max_rss_gb", "tree_gb", "cpus", "host_node", "job", "array_task"]
    d = d.sort_values(["step", "pool_gb", "genome_id"])
    d["used"] = np.where(d["sample"].isin(EXCLUDED_SAMPLES), "no", "yes")
    tidy(d).to_csv(f"{out}/fig_resources_source_data_real_steps.csv", index=False, columns=cols + ["used"])
    print(f"real metagenomes: {len(d)} timed steps")
    for name, why in EXCLUDED_SAMPLES.items():
        x = d[d["sample"] == name]
        print(f"  left out of the statistics: {name} ({len(x)} steps, {x['cpu_s'].sum() / 3600:.1f} CPU h): {why}")
    d = d[d["used"] == "yes"].drop(columns="used")
    print(f"  used: {len(d)} steps of {d['sample'].nunique()} samples")
    s = d.groupby("step").agg(n=("wall_s", "size"), wall_median=("wall_s", "median"), wall_min=("wall_s", "min"),
                              wall_max=("wall_s", "max"), cpu_h_median=("cpu_s", lambda x: x.median() / 3600),
                              peak_median=("peak_gb", "median"), peak_max=("peak_gb", "max"))
    print(s.round(2).to_string())
    samples(d, out)
    return d


def samples(d, out):
    """Panels c, d: one row per sample. The work on a sample = its pool index (once) + the mapping and the Finddel run
    of each timed genome; CPU and wall time are summed over these steps, the peak memory is the largest of them."""
    short = {"pool index": "pool", "mapping": "map", "Finddel run": "run"}
    n = d[d["step"] == "Finddel run"].groupby("sample").size()
    assert (d[d["step"] == "mapping"].groupby("sample").size() == n).all()
    assert (d[d["step"] == "pool index"].groupby("sample").size() == 1).all()
    t = d.groupby("sample").agg(habitat=("habitat", "first"), pool_reads=("pool_reads", "first"),
                                pool_gb=("pool_gb", "first"), index_gb=("index_gb", "first"), cpus=("cpus", "first"))
    assert (d.groupby("sample")["cpus"].nunique() == 1).all()
    t["n_genomes"] = n
    for step, k in short.items():
        g = d[d["step"] == step].groupby("sample")
        t[f"cpu_h_{k}"] = g["cpu_s"].sum() / 3600
        t[f"wall_h_{k}"] = g["wall_s"].sum() / 3600
        t[f"peak_gb_{k}"] = g["peak_gb"].max()
    t["cpu_h"] = t[[f"cpu_h_{k}" for k in short.values()]].sum(axis=1)
    t["wall_h"] = t[[f"wall_h_{k}" for k in short.values()]].sum(axis=1)
    peaks = t[[f"peak_gb_{k}" for k in short.values()]]
    t["peak_gb"] = peaks.max(axis=1)
    t["peak_step"] = peaks.idxmax(axis=1).str.replace("peak_gb_", "").map({v: k for k, v in short.items()})
    t = t.sort_values("pool_gb").reset_index()
    cols = (["sample", "habitat", "pool_reads", "pool_gb", "index_gb", "n_genomes", "cpus", "cpu_h", "peak_gb", "peak_step",
             "wall_h"] + [f"{m}_{k}" for m in ("cpu_h", "peak_gb", "wall_h") for k in short.values()])
    tidy(t).to_csv(f"{out}/fig_resources_source_data_cd.csv", index=False, columns=cols)
    print(f"real metagenomes: {len(t)} samples -> {len(t)} points (panels c, d)")
    print(t[["sample", "pool_gb", "n_genomes", "cpu_h", "cpu_h_pool", "cpu_h_map", "cpu_h_run", "peak_gb", "peak_step"]]
          .round(2).to_string(index=False))
    return t


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--res", required=True)
    ap.add_argument("--pair-manifest", required=True)
    ap.add_argument("--out", required=True, help="the figure folder (source_data/ is written inside)")
    ap.add_argument("--only", choices=["pairs", "real"])
    a = ap.parse_args()
    out = f"{a.out}/source_data"
    os.makedirs(out, exist_ok=True)
    if a.only != "real":
        pairs(a.res, a.pair_manifest, out)
    if a.only != "pairs":
        real(a.res, out)


if __name__ == "__main__":
    main()
