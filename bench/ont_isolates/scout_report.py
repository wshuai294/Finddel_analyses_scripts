#!/usr/bin/env python
"""Build the scouting report (markdown) from candidates.tsv / studies.tsv / probe.tsv of scout_ena.py.
Usage: scout_report.py [--out DIR] [--report FILE] [--minq 16]   (--minq is only the PROPOSED shortlist bar)"""
import argparse, re
import numpy as np, pandas as pd

OUTBREAK = re.compile(r"outbreak|cluster|transmission|nosocomial|hospital|ward|patient|nicu|icu|persist|carriage|within.host|clonal|longitudinal|evolution", re.I)
DIVERSE = re.compile(r"divers|collection|surveillance|population|epidemiolog|reference|isolates? from|environment|food|farm|wastewater|livestock|global|panel|genomic", re.I)

def md(df):
    df = df.copy()
    return "| " + " | ".join(df.columns) + " |\n|" + "---|" * len(df.columns) + "\n" + "\n".join(
        "| " + " | ".join("" if (isinstance(v, float) and np.isnan(v)) else (f"{v:.1f}" if isinstance(v, float) else str(v)) for v in r) + " |" for r in df.values)

p = argparse.ArgumentParser()
p.add_argument("--out", default="/groups/banfield/projects/multienv/findel/ont_isolates/scout")
p.add_argument("--report", default="/home/shuaiw/Finddel/ladder/reports/ont_isolate_scout_2026-12-10.md")
p.add_argument("--minq", type=float, default=16.0)
a = p.parse_args()
c = pd.read_csv(f"{a.out}/candidates.tsv", sep="\t", dtype=str, keep_default_na=False)
for k in ("base_count", "read_count", "depth_est", "mean_read_len", "fastq_bytes"):
    c[k] = pd.to_numeric(c[k], errors="coerce")
s = pd.read_csv(f"{a.out}/studies.tsv", sep="\t", keep_default_na=True)
pr = pd.read_csv(f"{a.out}/probe.tsv", sep="\t", keep_default_na=False)
pr["median_read_q"] = pd.to_numeric(pr["median_read_q"], errors="coerce")
s["class"] = np.where(s["study_title"].fillna("").str.contains(OUTBREAK), "outbreak-like title", np.where(s["study_title"].fillna("").str.contains(DIVERSE), "collection-like title", "unclear"))
L = ["# ONT isolate scout, 2026-12-10", "",
     "Source: ENA portal read_run, platform OXFORD_NANOPORE, WGS / GENOMIC, first_public >= 2023-06-01, base_count >= 60 x genome size, one fastq file, no amplicon selection, mean read length >= 2 kb.",
     "Code: /home/shuaiw/Finddel/.claude/worktrees/dev_ont/bench/ont_isolates/scout_ena.py and scout_report.py. Tables: " + a.out + "/{candidates,studies,probe}.tsv.", "",
     "## Runs kept per species", ""]
t = c.groupby("species").agg(runs=("run_accession", "count"), samples=("sample_accession", "nunique"), studies=("study_accession", "nunique"),
                             median_depth=("depth_est", "median"), total_fastq_GB=("fastq_bytes", lambda x: x.sum() / 1e9)).reset_index()
L += [md(t), ""]
L += ["## Probe: per-study median read Q", "",
      f"{pr['study'].nunique()} studies probed ({len(pr)} runs; {int(pr['median_read_q'].isna().sum())} runs without a Q: errors or stripped qualities). Reads of >= 1 kb in the first 3 MB of the fastq.", ""]
sq = pr.groupby(["species", "study"])["median_read_q"].median().dropna()
hist = np.histogram(sq.values, bins=np.arange(0, 36, 2))
L += ["Histogram of per-study median Q (bin lower edge: n studies):", "", "```"] + [f"{int(lo):2d}-{int(lo)+2:2d}: {'#' * n} {n}" for lo, n in zip(hist[1][:-1], hist[0])] + ["```", ""]
v = np.sort(sq.values); gaps = sorted(zip(np.diff(v), v[:-1], v[1:]), reverse=True)[:4]
L += ["Largest gaps between consecutive study medians: " + "; ".join(f"{lo:.1f} -> {hi:.1f} (gap {g:.1f})" for g, lo, hi in gaps) + ".", ""]
mods = pr[pr["model_string"] != ""].groupby("model_string").agg(n=("run", "count"), studies=("study", "nunique")).reset_index().sort_values("n", ascending=False).head(15)
L += ["Model strings found in the headers (regex r10|r9|sup|hac|fast|dorado|guppy):", "", md(mods) if len(mods) else "none found", "",
      "Header styles seen (first header of one run per distinct pattern):", ""]
pr["pat"] = pr["header"].str.replace(r"[0-9a-f]{8}[-_][0-9a-f]{4}[-_][0-9a-f]{4}[-_][0-9a-f]{4}[-_][0-9a-f]{12}", "<uuid>", regex=True).str.replace(r"[SDE]RR\d+", "<run>", regex=True).str.replace(r"=[^ ]+", "=*", regex=True)
L += ["```"] + [f"{n:4d}  {k[:150]}" for k, n in pr["pat"].value_counts().head(8).items()] + ["```", ""]
L += ["Per-study list, ascending median Q (R9-like / fast calls at the top, sup-like at the bottom; no bar applied):", ""]
q = s.dropna(subset=["probe_median_q"]).sort_values("probe_median_q")
q2 = q[["species", "study_accession", "n_runs", "probe_median_q", "probe_models", "median_depth", "class", "study_title"]].copy()
q2["study_title"] = q2["study_title"].str.slice(0, 70)
L += [md(q2), ""]
L += ["## Top studies per species (by kept runs)", ""]
cols = ["study_accession", "study_title", "n_runs", "n_samples", "center", "first_public_min", "first_public_max", "instruments", "median_depth", "probe_median_q", "probe_models", "class"]
for extra in ("samples_with_illumina", "samples_with_pacbio"):
    if extra in s.columns: cols.append(extra)
for sp, g in s.groupby("species"):
    g = g.sort_values("n_runs", ascending=False).head(10)[cols].copy()
    g["study_title"] = g["study_title"].str.slice(0, 60); g["instruments"] = g["instruments"].str.slice(0, 40); g["center"] = g["center"].str.slice(0, 30)
    L += [f"### {sp}", "", md(g), ""]
# shortlist
L += ["## Proposed shortlist (PROPOSAL, not a decision)", "",
      f"Rule used for this proposal only: studies probed with median Q >= {a.minq:g}, title not outbreak-like, >= 3 samples; per study at most 12 runs (distinct samples, depth 60-200x preferred, smallest files); studies taken by decreasing sample count until about 50 isolates per species (eco, kpn, sen, sau).", ""]
rows, picked = [], []
for sp in ("eco", "kpn", "sen", "sau"):
    g = s[(s.species == sp) & (s.probe_median_q >= a.minq) & (s["class"] != "outbreak-like title") & (s.n_samples >= 3)].sort_values("n_samples", ascending=False)
    tot = 0
    for _, r in g.iterrows():
        if tot >= 50: break
        cc = c[(c.species == sp) & (c.study_accession == r.study_accession)].copy()
        cc["ok"] = (cc.depth_est >= 60) & (cc.depth_est <= 200)
        cc = cc.sort_values(["ok", "fastq_bytes"], ascending=[False, True]).drop_duplicates("sample_accession").head(min(12, 50 - tot))
        picked.append(cc); tot += len(cc)
        rows.append(dict(species=sp, study=r.study_accession, runs=len(cc), probe_Q=r.probe_median_q, GB=cc.fastq_bytes.sum() / 1e9, title=str(r.study_title)[:60]))
    if tot < 50: L.append(f"Note: {sp} reaches only {tot} isolates under this rule.\n")
sl = pd.DataFrame(rows)
L += [md(sl), "", f"Total {int(sl.runs.sum())} runs, estimated download {sl.GB.sum():.0f} GB (sum of fastq_bytes).", ""]
if picked:
    pd.concat(picked).to_csv(f"{a.out}/shortlist_proposal.tsv", sep="\t", index=False)
    L.append(f"Run list: {a.out}/shortlist_proposal.tsv", )
L += ["", "## candidates.tsv columns", "",
      "species (code eco/kpn/sen/sau/pae/efm/lmo); depth_est = base_count / genome size (Mb: eco 5.0, kpn 5.5, sen 4.8, sau 2.8, pae 6.5, efm 2.9, lmo 2.9); mean_read_len = base_count / read_count; all other columns are ENA read_run fields of the same name: run_accession, sample_accession, study_accession, secondary_study_accession, experiment_accession, tax_id, scientific_name, instrument_model, library_selection, library_layout, library_name, base_count, read_count, first_public, fastq_ftp, fastq_bytes, fastq_md5, study_title, sample_alias, sample_title, strain, isolate, center_name, country, collection_date, host.", "",
      "studies.tsv: one row per species x study (n_runs, n_samples, study_title, center, first_public_min/max, instruments with counts, median_base_count, median_depth, median_mean_read_len, countries, fastq_bytes_total) plus probe_n, probe_median_q, probe_models, probe_header and, when run, samples_with_illumina / samples_with_pacbio.", ""]
open(a.report, "w").write("\n".join(L)); print("\n".join(L[:30])); print("wrote", a.report)
