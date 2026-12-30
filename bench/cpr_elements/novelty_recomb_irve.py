"""CPR element novelty, Q2: tycheposon test of every recombinase of the catalogue's elements >= 5 kb.

Input (run_cpr_novelty_genes_slurm.sh): novelty/work/prot.faa (pyrodigal -p meta on the 180 element representatives),
pfam36.domtbl (hmmsearch --cut_ga, full Pfam 36), irve.tbl (hmmsearch of the 128 irve-v6 profiles of Hackl et al. 2023, no cut).

Recombinase classes (Pfam 36 GA hits on the protein):
  LSR           Resolvase (PF00239) + Recombinase (PF07508), protein >= 350 aa (Zn_ribbon_recom PF13408 optional, recorded)
  serine_small  Resolvase without Recombinase (small serine recombinase / resolvase / invertase)
  Recombinase_only  Recombinase (PF07508) without Resolvase
  tyrosine      Phage_integrase (PF00589)
Tycheposon decision rule = the one of results/run2/ocean_1/tycheposon_2026-09-26/classify.py (the authors' irve_hitfilter.R):
  best profile per protein by full-sequence score; kept when score >= 0.5 x the profile's gathering score (GA);
  tycheposon-clade recombinase when that best profile is YR_IRVE-A / -M / -P / -R / -S / -T1 / -tm or LSR_IRVE.
Also reported: the best tycheposon-clade profile score and the best non-tycheposon profile score of each recombinase,
whatever the filter, so that a near miss is visible.
usage: python novelty_recomb_irve.py <novelty dir>      (env finddel; pandas)
"""
import re
import sys
from collections import defaultdict

import pandas as pd

ND = sys.argv[1]
W = f"{ND}/work"
INFO = "/groups/banfield/projects/multienv/findel/results/run2/ocean_1/tycheposon_2026-09-26/irve_data/irve-v6-info.tsv"
TYCHE = {"YR_IRVE-A", "YR_IRVE-M", "YR_IRVE-P", "YR_IRVE-R", "YR_IRVE-S", "YR_IRVE-T1", "YR_IRVE-tm", "LSR_IRVE"}
REC_PFAM = {"Resolvase", "Recombinase", "Zn_ribbon_recom", "Phage_integrase"}

# --- proteins ---------------------------------------------------------------------------------------------------
prot = {}
for line in open(f"{W}/prot.faa"):
    if line[0] == ">":
        f = line[1:].split(" # ")
        pid = f[0].split()[0]
        prot[pid] = dict(element_id=pid.rsplit("_", 1)[0], start=int(f[1]), end=int(f[2]), strand=int(f[3]), aa_len=0)
    else:
        prot[pid]["aa_len"] += len(line.strip().rstrip("*"))

# --- Pfam (domtblout: target name, ..., query name, query acc, ..., i-Evalue, score) ----------------------------------
dom = defaultdict(set)
for line in open(f"{W}/pfam36.domtbl"):
    if line[0] == "#":
        continue
    f = line.split()
    dom[f[0]].add(f[3])
rows = []
for pid, d in prot.items():
    s = dom.get(pid, set())
    if not (s & REC_PFAM):
        continue
    if "Phage_integrase" in s:
        cls = "tyrosine"
    elif "Resolvase" in s and "Recombinase" in s and d["aa_len"] >= 350:
        cls = "LSR"
    elif "Resolvase" in s and "Recombinase" in s:
        cls = "serine_Res+Rec_lt350"
    elif "Resolvase" in s:
        cls = "serine_small"
    elif "Recombinase" in s:
        cls = "Recombinase_only"
    else:
        cls = "Zn_ribbon_only"
    rows.append(dict(protein=pid, **d, recomb_class=cls, pfam=";".join(sorted(s))))
R = pd.DataFrame(rows)

# --- IRVE HMM hits ------------------------------------------------------------------------------------------------------
info = pd.read_csv(INFO, sep="\t")[["profile_id", "function", "profile_ga_score"]]
hits = defaultdict(list)
for line in open(f"{W}/irve.tbl"):
    if line[0] == "#":
        continue
    f = line.split()
    hits[f[0]].append((f[2], float(f[4]), float(f[5])))   # profile, evalue, score
ga = dict(zip(info.profile_id, info.profile_ga_score))
fn = dict(zip(info.profile_id, info.function))


def best(hs, pred):
    c = [h for h in hs if pred(h[0])]
    return max(c, key=lambda h: h[2]) if c else None


out = []
for _, r in R.iterrows():
    hs = hits.get(r.protein, [])
    b = best(hs, lambda p: True)
    bt = best(hs, lambda p: p in TYCHE)
    bn = best(hs, lambda p: p not in TYCHE)
    d = r.to_dict()
    d["best_profile"] = b[0] if b else ""
    d["best_function"] = fn.get(b[0], "") if b else ""
    d["best_score"] = b[2] if b else ""
    d["best_ga_frac"] = round(b[2] / ga[b[0]], 3) if b else ""
    d["best_evalue"] = b[1] if b else ""
    d["passes_filter"] = bool(b and b[2] >= 0.5 * ga[b[0]])
    d["tycheposon_clade"] = bool(d["passes_filter"] and b[0] in TYCHE)
    d["best_tyche_profile"] = bt[0] if bt else ""
    d["best_tyche_score"] = bt[2] if bt else ""
    d["best_tyche_ga_frac"] = round(bt[2] / ga[bt[0]], 3) if bt else ""
    d["best_nontyche_profile"] = bn[0] if bn else ""
    d["best_nontyche_score"] = bn[2] if bn else ""
    d["best_nontyche_ga_frac"] = round(bn[2] / ga[bn[0]], 3) if bn else ""
    out.append(d)
O = pd.DataFrame(out)
E = pd.read_csv("/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09/elements.tsv", sep="\t",
                usecols=["element_id", "length", "rep_type", "n_genomes", "host_genera", "sv_class", "batch_EG", "curated_element",
                         "integration_site"])
O = O.merge(E, on="element_id", how="left")
O["dist_to_element_end"] = O.apply(lambda r: min(r.start - 1, r.length - r.end) if pd.notna(r.length) else "", axis=1)
O.to_csv(f"{ND}/recombinase_irve_scores.tsv", sep="\t", index=False)

# --- summary ----------------------------------------------------------------------------------------------------------
print("recombinase proteins:", len(O), "in", O.element_id.nunique(), "of 180 elements")
print(O.recomb_class.value_counts().to_string())
print("\npass the irve filter (score >= 0.5 GA):", int(O.passes_filter.sum()), " tycheposon clade:", int(O.tycheposon_clade.sum()))
print(O[O.passes_filter].groupby(["recomb_class", "best_profile"]).size().to_string())
print("\nbest tycheposon-clade profile, all recombinases: max ga_frac by class")
t = O[O.best_tyche_ga_frac != ""].copy()
t["best_tyche_ga_frac"] = t.best_tyche_ga_frac.astype(float)
print(t.groupby("recomb_class").best_tyche_ga_frac.describe().to_string())
print("\nLSR_IRVE:", t[t.best_tyche_profile == "LSR_IRVE"].best_tyche_ga_frac.describe().to_string() if len(t) else "")
print(O[O.tycheposon_clade][["protein", "element_id", "recomb_class", "best_profile", "best_score", "best_ga_frac"]].to_string())
