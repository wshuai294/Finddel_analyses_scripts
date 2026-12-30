"""CPR element novelty, Q1: what does each standard mobile-element tool recognise among the catalogue's elements >= 5 kb?

One row per element (180). Sources, "copied" = read from an existing table, "recomputed" = run here on the representative sequence:
  copied     catalogue.tsv / elements.tsv (sv_class etc. of the 2026-11-05 annotation), per-record sv_annotation.tsv of the batch run /
             curated xs / ms1 (geNomad scores of the original run, ConjScan counts, IS families), satellites/2026-11-09/calls.tsv
             (SatelliteFinder 0.9.1 + the module rule), IE_protein_clusters elsewhere_elements.tsv (the 54 batch elements)
  recomputed geNomad 1.11.0 end-to-end (db v1.9) on elements_ge5kb.fna: aggregated scores, virus / plasmid summary (default filters),
             ConjScan genes from the marker annotation; bakta v6.0 (ISFinder 2019-09-25 IS cross-references); Pfam 36 transposase
             domains; IMG/VR v5 and IMG/PR proteins (diamond) and IMG/PR plasmids (minimap2 asm20)
usage: python novelty_tool_recognition.py <novelty dir>
"""
import csv
import glob
import os
import re
import sys
from collections import Counter, defaultdict

import pandas as pd

ND = sys.argv[1]
F = "/groups/banfield/projects/multienv/findel"
CAT = f"{F}/cpr_elements/2026-11-09"
RUN = f"{F}/batch/runs/2026-11-05_a2a5675"
CUR = f"{F}/curated_cpr/summary/2026-11-06_50c1fe7"
MS1 = f"{F}/curated_cpr/summary/2026-11-07_ms1"
SAT = f"{F}/satellites/2026-11-09"
W = f"{ND}/work"

E = pd.read_csv(f"{CAT}/elements.tsv", sep="\t", low_memory=False)
E = E[E.length >= 5000].copy()
K = pd.read_csv(f"{CAT}/catalogue.tsv", sep="\t", low_memory=False)
K = K[K.element_id.isin(set(E.element_id))].copy()

# ---------------------------------------------------------------- copied: the original geNomad / ConjScan / IS columns
ann_cache = {}


def ann_table(path):
    if path not in ann_cache:
        ann_cache[path] = {r["sv_id"]: r for r in csv.DictReader(open(path), delimiter="\t")} if os.path.exists(path) else {}
    return ann_cache[path]


def orig_annotation(r):
    if r.source == "batch":
        a = ann_table(f"{RUN}/CPR/{r.genome_id}/annot/sv_annotation.tsv").get(r.id)
    else:
        sv = f"{r.genome_id}_{str(r['sample']).replace('_MG_PACBIO', '')}_{r.id}"
        tab = ann_table(f"{CUR}/annot_all_xs/sv_annotation.tsv" if r.source == "curated_xs" else f"{MS1}/annot_all_own/sv_annotation.tsv")
        a = tab.get(sv)
    return a


K["_a"] = K.apply(orig_annotation, axis=1)
orig = {}
for el, g in K.groupby("element_id"):
    rec = g[g.is_representative == 1].iloc[0]
    recs = [x for x in g._a if x]
    ra = rec._a
    d = dict(orig_annotated_records=len(recs))
    if ra:
        d.update(orig_gn_flag=ra["gn_flag"], orig_gn_virus=ra["gn_virus_score"], orig_gn_plasmid=ra["gn_plasmid_score"],
                 orig_n_t4ss=ra["n_t4ss"], orig_n_relaxase=ra["n_relaxase"], orig_n_is=ra["n_is"], orig_is_families=ra["is_families"])
    # any annotated record of the element (the representative may be unannotated although a sibling record is)
    d["orig_any_gn_virus"] = int(any(x["gn_flag"] == "virus" for x in recs))
    d["orig_any_gn_plasmid"] = int(any(x["gn_flag"] == "plasmid" for x in recs))
    d["orig_any_t4ss"] = int(any(float(x["n_t4ss"] or 0) > 0 for x in recs))
    d["orig_any_relaxase"] = int(any(float(x["n_relaxase"] or 0) > 0 for x in recs))
    d["orig_any_is"] = int(any(float(x["n_is"] or 0) > 0 for x in recs))
    orig[el] = d

# ---------------------------------------------------------------- copied: SatelliteFinder / module rule
S = pd.read_csv(f"{SAT}/calls.tsv", sep="\t", low_memory=False)
S["sv_key"] = S.genome_id + "|" + S.sv_id
K["sv_key"] = K.genome_id + "|" + K.id
sat = {}
for el, g in K.groupby("element_id"):
    m = S[S.sv_key.isin(set(g.sv_key))]
    if curated := g.source.isin(["curated_xs", "curated_ms1"]).any():
        m = pd.concat([m, S[S.set.isin(["curated_xs", "curated_own"]) & S.genome_id.isin(set(g.genome_id)) &
                           S.pos.isin(set(g.pos))]]).drop_duplicates("element")
    sat[el] = dict(sat_n_matched=len(m),
                   sat_call=";".join(sorted(set(m.call.dropna()) - {"none"})) or ("none" if len(m) else ""),
                   sat_finder=";".join(sorted(set(m.satellitefinder.dropna()))),
                   sat_family=";".join(sorted(set(m.family.dropna()))))

# ---------------------------------------------------------------- recomputed: geNomad
G = f"{W}/genomad"
gn = {}
agg = glob.glob(f"{G}/*_aggregated_classification/*_aggregated_classification.tsv")
if agg:
    for r in csv.DictReader(open(agg[0]), delimiter="\t"):
        gn[r["seq_name"]] = dict(gn_chromosome_score=r["chromosome_score"], gn_plasmid_score=r["plasmid_score"],
                                 gn_virus_score=r["virus_score"])
    for kind in ("virus", "plasmid"):
        for p in glob.glob(f"{G}/*_summary/*_{kind}_summary.tsv"):
            for r in csv.DictReader(open(p), delimiter="\t"):
                gn.setdefault(r["seq_name"], {})["gn_summary_" + kind] = 1
                gn[r["seq_name"]][f"gn_{kind}_n_hallmarks"] = r.get("n_hallmarks", "")
                if kind == "virus":
                    gn[r["seq_name"]]["gn_virus_taxonomy"] = r.get("taxonomy", "")
                else:
                    gn[r["seq_name"]]["gn_conjugation_genes"] = r.get("conjugation_genes", "")
# ConjScan genes of the geNomad marker annotation
RELAX = re.compile(r"^MOB[A-Z][0-9]?$")
MPF = ("T_", "F_", "I_", "G_", "B_", "C_", "FA_", "FATA_")
conj = defaultdict(list)
for p in glob.glob(f"{G}/*_annotate/*_genes.tsv"):
    for r in csv.DictReader(open(p), delimiter="\t"):
        c = r.get("annotation_conjscan", "")
        if c and c != "NA":
            conj[r["gene"].rsplit("_", 1)[0]].append(c)

# ---------------------------------------------------------------- recomputed: IS from bakta ISFinder xrefs and Pfam
IS_PFAM = re.compile(r"^(DDE_Tnp\w*|Transposase_\w+|rve\w*|HTH_Tnp\w*|Y1_Tnp|OrfB\w*|Tn7\w*|TnsA\w*|TnpB|DEDD_Tnp_IS110|IS66\w*|"
                     r"Transposase|Tnp_\w+|zf-IS66|HTH_21|DUF4372|DUF1568|DDE_\w+)$")
pf = defaultdict(set)
for line in open(f"{W}/pfam36.domtbl"):
    if line[0] == "#":
        continue
    f = line.split()
    pf[f[0].rsplit("_", 1)[0]].add(f[3])
isb = defaultdict(set)     # bakta product names that name an IS family / transposase (no ISFinder cross-reference occurs in this set)
IS_PROD = re.compile(r"\bIS\d+\w*\b|[Tt]ransposase|\bTnp\w*|\bIS\d+-like", re.I)
bk = f"{ND}/bakta/elements.tsv"
if os.path.exists(bk):
    for line in open(bk):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) >= 8 and f[1] == "cds" and IS_PROD.search(f[7]) and not re.search(r"integrase|recombinase|resolvase", f[7], re.I):
            m = re.search(r"\b(IS\d+\w*)\b", f[7])
            isb[f[0]].add(m.group(1) if m else "transposase")

# ---------------------------------------------------------------- recomputed: IMG/VR, IMG/PR
EL = f"{ND}/elsewhere"
nprot = Counter(l[1:].split()[0].rsplit("_", 1)[0] for l in open(f"{W}/prot.faa") if l[0] == ">")
db = {}


def read_dm(path, tag):
    if not os.path.exists(path):
        return
    cols = "q t pident length evalue bits qcov scov".split()
    t = pd.read_csv(path, sep="\t", header=None, names=cols)
    t = t[(t.evalue <= 1e-5) & (t.qcov >= 50)]
    t["el"] = t.q.str.rsplit("_", n=1).str[0]
    t["u"] = t.t.str.split("|").str[0]
    for el, g in t.groupby("el"):
        best = g.sort_values("bits", ascending=False).drop_duplicates("q")
        cnt = g.drop_duplicates(["q", "u"]).groupby("u").q.nunique().sort_values(ascending=False)
        g50 = g[g.pident >= 50].drop_duplicates(["q", "u"]).groupby("u").q.nunique().sort_values(ascending=False)
        db.setdefault(el, {}).update({f"{tag}_n_prot_hit": best.q.nunique(), f"{tag}_best_pident": round(best.pident.max(), 1),
                                     f"{tag}_n_prot_id50": int((best.pident >= 50).sum()),
                                     f"{tag}_top_target": cnt.index[0], f"{tag}_top_target_nprot": int(cnt.iloc[0]),
                                     f"{tag}_top_target_nprot_id50": int(g50.iloc[0]) if len(g50) else 0,
                                     f"{tag}_top_target_id50": g50.index[0] if len(g50) else ""})


read_dm(f"{EL}/imgvr.m8", "imgvr")
read_dm(f"{EL}/imgpr.m8", "imgpr")
if os.path.exists(f"{EL}/elem_imgpr.paf"):
    cov = defaultdict(lambda: defaultdict(list))
    for line in open(f"{EL}/elem_imgpr.paf"):
        f = line.split("\t")
        # minimap2 target = the elements, query = the plasmids (as in IE_protein_clusters run_elsewhere_slurm.sh)
        cov[f[5]][f[0]].append((int(f[7]), int(f[8]), int(f[9]), int(f[10])))
    L = dict(zip(E.element_id, E.length))
    for el, d in cov.items():
        best = None
        for t, iv in d.items():
            iv.sort()
            u = 0
            end = -1
            for s, e, *_ in iv:
                s = max(s, end)
                if e > s:
                    u += e - s
                end = max(end, e)
            ident = sum(x[2] for x in iv) / max(1, sum(x[3] for x in iv))
            if best is None or u > best[1]:
                best = (t, u, ident)
        db.setdefault(el, {}).update(imgpr_nt_target=best[0], imgpr_nt_cov=round(best[1] / L[el], 3), imgpr_nt_ident=round(best[2], 3))

# ---------------------------------------------------------------- recombinases
RC = pd.read_csv(f"{ND}/recombinase_irve_scores.tsv", sep="\t")
rc = {}
for el, g in RC.groupby("element_id"):
    rc[el] = dict(n_LSR=int((g.recomb_class == "LSR").sum()), n_serine_other=int(g.recomb_class.isin(["serine_small", "Recombinase_only",
                  "serine_Res+Rec_lt350", "Zn_ribbon_only"]).sum()), n_tyrosine=int((g.recomb_class == "tyrosine").sum()),
                  tycheposon_clade=int(g.tycheposon_clade.sum()))

# ---------------------------------------------------------------- assemble
rows = []
for _, e in E.iterrows():
    el = e.element_id
    d = dict(element_id=el, length=e.length, rep_type=e.rep_type, n_records=e.n_records, n_genomes=e.n_genomes,
             environments=e.environments, host_genera=e.host_genera, sv_class_catalogue=e.sv_class, batch_EG=e.batch_EG,
             curated_element=e.curated_element, n_cds_proteins=nprot.get(el, 0))
    d.update(orig.get(el, {}))
    d.update(gn.get(el, {}))
    cg = conj.get(el, [])
    d["conjscan_genes"] = ";".join(sorted(set(cg)))
    d["n_relaxase_conjscan"] = sum(1 for c in cg if RELAX.match(c))
    d["n_t4ss_conjscan"] = len({c for c in cg if c.startswith(MPF) or c == "traU"}) + (1 if "virb4" in cg else 0) + \
        (1 if any(c in ("t4cp1", "t4cp2") for c in cg) else 0)
    d.update(sat.get(el, {}))
    d["is_pfam"] = ";".join(sorted(x for x in pf.get(el, set()) if IS_PFAM.match(x)))
    d["is_bakta_product"] = ";".join(sorted(isb.get(el, set())))
    d.update(db.get(el, {}))
    d.update(rc.get(el, dict(n_LSR=0, n_serine_other=0, n_tyrosine=0, tycheposon_clade=0)))
    rows.append(d)
T = pd.DataFrame(rows)


def num(s):
    return pd.to_numeric(s, errors="coerce")


def col(name):
    return T[name] if name in T else pd.Series(0, index=T.index)


# call columns (definitions in the report)
T["rec_geNomad_virus"] = (num(col("gn_summary_virus")).fillna(0) > 0).astype(int)
T["rec_geNomad_plasmid"] = (num(col("gn_summary_plasmid")).fillna(0) > 0).astype(int)
T["rec_geNomad_any"] = ((T.rec_geNomad_virus + T.rec_geNomad_plasmid) > 0).astype(int)
T["rec_geNomad_permissive"] = ((num(T.gn_virus_score) >= 0.5) | (num(T.gn_plasmid_score) >= 0.5)).astype(int)
T["rec_conjscan"] = ((T.n_t4ss_conjscan > 0) | (T.n_relaxase_conjscan > 0)).astype(int)
T["rec_satellitefinder"] = (T.sat_finder.fillna("") != "").astype(int)
T["rec_satellite_call"] = (~T.sat_call.fillna("").isin(["", "none"])).astype(int)
T["rec_IS"] = ((T.is_pfam.fillna("") != "") | (T.is_bakta_product.fillna("") != "")).astype(int)
T["rec_imgvr"] = (num(col("imgvr_top_target_nprot_id50")).fillna(0) >= 3).astype(int)
T["rec_imgpr"] = ((num(col("imgpr_top_target_nprot_id50")).fillna(0) >= 3) | (num(col("imgpr_nt_cov")).fillna(0) >= 0.5)).astype(int)
T["rec_tycheposon"] = (T.tycheposon_clade > 0).astype(int)
T["rec_any"] = (T[["rec_geNomad_any", "rec_conjscan", "rec_satellitefinder", "rec_satellite_call", "rec_IS", "rec_imgvr",
                   "rec_imgpr", "rec_tycheposon"]].sum(axis=1) > 0).astype(int)
T.to_csv(f"{ND}/tool_recognition.tsv", sep="\t", index=False)
print(len(T), "elements >= 5 kb")
for c in [c for c in T.columns if c.startswith("rec_")]:
    print(f"{c:24s} {int(T[c].sum()):4d}")
