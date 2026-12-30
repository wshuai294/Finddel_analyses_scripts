"""Master table of the CPR IE protein-cluster annotation, one row per superfamily (SF, superfamily_summary.tsv) with:
prevalence (element groups / host lineages / host orders / samples), Pfam 36, bakta, HHpred-style PDB100 hit (best
member family; titles from pdb_titles.tsv), sequence hits elsewhere (UniProtKB: share of members hit, best identity, share
of CPR best hits, best non-CPR hit; IMG/VR v5; IMG/PR; DPANN / infant-gut IEs), and, where modelled, ColabFold pLDDT
and the best foldseek hit per database (prob >= 0.5).
Novelty call ("dark"): no Pfam domain, HHpred PDB prob < 50, and (when modelled) no foldseek hit with prob >= 0.5 and
TM >= 0.5 in PDB / AFDB-SwissProt; "dark_seq" = no UniProtKB hit at all for any member; "dark_struct_all" =
modelled and no TM >= 0.5 relative in PDB, AFDB-SwissProt, BFVD or full AFDB; afdb_* = lineage of the full-AFDB relatives.
-> master_superfamilies.tsv, source data of the figure fig_ie_families/*. usage: <python with pandas> master.py"""
import os, glob, json, collections, pandas as pd
S = pd.read_csv("superfamily_summary.tsv", sep="\t"); P = pd.read_csv("proteins_annotated.tsv", sep="\t").fillna("")
X = pd.read_csv("elsewhere_proteins.tsv", sep="\t"); H = pd.read_csv("hh_pdb.tsv", sep="\t").fillna("")
T = pd.read_csv("pdb_titles.tsv", sep="\t").fillna("").set_index("id_chain")
fam = pd.read_csv("hh/families.tsv", sep="\t").set_index("rep").fam
P = P.merge(X, on="protein", how="left"); P["fam"] = P.clu30.map(fam)
H["pdb_id"] = H.pdb_top.str.split().str[0]
H["pdb_title"] = H.pdb_id.map(lambda i: (T.loc[i, "entity"] or T.loc[i, "title"]) if i in T.index else "")
H = H.set_index("fam")
rows = []
for _, s in S.iterrows():
    g = P[P.superfamily_id == s.id]; fams = g.fam.unique(); hh = H.loc[[f for f in fams if f in H.index]].sort_values("pdb_prob", ascending=False)
    up = g[g.up_n > 0]; nc = up[pd.to_numeric(up.up_best_nonCPR_pident, errors="coerce").notna()].assign(up_best_nonCPR_pident=lambda d: d.up_best_nonCPR_pident.astype(float))
    d = dict(sf=s.id, tier=s.tier, n_proteins=s.n_proteins, n_families=len(fams), n_element_groups=s.n_element_groups,
             n_host_lineages=s.n_host_lineages, n_host_orders=s.n_host_orders, samples=s.samples, median_aa=s.median_aa,
             pfam=s.pfam if isinstance(s.pfam, str) else "", bakta=s.bakta if isinstance(s.bakta, str) else "",
             frac_hypothetical=s.frac_hypothetical, frac_within_1kb_of_edge=s.frac_within_1kb_of_edge,
             hhpred_prob=hh.pdb_prob.iloc[0] if len(hh) else 0, hhpred_hit=f"{hh.pdb_id.iloc[0]} {hh.pdb_title.iloc[0]}" if len(hh) else "",
             hhpred_qcov=hh.pdb_qcov.iloc[0] if len(hh) else 0,
             uniprot_frac_hit=round(len(up) / len(g), 2), uniprot_best_pident=up.up_best_pident.max() if len(up) else "",
             uniprot_frac_cpr_best=round((up.up_best_cls == "CPR").mean(), 2) if len(up) else "",
             uniprot_best_nonCPR=(lambda r: f"{r.up_best_nonCPR} ({r.up_best_nonCPR_pident:.0f}%)")(nc.loc[nc.up_best_nonCPR_pident.astype(float).idxmax()]) if len(nc) else "",
             imgvr_frac_hit=round(g.imgvr_pident.notna().mean(), 2), imgvr_best_pident=g.imgvr_pident.max(),
             imgvr_hosts=";".join(f"{k}({v})" for k, v in collections.Counter(h.split(";")[1] if ";" in h else h for h in g.imgvr_host.dropna() if h).most_common(3)),
             imgpr_frac_hit=round(g.imgpr_pident.notna().mean(), 2), imgpr_best_pident=g.imgpr_pident.max(),
             imgpr_hosts=";".join(f"{k}({v})" for k, v in collections.Counter(h.split(";")[1] if ";" in h else h for h in g.imgpr_host.dropna() if h).most_common(3)),
             other_ie=";".join(f"{k}({v})" for k, v in g.other_ie_cat.dropna().value_counts().items()), other_ie_best_pident=g.other_ie_pident.max())
    rows.append(d)
M = pd.DataFrame(rows)
# structures (step 6), when present
sel = pd.read_csv("struct/selected.tsv", sep="\t").set_index("sf") if os.path.exists("struct/selected.tsv") else pd.DataFrame()
M["modelled"] = M.sf.isin(sel.index)
pl = {}
for f in glob.glob("struct/cf/*_scores_rank_001_*.json"):
    j = json.load(open(f)); pl[os.path.basename(f).split("_scores")[0]] = round(sum(j["plddt"]) / len(j["plddt"]), 1)
M["plddt"] = M.sf.map(pl)
fc = "query target fident alnlen evalue bits prob alntmscore qtmscore ttmscore qstart qend qlen tstart tend tlen theader".split()
for db in ("pdb", "alphafold_swissprot", "bfvd", "alphafold_uniprot"):
    fn = f"struct/fs/{db}.m8"
    if not os.path.exists(fn): continue
    t = pd.read_csv(fn, sep="\t", header=None, names=fc); t = t[t.prob >= 0.5].sort_values("bits", ascending=False).drop_duplicates("query").set_index("query")
    M[f"fs_{db}"] = M.sf.map(lambda q: f"{t.loc[q, 'theader'][:70]} (TM {t.loc[q, 'alntmscore']:.2f}, prob {t.loc[q, 'prob']:.2f})" if q in t.index else "")
    M[f"fs_{db}_tm"] = M.sf.map(lambda q: t.loc[q, "alntmscore"] if q in t.index else 0)
struct_hit = (M.get("fs_pdb_tm", 0) >= 0.5) | (M.get("fs_alphafold_swissprot_tm", 0) >= 0.5)
# lineage of the full-AFDB structural relatives (afdb_tax.sh; TM >= 0.5): CPR-restricted fold or broad
if os.path.exists("struct/afdb_taxonomy_summary.tsv"):
    A = pd.read_csv("struct/afdb_taxonomy_summary.tsv", sep="\t").set_index("sf")
    for c, n in (("n_tm05", "afdb_n_tm05"), ("n_CPR", "afdb_n_CPR"), ("n_DPANN", "afdb_n_DPANN"), ("best_nonCPR", "afdb_best_nonCPR")): M[n] = M.sf.map(A[c])
    M["afdb_frac_CPR"] = (M.afdb_n_CPR / M.afdb_n_tm05).round(2)
any_struct = sum((M.get(f"fs_{db}_tm", 0) >= 0.5) for db in ("pdb", "alphafold_swissprot", "bfvd", "alphafold_uniprot")) > 0
M["dark_struct_all"] = M.modelled & ~any_struct   # modelled, no structural relative (TM >= 0.5) in any of the four databases
M["dark"] = (M.pfam == "") & (M.hhpred_prob < 50) & ~(M.modelled & struct_hit)
M["dark_seq"] = M.uniprot_frac_hit == 0
M.to_csv("master_superfamilies.tsv", sep="\t", index=False)
c = M[M.n_element_groups >= 3]
print(f"{len(M)} superfamilies; >= 3 element groups: {len(c)}, of which dark {c.dark.sum()}, no structural relative anywhere {c.dark_struct_all.sum()}; all SFs: dark {M.dark.sum()}, no UniProt hit {M.dark_seq.sum()}")
