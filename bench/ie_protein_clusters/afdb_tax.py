"""Summarize the lineage of the full-AFDB structural hits per modelled superfamily (see afdb_tax.sh).
CPR = NCBI lineage under "Patescibacteria group" or a CPR phylum NCBI files beside it (WWE3, Peregrinibacteria, SR1, ...); DPANN = archaeal lineage with a DPANN phylum name.
-> struct/afdb_hits_lineage.tsv, struct/afdb_taxonomy_summary.tsv"""
import re, pandas as pd
fc = "query target fident alnlen evalue bits prob alntmscore qtmscore ttmscore qstart qend qlen tstart tend tlen theader".split()
t = pd.read_csv("struct/fs/alphafold_uniprot.m8", sep="\t", header=None, names=fc); t = t[t.prob >= 0.5].copy()
t["acc"] = t.target.str.split("-").str[1]
tx = pd.read_csv("struct/tax/acc_taxid.tsv", sep="\t", header=None, names=["acc", "taxid"]).drop_duplicates("acc").set_index("acc").taxid
ln = pd.read_csv("struct/tax/taxid_lineage.tsv", sep="\t", header=None, names=["taxid", "lineage"]).set_index("taxid").lineage
t["lineage"] = t.acc.map(tx).map(ln).fillna("")
CPR = re.compile(r"Patescibacteria group|candidate division WWE3|Peregrinibacteria|Absconditabacteria|Gracilibacteria|Dojkabacteria|candidate division WS6|candidate division CPR\d|CPR\d bacterium|Berkelbacteria|Saccharibacteria|Kazan")
DPANN = re.compile(r"Nanoarchaeota|Nanohaloarchaeota|Woesearchaeota|Pacearchaeota|Aenigmarchaeota|Diapherotrites|Micrarchaeota|Parvarchaeota|Huberarchaeota|Altiarchaeota|DPANN")
def cls(l):
    if not l: return "unknown"
    if "Viruses" in l: return "virus"
    if CPR.search(l): return "CPR"
    if "Archaea" in l: return "DPANN" if DPANN.search(l) else "other archaea"
    if "Bacteria" in l: return "other bacteria"
    if "Eukaryota" in l: return "eukaryote"
    return "other"
t["cls"] = t.lineage.map(cls); t["phylum"] = t.lineage.map(lambda l: l.split(";")[2] if l.count(";") >= 2 else l)
t.drop(columns=["theader"]).to_csv("struct/afdb_hits_lineage.tsv", sep="\t", index=False)
rows = []
for q, g in t.groupby("query"):
    g5 = g[g.alntmscore >= 0.5].sort_values("bits", ascending=False)
    nc = g5[g5.cls != "CPR"]
    d = dict(sf=q, n_hits=len(g), n_tm05=len(g5), **{f"n_{k.replace(' ', '_')}": int((g5.cls == k).sum()) for k in ("CPR", "other bacteria", "DPANN", "other archaea", "virus", "eukaryote", "unknown")},
             best_tm=g.alntmscore.max(), best_fident=g.fident.max(),
             best_nonCPR=(f"{nc.target.iloc[0]} {nc.theader.iloc[0].split(' ', 1)[-1][:50]} [{nc.lineage.iloc[0].split(';')[-1]}; {nc.phylum.iloc[0]}] TM {nc.alntmscore.iloc[0]:.2f} id {nc.fident.iloc[0]:.2f}" if len(nc) else ""),
             top_nonCPR_phyla=";".join(f"{k}({v})" for k, v in nc.phylum.value_counts().head(4).items()))
    rows.append(d)
S = pd.DataFrame(rows); S.to_csv("struct/afdb_taxonomy_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 300); pd.set_option("display.max_colwidth", 140)
print(S.to_string(index=False))
