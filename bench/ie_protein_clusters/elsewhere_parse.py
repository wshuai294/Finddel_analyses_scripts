"""Step 7 output: are the CPR IE proteins / elements found elsewhere? (outputs of run_elsewhere_slurm.sh)
Per protein (e <= 1e-5, query coverage >= 0.5):
  UniProtKB 2025_01 (mmseqs): n hits, best identity, best hit taxon, the share of hits in Patescibacteria (CPR),
    the lineage class of the best non-CPR hit; IMG/VR v5 (diamond): best identity, host taxonomy of the best UViG;
  IMG/PR (diamond): best identity, host taxonomy of the best plasmid; DPANN / infant-gut integrative elements of the same
    batch run (IE_recombinase_tree/element_orfs.faa minus CPR): best identity.
Per element (minimap2 asm20 vs the 66 sample assemblies): every contig other than the element's own host contig that
  aligns >= 50 % of the element (union of aligned query bases), with identity = matches / aligned columns.
-> elsewhere_proteins.tsv, elsewhere_elements.tsv. usage: <python with pandas + pyarrow> elsewhere_parse.py"""
import glob, os, collections, pandas as pd
B = "/groups/banfield/projects/multienv/findel/batch"; O = "elsewhere"
P = pd.read_csv("proteins.tsv", sep="\t"); E = pd.read_csv("elements.tsv", sep="\t")
cols = "q t pident alnlen evalue bits qcov tcov taxid taxname lineage".split()
up = pd.read_csv(f"{O}/uniprot.m8", sep="\t", header=None, names=cols)
up = up[(up.evalue <= 1e-5) & (up.qcov >= 0.5)]
def cls(l):
    l = str(l)
    return "CPR" if "Patescibacteria" in l else "virus" if "Viruses" in l else "archaea" if "Archaea" in l else \
        "eukaryote" if "Eukaryota" in l else "bacteria" if "Bacteria" in l else "other"
up["cls"] = up.lineage.map(cls)
r = {}
for q, g in up.groupby("q"):
    g = g.sort_values("bits", ascending=False); nc = g[g.cls != "CPR"]
    r[q] = dict(up_n=len(g), up_best_pident=g.pident.iloc[0], up_best_taxon=g.taxname.iloc[0], up_best_cls=g.cls.iloc[0],
                up_frac_cpr=round((g.cls == "CPR").mean(), 2), up_best_nonCPR_pident=nc.pident.iloc[0] if len(nc) else "",
                up_best_nonCPR=f"{nc.cls.iloc[0]}:{nc.taxname.iloc[0]}" if len(nc) else "")
dc = "q t pident alnlen evalue bits qcov scov".split()
def dm(fn):
    t = pd.read_csv(fn, sep="\t", header=None, names=dc); t = t[(t.evalue <= 1e-5) & (t.qcov >= 50)]
    return t.sort_values("bits", ascending=False).drop_duplicates("q").set_index("q")
vr, pr = dm(f"{O}/imgvr.m8"), dm(f"{O}/imgpr.m8")
vr["uvig"] = vr.t.str.split("|").str[0]; pr["plasmid"] = pr.t.str.split("|").str[0]
try:
    import pyarrow.parquet as pq
    mt = pq.read_table("/shared/db/imgvr/v5_IMG_VR_2026-11-05/METAVR_main_table.parquet", columns=["uvig", "host_taxonomy", "source"]).to_pandas()
    vr = vr.join(mt.drop_duplicates("uvig").set_index("uvig"), on="uvig")
except Exception as e: print("IMG/VR metadata not read:", e); vr["host_taxonomy"] = ""
pm = pd.read_csv("/shared/db/imgpr/latest/IMGPR_plasmid_data.tsv", sep="\t", usecols=["plasmid_id", "host_taxonomy", "ecosystem"]).set_index("plasmid_id")
pr = pr.join(pm, on="plasmid")
cat = {}
for c in ("DPANN", "human"):
    for g in pd.read_csv(f"{B}/{c}/manifest.tsv", sep="\t", usecols=["genome_id"]).genome_id: cat[g] = c
oi = pd.read_csv(f"{O}/other_ie.m8", sep="\t", header=None, names=dc)
oi["cat"] = oi.t.str.split("|").str[0].map(cat); oi = oi[oi.cat.notna() & (oi.evalue <= 1e-5) & (oi.qcov >= 50)]
oi = oi.sort_values("bits", ascending=False).drop_duplicates("q").set_index("q")
def short(tx): return ";".join(x for x in str(tx).split(";") if x[3:])[-80:] if isinstance(tx, str) else ""
rows = []
for p in P.protein:
    d = dict(protein=p, **r.get(p, dict(up_n=0)))
    if p in vr.index: d.update(imgvr_pident=vr.loc[p, "pident"], imgvr_uvig=vr.loc[p, "uvig"], imgvr_host=short(vr.loc[p, "host_taxonomy"]))
    if p in pr.index: d.update(imgpr_pident=pr.loc[p, "pident"], imgpr_plasmid=pr.loc[p, "plasmid"], imgpr_host=short(pr.loc[p, "host_taxonomy"]), imgpr_ecosystem=pr.loc[p, "ecosystem"])
    if p in oi.index: d.update(other_ie_pident=oi.loc[p, "pident"], other_ie_cat=oi.loc[p, "cat"], other_ie_hit=oi.loc[p, "t"])
    rows.append(d)
pd.DataFrame(rows).to_csv("elsewhere_proteins.tsv", sep="\t", index=False)
# elements vs sample assemblies
man = pd.concat([pd.read_csv(f"{B}/{c}/manifest.tsv", sep="\t", dtype=str) for c in ("CPR", "DPANN", "human")]).drop_duplicates("genome_id").set_index("genome_id")
own = {e.replace("|", "__"): man.loc[e.split("|")[0], "contig"] for e in E.element}
hits = []
for fn in glob.glob(f"{O}/asm/*.paf"):
    s = os.path.basename(fn)[:-4]
    t = pd.read_csv(fn, sep="\t", header=None, usecols=range(12), names="q ql qs qe st t tl ts te m al mq".split())
    for (q, tg), g in t.groupby(["q", "t"]):
        if own.get(q) == tg: continue
        iv = sorted(zip(g.qs, g.qe)); cov, cur = 0, (-1, -1)
        for a, b in iv:
            if a > cur[1]: cov += cur[1] - cur[0] if cur[0] >= 0 else 0; cur = (a, b)
            else: cur = (cur[0], max(cur[1], b))
        cov += cur[1] - cur[0]
        if cov >= 0.5 * g.ql.iloc[0]:
            hits.append(dict(element=q.replace("__", "|"), sample=s, contig=tg, contig_len=g.tl.iloc[0],
                             element_cov=round(cov / g.ql.iloc[0], 3), identity=round(g.m.sum() / g.al.sum(), 4),
                             contains_whole=int(cov >= 0.95 * g.ql.iloc[0])))
H = pd.DataFrame(hits).sort_values(["element", "element_cov"], ascending=[True, False]) if hits else pd.DataFrame()
H.to_csv("elsewhere_elements.tsv", sep="\t", index=False)
X = pd.DataFrame(rows)
print(f"proteins with a UniProt hit {(X.up_n > 0).sum()} / {len(X)}; IMG/VR {X.get('imgvr_pident', pd.Series()).notna().sum()}; "
      f"IMG/PR {X.get('imgpr_pident', pd.Series()).notna().sum()}; DPANN/gut IE {X.get('other_ie_pident', pd.Series()).notna().sum()}")
if len(H): print(f"element x other-contig hits >= 50 % cov: {len(H)}, elements {H.element.nunique()}, samples {H['sample'].nunique()}")
