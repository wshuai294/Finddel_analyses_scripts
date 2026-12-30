"""Step 6 input: one ColabFold query per superfamily in >= 3 element groups (core + shell of superfamily_summary.tsv):
the representative of its largest 30 % family, with that family's UniRef30-enriched hhblits MSA (hh/uni/<fam>.a3m)
as the custom MSA (no colabfold_search needed). -> struct/input/<SF>.a3m, struct/selected.tsv. usage: python struct_select.py"""
import os, shutil, pandas as pd
F = pd.read_csv("superfamily_summary.tsv", sep="\t"); P = pd.read_csv("proteins_annotated.tsv", sep="\t")
fam = pd.read_csv("hh/families.tsv", sep="\t").set_index("rep").fam
os.makedirs("struct/input", exist_ok=True); rows = []
for _, f in F[F.n_element_groups >= 3].iterrows():
    g = P[P.superfamily_id == f.id]; big = g.clu30.value_counts().index[0]; fid = fam[big]
    a = open(f"hh/uni/{fid}.a3m").read().split("\n")
    a[0] = f">{f.id}"   # ColabFold names the job after the file; the query header carries the superfamily id
    open(f"struct/input/{f.id}.a3m", "w").write("\n".join(a))
    rows.append(dict(sf=f.id, fam=fid, rep=big, aa=len(a[1].replace("-", "")), msa_nseq=sum(1 for l in a if l.startswith(">"))))
pd.DataFrame(rows).to_csv("struct/selected.tsv", sep="\t", index=False); print(pd.DataFrame(rows).to_string(index=False))
