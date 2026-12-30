"""Step 3b input: one MSA (a3m) per 30 % family (clu30), the family representative first. mafft --auto for
families with > 1 member; reformat.pl fas -> a3m with the representative as master (-M first).
usage: python hh_prep.py (in this dir)"""
import os, subprocess, pandas as pd
RF = "/shared/software/hhsuite/v3.2/scripts/reformat.pl"
c = pd.read_csv("clu30_cluster.tsv", sep="\t", header=None, names=["rep", "protein"])
seq, n = {}, None
for l in open("proteins.faa"):
    if l.startswith(">"): n = l[1:].strip(); seq[n] = ""
    else: seq[n] += l.strip()
os.makedirs("hh/fam", exist_ok=True); names = []
for i, (rep, g) in enumerate(c.groupby("rep", sort=False)):
    fid = f"fam{i:04d}"; names.append((fid, rep, len(g)))
    mem = [rep] + [p for p in g.protein if p != rep]
    with open(f"hh/fam/{fid}.fa", "w") as o:
        for p in mem: o.write(f">{p.replace('|', '__')}\n{seq[p]}\n")
    if len(mem) > 1:
        with open(f"hh/fam/{fid}.aln", "w") as o:
            subprocess.run(["mafft", "--auto", "--quiet", f"hh/fam/{fid}.fa"], stdout=o, check=True)
        src = f"hh/fam/{fid}.aln"
    else: src = f"hh/fam/{fid}.fa"
    subprocess.run(["perl", RF, "fas", "a3m", src, f"hh/fam/{fid}.a3m", "-M", "first", "-v", "0"], check=True)
pd.DataFrame(names, columns=["fam", "rep", "n"]).to_csv("hh/families.tsv", sep="\t", index=False)
print(len(names), "family a3m written")
