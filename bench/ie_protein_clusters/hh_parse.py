"""Step 3b output: parse the HH-suite results of run_hh_slurm.sh / run_hh_rev_slurm.sh.
- hh/pdb/<fam>.hhr: HHpred-style hits of the UniRef30-enriched family profile vs PDB100 (2021Mar03); the best hit,
  its probability, aligned columns, template description -> hh_pdb.tsv (confident >= 90, possible 50-90).
- hh/self/<fam>.hhr: family profile vs every family profile; a link = probability >= 95 in BOTH directions and the
  aligned columns cover >= 60 % of both families' match columns (so a shared HTH / small domain does not chain
  multi-domain proteins together); superfamily = single-linkage component -> superfamilies.tsv (family = clu30 rep).
usage: python hh_parse.py (in this dir)"""
import os, re, glob, pandas as pd
fam = pd.read_csv("hh/families.tsv", sep="\t"); rep_of = dict(zip(fam.fam, fam.rep))
by_name = {r.replace("|", "__"): f for f, r in rep_of.items()}   # full hit name from the alignment block (the hit list truncates at 30 chars)
def parse(fn):
    L = open(fn).read().split("\n"); q = int(L[1].split()[1]); hits, descs, i = [], {}, 0
    while not L[i].startswith(" No Hit"): i += 1
    i += 1
    while i < len(L) and L[i].strip():
        m = re.match(r"\s*(\d+)\s+(.{30})\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\d+)\s+(\d+)-(\d+)\s+(\d+)-(\d+)\s*\(\s*(\d+)\)", L[i])
        if m: hits.append(dict(no=int(m[1]), name=m[2].strip(), prob=float(m[3]), evalue=float(m[4]), cols=int(m[8]),
                               qb=int(m[9]), qe=int(m[10]), tb=int(m[11]), te=int(m[12]), tlen=int(m[13]), qlen=q))
        i += 1
    for j, l in enumerate(L):
        if l.startswith("No ") and j + 1 < len(L) and L[j + 1].startswith(">"): descs[int(l.split()[1])] = L[j + 1][1:].strip()
    for h in hits: h["desc"] = descs.get(h["no"], h["name"]); h["full"] = h["desc"].split()[0] if h["desc"] else h["name"]
    return hits
rows = []
for f in fam.fam:
    hs = parse(f"hh/pdb/{f}.hhr") if os.path.exists(f"hh/pdb/{f}.hhr") else []
    neff = [l for l in open(f"hh/pdb/{f}.hhr")][3].split()[1] if hs is not None and os.path.exists(f"hh/pdb/{f}.hhr") else ""
    nseq = sum(1 for l in open(f"hh/uni/{f}.a3m") if l.startswith(">"))
    b = hs[0] if hs else None
    good = [h for h in hs if h["prob"] >= 90]
    rows.append(dict(fam=f, rep=rep_of[f], msa_nseq=nseq, neff=neff,
                     pdb_top=b["desc"][:140] if b else "", pdb_prob=b["prob"] if b else 0, pdb_evalue=b["evalue"] if b else "",
                     pdb_qcov=round(b["cols"] / b["qlen"], 2) if b else 0,
                     pdb_class="confident" if b and b["prob"] >= 90 else "possible" if b and b["prob"] >= 50 else "none",
                     pdb_confident_hits=" | ".join(sorted({h["desc"][:60] for h in good[:5]}))))
pd.DataFrame(rows).to_csv("hh_pdb.tsv", sep="\t", index=False)
# superfamilies
link = {}
for f in fam.fam:
    for h in parse(f"hh/self/{f}.hhr"):
        t = by_name.get(h["full"])
        if t is None or t == f or h["prob"] < 95: continue
        if h["cols"] >= 0.6 * h["qlen"] and h["cols"] >= 0.6 * h["tlen"]: link[(f, t)] = h["prob"]
par = {f: f for f in fam.fam}
def root(x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
for (a, b) in link:
    if (b, a) in link: par[root(a)] = root(b)
sf = pd.DataFrame(dict(fam=fam.fam, family=fam.rep)); sf["superfamily"] = sf.fam.map(lambda f: rep_of[root(f)])
sf.to_csv("superfamilies.tsv", sep="\t", index=False)
n = sf.superfamily.nunique(); m = sf.groupby("superfamily").size()
print(f"{len(fam)} families -> {n} superfamilies ({(m > 1).sum()} merge >= 2 families, largest {m.max()}); "
      f"mutual links {sum(1 for a, b in link if (b, a) in link) // 2}")
t = pd.DataFrame(rows); print(t.pdb_class.value_counts().to_string())
