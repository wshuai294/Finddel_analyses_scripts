"""PDB titles for the top-5 PDB100 templates of every hh/pdb/*.hhr (pdb100_2021Mar03 lacks most descriptions):
_struct.title and the chain's _entity.pdbx_description (chain -> entity through _entity_poly.pdbx_strand_id), read
from the local mmCIF mirror (/shared/db/colabfold/latest/pdb/divided) with a minimal mmCIF tokenizer.
-> pdb_titles.tsv (id_chain, title, entity). usage: python pdb_titles.py"""
import glob, gzip, re, pandas as pd
D = "/shared/db/colabfold/latest/pdb/divided"; ids = set()
for f in glob.glob("hh/pdb/*.hhr"):
    n = 0
    for l in open(f):
        if l.startswith(">"):
            ids.add(l[1:].split()[0]); n += 1
            if n == 5: break
def tokens(txt):
    out, lines, i = [], txt.split("\n"), 0
    while i < len(lines):
        l = lines[i]
        if l.startswith(";"):
            buf = [l[1:]]; i += 1
            while i < len(lines) and not lines[i].startswith(";"): buf.append(lines[i]); i += 1
            out.append(" ".join(buf).strip()); i += 1; continue
        out += [a or b or c for a, b, c in re.findall(r"'((?:[^']|'(?=\S))*)'(?=\s|$)|\"([^\"]*)\"|(\S+)", l)]; i += 1
    return out
def cat(tok, name):   # rows of one mmCIF category (loop or key-value form)
    keys, i = [], 0
    while i < len(tok):
        if tok[i] == "loop_" and i + 1 < len(tok) and tok[i + 1].startswith(name + "."):
            i += 1
            while tok[i].startswith(name + "."): keys.append(tok[i][len(name) + 1:]); i += 1
            vals = []
            while i < len(tok) and not tok[i].startswith("_") and tok[i] != "loop_" and not tok[i].startswith("#"): vals.append(tok[i]); i += 1
            return [dict(zip(keys, vals[k:k + len(keys)])) for k in range(0, len(vals) - len(keys) + 1, len(keys))]
        if tok[i].startswith(name + "."):
            d = {}
            while i + 1 < len(tok) and tok[i].startswith(name + "."): d[tok[i][len(name) + 1:]] = tok[i + 1]; i += 2
            return [d]
        i += 1
    return []
rows = []
for pid in sorted({i.split("_")[0].lower() for i in ids}):
    try: txt = gzip.open(f"{D}/{pid[1:3]}/{pid}.cif.gz", "rt").read()
    except FileNotFoundError: txt = ""
    cut = txt.find("_atom_site."); tok = tokens(txt[:cut] if cut > 0 else txt)   # titles / entities precede the atoms
    st = cat(tok, "_struct"); title = st[0].get("title", "") if st else ""
    ent = {e.get("id"): e.get("pdbx_description", "") for e in cat(tok, "_entity")}
    ch = {}
    for p in cat(tok, "_entity_poly"):
        for c in p.get("pdbx_strand_id", "").split(","): ch[c.strip()] = ent.get(p.get("entity_id"), "")
    for i in [x for x in ids if x.split("_")[0].lower() == pid]:
        c = i.split("_")[1] if "_" in i else ""
        rows.append(dict(id_chain=i, title=title[:160], entity=ch.get(c, "")[:120]))
pd.DataFrame(rows).to_csv("pdb_titles.tsv", sep="\t", index=False)
print(len(rows), "templates,", sum(1 for r in rows if r["title"]), "with a title")
