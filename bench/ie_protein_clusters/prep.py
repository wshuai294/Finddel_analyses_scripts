"""Step 1 of the protein-cluster annotation of the 54 CPR integrative elements (shuai 2026-11-06: assign every
predicted protein of every element to protein clusters, find the conserved / universal ones, then structures and
'found elsewhere'). Elements = CPR_integrative_elements.tsv (sv_class integrative_element, >= 10 kb complete).
ORFs: pyrodigal meta on 5 kb flank + element + 5 kb flank (the element-carrying haplotype, as ie_tree.py); an ORF is
an element protein when >= 50 % of its nt lie inside the element. bakta product joined by element coordinates
(sv_genes.tsv, same strand, same stop codon). usage: R=<run dir> W=<this dir> python prep.py (env finddel)"""
import os, pandas as pd, pysam, pyrodigal
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import annotation_prefix
R, W = os.environ["R"], os.environ["W"]; B = "/groups/banfield/projects/multienv/findel/batch"; FL = 5000
def rd(fn):
    d, n = {}, None
    for l in open(fn):
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = []
        else: d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}
ie = pd.read_csv(f"{R}/CPR_integrative_elements.tsv", sep="\t", dtype=str).fillna("")
man = pd.read_csv(f"{B}/CPR/manifest.tsv", sep="\t", dtype=str).set_index("genome_id")
finder = pyrodigal.GeneFinder(meta=True); els, prots = [], []
for g, grp in ie.groupby("genome_id", sort=False):
    fa = pysam.FastaFile(f"{B}/CPR/genomes/{g}/{g}.fa"); ctg = fa.references[0]; L = fa.get_reference_length(ctg)
    m = pd.read_csv(f"{R}/CPR/{g}/annot/work/sv_seqs.map.tsv", sep="\t", dtype=str).drop_duplicates("sv_id").set_index("sv_id")
    svs = rd(f"{R}/CPR/{g}/annot/work/{annotation_prefix(f'{R}/CPR/{g}/annot/work')}.fna")
    bk = pd.read_csv(f"{R}/CPR/{g}/annot/sv_genes.tsv", sep="\t", dtype=str).fillna("")
    for _, r in grp.iterrows():
        mm = m.loc[r.id]; pos, end = int(mm.pos), int(mm["end"]); el = svs[r.id]
        left = fa.fetch(ctg, max(0, pos - FL), pos); right = fa.fetch(ctg, end, min(L, end + FL))
        ctx = left + el + right; s0, s1 = len(left) + 1, len(left) + len(el); key = f"{g}|{r.id}"
        els.append(dict(element=key, genome=g, record=r.id, type=r.type, size_bp=len(el), af=r.af, filter=r.filter,
                        sample=man.loc[g, "sample"], phylum=man.loc[g, "phylum"], classification=man.loc[g, "classification"],
                        mobility_edge=r.mobility_edge, mobility_edge_gene=r.mobility_edge_gene))
        b2 = bk[bk.sv_id == r.id]
        k = 0
        for gn in finder.find_genes(ctx.encode()):
            ov = min(gn.end, s1) - max(gn.begin, s0) + 1
            if ov < 0.5 * (gn.end - gn.begin + 1): continue
            k += 1; eb, ee = gn.begin - len(left), gn.end - len(left)   # 1-based closed, element coordinates
            st = "+" if gn.strand == 1 else "-"
            hit = b2[(b2.strand == st) & (b2.end.astype(int) == ee if st == "+" else b2.start.astype(int) == eb)] if len(b2) else b2
            prots.append(dict(protein=f"{key}#p{k:03d}", element=key, genome=g, idx=k, el_start=eb, el_end=ee, strand=st,
                              frac_inside=round(ov / (gn.end - gn.begin + 1), 3), crosses_boundary=int(eb < 1 or ee > len(el)),
                              aa_len=len(gn.translate().rstrip("*")), partial=int(gn.partial_begin or gn.partial_end),
                              bakta_product=hit["product"].iloc[0] if len(hit) else "", bakta_gene=hit["gene"].iloc[0] if len(hit) else "",
                              genomad_marker=hit["genomad_marker"].iloc[0] if len(hit) else "", seq=gn.translate().rstrip("*")))
E = pd.DataFrame(els); P = pd.DataFrame(prots)
E["n_proteins"] = E.element.map(P.groupby("element").size()).fillna(0).astype(int)
E.to_csv(f"{W}/elements.tsv", sep="\t", index=False)
P.drop(columns="seq").to_csv(f"{W}/proteins.tsv", sep="\t", index=False)
with open(f"{W}/proteins.faa", "w") as o:
    for _, p in P.iterrows(): o.write(f">{p.protein}\n{p.seq}\n")
print(len(E), "elements,", len(P), "proteins,", (P.bakta_product != "").sum(), "joined to bakta,",
      (P.bakta_product == "hypothetical protein").sum(), "bakta hypothetical")
