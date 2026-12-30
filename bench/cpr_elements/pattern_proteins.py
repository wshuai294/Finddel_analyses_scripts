"""Step 2a-3: proteins.tsv = gene calls (pattern_context.py) + Pfam 36 domains (hmmsearch --cut_ga) + family assignment.
Family assignment: (1) mmseqs easy-search against the 939 proteins of the 54 batch integrative elements, each labelled with its
superfamily id (SFxxx, CPR_IE_protein_clusters/proteins_annotated.tsv), e <= 1e-5, query and target coverage >= 0.5, best bit score;
(2) proteins without a hit are clustered (mmseqs easy-cluster, 30 % identity, 80 % bidirectional coverage) into new families NFxxxx.
Usage: python pattern_proteins.py PATTERN_DIR
"""
import sys, csv, collections
P = sys.argv[1]
def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))
genes = tsv(f"{P}/context_genes.tsv")
dom = collections.defaultdict(list)
for l in open(f"{P}/pfam36.domtbl"):
    if l[0] == "#":
        continue
    f = l.split()
    # target name, ..., query name (pfam), acc, ..., domain i-evalue f[12], score f[13], ali from f[17] to f[18]
    dom[f[0]].append((int(f[19]) if False else int(f[17]), int(f[18]), f[3], f[4].split(".")[0], float(f[13])))
best = {}
for l in open(f"{P}/sf_hits.tsv"):
    q, t, pid, qc, tc, ev, bits, ql, tl = l.rstrip("\n").split("\t")
    if q not in best or float(bits) > best[q][1]:
        best[q] = (t, float(bits), float(pid), float(ev))
lab = dict(l.split() for l in open(f"{P}/sf_ref_labels.tsv"))
clu = collections.defaultdict(list)
for l in open(f"{P}/nf_clu_cluster.tsv"):
    a, b = l.split()
    clu[a].append(b)
order = sorted(clu, key=lambda r: (-len(clu[r]), r))
nf = {}
for i, rep in enumerate(order, 1):
    for m in clu[rep]:
        nf[m] = f"NF{i:04d}"
out = open(f"{P}/proteins.tsv", "w")
cols = ["element", "protein", "start", "end", "strand", "class", "part", "aa_len", "partial", "pfam", "pfam_acc", "pfam_all", "superfamily",
        "family_source", "sf_pident", "sf_evalue", "sf_best_target"]
out.write("\t".join(cols) + "\n")
for g in genes:
    d = sorted(dom.get(g["protein"], []))
    # drop a domain that lies >= 80 % inside an earlier (higher-scoring first) one: keep the best-scoring of overlapping hits (pfam); pfam_all = every GA hit, used for the machinery rules
    keep = []
    for x in sorted(d, key=lambda z: -z[4]):
        if all(min(x[1], y[1]) - max(x[0], y[0]) < 0.5 * min(x[1] - x[0] + 1, y[1] - y[0] + 1) for y in keep):
            keep.append(x)
    keep.sort()
    pf = ";".join(x[2] for x in keep); pa = ";".join(x[3] for x in keep)
    pall = ";".join(sorted({x[2] for x in d}))
    b = best.get(g["protein"])
    if b:
        sf, src, pid, ev, tg = lab[b[0]], "SF_search", f"{b[2]:.3f}", f"{b[3]:.2g}", b[0]
    else:
        sf, src, pid, ev, tg = nf[g["protein"]], "new_cluster30_80", "", "", ""
    out.write("\t".join([g["element"], g["protein"], g["start"], g["end"], g["strand"], g["class"], g["part"], g["aa_len"],
                         g["partial"], pf, pa, pall, sf, src, pid, ev, tg]) + "\n")
