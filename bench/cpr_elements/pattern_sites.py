"""Step 2a-4: the empty integration site of every element = left flank + right flank of the representative context (the junction
the element interrupts). Outputs in PATTERN_DIR:
  empty_windows.fna      +-300 bp around the junction (tRNAscan-SE input, names = element)
  empty_genes.tsv        pyrodigal (meta) genes on the full empty site (5 kb + 5 kb): the gene covering the junction or the nearest
                         upstream / downstream gene, with coordinates relative to the junction
  empty_genes.faa        their proteins (for hmmsearch Pfam 36)
  dr.tsv                 direct repeat at the two junctions: k_end = longest common suffix(left flank, element), k_start = longest
                         common prefix(element, right flank); att core = k_end + k_start (exact for any placement of the
                         insertion inside the core); null = the same measure with the element paired to a random other
                         element's flanks (mean of 20 draws)
Usage: python pattern_sites.py PATTERN_DIR
"""
import sys, csv, random, pyrodigal
P = sys.argv[1]
W = 300
meta = list(csv.DictReader(open(f"{P}/context_meta.tsv"), delimiter="\t"))
ctx = {}
n = None
for l in open(f"{P}/context.fna"):
    if l[0] == ">":
        n = l[1:].strip(); ctx[n] = []
    else:
        ctx[n].append(l.strip())
ctx = {k: "".join(v) for k, v in ctx.items()}
parts = {}
for m in meta:
    e = m["element"]; a = int(m["left_flank"]); b = a + int(m["element_len"])
    parts[e] = (ctx[e][:a], ctx[e][a:b], ctx[e][b:], m["type"])
def kend(L, E):
    k = 0
    while k < min(len(L), len(E)) and L[-1 - k] == E[-1 - k]:
        k += 1
    return k
def kstart(E, R):
    k = 0
    while k < min(len(R), len(E)) and E[k] == R[k]:
        k += 1
    return k
random.seed(1)
ids = list(parts)
gf = pyrodigal.GeneFinder(meta=True)
fw = open(f"{P}/empty_windows.fna", "w")
fg = open(f"{P}/empty_genes.tsv", "w")
fa = open(f"{P}/empty_genes.faa", "w")
fd = open(f"{P}/dr.tsv", "w")
fg.write("element\tprotein\tstart_rel\tend_rel\tstrand\trelation\taa_len\tpartial\n")
fd.write("element\ttype\tleft_len\tright_len\tk_end\tk_start\tatt_core\tnull_mean\tnull_max\n")
for e in ids:
    L, E, R, typ = parts[e]
    fw.write(f">{e}\n{L[-W:] + R[:W]}\n")
    ke, ks = kend(L, E), kstart(E, R)
    nulls = []
    for _ in range(20):
        o = random.choice(ids)
        while o == e:
            o = random.choice(ids)
        nulls.append(kend(parts[o][0], E) + kstart(E, parts[o][2]))
    fd.write(f"{e}\t{typ}\t{len(L)}\t{len(R)}\t{ke}\t{ks}\t{ke + ks}\t{sum(nulls) / 20:.2f}\t{max(nulls)}\n")
    empty = L + R
    j = len(L)                                    # junction between 0-based index j-1 and j
    genes = gf.find_genes(empty.encode())
    cand = []
    for i, g in enumerate(genes, 1):
        gs, ge = g.begin, g.end                   # 1-based closed
        if gs - 1 < j < ge:
            rel = "covers_junction"; d = 0
        elif ge <= j:
            rel = "upstream"; d = j - ge
        else:
            rel = "downstream"; d = gs - 1 - j
        if d <= 400:
            cand.append((d, i, g, rel))
    for d, i, g, rel in cand:
        pid = f"{e}_E{i:03d}"
        prot = g.translate().rstrip("*")
        fa.write(f">{pid}\n{prot}\n")
        fg.write(f"{e}\t{pid}\t{g.begin - j}\t{g.end - j}\t{'+' if g.strand == 1 else '-'}\t{rel}\t{len(prot)}\t{int(g.partial_begin) + int(g.partial_end)}\n")
