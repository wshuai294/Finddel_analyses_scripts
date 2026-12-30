"""Step 2a-1: element + 5 kb flank sequences and pyrodigal gene calls for all 538 elements.

For each element the representative record is placed in genome context:
  INS: left flank = genome[pos-F+1 .. pos], element = inserted sequence, right flank = genome[pos+1 .. pos+F]
  DEL / REP: left flank = genome[pos-F+1 .. pos], element = representative sequence (removed side or the longer side),
             right flank = genome[end+1 .. end+F]   (VCF POS = base before the event)
Genes: pyrodigal meta mode; a gene is 'in_element' when >= 50 % lies inside the element, 'flank_edge' when it lies
outside but within EDGE bp of an element boundary, otherwise 'flank'.
Usage: python pattern_context.py CAT OUTDIR
"""
import sys, csv, pysam, pyrodigal, re
CAT, OUT = sys.argv[1], sys.argv[2]
F = "/groups/banfield/projects/multienv/findel"
FL, EDGE = 5000, 1000
def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))
el = tsv(f"{CAT}/elements.tsv")
cat = {(r["source"], r["genome_id"], r["sample"], r["id"]): r for r in tsv(f"{CAT}/catalogue.tsv")}
seqs = {}
name = None
for l in open(f"{CAT}/elements.fna"):
    if l[0] == ">":
        name = l[1:].split()[0]; seqs[name] = []
    else:
        seqs[name].append(l.strip())
seqs = {k: "".join(v).upper() for k, v in seqs.items()}
man = {r["genome_id"]: r["ref_fa"] for r in tsv(f"{F}/batch/CPR/manifest.tsv")}
man.update({r["genome_id"]: r["fasta"] for r in tsv(f"{F}/curated_cpr/genomes.tsv")})
fas = {}
gf = pyrodigal.GeneFinder(meta=True)
fo = open(f"{OUT}/context.fna", "w")
fp = open(f"{OUT}/context_proteins.faa", "w")
fc = open(f"{OUT}/context_genes.tsv", "w")
fm = open(f"{OUT}/context_meta.tsv", "w")
fc.write("element\tprotein\tstart\tend\tstrand\tpart\tclass\tdist_to_boundary\tpartial\taa_len\n")
fm.write("element\trep_key\ttype\tgenome\tcontig\tpos\tend\tleft_flank\tright_flank\telement_len\n")
for e in el:
    eid = e["element_id"]
    src, gid, smp, rid = e["representative"].split("|")
    r = cat[(src, gid, smp, rid)]
    fa = fas.get(gid) or fas.setdefault(gid, pysam.FastaFile(man[gid]))
    pos, end = int(r["pos"]), int(r["end"])
    s = seqs[eid]
    ls = max(0, pos - FL)
    left = fa.fetch(r["contig"], ls, pos).upper()
    rs = pos if r["type"] == "INS" else end
    clen = fa.get_reference_length(r["contig"])
    right = fa.fetch(r["contig"], rs, min(clen, rs + FL)).upper()
    full = left + s + right
    a, b = len(left), len(left) + len(s)         # element = full[a:b] 0-based half-open
    fm.write(f"{eid}\t{e['representative']}\t{r['type']}\t{gid}\t{r['contig']}\t{pos}\t{end}\t{len(left)}\t{len(right)}\t{len(s)}\n")
    fo.write(f">{eid}\n{full}\n")
    genes = gf.find_genes(full.encode())
    for i, g in enumerate(genes, 1):
        gs, ge = g.begin, g.end                    # 1-based closed
        inside = max(0, min(ge, b) - max(gs - 1, a))
        frac = inside / (ge - gs + 1)
        if frac >= 0.5:
            cl, d = "in_element", 0
        else:
            d = (a - ge) if ge <= a else (gs - 1 - b)
            d = max(d, 0)
            cl = "flank_edge" if d <= EDGE else "flank"
        part = "cross_left" if (gs - 1 < a < ge) else ("cross_right" if (gs - 1 < b < ge) else "")
        pid = f"{eid}_{i:03d}"
        prot = g.translate().rstrip("*")
        fp.write(f">{pid}\n{prot}\n")
        pa = int(g.partial_begin) + int(g.partial_end)
        # coordinates relative to the element: 1-based, element start = 1
        fc.write(f"{eid}\t{pid}\t{gs - a}\t{ge - a}\t{'+' if g.strand == 1 else '-'}\t{part}\t{cl}\t{d}\t{pa}\t{len(prot)}\n")
