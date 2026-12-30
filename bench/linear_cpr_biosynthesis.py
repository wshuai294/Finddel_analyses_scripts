#!/usr/bin/env python
"""Biosynthesis genes in the NEW CPR InDel elements of the linear contigs (shuai 2026-11-23: "在linear contig新得到的CPR indels，
有哪些包含biosythesis gene的吗").

New elements: the CPR element clusters of bench/linear_element_derep.py (<derep dir>/work/clusters_single.tsv, single linkage,
0.95 identity / 0.80 of both) that hold no circle record of release complete_indels_2026-11-20.
Proteins: the pyrodigal genes inside the element (context_genes.tsv class != flank, >= 50 % inside) of every side of every
linear CPR record (<derep dir>/ie, REP_SIDES=both), from context_proteins.faa.
KO: KOfam with pyhmmer and each KO's own adaptive threshold, best-scoring KO kept (the rule of bench/metabolism_indel_data.py).
Metabolism = a KO in a pathway map of KEGG A09100 (not 09112), without the DNA modification KOs of NOT_METAB (defence, not
metabolism). Biosynthesis = a metabolism KO with at least one map whose name contains "biosynthesis".
Writes <out>/biosynthesis_genes.tsv (one row per metabolism gene, column biosynthesis), <out>/biosynthesis_elements.tsv (one row
per new element with >= 1 biosynthesis gene), kofam_hits.tsv.
usage (env finddel): python bench/linear_cpr_biosynthesis.py <derep dir> <out dir> [threads]
"""
import collections
import csv
import os
import re
import sys

DER, OUT = sys.argv[1], sys.argv[2]
CPU = int(sys.argv[3]) if len(sys.argv) > 3 else 12
F = "/groups/banfield/projects/multienv/findel"
IE = f"{F}/bench/linear_element_derep_2026-11-23/ie"
KOFAM = "/shared/db/kegg/kofam/latest"
KEG = f"{F}/release/metabolism_indels_2026-11-16/work/ko/ko00001.keg"
NOT_METAB = {"K00558", "K17398", "K17399", "K00571", "K07319", "K00590", "K06223", "K13581"}
os.makedirs(OUT, exist_ok=True)


def name(x):
    return x.decode() if isinstance(x, bytes) else x


# new CPR elements and their linear records
meta = {}
for r in csv.DictReader(open(f"{DER}/work/records_all.tsv"), delimiter="\t"):
    meta[f"{r['source']}|{r['genome_id']}|{r['sample']}|{r['id']}"] = r
cl = {r["name"]: r["cluster"] for r in csv.DictReader(open(f"{DER}/work/clusters_single.tsv"), delimiter="\t")}
mem = collections.defaultdict(list)
for n, c in cl.items():
    mem[c].append(n)
new = {c for n, c in cl.items() if meta[n]["source"] == "linear" and meta[n]["group"] == "CPR"
       and not any(meta[x]["source"] == "circle" for x in mem[c])}
rec2el = {f"{meta[n]['genome_id']}|{meta[n]['id']}": cl[n] for n in cl if meta[n]["source"] == "linear" and cl[n] in new}
# proteins inside those records' elements
recs = {r["rec"]: r for r in csv.DictReader(open(f"{IE}/records.tsv"), delimiter="\t")}
want = {}
for g in csv.DictReader(open(f"{IE}/context_genes.tsv"), delimiter="\t"):
    r = recs.get(g["rec"])
    if g["class"] == "flank" or r is None or r["record_uid"] not in rec2el:
        continue
    want[g["protein"]] = (r, g)
faa = f"{OUT}/proteins.faa"
with open(f"{IE}/context_proteins.faa") as fi, open(faa, "w") as fo:
    keep = False
    for line in fi:
        if line[0] == ">":
            keep = line[1:].split()[0] in want
        if keep:
            fo.write(line)
print(f"new CPR elements {len(new)}, their linear records {len(rec2el)}, proteins inside {len(want)}")
thr = {}
for r in csv.DictReader(open(f"{KOFAM}/metadata/ko_list"), delimiter="\t"):
    if r["threshold"] != "-":
        thr[r["knum"]] = (float(r["threshold"]), r["score_type"], r["definition"])
hits_fn = f"{OUT}/kofam_hits.tsv"
if not os.path.exists(hits_fn):
    import pyhmmer
    with pyhmmer.easel.SequenceFile(faa, digital=True, alphabet=pyhmmer.easel.Alphabet.amino()) as sf:
        seqs = sf.read_block()
    with pyhmmer.plan7.HMMFile(f"{KOFAM}/hmm/kofam.all.hmm") as hf, open(hits_fn + ".tmp", "w") as fo:
        fo.write("protein\tko\tscore\tbest_domain_score\tevalue\tthreshold\tscore_type\n")
        for hits in pyhmmer.hmmsearch((h for h in hf if name(h.name) in thr), seqs, cpus=CPU, E=1e-3):
            ko = name(hits.query.name)
            t, st, _ = thr[ko]
            for h in hits:
                dom = max((d.score for d in h.domains), default=0.0)
                if (h.score if st == "full" else dom) >= t:
                    fo.write(f"{name(h.name)}\t{ko}\t{h.score:.1f}\t{dom:.1f}\t{h.evalue:.2g}\t{t}\t{st}\n")
    os.rename(hits_fn + ".tmp", hits_fn)
place = collections.defaultdict(list)
a = b = c = ""
for line in open(KEG):
    if line.startswith("A"):
        a = line[1:].strip()
    elif line.startswith("B  "):
        b = line[3:].strip()
    elif line.startswith("C    "):
        c = re.sub(r"\s*\[(PATH|BR):.*\]$", "", line[5:].strip())
    elif line.startswith("D      "):
        place[line.split()[1]].append((a, b, c))
best = {}
for r in csv.DictReader(open(hits_fn), delimiter="\t"):
    if r["protein"] not in best or float(r["score"]) > best[r["protein"]][1]:
        best[r["protein"]] = (r["ko"], float(r["score"]), r["evalue"])
rows = []
for p, (ko, s, e) in best.items():
    met = [(b, c) for a, b, c in place.get(ko, []) if a.startswith("09100") and not b.startswith("09112")]
    if not met or ko in NOT_METAB:
        continue
    r, g = want[p]
    paths = sorted({c for b, c in met})
    rows.append(dict(element=rec2el[r["record_uid"]].split("|", 1)[1], record_uid=r["record_uid"], side=r["side"], genome_id=r["genome_id"],
                     tax_class=r["tax_class"], tax_genus=r["tax_genus"], type=r["type"], element_bp=r["length"], filter=r["filter"],
                     mobility_gene=r["class_in_element"], tRNA=r["tRNA"] if r["tRNA_junction_class"] == "3prime_end_of_tRNA" else "",
                     protein=p, gene_start=g["start"], gene_end=g["end"], strand=g["strand"], ko=ko, definition=thr[ko][2], score=f"{s:.1f}",
                     evalue=e, biosynthesis="yes" if any("biosynthesis" in x.lower() for x in paths) else "no",
                     kegg_categories="; ".join(sorted({b.split(" ", 1)[1] for b, c in met})), kegg_pathways="; ".join(paths)))
rows.sort(key=lambda x: (x["element"], x["record_uid"], int(x["gene_start"])))
with open(f"{OUT}/biosynthesis_genes.tsv", "w") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
el = collections.OrderedDict()
for x in rows:
    if x["biosynthesis"] != "yes":
        continue
    e = el.setdefault(x["element"], dict(element=x["element"], records=set(), genomes=set(), tax=set(), element_bp=x["element_bp"],
                                         mobility_gene=x["mobility_gene"], tRNA=x["tRNA"], genes=collections.OrderedDict()))
    e["records"].add(x["record_uid"])
    e["genomes"].add(x["genome_id"])
    e["tax"].add(f"{x['tax_class']}; {x['tax_genus']}")
    e["genes"].setdefault(x["ko"], (x["definition"], x["kegg_pathways"]))
out = []
for e in el.values():
    out.append(dict(element=e["element"], n_records=len(e["records"]), genomes=",".join(sorted(e["genomes"])), host=" | ".join(sorted(e["tax"])),
                    element_bp=e["element_bp"], mobility_gene=e["mobility_gene"], tRNA_site=e["tRNA"], n_biosynthesis_ko=len(e["genes"]),
                    biosynthesis_genes=" || ".join(f"{k} {d}" for k, (d, p) in e["genes"].items()),
                    pathways=" || ".join(sorted({q for d, p in e["genes"].values() for q in p.split("; ") if "biosynthesis" in q.lower()}))))
with open(f"{OUT}/biosynthesis_elements.tsv", "w") as fo:
    w = csv.DictWriter(fo, fieldnames=list(out[0]), delimiter="\t")
    w.writeheader()
    w.writerows(out)
print(f"proteins with a KO {len(best)}, metabolism genes {len(rows)}, biosynthesis genes {sum(x['biosynthesis'] == 'yes' for x in rows)}, "
      f"new elements with >= 1 biosynthesis gene {len(out)}")
