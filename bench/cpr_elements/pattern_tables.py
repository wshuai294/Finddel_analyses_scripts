"""Step 2a-8: every number of the report as markdown tables -> CAT/pattern/report_tables.md (recount source of the report).
Usage: python pattern_tables.py"""
import collections, statistics as st, csv, os
from pattern_common import *
ec = tsv(f"{P}/element_classes.tsv"); E = {r["element_id"]: r for r in ec}
fp = tsv(f"{P}/family_prevalence.tsv"); FP = {r["family"]: r for r in fp}
pm = tsv(f"{P}/presence_matrix.tsv")
arch = tsv(f"{P}/lsr_architecture.tsv")
sites = tsv(f"{P}/integration_sites.tsv"); S = {r["element_id"]: r for r in sites}
carg = tsv(f"{P}/cargo.tsv")
prot = tsv(f"{P}/proteins.tsv")
cp = {r["element_id"]: r for r in tsv(f"{P}/copies_small.tsv")} if os.path.exists(f"{P}/copies_small.tsv") else {}
out = []
def w(s=""):
    out.append(s)
def table(head, rows):
    w("| " + " | ".join(head) + " |"); w("|" + "---|" * len(head))
    for r in rows:
        w("| " + " | ".join(str(x) for x in r) + " |")
    w()
SC = [k for k, _ in SIZE_BINS]
CL = ["LSR", "tyrosine_recombinase", "small_serine_recombinase", "DDE_IS_transposase", "none"]
def lin(es):
    g, o = set(), set()
    for e in es:
        g |= set(E[e]["host_genera"].split(";")); o |= set(E[e]["host_orders"].split(";"))
    return len(g), len(o)
w("## T1 element classes by size (class_in_element: machinery inside the element; one vote per element)")
for key in ("class_in_element", "class_with_flank_edge"):
    w(f"### {key}")
    rows = []
    for s in SC + ["total"]:
        es = [r["element_id"] for r in ec if s == "total" or r["size_class"] == s]
        rows.append([s, len(es)] + [sum(E[e][key] == c for e in es) for c in CL])
    table(["size", "n"] + CL, rows)
w("### host lineages per class (genus-level / order-level distinct, max share of the largest genus-lineage = elements carrying it / elements of the class)")
rows = []
for c in CL:
    es = [r["element_id"] for r in ec if r["class_in_element"] == c]
    cnt = collections.Counter(g for e in es for g in E[e]["host_genera"].split(";"))
    rows.append([c, len(es), *lin(es), "%.2f (%s)" % (cnt.most_common(1)[0][1] / len(es), cnt.most_common(1)[0][0])])
table(["class", "elements", "genus lineages", "order lineages", "largest genus share"], rows)
w("### sources per class (elements with >= 1 batch record / >= 1 curated record)")
table(["class", "elements", "batch", "curated"], [[c, sum(r["class_in_element"] == c for r in ec),
      sum(r["class_in_element"] == c and "batch" in r["sources"] for r in ec), sum(r["class_in_element"] == c and "curated" in r["sources"] for r in ec)] for c in CL])
w("### machinery combinations inside the element")
c = collections.Counter(r["machinery_in_element"] for r in ec)
table(["machinery", "elements"], c.most_common())
w("### other mobility genes inside the element (T4SS/relaxase, phage, RT)")
c = collections.Counter(x for r in ec for x in r["other_mobility_in"].split(";") if x)
table(["label", "elements"], c.most_common())
w("### IS families (inside the element), element-level; an element with several families counts once in each")
c = collections.Counter(x for r in ec for x in r["IS_families_in"].split(";") if x)
rows = []
for k, v in c.most_common():
    es = [r["element_id"] for r in ec if k in r["IS_families_in"].split(";")]
    rows.append([k, v, *lin(es), "; ".join(f"{s}:{sum(E[e]['size_class'] == s for e in es)}" for s in SC if any(E[e]['size_class'] == s for e in es))])
table(["family", "elements", "genus lineages", "order lineages", "elements per size class"], rows)
w("### the 1-5 kb elements (n = %d)" % sum(r["size_class"] in ("1-2 kb", "2-5 kb") for r in ec))
sm = [r for r in ec if r["size_class"] in ("1-2 kb", "2-5 kb")]
c = collections.Counter(r["class_in_element"] for r in sm)
table(["class_in_element", "elements"], [[k, c[k]] for k in CL])
w("class_with_flank_edge (a transposase / recombinase gene within 1 kb outside the boundary counted): " + ", ".join(f"{k} {sum(r['class_with_flank_edge'] == k for r in sm)}" for k in CL)); w()
w("#### copies per genome and terminal repeats of the 1-5 kb elements (copies_small.tsv; see pattern_copies.py)")
rows = []
for c_ in CL:
    es = [r["element_id"] for r in sm if r["class_in_element"] == c_ and r["element_id"] in cp]
    if not es:
        continue
    cm = [float(cp[e]["copies_mean"]) for e in es]; tir = [int(cp[e]["TIR_k"]) for e in es]; dr = [int(cp[e]["DR_ends_k"]) for e in es]
    rows.append([c_, len(es), "%.2f" % st.mean(cm), "%.1f" % st.median(cm), sum(x >= 2 for x in cm), sum(x > 0 for x in cm), "%d (%.0f %%)" % (sum(t >= 12 for t in tir), 100 * sum(t >= 12 for t in tir) / len(es)),
                 "%d (%.0f %%)" % (sum(d >= 12 for d in dr), 100 * sum(d >= 12 for d in dr) / len(es))])
table(["class", "elements with copy data", "mean copies/genome", "median", "elements >= 2 copies", "elements >= 1 copy", "TIR >= 12 nt", "terminal DR >= 12 nt"], rows)
w("#### IS family of the 1-5 kb transposase elements: copies and length")
rows = []
for fam in sorted({x for r in sm for x in r["IS_families_in"].split(";") if x}):
    es = [r["element_id"] for r in sm if fam in r["IS_families_in"].split(";")]
    cm = [float(cp[e]["copies_mean"]) for e in es if e in cp]
    rows.append([fam, len(es), int(st.median([int(E[e]["length"]) for e in es])), ("%.2f" % st.mean(cm)) if cm else "", sum(x >= 2 for x in cm)])
table(["IS family", "elements", "median length bp", "mean copies/genome", "elements >= 2 copies"], rows)
# n records per genome for IS elements
cat = tsv(f"{CAT}/catalogue.tsv")
loci = collections.defaultdict(lambda: collections.defaultdict(set))
for r in cat:
    if r["element_id"]:
        loci[r["element_id"]][r["genome_id"]].add((r["contig"], int(r["pos"]) // 500))
w("#### polymorphic loci per genome of the 1-5 kb transposase elements (catalogue records collapsed to 500 bp windows; this counts copies Finddel saw as InDels, not all copies)")
v = [len(x) for e, d in loci.items() if E[e]["size_class"] in ("1-2 kb", "2-5 kb") and E[e]["class_in_element"] == "DDE_IS_transposase" for x in d.values()]
w(f"genome x element pairs {len(v)}; loci per pair: mean {st.mean(v):.2f}, median {st.median(v)}, max {max(v)}; pairs with >= 2 loci {sum(x >= 2 for x in v)}"); w()

w("## T2 core: families present in >= 5 elements and >= 3 genus lineages (in_element or flank_edge; presence_matrix.tsv)")
sel = [r for r in fp if int(r["n_elements_in_or_edge"]) >= 5 and int(r["n_lineages_genus"]) >= 3]
table(["family", "top Pfam", "median aa", "elements in+edge", "elements in", "frac of 538", "genus lin", "order lin", "genomes", "batch", "curated", "5-10 kb", "LSR elements", "largest lineage share", "earlier groups/lineages"],
      [[r["family"], r["top_pfam"][:40], r["median_aa"], r["n_elements_in_or_edge"], r["n_elements_in_element"], r["frac_of_538"], r["n_lineages_genus"], r["n_lineages_order"],
        r["n_genomes"], r["n_elements_batch"], r["n_elements_curated"], r["n_elements_5_10kb"], r["n_elements_LSR"], r["max_lineage_share"],
        (r["earlier_n_element_groups"] + "/" + r["earlier_n_host_lineages"]) if r["earlier_n_element_groups"] else ""] for r in sel])
w("number of families in >= 5 elements and >= 3 genus lineages: %d; families in >= 2 elements: %d" % (len(sel), len(fp)))
# presence per class
mat = {r["element_id"]: r for r in pm}
def has(e, f, strict=False):
    v = mat[e].get(f, "0")
    return v == "2" if strict else v in ("1", "2")
lsr_es = [e for e in E if E[e]["class_with_flank_edge"] == "LSR"]
w(); w("### the five earlier families in the unified set (in_element or flank_edge; 'strict' = in_element only)")
groups = {
    "all 538": list(E),
    "LSR elements (with edge)": lsr_es,
    ">= 10 kb (all)": [e for e in E if int(E[e]["length"]) >= 10000],
    ">= 10 kb LSR": [e for e in lsr_es if int(E[e]["length"]) >= 10000],
    "5-10 kb (all)": [e for e in E if E[e]["size_class"] == "5-10 kb"],
    "5-10 kb LSR": [e for e in lsr_es if E[e]["size_class"] == "5-10 kb"],
    "curated Saccharibacteria (>= 1 curated record)": [e for e in E if "curated" in E[e]["sources"]],
    "curated Saccharibacteria LSR": [e for e in lsr_es if "curated" in E[e]["sources"]],
    "batch-only (no curated record)": [e for e in E if "curated" not in E[e]["sources"]],
    "batch-only LSR": [e for e in lsr_es if "curated" not in E[e]["sources"]],
    "the 54 earlier IE (annotated_by batch_IE_protein_clusters)": [e for e in E if "batch_IE_protein_clusters" in E[e]["annotated_by"]],
}
fl = ["SF001", "SF002", "SF004", "SF006", "SF017", "SF003"]
rows = []
for g, es in groups.items():
    rows.append([g, len(es)] + ["%d (%.0f %%) / %d" % (sum(has(e, f) for e in es), 100 * sum(has(e, f) for e in es) / max(1, len(es)), sum(has(e, f, True) for e in es)) for f in fl] + ["%d genus lin" % lin(es)[0]])
table(["element set", "n"] + [f + " in+edge (%) / strict" for f in fl] + ["lineages"], rows)
w("per-lineage view: lineages (genus level) with >= 1 element carrying the family / all lineages of the set")
rows = []
for f in fl:
    def lc(es, fam):
        carriers = [e for e in es if has(e, fam)]
        return lin(carriers)[0], lin(es)[0]
    rows.append([f, FP[f]["top_pfam"] if f in FP else "", *["%d / %d" % lc(es, f) for es in (groups["all 538"], groups["LSR elements (with edge)"], groups["curated Saccharibacteria (>= 1 curated record)"], groups["the 54 earlier IE (annotated_by batch_IE_protein_clusters)"])]])
table(["family", "top Pfam", "all", "LSR elements", "curated", "54 earlier IE"], rows)
w("### earlier sv_class label (annotated elements only) against the class of this analysis")
c = collections.Counter((r["earlier_sv_class"] or "(not annotated)", r["class_in_element"]) for r in ec)
labs = sorted({k[0] for k in c})
table(["earlier sv_class"] + CL, [[l] + [c[(l, k)] for k in CL] for l in labs])
w("### Pfam-level cross-check of the recombinase and the RDF family")
sr = {r["element"] for r in prot if r["machinery_label"].startswith("LSR") and r["class"] in ("in_element", "flank_edge")}
sf1 = {r["element"] for r in prot if r["superfamily"] == "SF001" and r["class"] in ("in_element", "flank_edge")}
w(f"elements with a protein carrying the LSR rule (Pfam / propagation) in element or edge: {len(sr)}; elements with an SF001-assigned protein: {len(sf1)}; both {len(sr & sf1)}; SF001 only {sorted(sf1 - sr)[:10]}; LSR rule only {len(sr - sf1)}")
sf1p = [r for r in prot if r["superfamily"] == "SF001"]
w(f"SF001-assigned proteins {len(sf1p)}: machinery label LSR* {sum(r['machinery_label'].startswith('LSR') for r in sf1p)}, small_SR {sum(r['machinery_label']=='small_SR' for r in sf1p)}, none {sum(r['machinery_label']=='' for r in sf1p)}"); w()
h17 = {r["element"] for r in prot if r["class"] in ("in_element", "flank_edge") and 55 <= int(r["aa_len"]) <= 75 and any(x in r["pfam_all"].split(";") for x in ("HTH_17", "MerR_1", "MerR", "HTH_11"))}
sf2 = {r["element"] for r in prot if r["superfamily"] == "SF002" and r["class"] in ("in_element", "flank_edge")}
w(f"SF002 (earlier RDF family) elements {len(sf2)}; elements with a 55-75 aa HTH_17 / MerR protein (Pfam only) {len(h17)}; overlap {len(sf2 & h17)}"); w()
w("### what else is as frequent as the LSR among LSR elements (non-recombinase families, in+edge)")
rows = []
nl = len(lsr_es)
cand = []
for r in fp:
    f = r["family"]
    n_ = sum(has(e, f) for e in lsr_es)
    if n_ >= 5:
        cand.append((n_, f, r))
cand.sort(reverse=True)
for n_, f, r in cand[:25]:
    rows.append([f, r["top_pfam"][:40], r["median_aa"], n_, "%.1f %%" % (100 * n_ / nl), lin([e for e in lsr_es if has(e, f)])[0], r["n_elements_in_or_edge"]])
table(["family", "top Pfam", "median aa", f"of {nl} LSR elements", "%", "genus lineages (LSR elements)", "all elements"], rows)
# LSR prevalence itself
w(f"LSR (Pfam rule, in_element) elements: {sum(E[e]['class_in_element'] == 'LSR' for e in E)} of 538; with flank_edge {len(lsr_es)}; >= 5 kb: {sum(E[e]['class_in_element']=='LSR' and int(E[e]['length'])>=5000 for e in E)} of {sum(int(E[e]['length'])>=5000 for e in E)}"); w()

w("## T3 LSR architecture (lsr_architecture.tsv, one row per element with a serine-recombinase protein of the LSR rule; n = %d)" % len(arch))
d = [int(r["dist_LSR_to_nearest_end_nt"]) for r in arch]
w(f"distance LSR gene to nearest element end (nt; negative = the gene protrudes outside the element boundary): median {st.median(d)}, quartiles {st.quantiles(d, n=4)}, <= 100 nt {sum(x <= 100 for x in d)}, <= 1 kb {sum(x <= 1000 for x in d)}, > 1 kb {sum(x > 1000 for x in d)}"); w()
c = collections.Counter(r["LSR_orientation"] for r in arch); w("orientation: " + ", ".join(f"{k} {v}" for k, v in c.items())); w("nearest end: " + ", ".join(f"{k} {v}" for k, v in collections.Counter(r["nearest_end"] for r in arch).items())); w()
w("LSR gene class: " + ", ".join(f"{k} {v}" for k, v in collections.Counter(r["LSR_class"] for r in arch).items()) + "; LSR length (aa) median %d" % st.median([int(r["LSR_aa"]) for r in arch])); w()
w("elements with >= 2 LSR genes inside: %d" % sum(int(r["n_LSR_in_element"]) >= 2 for r in arch)); w()
w("### first gene between the end and the LSR, and first inward gene")
table(["inward neighbour", "elements"], collections.Counter(r["inward_gene_1"] for r in arch).most_common(14))
table(["genes between element end and LSR", "elements"], collections.Counter(r["gene_between_end_and_LSR"] for r in arch).most_common(8))
w("### most frequent strings (arrow '<' = transcribed toward the nearest element end, '>' inward; hyp = no Pfam / no shared family; token = SF/NF id [Pfam] for families in >= 3 elements)")
gs = tsv(f"{P}/lsr_gene_strings.tsv")
table(["kind", "string", "elements", "genus lineages"], [[r["kind"], r["string"], r["n_elements"], r["n_genus_lineages"]] for r in gs if int(r["n_elements"]) >= 3])
w("SF002 position (offset in genes inward of the LSR): " + str(collections.Counter(r["SF002"].split(";")[0] for r in arch if r["SF002"]).most_common(8))); w()
w("SF002 strand relative to the LSR: " + str(collections.Counter(r["SF002"].split(";")[1] for r in arch if r["SF002"]).most_common(3))); w()
lo = [r for r in arch if r["LOOT"]]
w(f"LOOT (RF03000, GA 46.4) within the element or 1 kb outside: {len(lo)} of {len(arch)} LSR elements; relative to the LSR: " + str(collections.Counter(r['LOOT'].split(';')[1] for r in lo).items())); w()
w("LOOT gap to LSR start (nt, LSR direction): " + str(sorted(int(r["LOOT"].split("nt")[0]) for r in lo))); w()
al = sum(1 for r in ec if r["LOOT_in_or_within_1kb"]); w(f"LOOT in any element (all classes): {al}; by class: " + str(collections.Counter(r["class_in_element"] for r in ec if r["LOOT_in_or_within_1kb"]).items())); w()
w("earlier loot label (partial scan) vs this scan: earlier non-blank " + str(sum(1 for r in ec if r["earlier_loot"])) + ", this scan " + str(al) + ", both " + str(sum(1 for r in ec if r["earlier_loot"] and r["LOOT_in_or_within_1kb"]))); w()
gi_ = "empty_groupI.tbl"
w("### size and GC")
for lab, es in (("LSR elements", [r for r in ec if r["class_with_flank_edge"] == "LSR"]), ("all elements", ec), ("IS elements", [r for r in ec if r["class_in_element"] == "DDE_IS_transposase"]), ("none", [r for r in ec if r["class_in_element"] == "none"])):
    L = [int(r["length"]) for r in es]; gd = [float(r["GC_delta"]) for r in es]
    w(f"- {lab} n={len(es)}: length median {st.median(L)} (quartiles {st.quantiles(L, n=4)}); GC element mean {st.mean([float(r['GC_element']) for r in es]):.3f}, host {st.mean([float(r['GC_host_contig']) for r in es]):.3f}, delta median {st.median(gd):+.3f} (quartiles {[round(x,3) for x in st.quantiles(gd, n=4)]}); elements with element GC below host GC: {sum(x < 0 for x in gd)}")
w()
w("## T4 integration sites (integration_sites.tsv)")
for scope in ("LSR_ge5kb", "LSR_lt5kb", "other_ge5kb", "other_lt5kb"):
    rows = [r for r in sites if r["scope"] == scope]
    c = collections.Counter(r["tRNA_junction_class"].rstrip("0123456789_bp").split("_")[0] if False else (r["tRNA_junction_class"] if not r["tRNA_junction_class"].startswith(("downstream", "upstream")) else r["tRNA_junction_class"].split("_")[0] + "_of_tRNA(<=100bp)") for r in rows)
    w(f"### {scope} (n = {len(rows)}): tRNA junction class")
    table(["class", "elements"], c.most_common())
lsr5 = [r for r in sites if r["scope"] == "LSR_ge5kb"]
w("### LSR >= 5 kb: tRNA type at the 3' end")
c = collections.Counter(r["tRNA"] for r in lsr5 if r["tRNA_junction_class"] == "3prime_end_of_tRNA")
table(["tRNA", "elements"], c.most_common(20))
w("### LSR >= 5 kb: gene at the junction when no tRNA within 100 bp")
c = collections.Counter((r["gene_at_junction"].split("(")[0] if r["gene_at_junction"].startswith("inside") else "intergenic", "YchF" if r["YchF_at_junction"] == "1" else "") for r in lsr5 if r["tRNA_junction_class"].startswith("no_tRNA"))
table(["gene context", "YchF-like start", "elements"] if False else ["context", "ychF", "elements"], [[a, b, n] for (a, b), n in c.most_common()])
w("YchF-like gene start at the junction (FeoB_N / YchF-GTPase_C, 330-400 aa, junction <= 60 nt from the start codon), all scopes: " + str(collections.Counter(r["scope"] for r in sites if r["YchF_at_junction"] == "1"))); w()
w("### att core (k_end + k_start) of LSR >= 5 kb elements vs the null (same element, flanks of a random other element)")
ac = [int(r["att_core_len"]) for r in lsr5 if r["rep_type"] != "REP"]
nm = [float(r["att_core_null_mean"]) for r in lsr5 if r["rep_type"] != "REP"]; nx = [int(r["att_core_null_max"]) for r in lsr5 if r["rep_type"] != "REP"]
w(f"INS/DEL representatives n={len(ac)}: att core distribution {sorted(collections.Counter(ac).items())}; median {st.median(ac)}; null mean {st.mean(nm):.2f}, null max per element: median {st.median(nx)}, 95th {sorted(nx)[int(0.95*len(nx))]}; elements with core > null max {sum(a > b for a, b in zip(ac, nx))}"); w()
w("att core by junction class (INS/DEL, LSR >= 5 kb): " + str({k: (len(v), st.median(v)) for k, v in {k: [int(r['att_core_len']) for r in lsr5 if r['rep_type'] != 'REP' and r['tRNA_junction_class'] == k] for k in {r['tRNA_junction_class'] for r in lsr5}}.items() if v})); w()
gi = [(r["element_id"], r["scope"], r["tRNA"], r["tRNA_len"], r["tRNA_junction_class"], r["group_I_intron_in_300bp_window"]) for r in sites if r["group_I_intron_in_300bp_window"]]
w(f"### group I intron (RF00028, Rfam GA) within the 600 bp empty-site window: {len(gi)} elements"); table(["element", "scope", "tRNA", "tRNA len", "junction class", "intron"], gi)
w("### tRNA-adjacent elements in the anticodon-loop region (any scope): " + str([(r["element_id"], r["tRNA"], r["att_interval_in_tRNA"]) for r in sites if r["tRNA_junction_class"].startswith("anticodon")])); w()
w("tRNA junction classes, all 538: " + str(collections.Counter(r["tRNA_junction_class"] if not r["tRNA_junction_class"].startswith(("downstream", "upstream")) else r["tRNA_junction_class"].split("_")[0] + "_of_tRNA" for r in sites).most_common())); w()
w("tRNA-adjacent by size class and machinery (3' end class)")
rows = []
for s in SC:
    r_ = [r for r in sites if r["size_class"] == s]
    rows.append([s, len(r_), sum(r["tRNA_junction_class"] == "3prime_end_of_tRNA" for r in r_), sum(r["tRNA_junction_class"].startswith("no_tRNA") for r in r_)])
table(["size", "elements", "junction at tRNA 3' end", "no tRNA within 100 bp"], rows)
rows = []
for c_ in CL:
    r_ = [r for r in sites if r["class_in_element"] == c_]
    rows.append([c_, len(r_), sum(r["tRNA_junction_class"] == "3prime_end_of_tRNA" for r in r_), sum(r["tRNA_junction_class"].startswith("no_tRNA") for r in r_)])
table(["class", "elements", "junction at tRNA 3' end", "no tRNA within 100 bp"], rows)
w("## T5 cargo (in-element proteins by keyword category; element-level = number of elements with >= 1 protein of the category)")
cats = list(carg[0])[4:]
rows = []
for c_ in CL:
    es = [r for r in carg if r["class_in_element"] == c_]
    if not es:
        continue
    tot = sum(int(r["n_proteins"]) for r in es)
    rows.append([c_, len(es), tot] + ["%d / %.1f %%" % (sum(int(r[k]) > 0 for r in es), 100 * sum(int(r[k]) for r in es) / max(1, tot)) for k in cats])
table(["class", "elements", "proteins"] + cats, rows)
rows = []
for s in SC:
    es = [r for r in carg if r["size_class"] == s]
    tot = sum(int(r["n_proteins"]) for r in es)
    rows.append([s, len(es), tot] + ["%d / %.1f %%" % (sum(int(r[k]) > 0 for r in es), 100 * sum(int(r[k]) for r in es) / max(1, tot)) for k in cats])
table(["size", "elements", "proteins"] + cats, rows)
open(f"{P}/report_tables.md", "w").write("\n".join(out))
print("ok", len(out))
