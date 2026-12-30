#!/usr/bin/env python
"""Recombinase class and integration site of the release InDels, step 2: classes, tRNA junction class, tables.

Reads the folder of bench/release_ie_context.py after
  hmmsearch --cut_ga  <mobility Pfam 36 subset>  context_proteins.faa  -> mob.domtbl
  hmmsearch --cut_ga  db/promge/hmm/subfamilies_all.hmm  context_proteins.faa  -> promge.domtbl
  bench/release_ie_trna.py (tRNAscan-SE -B / -A on the empty-site windows)  -> empty_trna.tsv
  hmmsearch --cut_ga  <carrier Pfam 36 families, work/carrier_names.tsv>  context_proteins.faa  -> carrier.domtbl
  bench/cpr_elements/cluster_elements.py  -> work/clusters_greedy.tsv
and applies the rules of the CPR pattern analysis unchanged (bench/cpr_elements/pattern_common.classify_protein,
pattern_classes.primary, the tRNA junction classes of pattern_arch_sites.py):
  class_in_element = first of LSR > tyrosine recombinase > small serine recombinase > DDE / IS transposase > none among
                     the genes >= 50 % inside the element; class_with_flank_edge also counts genes <= 1 kb outside.
  tRNA 3' end      = the att interval (junction placement +- the direct repeat) touches the last 3 nt of a tRNA call
                     within 100 bp of the empty-site junction.
Not applied here: the family propagation of pattern_classes.py (a protein without a Pfam hit inheriting the label of
its protein family), since no protein families were built for this set.

Carrier of an element (genes >= 50 % inside): phage_like = >= 2 of large terminase / major capsid / portal;
conjugative = a coupling protein or VirB4 plus a second conjugation gene (T4SS, relaxase); otherwise the single-gene
classes or neither.

Writes records.tsv (one row per record), elements.tsv (the representative row of every sequence cluster) and
summary_*.tsv; prints the summaries.
NOTE: the column is_representative (and the row of elements.tsv) is the SEED of the sequence cluster, chosen by the
clustering program before any survey filter. It is NOT the element's record: that is element_rep == 1 of
bench/indel_landscape_data.py (bench/element_filter.py), which every analysis of an element uses.
With a third argument, elements.tsv is also written there as ie_trna_niche_source_data.csv (the source data of
bench/plot_ie_trna_niche.py, one row per non-redundant element).
usage (env sv_bench or finddel): python release_ie_classify.py <release dir> <out dir> [<figure dir>]
"""
import collections
import csv
import re
import statistics as st
import sys

sys.path.insert(0, __file__.rsplit("/", 1)[0] + "/cpr_elements")
from pattern_common import IS3_HTH, classify_protein, size_class  # noqa: E402

REL, OUT = sys.argv[1], sys.argv[2]
W = 300
CELLULAR_TYR = {"Xer", "Cyan", "Arch1", "Candidate"}          # proMGE / Smyshlyaev 2021: cellular, not mobile
VIRION = {"terL", "capsid", "portal"}
CONJ = {"t4ss", "virb4", "t4cp", "relaxase", "relaxase_like"}
PROMGE_NAME = {"c1_n1ser": "ser_tn", "c2_n1ser": "ser_ce", "c3_n1ser": "ser_lsr", "Casposons": "cas1"}


def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


rel = {r["record_uid"]: r for r in tsv(f"{REL}/complete_indels_ge500bp.tsv")}
meta = tsv(f"{OUT}/context_meta.tsv")
pf = collections.defaultdict(set)
for line in open(f"{OUT}/mob.domtbl"):
    if line[0] != "#":
        f = line.split()
        pf[f[0]].add(f[3])
pm = {}
for line in open(f"{OUT}/promge.domtbl"):
    if line[0] != "#":
        f = line.split()
        sc = float(f[7])                                         # full-sequence score
        if f[0] not in pm or sc > pm[f[0]][1]:
            pm[f[0]] = (PROMGE_NAME.get(f[3], f[3]), sc)
genes = collections.defaultdict(list)
for g in tsv(f"{OUT}/context_genes.tsv"):
    if g["class"] != "flank":
        genes[g["rec"]].append(g)
cover = {r["rec"]: r["gene_covering_junction"] for r in tsv(f"{OUT}/empty_genes.tsv")}
trna = collections.defaultdict(list)
for t in tsv(f"{OUT}/empty_trna.tsv"):
    trna[t["rec"]].append(dict(n=int(t["n"]), b=int(t["begin"]), e=int(t["end"]), type=t["type"], codon=t["anticodon"],
                               score=float(t["score"]), ac=(int(t["ac_start"]), int(t["ac_end"]))))
# carrier genes (Pfam 36 GA, the accession sets of bench/cpr_elements/transfer_machinery.py + capsid / portal families)
ccat = {r[0]: r[2] for r in csv.reader(open(f"{OUT}/work/carrier_names.tsv"), delimiter="\t")}
carrier = collections.defaultdict(set)
for line in open(f"{OUT}/carrier.domtbl"):
    if line[0] != "#":
        f = line.split()
        carrier[f[0]].add(ccat[f[3]])
clu = {}
for r in tsv(f"{OUT}/work/clusters_greedy.tsv"):
    clu[r["name"].split("|")[-1]] = r["cluster"].split("|")[-1]
csize = collections.Counter(clu.values())


def machinery(gs):
    lsr = tyr = ssr = isf = False
    sub = []
    for g in gs:
        s_, t_, i_ = classify_protein(sorted(pf.get(g["protein"], ())), int(g["aa_len"]))
        lsr |= s_ in ("LSR", "LSR_fragment")
        ssr |= s_ == "small_SR"
        tyr |= t_
        isf |= bool(i_)
        if (s_ or t_) and g["protein"] in pm:
            sub.append(pm[g["protein"]][0])
    return lsr, tyr, ssr, isf, sub


def primary(lsr, tyr, ssr, isf):
    return "LSR" if lsr else "tyrosine_recombinase" if tyr else "small_serine_recombinase" if ssr else "DDE_IS_transposase" if isf else "none"


def trna_site(rid, jl, k_end, k_start):
    best = None
    for t in trna.get(rid, []):
        lo, hi = min(t["b"], t["e"]), max(t["b"], t["e"])
        Lt = hi - lo + 1
        plus = t["b"] < t["e"]
        pos = (jl - (lo - 1)) if plus else (hi - jl)           # tRNA nt 5' of the junction (left-normalized placement)
        a_, b_ = (pos - k_end, pos + k_start) if plus else (pos - k_start, pos + k_end)
        dist = 0 if (lo - 1 <= jl <= hi) else min(abs(lo - 1 - jl), abs(jl - hi))
        if dist > 100:
            continue
        acs, ace = t["ac"]
        if a_ <= Lt + 3 and b_ >= Lt - 3:
            cat_ = "3prime_end_of_tRNA"
        elif b_ < 0:
            cat_ = "upstream_of_tRNA"
        elif a_ > Lt + 3:
            cat_ = "downstream_of_tRNA"
        elif a_ <= ace + 2 and b_ >= acs - 2:
            cat_ = "anticodon_loop_region"
        elif a_ > ace + 2:
            cat_ = "tRNA_3prime_half_internal"
        else:
            cat_ = "tRNA_5prime_half"
        cand = dict(t=t, pos=pos, Lt=Lt, cat=cat_, dist=dist)
        if best is None or dist < best["dist"] or (dist == best["dist"] and t["score"] > best["t"]["score"]):
            best = cand
    return best


rows = []
for m in meta:
    rid, r = m["rec"], rel[m["record_uid"]]
    gin = [g for g in genes[rid] if g["class"] == "in_element"]
    ged = [g for g in genes[rid] if g["class"] == "flank_edge"]
    mi, me = machinery(gin), machinery(ged)
    k_end, k_start = int(m["k_end"]), int(m["k_start"])
    best = trna_site(rid, min(W, int(m["left_flank"])), k_end, k_start)
    subs = sorted(set(mi[4]))
    cg = set().union(*[carrier.get(g["protein"], set()) for g in gin]) if gin else set()
    cls = primary(*mi[:4])
    # a tyrosine-class element whose only tyrosine recombinases are cellular subfamilies (Xer, ...) is flagged, not reclassified
    L = int(m["element_len"])
    rows.append({
        "rec": rid, "record_uid": m["record_uid"], "dataset": r["dataset"], "habitat": r["habitat"], "host_group": r["host_group"],
        "tax_phylum": r["tax_phylum"], "tax_class": r["tax_class"], "tax_genus": r["tax_genus"], "genome_id": r["genome_id"],
        "type": m["type"], "side": m["side"], "filter": r["filter"], "length": L, "size_class": size_class(L),
        "class_in_element": cls, "class_with_flank_edge": primary(*[a or b for a, b in zip(mi[:4], me[:4])]),
        "promge_subfamilies_in": ";".join(subs),
        "cellular_tyrosine_only": int(cls == "tyrosine_recombinase" and bool(subs) and set(subs) <= CELLULAR_TYR),
        "n_genes_in": len(gin),
        "virion_genes_in": ";".join(sorted(cg & VIRION)), "conjugation_genes_in": ";".join(sorted(cg & CONJ)),
        "carrier": ("phage_like" if len(cg & VIRION) >= 2 else "conjugative" if (cg & {"t4cp", "virb4"}) and len(cg & CONJ) >= 2
                    else "virion_gene_only" if cg & VIRION else "conjugation_gene_only" if cg & CONJ else "neither"),
        "tRNA": f"tRNA-{best['t']['type']}({best['t']['codon']})" if best else "",
        "tRNA_junction_class": best["cat"] if best else "no_tRNA_within_100bp",
        "junction_offset_from_tRNA_3prime_end": (best["pos"] - best["Lt"]) if best else "",
        "gene_covering_junction": cover.get(rid, ""),
        "k_end": k_end, "k_start": k_start, "att_core_len": k_end + k_start, "att_core_null_max": m["null_max"],
        "findel_sv_class": r["sv_class"], "cluster": clu[rid], "is_representative": int(clu[rid] == rid), "cluster_records": csize[clu[rid]],
    })
cols = list(rows[0])
for fn, sel in (("records.tsv", rows), ("elements.tsv", [x for x in rows if x["is_representative"]])):
    with open(f"{OUT}/{fn}", "w") as o:
        o.write("\t".join(cols) + "\n")
        for x in sel:
            o.write("\t".join(str(x[c]) for c in cols) + "\n")
el = [x for x in rows if x["is_representative"]]
if len(sys.argv) > 3:
    import os
    os.makedirs(sys.argv[3], exist_ok=True)
    with open(f"{sys.argv[3]}/ie_trna_niche_source_data.csv", "w", newline="") as o:
        w = csv.writer(o)
        w.writerow(cols)
        for x in el:
            w.writerow([x[c] for c in cols])
print(f"records {len(rows)}, non-redundant elements (greedy sequence clusters) {len(el)}")

CL = ["LSR", "tyrosine_recombinase", "small_serine_recombinase", "DDE_IS_transposase", "none"]


def summary(fn, key, sel, title):
    grp = collections.defaultdict(list)
    for x in sel:
        grp[x[key]].append(x)
    hdr = [key, "n"] + [f"{c}" for c in CL] + [f"{c}_at_tRNA_3prime_end" for c in CL] + ["LSR_att_core_median", "tyrosine_att_core_median"]
    out = []
    for k, v in sorted(grp.items(), key=lambda kv: -len(kv[1])):
        by = {c: [x for x in v if x["class_in_element"] == c] for c in CL}
        row = [k, len(v)] + [len(by[c]) for c in CL] + [sum(x["tRNA_junction_class"] == "3prime_end_of_tRNA" for x in by[c]) for c in CL]
        for c in ("LSR", "tyrosine_recombinase"):
            ac = [x["att_core_len"] for x in by[c] if x["type"] != "REP"]
            row.append(st.median(ac) if ac else "")
        out.append(row)
    with open(f"{OUT}/{fn}", "w") as o:
        o.write("\t".join(hdr) + "\n")
        for row in out:
            o.write("\t".join(str(c) for c in row) + "\n")
    print(f"\n## {title} ({fn})")
    print("\t".join(hdr))
    for row in out[:25]:
        print("\t".join(str(c) for c in row))


summary("summary_host_group_all.tsv", "host_group", el, "elements >= 1 kb by host group")
summary("summary_host_group_ge2kb.tsv", "host_group", [x for x in el if x["length"] > 2000], "elements > 2 kb by host group")
summary("summary_host_group_ge5kb.tsv", "host_group", [x for x in el if x["length"] >= 5000], "elements >= 5 kb by host group")
summary("summary_phylum_ge5kb.tsv", "tax_phylum", [x for x in el if x["length"] >= 5000], "elements >= 5 kb by phylum")
summary("summary_habitat_ge5kb.tsv", "habitat", [x for x in el if x["length"] >= 5000 and x["host_group"] == "bacteria (other)"], "bacteria (other), elements >= 5 kb by habitat")
summary("summary_host_group_ge5kb_records.tsv", "host_group", [x for x in rows if x["length"] >= 5000], "RECORDS >= 5 kb by host group (no dedup)")
print("\n## proMGE subfamily of the in-element recombinases, elements >= 5 kb (host group, class, subfamily: n)")
c = collections.Counter()
for x in el:
    if x["length"] >= 5000 and x["class_in_element"] in CL[:3]:
        for s in (x["promge_subfamilies_in"].split(";") if x["promge_subfamilies_in"] else ["(no proMGE hit)"]):
            c[(x["host_group"], x["class_in_element"], s)] += 1
for k, v in sorted(c.items(), key=lambda kv: (kv[0][0], kv[0][1], -kv[1])):
    print("\t".join(k), v, sep="\t")
