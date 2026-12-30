#!/usr/bin/env python
"""How many of the elements carry an auxiliary metabolic gene (shuai 2026-11-18: "在我们找到的元件里面，多少带有AMG？").

Elements = the non-redundant elements of Figure 2 (panel_b_events.csv: set == survey, element_rep == 1; an element = a complete
InDel >= 500 bp with a mobility gene inside, one per sequence cluster). Metabolism genes = bench/metabolism_indel_data.py on the
same release (KOfam at each KO's own threshold, KO in a pathway map of KEGG 09100 Metabolism, R-M methyltransferases out).

Three nested definitions, because "AMG" is a phage term and the answer depends on which one is meant:
  metabolism      >= 1 gene with a KO in a KEGG metabolism map (any element)
  candidate       the same without the genes whose pathway maps are ONLY those of nucleotide metabolism, glycan biosynthesis
                  (the two groups a phage needs for its own replication / host-surface work, the usual exclusions of AMG
                  curation) or map 00983 "Drug metabolism - other enzymes" (KEGG files the nucleotide-salvage enzymes there
                  a second time: dUTPase, cytidine deaminase; judged by category, 11 prophage dUTPases counted as AMGs)
  phage AMG       a candidate gene in a phage element (finddel annotate class prophage / phage_satellite, or >= 2 virion genes =
                  carrier phage_like). The element ends are read-defined junctions, so "inside the phage" needs no flank rule.
  flanked         a phage AMG with a virion hallmark hit (terL / portal / capsid, the only virion profiles of carrier.hmm) on
                  BOTH sides of it inside the element: the DRAM-v idea of an auxiliary score, far too strict with three
                  hallmark genes (morons sit at the element ends, outside the packaging-head module); reported, not the answer
Gene coordinates of the two sources are the same axis (1 = first base of the element sequence; checked on release 2026-11-11:
47,477 of 56,885 genes identical, the rest are the edge genes that the context call extends into the flank).

Output in <out dir>: element_amg_elements.tsv (one row per non-redundant element), element_amg_genes.tsv (one row per metabolism
gene of those elements), element_amg_summary.tsv (the counts by mobility gene / class / carrier / host group / habitat),
element_amg_ko.tsv (KOs by number of elements), element_amg_all_records.tsv (the three sets of records: survey, phage genomes, all).
usage: python bench/element_amg_stats.py <out dir> [<panel_b_events.csv>]     (env finddel)
"""
import collections
import csv
import os
import re
import sys

OUT = sys.argv[1]
ROOT = "/groups/banfield/projects/multienv/findel"
EV = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                         "figures/paper_final/fig2_indel_landscape/source_data/panel_b_events.csv")
IE = f"{ROOT}/release/indel_mobility_gene_2026-11-20_sides"
REL = f"{ROOT}/release/complete_indels_2026-11-20/complete_indels_ge500bp.tsv"
MET = f"{ROOT}/release/metabolism_indels_2026-11-16"
OWN_USE = ("09104", "09107")  # KEGG B classes: Nucleotide metabolism, Glycan biosynthesis and metabolism
OWN_USE_MAPS = {"00983 Drug metabolism - other enzymes"}
PHAGE_CLASS = {"prophage", "phage_satellite"}
VIRION = {"terL", "portal", "capsid"}
csv.field_size_limit(10 ** 9)
os.makedirs(OUT, exist_ok=True)


def tsv(fn, delim="\t"):
    return list(csv.DictReader(open(fn), delimiter=delim))


def own_use_maps():
    """The pathway maps (as written in metabolism_indel_genes.tsv) of the OWN_USE classes of ko00001.keg, plus OWN_USE_MAPS."""
    maps, b = set(OWN_USE_MAPS), ""
    for l in open(f"{MET}/work/ko/ko00001.keg"):
        if l.startswith("B  "):
            b = l[3:].strip()
        elif l.startswith("C    ") and b.startswith(OWN_USE):
            maps.add(re.sub(r"\s*\[(PATH|BR):.*\]$", "", l[5:].strip()))
    return maps


def main():
    own = own_use_maps()
    ie = {(r["record_uid"], r["side"]): r for r in tsv(f"{IE}/records.tsv")}
    events = tsv(EV, ",")
    reps = [e for e in events if e["set"] == "survey" and e["element_rep"] == "1"]
    # virion-gene hits (carrier.domtbl, the names of work/carrier_names.tsv that are not conjugation genes) on the element axis
    names = {l.split("\t")[0]: l.rstrip("\n").split("\t")[2] for l in open(f"{IE}/work/carrier_names.tsv")}
    vir_prot = collections.defaultdict(set)
    for l in open(f"{IE}/carrier.domtbl"):
        if l[0] != "#":
            f = l.split()
            if names.get(f[3]) in VIRION:
                vir_prot[f[0]].add(names[f[3]])
    vir_pos = collections.defaultdict(list)  # rec -> [(mid, gene name)]
    for r in tsv(f"{IE}/context_genes.tsv"):
        if r["class"] == "in_element" and r["protein"] in vir_prot:
            vir_pos[r["rec"]].append(((int(r["start"]) + int(r["end"])) / 2, "/".join(sorted(vir_prot[r["protein"]]))))
    genes = collections.defaultdict(list)
    for g in tsv(f"{MET}/metabolism_indel_genes.tsv"):
        side = g["side"] or ("removed" if g["type"] == "DEL" else "inserted")
        genes[(g["record_uid"], side)].append(g)

    rows, grows = [], []
    for e in reps:
        key = (e["record_uid"], e["side"])
        r = ie[key]
        phage = r["findel_sv_class"] in PHAGE_CLASS or r["carrier"] == "phage_like"
        vp = vir_pos.get(r["rec"], [])
        n_cand = n_amg = n_fl = 0
        for g in genes.get(key, []):
            cand = not set(g["kegg_pathways"].split("; ")) <= own
            mid = (int(g["start"]) + int(g["end"])) / 2
            left, right = [n for p, n in vp if p < int(g["start"])], [n for p, n in vp if p > int(g["end"])]
            flanked = bool(left and right)
            amg = cand and phage
            n_cand += cand
            n_amg += amg
            n_fl += amg and flanked
            grows.append(dict(element=e["element"], record_uid=e["record_uid"], side=e["side"], habitat=e["habitat"], host_group=e["host_group"],
                              tax_phylum=g["tax_phylum"], tax_genus=g["tax_genus"], element_bp=e["element_bp"], mobility_gene=e["mobility_gene"],
                              sv_class=r["findel_sv_class"], carrier=r["carrier"], protein=g["protein"], start=g["start"], end=g["end"], strand=g["strand"],
                              rel_pos=f"{mid / max(1, int(e['element_bp'])):.2f}", ko=g["ko"], definition=g["definition"],
                              kegg_categories=g["kegg_categories"], kegg_pathways=g["kegg_pathways"], score=g["score"], candidate=int(cand),
                              phage_element=int(phage), virion_genes_left=len(left), virion_genes_right=len(right), phage_amg=int(amg), phage_amg_flanked=int(amg and flanked)))
        ng = len(genes.get(key, []))
        rows.append(dict(element=e["element"], record_uid=e["record_uid"], side=e["side"], dataset=e["dataset"], habitat=e["habitat"],
                         host_group=e["host_group"], tax_phylum=r["tax_phylum"], type=e["type"], filter=e["filter"], af=e["af"], element_bp=e["element_bp"],
                         n_genes_in=e["n_genes_in"], mobility_gene=e["mobility_gene"], sv_class=r["findel_sv_class"] or "not annotated",
                         carrier=r["carrier"], virion_genes_in=r["virion_genes_in"], phage_element=int(phage), cluster_records=r["cluster_records"],
                         n_metabolism_genes=ng, n_candidate_genes=n_cand, n_phage_amg=n_amg, n_phage_amg_flanked=n_fl,
                         metabolism_genes="; ".join(f"{g['ko']} {g['definition']}" for g in genes.get(key, []))))
    for fn, rs in (("element_amg_elements.tsv", rows), ("element_amg_genes.tsv", grows)):
        with open(f"{OUT}/{fn}", "w") as fo:
            w = csv.DictWriter(fo, list(rs[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rs)

    def line(by, level, rs):
        n = len(rs)
        m, c, a, f = (sum(int(r[k]) > 0 for r in rs) for k in ("n_metabolism_genes", "n_candidate_genes", "n_phage_amg", "n_phage_amg_flanked"))
        return dict(by=by, level=level, elements=n, with_metabolism_gene=m, pct_metabolism=f"{100 * m / n:.1f}", with_candidate_gene=c,
                    pct_candidate=f"{100 * c / n:.1f}", with_phage_amg=a, pct_phage_amg=f"{100 * a / n:.1f}", with_flanked_phage_amg=f,
                    median_bp=sorted(int(r["element_bp"]) for r in rs)[n // 2])

    summ = [line("all", "all non-redundant elements", rows), line("phage_element", "phage elements (class prophage / satellite or >= 2 virion genes)",
                                                                     [r for r in rows if r["phage_element"]])]
    for by in ("mobility_gene", "sv_class", "carrier", "host_group", "habitat"):
        groups = collections.defaultdict(list)
        for r in rows:
            groups[r[by]].append(r)
        summ += [line(by, k, v) for k, v in sorted(groups.items(), key=lambda kv: -len(kv[1]))]
    for lo, hi in ((500, 2000), (2000, 5000), (5000, 10000), (10000, 20000), (20000, 50000), (50000, 10 ** 9)):
        rs = [r for r in rows if lo <= int(r["element_bp"]) < hi]
        if rs:
            summ.append(line("element_bp", f"{lo}-{hi if hi < 10 ** 9 else ''}", rs))
    with open(f"{OUT}/element_amg_summary.tsv", "w") as fo:
        w = csv.DictWriter(fo, list(summ[0]), delimiter="\t")
        w.writeheader()
        w.writerows(summ)

    ko = collections.defaultdict(lambda: [set(), set(), set(), "", ""])
    for g in grows:
        k = ko[g["ko"]]
        k[0].add(g["element"])
        if g["candidate"]:
            k[1].add(g["element"])
        if g["phage_amg"]:
            k[2].add(g["element"])
        k[3], k[4] = g["definition"], g["kegg_categories"]
    with open(f"{OUT}/element_amg_ko.tsv", "w") as fo:
        fo.write("ko\tdefinition\tkegg_categories\telements\tcandidate_elements\tphage_amg_elements\n")
        for k, v in sorted(ko.items(), key=lambda kv: -len(kv[1][0])):
            fo.write(f"{k}\t{v[3]}\t{v[4]}\t{len(v[0])}\t{len(v[1])}\t{len(v[2])}\n")

    # every record of the release, whatever is inside (not deduplicated): the survey genomes, the phage genomes, all
    # (the lookup table was made on release 2026-11-16: only the records of the current release, the asthma cohort is out)
    uids = {r["record_uid"] for r in tsv(REL)}
    allr = [r for r in tsv(f"{MET}/metabolism_all_records.tsv") if r["record_uid"] in uids]
    gene_maps = collections.defaultdict(list)
    for (uid, side), gs in genes.items():
        gene_maps[uid] += [set(g["kegg_pathways"].split("; ")) for g in gs]
    with open(f"{OUT}/element_amg_all_records.tsv", "w") as fo:
        fo.write("set\trecords\twith_cds\twith_metabolism_gene\tpct\twith_candidate_gene\tpct_candidate\n")
        for name, rs in (("all records of the release", allr), ("phage genomes (dataset phage)", [r for r in allr if r["dataset"] == "phage"]),
                         ("prokaryote genomes without mock / isolate", [r for r in allr if r["dataset"] not in ("phage", "mock", "isolate")])):
            m = sum(int(r["n_metabolism_genes"]) > 0 for r in rs)
            c = sum(any(not ms <= own for ms in gene_maps.get(r["record_uid"], [])) for r in rs)
            fo.write(f"{name}\t{len(rs)}\t{sum(int(r['n_cds']) > 0 for r in rs)}\t{m}\t{100 * m / len(rs):.1f}\t{c}\t{100 * c / len(rs):.1f}\n")
    for fn in ("element_amg_summary.tsv", "element_amg_all_records.tsv"):
        print(f"== {OUT}/{fn}")
        print(open(f"{OUT}/{fn}").read())
    cats = collections.Counter(c for g in grows for c in g["kegg_categories"].split("; "))
    print("metabolism genes on the elements:", len(grows), "| by KEGG category:", dict(cats.most_common()))


main()
