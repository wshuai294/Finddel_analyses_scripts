#!/usr/bin/env python
"""What the elements carry besides their mobility gene: resistance, virulence, defence, toxin-antitoxin, metabolism, transport
(shuai 2026-11-18: "我想问有多少带有耐药性基因", "还有什么，比如virulence gene，之类的").

Elements = the non-redundant elements of Figure 2 (panel_b_events.csv: set == survey, element_rep == 1), as in
bench/element_amg_stats.py. One flag per element and category; a gene may fall into several categories, the categories are
not exclusive and are not a partition of the genes.

Category            source (all on the sequences / proteins of release complete_indels_2026-11-16)
  antibiotic_resistance   AMRFinderPlus 4.2.7 (db 2026-08-07.1, --plus), Type AMR; protein mode (BLASTP + HMM) on the pyrodigal proteins and
                      nucleotide mode (translated) on the sequences, a record side counts with either
  metal_resistance    AMRFinderPlus Type STRESS / METAL
  biocide_resistance  AMRFinderPlus STRESS / BIOCIDE
  heat_resistance     AMRFinderPlus STRESS / HEAT
  virulence           AMRFinderPlus Type VIRULENCE, or VFDB core set A (proteins, downloaded 2026-11-18 into <out dir>/work/vfdb;
                      diamond blastp --very-sensitive, best hit at >= 80 % identity over >= 80 % of both proteins: a known
                      virulence factor of a close relative, not a remote homologue). abricate (2018 build) is not used: its
                      seqret step never ends on this FASTA.
  antiviral_defence   gene of a PADLOC v2.0.0 system (DMS_other = lone methyltransferases and PDC-* candidates are not counted);
                      old records from bench/indel_function_matrix_data.py, new records from <out dir>/work/padloc_delta
  toxin_antitoxin     KOfam KO of the toxin-antitoxin part of KEGG BRITE ko02048
  secretion           KOfam KO of BRITE ko02044 Secretion system (conjugative T4SS genes are in here too: the carrier column says so)
  transport           KOfam KO in BRITE 02000 Transporters or B 09131 Membrane transport
  metabolism          KOfam KO in a KEGG 09100 Metabolism map (bench/metabolism_indel_data.py); metabolism_not_own_use as in
                      bench/element_amg_stats.py (read from its element table)

Output in <out dir>: element_cargo_elements.tsv (one row per non-redundant element), element_cargo_genes.tsv (one row per hit),
element_cargo_summary.tsv (elements with the category, by group), element_cargo_all_records.tsv (every record, not deduplicated).
usage: python bench/element_cargo_stats.py <out dir> [<panel_b_events.csv>]     (env finddel)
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
REL = f"{ROOT}/release/complete_indels_2026-11-20/complete_indels_ge500bp.tsv"
IE = f"{ROOT}/release/indel_mobility_gene_2026-11-20_sides"
MET = f"{ROOT}/release/metabolism_indels_2026-11-16"
AMG = f"{ROOT}/release/element_amg_2026-11-20/element_amg_elements.tsv"
AMR = f"{ROOT}/release/arg_indels_2026-11-18/work"
PADLOC_OLD = f"{ROOT}/bench/figures/indel_function_matrix/work"
W = f"{OUT}/work"
CATS = ["antibiotic_resistance", "metal_resistance", "biocide_resistance", "heat_resistance", "virulence", "antiviral_defence",
        "toxin_antitoxin", "secretion", "transport", "metabolism", "metabolism_not_own_use"]
AMR_CAT = {("AMR", "AMR"): "antibiotic_resistance", ("AMR", "POINT"): "antibiotic_resistance", ("STRESS", "METAL"): "metal_resistance",
           ("STRESS", "BIOCIDE"): "biocide_resistance", ("STRESS", "HEAT"): "heat_resistance", ("STRESS", "ACID"): "acid_resistance",
           ("VIRULENCE", "VIRULENCE"): "virulence", ("VIRULENCE", "ANTIGEN"): "virulence"}
VF_ID, VF_COV = 80.0, 80.0
csv.field_size_limit(10 ** 9)


def tsv(fn, delim="\t"):
    return list(csv.DictReader(open(fn), delimiter=delim))


def seq_key(seq, types):
    """<record_uid> or <record_uid>|removed / |inserted -> (record_uid, side)."""
    uid = seq.rsplit("|", 1)[0] if seq.count("|") == 2 else seq
    if uid not in types:      # a record of the older release that is not in this one (the asthma cohort, excluded 2026-11-20)
        return None
    if seq.count("|") == 2:
        return tuple(seq.rsplit("|", 1))
    return seq, "removed" if types[seq] == "DEL" else "inserted"


def brite_kos(fn, top=None):
    """KOs of a BRITE .keg file; top = a regex on the A line (the section), None = the whole file."""
    kos, a = set(), ""
    for l in open(fn):
        if l.startswith("A"):
            a = re.sub(r"<[^>]+>", "", l[1:]).strip()
        m = re.match(r"[B-E]\s+(K\d{5})\s", l)
        if m and (top is None or re.search(top, a)):
            kos.add(m.group(1))
    return kos


def main():
    types = {r["record_uid"]: r["type"] for r in tsv(REL)}
    hits = []  # (key, category, source, symbol, name, protein or position)

    for r in tsv(f"{AMR}/amrfinder_prot.tsv"):
        cat = AMR_CAT[(r["Type"], r["Subtype"])]
        p = r["Protein id"]
        hits.append((seq_key(p.rsplit("_", 1)[0], types), cat, f"AMRFinderPlus protein {r['Method']}", r["Element symbol"],
                     f"{r['Element name']} [{r['Class']}]" if r["Class"] != "NA" else r["Element name"], p))
    for r in tsv(f"{AMR}/amrfinder_nucl.tsv"):
        cat = AMR_CAT[(r["Type"], r["Subtype"])]
        hits.append((seq_key(r["Contig id"], types), cat, f"AMRFinderPlus nucleotide {r['Method']}", r["Element symbol"],
                     f"{r['Element name']} [{r['Class']}]" if r["Class"] != "NA" else r["Element name"], f"{r['Start']}-{r['Stop']}"))
    for l in open(f"{W}/vfdb_diamond.tsv"):  # qseqid sseqid pident length qlen slen qcovhsp scovhsp evalue bitscore stitle
        f = l.rstrip("\n").split("\t")
        if float(f[2]) >= VF_ID and float(f[6]) >= VF_COV and float(f[7]) >= VF_COV:
            m = re.match(r"\S+ \((.+?)\) (.*)", f[10])
            hits.append((seq_key(f[0].rsplit("_", 1)[0], types), "virulence", f"VFDB setA diamond {f[2]} % id", m.group(1), m.group(2), f[0]))
    for idmap, pad in ((f"{PADLOC_OLD}/idmap.tsv", f"{PADLOC_OLD}/padloc_out/all_padloc.csv"),
                       (f"{W}/delta_idmap.tsv", f"{W}/padloc_delta/delta_padloc.csv")):
        idm = dict(l.split() for l in open(idmap))
        for r in csv.DictReader(open(pad)):
            if r["system"] == "DMS_other" or r["system"].startswith("PDC-"):
                continue
            c, i = r["target.name"].rsplit("_", 1)
            hits.append((seq_key(idm[c], types), "antiviral_defence", "PADLOC", r["system"], r["protein.name"], f"{idm[c]}_{i}"))

    place = collections.defaultdict(set)  # ko -> {(A, B, C)} of ko00001
    a = b = c = ""
    for l in open(f"{MET}/work/ko/ko00001.keg"):
        if l.startswith("A"):
            a = l[1:].strip()
        elif l.startswith("B  "):
            b = l[3:].strip()
        elif l.startswith("C    "):
            c = l[5:].strip()
        elif l.startswith("D      "):
            place[l.split()[1]].add((a[:5], b[:5], c[:5]))
    ta, sec = brite_kos(f"{W}/ko/ko02048.keg", "Toxin-antitoxin"), brite_kos(f"{W}/ko/ko02044.keg")
    defn = {r["knum"]: r["definition"] for r in tsv("/shared/db/kegg/kofam/latest/metadata/ko_list")}
    best = {}
    for r in tsv(f"{MET}/work/kofam_hits.tsv"):
        s = float(r["score"])
        if r["protein"] not in best or s > best[r["protein"]][1]:
            best[r["protein"]] = (r["ko"], s)
    for p, (ko, s) in best.items():
        key = seq_key(p.rsplit("_", 1)[0], types)
        if ko in ta:
            hits.append((key, "toxin_antitoxin", "KOfam / BRITE ko02048", ko, defn[ko], p))
        if ko in sec:
            hits.append((key, "secretion", "KOfam / BRITE ko02044", ko, defn[ko], p))
        if any(c == "02000" or b == "09131" for a, b, c in place[ko]):
            hits.append((key, "transport", "KOfam / BRITE 02000 or 09131", ko, defn[ko], p))
    for g in tsv(f"{MET}/metabolism_indel_genes.tsv"):
        hits.append((seq_key(g["protein"].rsplit("_", 1)[0], types), "metabolism", "KOfam / KEGG 09100", g["ko"], g["definition"], g["protein"]))

    hits = [h for h in hits if h[0] is not None]  # the lookups were made on release 2026-11-16: keep this release's records only
    by_key = collections.defaultdict(lambda: collections.defaultdict(list))
    for key, cat, src, sym, name, where in hits:
        by_key[key][cat].append((src, sym, name, where))
    amg = {(r["record_uid"], r["side"]): r for r in tsv(AMG)}
    ie = {(r["record_uid"], r["side"]): r for r in tsv(f"{IE}/records.tsv")}
    reps = [e for e in tsv(EV, ",") if e["set"] == "survey" and e["element_rep"] == "1"]
    rows, grows = [], []
    for e in reps:
        key = (e["record_uid"], e["side"])
        r = ie[key]
        row = dict(element=e["element"], record_uid=e["record_uid"], side=e["side"], dataset=e["dataset"], habitat=e["habitat"],
                   host_group=e["host_group"], tax_phylum=r["tax_phylum"], tax_genus=r["tax_genus"], type=e["type"], af=e["af"],
                   element_bp=e["element_bp"], n_genes_in=e["n_genes_in"], mobility_gene=e["mobility_gene"],
                   sv_class=r["findel_sv_class"] or "not annotated", carrier=r["carrier"], cluster_records=r["cluster_records"])
        for cat in CATS:
            if cat == "metabolism_not_own_use":
                row[cat] = int(int(amg[key]["n_candidate_genes"]) > 0)
                continue
            hs = by_key.get(key, {}).get(cat, [])
            # one gene found by both AMRFinderPlus modes is one gene: count the distinct symbols
            row[cat] = len({h[1] for h in hs})
            row[cat + "_genes"] = "; ".join(sorted({h[1] for h in hs}))
            grows += [dict(element=e["element"], record_uid=e["record_uid"], side=e["side"], habitat=e["habitat"], host_group=e["host_group"],
                           tax_genus=r["tax_genus"], element_bp=e["element_bp"], mobility_gene=e["mobility_gene"], sv_class=row["sv_class"],
                           carrier=r["carrier"], category=cat, source=h[0], symbol=h[1], name=h[2], protein_or_position=h[3]) for h in hs]
        row["any_resistance_or_virulence"] = int(any(row[c] for c in CATS[:5]))
        rows.append(row)
    for fn, rs in (("element_cargo_elements.tsv", rows), ("element_cargo_genes.tsv", grows)):
        with open(f"{OUT}/{fn}", "w") as fo:
            w = csv.DictWriter(fo, list(rs[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rs)

    def line(by, level, rs):
        d = dict(by=by, level=level, elements=len(rs))
        for cat in CATS:
            n = sum(int(r[cat]) > 0 for r in rs)
            d[cat] = n
            d["pct_" + cat] = f"{100 * n / len(rs):.1f}"
        return d

    summ = [line("all", "all non-redundant elements", rows)]
    for by in ("mobility_gene", "sv_class", "carrier", "host_group", "habitat"):
        groups = collections.defaultdict(list)
        for r in rows:
            groups[r[by]].append(r)
        summ += [line(by, k, v) for k, v in sorted(groups.items(), key=lambda kv: -len(kv[1]))]
    with open(f"{OUT}/element_cargo_summary.tsv", "w") as fo:
        w = csv.DictWriter(fo, list(summ[0]), delimiter="\t")
        w.writeheader()
        w.writerows(summ)

    # every record of the release (a REP = its two sides together), not deduplicated
    rel = tsv(REL)
    with open(f"{OUT}/element_cargo_all_records.tsv", "w") as fo:
        fo.write("set\trecords\t" + "\t".join(CATS[:-1]) + "\n")
        for name, rs in (("all records of the release", rel), ("phage genomes (dataset phage)", [r for r in rel if r["dataset"] == "phage"]),
                         ("mock + isolate", [r for r in rel if r["dataset"] in ("mock", "isolate")]),
                         ("survey genomes", [r for r in rel if r["dataset"] not in ("phage", "mock", "isolate")])):
            n = [sum(any(by_key.get((r["record_uid"], s), {}).get(cat) for s in ("removed", "inserted")) for r in rs) for cat in CATS[:-1]]
            fo.write(f"{name}\t{len(rs)}\t" + "\t".join(map(str, n)) + "\n")

    short = ["ARG", "metal", "biocide", "heat", "virul", "defence", "TA", "secr", "transp", "metab", "metab*"]
    print(f"{'group':<44}{'n':>6}" + "".join(f"{s:>8}" for s in short))
    for d in summ:
        print(f"{(d['by'] + ': ' + d['level'])[:43]:<44}{d['elements']:>6}" + "".join(f"{d[c]:>8}" for c in CATS))
    print(open(f"{OUT}/element_cargo_all_records.tsv").read())
    for cat in CATS[:5]:
        sym = collections.Counter()
        for r in rows:
            sym.update(filter(None, r[cat + "_genes"].split("; ")))
        print(cat, "| elements per gene:", dict(sym.most_common(25)))
    pad = collections.Counter()
    for r in rows:
        pad.update(filter(None, r["antiviral_defence_genes"].split("; ")))
    print("antiviral_defence | elements per system:", dict(pad.most_common(20)))


main()
