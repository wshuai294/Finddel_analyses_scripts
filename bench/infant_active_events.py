#!/usr/bin/env python
"""The structural changes that happened inside the lineages of the infant gut genomes: same-strain InDels (shuai 2026-11-15).

A same-strain record = a complete InDel whose supporting reads carry < 5e-4 substitutions per base in the flanks
(bench/infant_indel_flank_divergence.py; > 500 bp away from every record): the reads differ from the genome by the event only, so
the event happened inside this lineage (in either direction: the genome may carry the new or the old form). Records of a diverged
strain (>= 1e-3) are differences older than the population and are not used here.

Input: release/complete_indels_2026-11-11 (dataset human, PASS), release/infant_indel_mechanism_2026-11-13 (mechanism_records.tsv:
recombinase class, breakpoint signature, strain call, circle), release/infant_enrichment_2026-11-13/work (genome genes, families,
KOfam, eggNOG-mapper), the subject of every sample (NICU: NANO_<batch>_INF<infant>_<k>G1; TIPS: TIPS_<child>_<visit>).

Tables in <out dir>:
  events.tsv          one row per same-strain record: subject, genome, species, class, type, signature, AF, support, circle, the
                      transposase Pfam families on the element, and the TARGET of an insertion = the genome gene that holds the
                      insertion point (INS, and REP with < 50 bp removed), with its family, KO and description; `site_key` = family
                      and position inside the gene (codon), the identity of an insertion site across genomes
  genome_rates.tsv    one row per genome: depth, records, same-strain records by class, sum of their AF (= the mean number of
                      events by which one cell differs from the genome), per Mb
  species_rates.tsv   the same summed per GTDB species (genomes, subjects)
  parallel_targets.tsv  gene families hit by same-strain insertions at >= 2 different sites (sites, genomes, subjects); the one-genome
                      test counts the sites inside ONE gene (a family can have several copies in a genome, e.g. an IS transposase)
  active_elements.tsv   same-strain records with a tyrosine / serine recombinase, with the circle evidence
With <fig dir> the source data of bench/plot_infant_active_events.py are written there: infant_active_events_source_data.csv (one
row per same-strain record), infant_active_events_genomes.csv (one row per genome) and infant_active_events_loci.csv (the genes and
the insertions of the loci drawn: LOCI, five of the parallel targets, chosen for display; parallel_targets.tsv holds all of them).
usage: python bench/infant_active_events.py <out dir> [<fig dir>]     (env finddel)
"""
import collections
import csv
import glob
import math
import os
import re
import sys

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
ROOT = "/groups/banfield/projects/multienv/findel"
REL = f"{ROOT}/release/complete_indels_2026-11-11"
MECH = f"{ROOT}/release/infant_indel_mechanism_2026-11-13/mechanism_records.tsv"
ENR = f"{ROOT}/release/infant_enrichment_2026-11-13"
DATASETS = f"{ROOT}/public/datasets.tsv"
# three TIPS samples whose run name carries no child id (memory reference-tips-cohort-phenotype: by sequencing movie; asthma_17 by
# elimination only)
TIPS_EXTRA = {"asthma_6": ("208075159", "1Mo"), "asthma_16": ("210173216", "1Mo"), "asthma_17": ("211245247", "12Mo")}
TNP = re.compile(r"DDE|Tnp|rve|Transposase|^IS\d|MULE|Y1_Tnp|Y2_Tnp|HTH_21|HTH_23|HTH_28|HTH_29|HTH_38|LZ_Tnp|zf-IS66|TniB|TniQ", re.I)
CL = ["LSR", "tyrosine_recombinase", "small_serine_recombinase", "DDE_IS_transposase", "none", "lt1kb"]
csv.field_size_limit(10 ** 9)


def tsv(fn):
    return csv.DictReader(open(fn), delimiter="\t")


# ---------------------------------------------------------------- subjects
subject = {}
for r in tsv(DATASETS):
    s = r["sample"]
    m = re.match(r"NANO_(\d+)_(INF|MAT)(\d+)_(\d+)G1", r["runs"])
    t = re.match(r"TIPS_(\d+)_(\d+Mo)", r["runs"])
    if m:
        subject[s] = (("NICU_" if m.group(2) == "INF" else "NICU_mother_") + m.group(3), m.group(4), "NICU")
    elif t:
        subject[s] = ("TIPS_" + t.group(1), t.group(2), "TIPS")
for s, (c, v) in TIPS_EXTRA.items():
    subject.setdefault(s, ("TIPS_" + c, v, "TIPS"))

# ---------------------------------------------------------------- records
rel = {r["record_uid"]: r for r in tsv(REL + "/complete_indels_ge500bp.tsv") if r["dataset"] == "human" and r["filter"] == "PASS"}
genomes = {r["genome_id"]: r for r in tsv(REL + "/genomes.tsv") if r["dataset"] == "human"}
mech = {}
for r in tsv(MECH):  # one row per record: a REP takes the side whose class ranks first
    if r["record_uid"] not in mech or CL.index(r["class"]) < CL.index(mech[r["record_uid"]]["class"]):
        mech[r["record_uid"]] = r

# ---------------------------------------------------------------- genes and families
fam_of = {r["protein"]: r["family"] for r in tsv(f"{ENR}/work/families.tsv")}
fam = {r["family"]: r for r in tsv(f"{ENR}/families.tsv")}
pfam = {}
for fn in glob.glob(f"{ENR}/work/emapper_*.emapper.annotations"):
    for l in open(fn):
        if l[0] != "#":
            f = l.rstrip("\n").split("\t")
            pfam[f[0]] = f[20]
ggenes = collections.defaultdict(list)  # genome -> [(start, end, strand, family)] sorted
for r in tsv(f"{ENR}/work/genome_genes.tsv"):
    ggenes[r["genome_id"]].append((int(r["start"]), int(r["end"]), r["strand"], fam_of[r["protein"]]))
el_fams = collections.defaultdict(list)  # record -> families of its complete genes
for r in tsv(f"{ENR}/work/indel_genes.tsv"):
    if r["used"] == "1":
        el_fams[r["record_uid"]].append(fam_of[r["protein"]])


def describe(f):
    x = fam.get(f, {})
    return (x.get("ko", ""), x.get("ko_definition", "") or x.get("eggnog_name_description", ""))


def target(g, pos):
    """the gene of genome g that holds the insertion point between pos and pos + 1 -> (family, codon, gene length in codons)"""
    for s, e, strand, f in ggenes[g]:
        if s <= pos and pos + 1 <= e:
            off = (pos - s + 1) if strand == "+" else (e - pos)
            return f, off // 3, (e - s + 1) // 3, s
    return None


# ---------------------------------------------------------------- events
events = []
for uid, m in mech.items():
    if m["reads"] != "same_strain":
        continue
    r = rel[uid]
    g = r["genome_id"]
    sub, visit, cohort = subject.get(r["sample"], (r["sample"], "", ""))
    tn = sorted({p for f in el_fams.get(uid, []) for p in pfam.get(f, "").split(",") if TNP.search(p)})
    ev = dict(record_uid=uid, cohort=cohort, subject=sub, visit=visit, sample=r["sample"], genome_id=g, tax_genus=r["tax_genus"], tax_species=r["tax_species"] or g,
              type=r["type"], start=r["start"], end=r["end"], removed_bp=r["removed_bp"], inserted_bp=r["inserted_bp"], element_bp=r["event_bp"], af=r["af"],
              support=r["support"], **{"class": m["class"]}, signature=m["signature"], repeat_bp=m["repeat_bp"], circular=m["circular"], svclass=m["svclass"],
              sv_class=r["sv_class"], flank_sub_rate=m["flank_sub_rate"], n_genes=len(el_fams.get(uid, [])), transposase_pfam=";".join(tn),
              target_family="", target_ko="", target_description="", target_codon="", target_gene_codons="", site_key="", target_gene="")
    if r["type"] == "INS" or (r["type"] == "REP" and int(r["removed_bp"]) < 50):
        t = target(g, int(r["start"]) if r["type"] == "INS" else int(r["start"]) - 1)
        if t:
            ko, d = describe(t[0])
            ev.update(target_family=t[0], target_ko=ko, target_description=d, target_codon=t[1], target_gene_codons=t[2], site_key=f"{t[0]}:{t[1]}", target_gene=f"{g}:{t[3]}")
        else:
            ev.update(target_family="intergenic")
    events.append(ev)
with open(f"{OUT}/events.tsv", "w") as fo:
    w = csv.DictWriter(fo, list(events[0]), delimiter="\t")
    w.writeheader()
    w.writerows(events)

# ---------------------------------------------------------------- rates
GROUP = {"LSR": "recombinase", "tyrosine_recombinase": "recombinase", "small_serine_recombinase": "recombinase", "DDE_IS_transposase": "IS", "none": "none", "lt1kb": "lt1kb"}
by_g = collections.defaultdict(list)
for e in events:
    by_g[e["genome_id"]].append(e)
all_g = collections.Counter(r["genome_id"] for r in rel.values())
strain_g = collections.defaultdict(collections.Counter)
for uid, m in mech.items():
    strain_g[rel[uid]["genome_id"]][m["reads"]] += 1
rows = []
for g, x in genomes.items():
    ev = by_g.get(g, [])
    mb = int(x["genome_length"]) / 1e6
    sub, visit, cohort = subject.get(x["sample"], (x["sample"], "", ""))
    row = dict(genome_id=g, cohort=cohort, subject=sub, visit=visit, sample=x["sample"], tax_genus=x["tax_genus"], tax_species=x["tax_species"] or g, genome_mb=f"{mb:.3f}",
               depth=x["depth_used"], records=all_g.get(g, 0), other_strain=strain_g[g]["other_strain"], strain_unknown=strain_g[g]["unknown"] + strain_g[g]["intermediate"],
               same_strain=len(ev))
    for c in ("IS", "recombinase", "none", "lt1kb"):
        row[f"same_{c}"] = sum(GROUP[e["class"]] == c for e in ev)
    row["same_af_ge0.05"] = sum(float(e["af"]) >= 0.05 for e in ev)
    row["same_sum_af"] = f"{sum(float(e['af']) for e in ev):.3f}"
    row["same_per_mb"] = f"{len(ev) / mb:.3f}"
    row["same_sum_af_per_mb"] = f"{sum(float(e['af']) for e in ev) / mb:.4f}"
    rows.append(row)
with open(f"{OUT}/genome_rates.tsv", "w") as fo:
    w = csv.DictWriter(fo, list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
sp = collections.defaultdict(list)
for r in rows:
    sp[r["tax_species"]].append(r)
with open(f"{OUT}/species_rates.tsv", "w") as fo:
    cols = ["tax_species", "genomes", "subjects", "total_mb", "median_depth", "records", "same_strain", "same_IS", "same_recombinase", "same_none", "same_lt1kb", "same_af_ge0.05",
            "same_sum_af", "same_per_mb", "same_sum_af_per_mb"]
    fo.write("\t".join(cols) + "\n")
    for s, v in sorted(sp.items(), key=lambda kv: -sum(r["same_strain"] for r in kv[1])):
        mb = sum(float(r["genome_mb"]) for r in v)
        d = sorted(float(r["depth"]) for r in v)
        tot = {c: sum(float(r[c]) for r in v) for c in cols[5:13]}
        fo.write("\t".join([s, str(len(v)), str(len({r["subject"] for r in v})), f"{mb:.2f}", f"{d[len(d) // 2]:.1f}"] + [f"{tot[c]:g}" for c in cols[5:13]]
                           + [f"{tot['same_strain'] / mb:.3f}", f"{tot['same_sum_af'] / mb:.4f}"]) + "\n")

# ---------------------------------------------------------------- parallel insertion targets
# test inside one genome: n = the genome's same-strain insertion sites inside genes, k of them in one gene of L bp, C = the coding
# bp of the genome; p = P(Binomial(n, L / C) >= k), Bonferroni over the genes of the genome. A uniform target choice is the null:
# an IS with a target sequence preference can repeat a gene without selection, so the p-value ranks, it does not prove selection.
coding = {g: sum(e - s + 1 for s, e, _, _ in v) for g, v in ggenes.items()}
n_in_gene = collections.Counter()
for g_, k in {(e["genome_id"], e["site_key"]) for e in events if e["site_key"]}:
    n_in_gene[g_] += 1


def binom_tail(n, p, k):
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1))


tg = collections.defaultdict(list)
for e in events:
    if e["target_family"] not in ("", "intergenic"):
        tg[e["target_family"]].append(e)
with open(f"{OUT}/parallel_targets.tsv", "w") as fo:
    fo.write("family\tko\tdescription\tinsertions\tsites\tgenomes\tsubjects\tspecies\tmax_sites_in_one_gene\tthat_genome\tinsertion_sites_in_genes_of_that_genome\t"
             "p_one_genome\tp_bonferroni\tmax_af\tclasses\ttransposases\trecords\n")
    for f, v in sorted(tg.items(), key=lambda kv: (-len({e["site_key"] for e in kv[1]}), -len({e["subject"] for e in kv[1]}))):
        sites = {e["site_key"] for e in v}
        if len(sites) < 2:
            continue
        per_g = collections.Counter()
        for tgene, k in {(e["target_gene"], e["site_key"]) for e in v}:  # per GENE: a family can have several copies in a genome
            per_g[tgene] += 1
        tgene, k = per_g.most_common(1)[0]
        g_ = tgene.rsplit(":", 1)[0]
        L = 3 * max(int(float(e["target_gene_codons"])) for e in v if e["target_gene"] == tgene)
        pv = binom_tail(n_in_gene[g_], L / coding[g_], k) if k >= 2 else float("nan")
        ko, d = describe(f)
        fo.write("\t".join([f, ko, d, str(len(v)), str(len(sites)), str(len({e["genome_id"] for e in v})), str(len({e["subject"] for e in v})),
                            ";".join(sorted({e["tax_species"] for e in v})), str(k), g_, str(n_in_gene[g_]), f"{pv:.3g}", f"{min(pv * len(ggenes[g_]), 1):.3g}",
                            f"{max(float(e['af']) for e in v):.3f}", ";".join(sorted({e["class"] for e in v})),
                            ";".join(sorted({e["transposase_pfam"] for e in v if e["transposase_pfam"]})), ";".join(e["record_uid"] for e in v)]) + "\n")

# ---------------------------------------------------------------- active recombinase elements
with open(f"{OUT}/active_elements.tsv", "w") as fo:
    cols = ["record_uid", "subject", "visit", "tax_species", "class", "type", "element_bp", "n_genes", "af", "support", "signature", "repeat_bp", "circular", "sv_class"]
    fo.write("\t".join(cols) + "\n")
    for e in sorted(events, key=lambda e: -int(e["element_bp"])):
        if GROUP[e["class"]] == "recombinase":
            fo.write("\t".join(str(e[c]) for c in cols) + "\n")
# ---------------------------------------------------------------- figure source data
# (label, target families, genomes): the genes within FLANK bp of the insertions are drawn
LOCI = [("LacI-family regulator", {"F0262564"}), ("uvrY (BarA / UvrY two-component regulator)", {"F0258661"}),
        ("yfiR / yfiN (YfiBNR c-di-GMP system)", {"F0246029", "F0246028"}), ("capsule locus, cpsB / cpsE", {"F0055000", "F0226188"}), ("lacY (lactose permease)", {"F0253021"})]
TARGET_NAME = {"F0262564": "lacI family", "F0258661": "uvrY", "F0246029": "yfiR", "F0246028": "yfiN", "F0055000": "cpsB", "F0226188": "cpsE", "F0253021": "lacY"}
FLANK = 3500
if len(sys.argv) > 2:
    FIG = sys.argv[2]
    os.makedirs(FIG, exist_ok=True)
    for name, table in (("source_data", events), ("genomes", rows)):
        with open(f"{FIG}/infant_active_events_{name}.csv", "w") as fo:
            w = csv.DictWriter(fo, list(table[0]))
            w.writeheader()
            w.writerows(table)
    with open(f"{FIG}/infant_active_events_loci.csv", "w") as fo:
        w = csv.writer(fo)
        w.writerow(["locus", "genome_id", "subject", "visit", "tax_species", "row", "start", "end", "strand", "family", "is_target", "label", "description", "record_uid", "af",
                    "support", "element_bp", "transposase_pfam"])
        for label, fams in LOCI:
            for g in sorted({e["genome_id"] for e in events if e["target_family"] in fams}):
                ins = [e for e in events if e["genome_id"] == g and e["target_family"] in fams]
                lo, hi = min(int(e["start"]) for e in ins) - FLANK, max(int(e["start"]) for e in ins) + FLANK
                head = [label, g, ins[0]["subject"], ins[0]["visit"], ins[0]["tax_species"]]
                for s_, e_, strand, f in ggenes[g]:
                    if e_ >= lo and s_ <= hi:
                        ko, d = describe(f)
                        nm = TARGET_NAME.get(f) or fam.get(f, {}).get("eggnog_name_description", "").split("|")[0]
                        w.writerow(head + ["gene", s_, e_, strand, f, int(f in fams), nm, d, "", "", "", "", ""])
                for e in ins:
                    w.writerow(head + ["insertion", e["start"], e["start"], "", e["target_family"], 1, "", "", e["record_uid"], e["af"], e["support"], e["element_bp"],
                                       e["transposase_pfam"]])
n = collections.Counter((GROUP[e["class"]], e["type"]) for e in events)
print("same-strain records", len(events), dict(n))
print("subjects", len({e["subject"] for e in events}), "genomes", len(by_g), "species", len({e["tax_species"] for e in events}))
