#!/usr/bin/env python
"""Statistics on the host genes the InDels interrupt (tables of bench/indel_target_genes_data.py; shuai 2026-11-15).

Unit = a SITE: the records of one genome with the same form and the same vcf_pos (the alleles of one insertion point)
are one site; the site takes the mobility class of its first-ranked record (recombinase > transposase > none) and the
highest gene_disrupted_freq. Replacements (REP with >= 50 bp on both sides) have no element-absent haplotype and are
in no table but targets_annotated.tsv.

Written into <out dir>:
  targets_annotated.tsv        targets.tsv + site id, gene family (mmseqs 90 % / 80 %), KO + definition (KOfam), Pfam
                               domains, COG category / eggNOG description / name; the same for the gene downstream of an
                               `upstream` (5' side, <= 150 bp) junction
  in_gene_observed_expected.tsv  per set x habitat x form x mobility class (and the pooled rows): sites, sites inside
                               a gene, expected = sum of the genomes' coding fractions, ratio, two-sided P (Poisson-
                               binomial; exact up to 3,000 sites, normal above); the same for `upstream`
  parallel_targets.tsv         gene families hit at >= 2 different sites (a site inside a family = positions within
                               4 codons of each other, counted from the stop codon), separately for the sites with a
                               mobility gene and without one; the one-genome test of bench/infant_active_events.py:
                               k sites in one gene of L bp among the n gene-internal sites of the genome, coding C bp,
                               P(Binomial(n, L / C) >= k), Bonferroni over the genes of the genome
  ko_recurrence.tsv            KOs hit (sites with a mobility gene) in >= 2 gene families: families, sites, genera
  hydrogenase_methane_targets.tsv  targets and upstream genes whose KO definition / Pfam names a hydrogenase or a
                               step of methane metabolism (to be read by eye: the pattern is wide)
  cog_categories.tsv           COG category of the interrupted genes per habitat (sites with a mobility gene), counts
usage: python bench/indel_target_genes_stats.py <out dir>      (env sv_bench or finddel; seconds)
"""
import collections
import csv
import math
import os
import re
import sys

import numpy as np

OUT = sys.argv[1]
W = f"{OUT}/work"
MOB_RANK = ["LSR", "tyrosine_recombinase", "small_serine_recombinase", "DDE_IS_transposase", "none"]
CLASS = {"LSR": "recombinase", "tyrosine_recombinase": "recombinase", "small_serine_recombinase": "recombinase",
         "DDE_IS_transposase": "transposase only", "none": "no mobility gene"}
CODON_TOL = 4
HM_KO = re.compile(r"(?<![Dd]e)hydrogenase|methyl-coenzyme M|[Mm]ethane|[Mm]ethanol|heterodisulfide|tetrahydromethanopterin|"
                   r"methanofuran|F420|coenzyme M\b|coenzyme B\b|corrinoid|[Mm]ethylamine")
HM_PF = re.compile(r"^(NiFeSe_Hases|Oxidored_q6|NiFe_hyd|NiFe-hyd|Fe_hyd|HypA|HupF_HypC|HypD|HycI|HupH_C|MCR_|Mtr[A-H]$|MtrH|"
                   r"FwdE|Fwd[A-D]|MMO|Monooxygenase_B|AMO$|Pmo|HdrB|FrhB|Coenzyme_F420|F420|Methyltransf_MtaB|MtmB|MttB|MtbB)")
csv.field_size_limit(10 ** 9)


def tsv(fn):
    return list(csv.DictReader(open(fn), delimiter="\t")) if os.path.exists(fn) else []


def pb_two_sided(ps, k):
    """Two-sided P of k successes among independent trials with probabilities ps."""
    n, mu = len(ps), float(np.sum(ps))
    if n == 0:
        return float("nan")
    if n > 3000:
        sd = math.sqrt(float(np.sum(ps * (1 - ps))))
        return math.erfc(abs(k - mu) / sd / math.sqrt(2)) if sd else 1.0
    pmf = np.zeros(n + 1)
    pmf[0] = 1.0
    for i, p in enumerate(ps):
        pmf[1:i + 2] = pmf[1:i + 2] * (1 - p) + pmf[:i + 1] * p
        pmf[0] *= 1 - p
    return float(min(1.0, pmf[pmf <= pmf[k] * (1 + 1e-9)].sum()))


# ---------------------------------------------------------------- annotation of the proteins
fam = {r["protein"]: r["family"] for r in tsv(f"{W}/families.tsv")}
ko = {}
for r in tsv(f"{W}/kofam.tsv"):
    if r["protein"] not in ko or float(r["score"]) > float(ko[r["protein"]]["score"]):
        ko[r["protein"]] = r
pf = collections.defaultdict(list)
for r in tsv(f"{W}/pfam.tsv"):
    pf[r["protein"]].append((int(r["env_from"]), r["pfam"]))
pf = {p: ";".join(dict.fromkeys(n for _, n in sorted(v))) for p, v in pf.items()}
emap = {}
fn = f"{W}/emapper.emapper.annotations"
if os.path.exists(fn):
    for line in open(fn):
        if line.startswith("#query"):
            hdr = line[1:].rstrip("\n").split("\t")
        elif line[0] != "#":
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            emap[r["query"]] = r
print(f"annotation: families {len(fam):,} proteins, KO {len(ko):,}, Pfam {len(pf):,}, eggNOG {len(emap):,}")


def annot(p, pre):
    e = emap.get(p, {})
    k = ko.get(p, {})
    return {f"{pre}family": fam.get(p, ""), f"{pre}ko": k.get("ko", ""), f"{pre}ko_definition": k.get("definition", ""),
            f"{pre}pfam": pf.get(p, ""), f"{pre}cog_category": e.get("COG_category", "").replace("-", ""),
            f"{pre}name": "" if e.get("Preferred_name", "-") == "-" else e["Preferred_name"],
            f"{pre}description": "" if e.get("Description", "-") == "-" else e["Description"]}


genome = {r["genome_id"]: r for r in tsv(f"{OUT}/genomes.tsv")}
rows = tsv(f"{OUT}/targets.tsv")
site_no = {}
for r in rows:
    r["site"] = "" if r["form"] == "replacement" else f"S{site_no.setdefault((r['genome_id'], r['form'], r['vcf_pos']), len(site_no) + 1):05d}"
    r.update(annot(r["target_protein"], "target_"))
    r.update(annot(r["upstream_protein"], "upstream_"))
cols = list(rows[0])
with open(f"{OUT}/targets_annotated.tsv", "w") as fo:
    fo.write("\t".join(cols) + "\n")
    for r in rows:
        fo.write("\t".join(str(r[c]) for c in cols) + "\n")

# ---------------------------------------------------------------- sites
sites = {}
for r in rows:
    if not r["site"]:
        continue
    s = sites.get(r["site"])
    if s is None or MOB_RANK.index(r["mobility_gene"]) < MOB_RANK.index(s["mobility_gene"]):
        keep = dict(r)
        if s:
            keep["gene_disrupted_freq"] = max(s["gene_disrupted_freq"], r["gene_disrupted_freq"], key=float)
            keep["records"] = s["records"] + [r["record_uid"]]
        else:
            keep["records"] = [r["record_uid"]]
        sites[r["site"]] = keep
    else:
        s["gene_disrupted_freq"] = max(s["gene_disrupted_freq"], r["gene_disrupted_freq"], key=float)
        s["records"].append(r["record_uid"])
S = list(sites.values())
for s in S:
    s["class"] = CLASS[s["mobility_gene"]]
print(f"records {len(rows):,}: replacements {sum(r['form'] == 'replacement' for r in rows):,}, with an element-absent haplotype "
      f"{sum(r['form'] != 'replacement' for r in rows):,} = {len(S):,} sites")

# ---------------------------------------------------------------- observed against expected
strata = collections.defaultdict(list)
for s in S:
    for key in {(s["set"], "all", "all", "all"), (s["set"], "all", "all", s["class"]), (s["set"], "all", s["form"], s["class"]),
                (s["set"], s["habitat"], "all", "all"), (s["set"], s["habitat"], "all", s["class"]),
                (s["set"], s["habitat"], s["form"], s["class"])}:
        strata[key].append(s)
order = {"all": 0, "transposase only": 1, "recombinase": 2, "no mobility gene": 3, "insertion": 1, "deletion": 2}
oe = []
with open(f"{OUT}/in_gene_observed_expected.tsv", "w") as fo:
    fo.write("set\thabitat\tform\tclass\tsites\tgenomes\tin_gene\tin_gene_expected\tin_gene_ratio\tin_gene_p\tin_gene_internal\t"
             "upstream\tupstream_expected\tupstream_ratio\tupstream_p\tintergenic_other\t"
             "upstream_share_of_intergenic\tupstream_share_of_intergenic_expected\tupstream_given_intergenic_p\n")
    for key in sorted(strata, key=lambda k: (k[0] != "survey", k[1] != "all", k[1], order[k[2]], order[k[3]])):
        v = strata[key]
        pc = np.array([float(genome[s["genome_id"]]["coding_fraction"]) for s in v])
        pu = np.array([float(genome[s["genome_id"]]["upstream_fraction"]) for s in v])
        k_in = sum(s["location"] == "in_gene" for s in v)
        k_up = sum(s["location"] == "upstream" for s in v)
        row = [*key, len(v), len({s["genome_id"] for s in v}), k_in, f"{pc.sum():.1f}", f"{k_in / pc.sum():.3f}", f"{pb_two_sided(pc, k_in):.3g}",
               sum(s["location"] == "in_gene" and s["zone"] == "internal" for s in v), k_up, f"{pu.sum():.1f}",
               f"{k_up / pu.sum():.3f}" if pu.sum() else "", f"{pb_two_sided(pu, k_up):.3g}", len(v) - k_in - k_up]
        # is the 5' side of a gene preferred beyond the preference for intergenic sequence? among the intergenic sites
        # the chance of `upstream` is the genome's upstream_fraction / (1 - coding_fraction)
        inter = [s for s in v if s["location"] != "in_gene"]
        pg = np.array([float(genome[s["genome_id"]]["upstream_fraction"]) / (1 - float(genome[s["genome_id"]]["coding_fraction"])) for s in inter])
        row += [f"{k_up / len(inter):.3f}" if inter else "", f"{pg.mean():.3f}" if inter else "", f"{pb_two_sided(pg, k_up):.3g}"]
        fo.write("\t".join(map(str, row)) + "\n")
        oe.append(row)
print("\nset / habitat / form / class: sites, in gene observed / expected (ratio, P), upstream observed / expected (ratio, P)")
for r in oe:
    if r[2] == "all" and (r[1] == "all" or r[3] == "all" or r[3] == "transposase only"):
        print(f"  {r[0]:7s} {r[1]:17s} {r[3]:17s} {r[4]:6,d}  in gene {r[6]:5,d} / {r[7]:>7s} ({r[8]}, P {r[9]})   upstream {r[11]:5,d} / {r[12]:>6s} ({r[13]}, P {r[14]}); of the intergenic sites {r[16]} upstream, {r[17]} expected (P {r[18]})")

# ---------------------------------------------------------------- parallel targets
ingene = [s for s in S if s["location"] == "in_gene" and s["target_family"]]
by_fam = collections.defaultdict(list)
for s in ingene:
    s["codon_from_stop"] = int(s["to_stop_nt"]) // 3
    by_fam[s["target_family"]].append(s)
for f, v in by_fam.items():                    # a family site: positions within CODON_TOL codons (single linkage)
    v.sort(key=lambda s: s["codon_from_stop"])
    n, last = 0, None
    for s in v:
        if last is None or s["codon_from_stop"] - last > CODON_TOL:
            n += 1
        last = s["codon_from_stop"]
        s["family_site"] = f"{f}:{n}"


def binom_tail(n, p, k):
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1))


par = []
for scope, pick in (("mobility gene", lambda s: s["class"] != "no mobility gene"), ("no mobility gene", lambda s: s["class"] == "no mobility gene")):
    sel = [s for s in ingene if pick(s)]
    n_g = collections.Counter()
    for g, _ in {(s["genome_id"], s["family_site"]) for s in sel}:
        n_g[g] += 1
    fam_sel = collections.defaultdict(list)
    for s in sel:
        fam_sel[s["target_family"]].append(s)
    for f, v in fam_sel.items():
        fs = {s["family_site"] for s in v}
        if len(fs) < 2:
            continue
        per_g = collections.Counter(g for g, _ in {(s["genome_id"], s["family_site"]) for s in v})
        # The family is tested in the genome that holds most of its sites. Several genomes can tie at that number, and
        # their p differ (other gene length, other number of gene-internal sites): the tie is settled by the LARGEST p
        # (conservative), then by the genome id. Before 2026-11-20 it was `per_g.most_common(1)` over a set, so the pick
        # followed the string hash seed and the number of significant families changed from run to run.
        k = max(per_g.values())

        def p_in(g):
            L = max(int(s["gene_nt"]) for s in v if s["genome_id"] == g)
            return binom_tail(n_g[g], L / int(genome[g]["coding_bp"]), k) if k >= 2 else float("nan")
        p, g = max((p_in(g), g) for g in sorted(per_g) if per_g[g] == k) if k >= 2 else (float("nan"), min(
            g for g in per_g if per_g[g] == k))
        a = v[0]
        par.append(dict(scope=scope, family=f, ko=a["target_ko"], ko_definition=a["target_ko_definition"], name=a["target_name"],
                        description=a["target_description"], pfam=a["target_pfam"], sites=len(fs), genome_sites=len(v),
                        genomes=len({s["genome_id"] for s in v}), samples=len({s["sample"] for s in v}),
                        species=";".join(sorted({s["tax_species"] or s["tax_genus"] or s["tax_phylum"] for s in v})),
                        habitats=";".join(sorted({s["habitat"] for s in v})), max_sites_in_one_genome=k, that_genome=g,
                        gene_internal_sites_of_that_genome=n_g[g], p_one_genome=f"{p:.3g}",
                        p_bonferroni=f"{min(1.0, p * int(genome[g]['genes'])):.3g}",
                        max_gene_disrupted_freq=max(float(s["gene_disrupted_freq"]) for s in v),
                        classes=";".join(sorted({s["mobility_gene"] for s in v})), forms=";".join(sorted({s["form"] for s in v})),
                        records=";".join(r for s in v for r in s["records"])))
par.sort(key=lambda r: (r["scope"] != "mobility gene", -r["sites"], -r["genomes"]))
with open(f"{OUT}/parallel_targets.tsv", "w") as fo:
    if par:
        fo.write("\t".join(par[0]) + "\n")
        for r in par:
            fo.write("\t".join(str(x) for x in r.values()) + "\n")
for scope in ("mobility gene", "no mobility gene"):
    v = [r for r in par if r["scope"] == scope]
    sig = [r for r in v if r["p_bonferroni"] != "nan" and float(r["p_bonferroni"]) < 0.05]
    print(f"\nparallel targets, sites with {scope}: {len(v)} families with >= 2 sites, {len(sig)} with Bonferroni p < 0.05 in one genome, "
          f"{sum(r['genomes'] >= 2 for r in v)} hit in >= 2 genomes")
    for r in v[:25]:
        print(f"  {r['sites']} sites / {r['genomes']} genomes / {r['samples']} samples  p_bonf {r['p_bonferroni']:>8s}  {r['ko'] or '-':7s} "
              f"{(r['name'] or '-'):8s} {(r['ko_definition'] or r['description'] or r['pfam'] or 'no annotation')[:60]:60s} {r['species'][:40]}  [{r['habitats']}]")

# ---------------------------------------------------------------- KO recurrence across families
kr = collections.defaultdict(list)
for s in ingene:
    if s["class"] != "no mobility gene" and s["target_ko"]:
        kr[s["target_ko"]].append(s)
with open(f"{OUT}/ko_recurrence.tsv", "w") as fo:
    fo.write("ko\tdefinition\tfamilies\tfamily_sites\tgenomes\tgenera\thabitats\tclasses\n")
    for k, v in sorted(kr.items(), key=lambda kv: -len({s["target_family"] for s in kv[1]})):
        if len({s["target_family"] for s in v}) >= 2:
            fo.write("\t".join(map(str, [k, v[0]["target_ko_definition"], len({s["target_family"] for s in v}), len({s["family_site"] for s in v}),
                                         len({s["genome_id"] for s in v}), ";".join(sorted({s["tax_genus"] or s["tax_phylum"] for s in v})),
                                         ";".join(sorted({s["habitat"] for s in v})), ";".join(sorted({s["mobility_gene"] for s in v}))])) + "\n")

# ---------------------------------------------------------------- hydrogenase / methane
with open(f"{OUT}/hydrogenase_methane_targets.tsv", "w") as fo:
    hc = ["record_uid", "set", "habitat", "tax_phylum", "tax_genus", "type", "form", "element_bp", "mobility_gene", "af", "gene_disrupted_freq",
          "location", "zone", "gene_nt", "from_start_nt", "upstream_dist"]
    fo.write("\t".join(hc + ["hit_gene", "ko", "ko_definition", "pfam", "name", "description"]) + "\n")
    n_hm = 0
    for r in rows:
        for pre in ("target_", "upstream_"):
            if HM_KO.search(r[pre + "ko_definition"]) or any(HM_PF.search(x) for x in r[pre + "pfam"].split(";") if x):
                n_hm += 1
                fo.write("\t".join([str(r[c]) for c in hc] + [pre.rstrip("_"), r[pre + "ko"], r[pre + "ko_definition"], r[pre + "pfam"],
                                                              r[pre + "name"], r[pre + "description"]]) + "\n")
print(f"\nhydrogenase / methane pattern: {n_hm} target or upstream genes (hydrogenase_methane_targets.tsv)")

# ---------------------------------------------------------------- COG categories
cog = collections.Counter()
for s in ingene:
    if s["class"] != "no mobility gene":
        for c in (list(s["target_cog_category"]) or ["none"]):
            cog[(s["set"], s["habitat"], c)] += 1
with open(f"{OUT}/cog_categories.tsv", "w") as fo:
    fo.write("set\thabitat\tcog_category\tsites\n")
    for k, n in sorted(cog.items()):
        fo.write("\t".join(map(str, [*k, n])) + "\n")
n_t = [s for s in ingene if s["class"] != "no mobility gene"]
print(f"interrupted genes (sites with a mobility gene): {len(n_t):,}; with a KO {sum(bool(s['target_ko']) for s in n_t):,}, "
      f"a Pfam domain {sum(bool(s['target_pfam']) for s in n_t):,}, a COG category {sum(bool(s['target_cog_category']) for s in n_t):,}")
