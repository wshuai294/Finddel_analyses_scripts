#!/usr/bin/env python
"""Data step of Fig_omni and of its supplementary figures Fig_omni_supp1 and Fig_omni_supp2 (paper_final_v2, 2026-12-07 / 12-08):
the large genes of the complete Omnitrophota genomes vary in length within populations.

Size terms (shuai 2026-12-07, after West-Roberts et al. 2023, bioRxiv, DOI 10.1101/2023.11.21.568195): a gene longer than
30,000 bp (10,000 aa) is LARGE, a gene of at least 90,000 bp (>= 30,000 aa) is GIANT. The figures are about the ten large genes
of the seven complete genomes (four of them giant). Complete genomes only: nothing of a linear contig is read here.

Everything the plots need is written to <fig dir>/source_data/ (bench/plot_fig_omni.py), to <supp dir>/source_data/
(bench/plot_fig_omni_supp1.py) and to <supp2 dir>/source_data/ (bench/plot_fig_omni.py --part supp2); the plot scripts read ONLY
those folders. All coordinates 1-based closed (aa and bp). Inputs are
the tables of the four analyses of 2026-12-07 under /groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-12-07_complete/
(frame_test, repeat_architecture, orthologs, verify; scripts bench/omni_complete_*.py, reports
ladder/reports/omni_complete_*_2026-12-07.md), the gene tables of omnitrophota_giant/2026-11-20 and the tables of two earlier figures
(g00802 protein, findel_DEL_13).

Main figure
 a  Sites per Mb of coding sequence in large genes and in all other genes, three classes (in frame and not a mobile element, frame
    broken and not a mobile element, mobile element). frame_test/union_sites.tsv with the exclusions of the table EXCLUSIONS below
    (also written to the source data); the coding sequence of each class from the gene tables. Exact Poisson 95 % intervals of the
    rates, exact conditional (binomial) two-sided test and Clopper-Pearson interval of the rate ratio. A class with no site gets
    the upper end of the same exact interval as an upper limit.
 b  The in-frame sites of the large genes = the sites counted in panel a (four loci): three add units to a tandem array of the
    gene, one adds a sequence that is no copy of any array. Per locus the gene (its TRF arrays), the reference allele and one row
    per variant allele with its reads, AF and audit verdict; a Finddel insert is aligned to the unit here (edlib), and the part of
    it that is not a copy of the unit is marked.
 c  susan2_1125_C: findel_DEL_64 (836,781-869,974, 33,194 bp) inside the multi-domain large gene g00802 (+, 824,360-870,796,
    15,478 aa).
    Since 2026-12-08 (shuai: "panel a 去除中间两个例子，放在附件") the main figure draws two of the four loci of this panel (the
    column drawn_in of the loci table) and the other two are supplementary figure 2, whose tables are the rows of those loci.
    The same day (shuai: "去除added deleted 等标注，只是difference，我们不知道是insertion还是deletion"): which allele is the older
    one is not known, so a box that one allele has and the other lacks is a DIFFERENCE between the alleles (kinds "differing
    unit", "differing sequence ..."), not an added or a lost one. The signed columns (units_changed, event_bp) stay relative to
    the reference allele, which is only the allele of the assembly.
    Since 2026-12-08 (shuai: "why not mark domain in a?") the genes of this panel carry their protein domains and TM helices like
    the gene of the deletion map: the Pfam 36 hits of omnitrophota_giant/2026-11-20/pfam_giant_domains.tsv (hmmsearch --cut_ga on
    the proteins of at least 2,000 aa) and tmhmm on the protein (run here once, kept in <2026-12-07_complete>/tm_helices/).
 structure (panel c of the figure since 2026-12-15; the letters a, b, c above are the old ones, see MAIN_PANEL)
    The predicted structure of g00802 at the breakpoint of findel_DEL_64 in the short and in the long protein. The input is one
    PDF of three renders handed over by shuai (omnitrophota_giant/2026-12-15_g00802_breakpoint_structure/): short protein, the
    two superimposed, long protein. The superimposed render is not drawn (shuai 2026-12-15: "去掉中间的叠加图，只留左右两张").
    Since 2026-12-17 the table b_images.csv (c_images.csv until the same day's "主图 panel a 放进附件") also gives the residues of g00802 each render shows (short 4,001-4,151, long 4,001-4,245,
    stated by shuai; asserted against alt_aa and the breakpoint), which panel b of the figure frames.
    Main figure since 2026-12-17 (3), shuai "主图 panel a 放进附件": TWO panels, a = the deletion map of g00802 (tables a_*, formerly b_*),
    b = the structure renders (tables b_*, formerly c_*). The allele maps (the old panel a, loci 1-4) are tables of supplementary figure 2 only:
    ALL four loci with the column drawn_in ("supplementary figure 2" for loci 1, 2, 3; "not drawn" for locus 4, g00965), the field lists of the
    old panel-a tables; the plot draws the loci with drawn_in "supplementary figure 2" (locus 1 is its first panel). The main figure keeps the
    mm per aa of supplementary figure 2 (key gene_bar_span_aa in a_summary.csv).
    The step extracts the renders (pdfimages), cuts the two that are drawn to ONE box (they share one camera, so the box keeps
    them in register) and writes them as PNG beside a table of the two. The models themselves are not in this project.
Supplementary figure 1 (one panel)
    susan2_1189_C: findel_DEL_13 (804,506-895,068, 90,563 bp), a conjugative element with a large serine recombinase that
    carries the whole gene g00738 (9,476 aa, below the size of a large gene).
Not drawn, written beside it (not_drawn_large_genes*.csv): the ten large genes with their non-repeat core and repeat part
(repeat_architecture/giant_genes_summary.tsv: aa, core_aa_combined); it was a supplementary panel until 6165df6 (shuai
2026-12-07: "附图只放b"). The paralogue pair g00965 / g01008 was a supplementary panel until a15dbd6 (removed the same day: a
comparison of two genes of the reference genome, not a Finddel result).
Not drawn, written as a plain table (a_cutoffs_not_drawn): the counts of panel a at other length cutoffs.

History: the three-panel version of 2026-12-03 is commit 5e11aae, the five-panel versions with the class ">= 2,000 aa" are
ff3327d and b6c5594.

usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/fig_omni_data.py [--fig-dir DIR] [--supp-dir DIR] [--supp2-dir DIR]
       (needs scipy and edlib)
"""
import argparse
import csv
import math
import os
import re
import hashlib
import subprocess
import sys
import tempfile

import edlib
from PIL import Image, ImageChops
from scipy.stats import binomtest, chi2

sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()
ap.add_argument("--fig-dir", default=f"{F}/bench/figures/fig_omni_2026-12-07")
ap.add_argument("--supp-dir", default=f"{F}/bench/figures/fig_omni_supp1_2026-12-07")
ap.add_argument("--supp2-dir", default=f"{F}/bench/figures/fig_omni_supp2_2026-12-08")
a = ap.parse_args()
# the three figures: False = the main figure, True = supplementary figure 1, "supp2" = supplementary figure 2
SD = {False: f"{a.fig_dir}/source_data", True: f"{a.supp_dir}/source_data", "supp2": f"{a.supp2_dir}/source_data"}
NAME = {False: "fig_omni_source_data", True: "fig_omni_supp1_source_data", "supp2": "fig_omni_supp2_source_data"}
for d in SD.values():
    os.makedirs(d, exist_ok=True)
RUN = f"{F}/batch/runs/2026-11-10_bcb4dd0/mine"
C07 = f"{F}/omnitrophota_giant/2026-12-07_complete"
G20 = f"{F}/omnitrophota_giant/2026-11-20"
RELEASE = f"{F}/release/complete_indels_2026-11-24"
LARGE_BP, GIANT_BP = 30000, 90000                  # large: longer than 30,000 bp; giant: at least 90,000 bp (West-Roberts et al. 2023)
LARGE_AA, GIANT_AA = 10000, 30000                  # the same in aa (a gene of n aa is 3 n + 3 bp with its stop codon)
GENOMES = ["soil_2_450_C", "soil_2_2063_C", "susan2_163_C", "susan2_1096_C", "susan2_1125_C", "susan2_1189_C", "susan_543_C"]


def rows(path, delim=","):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter=delim))


WRITTEN = {False: set(), True: set(), "supp2": set()}


MAIN_PANEL = {"a": "stat", "b": None, "c": "a", "structure": "b"}           # main figure since "主图 panel a 放进附件" (shuai 2026-12-17): the rate tables are
# written as stat_* (not drawn); the allele maps (b_* below) are no longer in the main figure, they are the tables of supplementary figure 2 (written
# with supp="supp2"); the deletion map (c_*) is panel a and the structure renders panel b; the names in the write() calls below are the old letters


def write(name, fields, recs, supp=False):
    if not supp:
        pre, rest = name.split("_", 1)
        if MAIN_PANEL[pre] is None:                     # a table of the allele maps: not of the main figure
            return
        name = f"{MAIN_PANEL[pre]}_{rest}"
    p = f"{SD[supp]}/{NAME[supp]}_{name}.csv"
    with open(p, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(recs)
    WRITTEN[supp].add(os.path.basename(p))
    print(f"  {p}: {len(recs)} rows")


def vcf_records(path, lo, hi):
    """Every record with lo <= POS <= hi. first_base / last_base = the affected reference bases (DEL / REP: POS + 1 .. END)."""
    out = []
    for line in open(path):
        if line.startswith("#"):
            continue
        t = line.rstrip("\n").split("\t")
        pos = int(t[1])
        if not lo <= pos <= hi:
            continue
        info = dict(kv.split("=", 1) if "=" in kv else (kv, "1") for kv in t[7].split(";"))
        typ = info["SVTYPE"]
        end = int(info.get("END", pos))
        out.append(dict(id=t[2], type=typ, pos=pos, end=end, first_base=pos + 1 if typ in ("DEL", "REP") else pos,
                        last_base=end, svlen=info.get("SVLEN", ""), inslen=info.get("INSLEN", ""), support=info["SUPPORT"],
                        af=info["AF"], filter=t[6], one_sided=info.get("ONE_SIDED", ""), ref=t[3], alt=t[4],
                        tandem_repeat=info.get("TANDEM_REPEAT", ""), tr_class=info.get("TR_CLASS", "")))
    return out


REC_F = ["id", "type", "pos", "end", "first_base", "last_base", "svlen", "inslen", "support", "af", "filter", "one_sided"]
COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def fasta(path):
    return "".join(line.strip() for line in open(path) if not line.startswith(">"))


def fasta_all(path):
    """Every record of a FASTA file: {header line without '>': sequence}."""
    out, k = {}, None
    for line in open(path):
        if line.startswith(">"):
            k = line[1:].strip()
            out[k] = []
        else:
            out[k].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


tax = {r["genome_id"]: r for r in rows(f"{RELEASE}/genomes.tsv", "\t") if r["genome_id"] in GENOMES}
assert len(tax) == 7


def taxon(g):
    """Lowest named rank of the release taxonomy (GTDB): the genus, else the order."""
    t = tax[g]
    return (t["tax_genus"], "genus") if t["tax_genus"] else (t["tax_order"], "order")


# ---- the genes of the seven complete genomes and their size class ---------------------------------------------------
# A gene cut by the contig origin (the last and the first gene of the table are its two halves) is ONE gene: the joins of the
# frame test (frame_test/sanity.tsv; five genomes, among them g01830 + g00001 of susan2_1189_C = 60,734 aa). The soil genomes
# were not in the frame test (no indel); none of their four large genes touches the origin.
JOIN = {}
for r in rows(f"{C07}/frame_test/sanity.tsv", "\t"):
    m = re.search(r"joined across the origin: (g\d+)\+(g\d+) \((\d+) aa\)", r["found"])
    if m:
        JOIN[r["record_uid"].split()[0]] = (m.group(1), m.group(2), int(m.group(3)))
assert len(JOIN) == 5 and JOIN["susan2_1189_C"] == ("g01830", "g00001", 60734)
GENES = {}                                          # genome -> {gid: dict(aa, bp)}
for g in GENOMES:
    d = {}
    for r in rows(f"{G20}/genes_{g}.tsv", "\t"):
        d[r["gid"]] = dict(gid=r["gid"], aa=int(r["aa"]), bp=int(r["end"]) - int(r["start"]) + 1)
    if g in JOIN:
        x, y, aa = JOIN[g]
        assert abs(d[x]["aa"] + d[y]["aa"] - aa) <= 1
        d[f"{x}+{y}"] = dict(gid=f"{x}+{y}", aa=aa, bp=d[x]["bp"] + d[y]["bp"])
        del d[x], d[y]
    GENES[g] = d
assert GENES["susan2_1189_C"]["g01830+g00001"]["aa"] == 60734
for g in GENOMES:                                   # the two ways to say "large" agree for every gene
    assert all((x["bp"] > LARGE_BP) == (x["aa"] >= LARGE_AA) and (x["bp"] >= GIANT_BP) == (x["aa"] >= GIANT_AA) for x in GENES[g].values()), g
LARGE = {(g, x["gid"]): x for g in GENOMES for x in GENES[g].values() if x["bp"] > LARGE_BP}
assert len(LARGE) == 10 and sum(x["bp"] >= GIANT_BP for x in LARGE.values()) == 4
assert min(x["aa"] for x in LARGE.values()) == 11566 and max(x["aa"] for x in LARGE.values()) == 78141

# ---- main panel a ---------------------------------------------------------------------------------------------------
# The exclusions, applied to frame_test/union_sites.tsv and to the coding sequence before any count. One row = one decision.
EXCLUSIONS = [
    dict(action="drop_record", genome="susan2_1096_C", record="findel_REP_70", into="",
         reason="An allele of a related strain, not an indel of this strain: the 916 bp replacement is carried exactly by contig "
                "50069_L of the same assembly and its carrier reads fit that contig with 0 to 4 edits; audit UNPROVEN in three "
                "runs (ladder/reports/omni_complete_cargo_verify_2026-12-07.md)."),
    dict(action="drop_genome", genome="susan_543_C", record="", into="",
         reason="The same strain as susan2_1189_C in the other sample (the two genomes are identical over the large genes): its "
                "sites AND its coding sequence are left out, the strain is counted once."),
    dict(action="merge_record", genome="susan2_1125_C", record="findel_INS_62_a1", into="findel_INS_61",
         reason="One haplotype (VCF HAP = H5, HAP_MEMBERS): the +126 bp and the +570 bp are carried by the same molecules, 1.8 kb "
                "apart in g00798; counted as one site."),
]
print("main panel a")
write("a_exclusions", ["action", "genome", "record", "into", "reason"], EXCLUSIONS)
sites = rows(f"{C07}/frame_test/union_sites.tsv", "\t")
expo = rows(f"{C07}/frame_test/exposure.tsv", "\t")
DROP_G = {e["genome"] for e in EXCLUSIONS if e["action"] == "drop_genome"}
DROP_R = {(e["genome"], e["record"]) for e in EXCLUSIONS if e["action"] == "drop_record"}
MERGE = {(e["genome"], e["record"]): e["into"] for e in EXCLUSIONS if e["action"] == "merge_record"}
CLASSES = ["in frame", "frame broken", "mobile element"]
SCAN_G = [e["genome_id"] for e in expo]             # the five genomes with indels (the frame test)
KEPT_G = [g for g in SCAN_G if g not in DROP_G]
for e in expo:                                      # the gene tables give the coding sequence of the frame test (its joined gene: up to one codon more)
    assert 0 <= int(e["giant_cds_bp"]) + int(e["ordinary_cds_bp"]) - sum(x["bp"] for x in GENES[e["genome_id"]].values()) <= 3, e["genome_id"]
    assert len(GENES[e["genome_id"]]) == int(e["n_genes"])


def site_class(r):
    """in frame = the alternative ORF runs to the native stop with a length change divisible by 3; frame broken = every other
    non-mobile in-gene event (frameshift, or divisible by 3 with a new stop); mobile element = the site's class of the depletion
    analysis (transposase / IS, recombinase, group II intron)."""
    if r["mobile"] == "1":
        return "mobile element"
    return "in frame" if r["frame_class"] == "in_frame" else "frame broken"


a_sites, merged_into = [], {}
for r in sites:
    recs = r["records"].split(",")
    used, note = "1", ""
    if r["genome_id"] in DROP_G:
        used, note = "0", "genome dropped (same strain as susan2_1189_C)"
    elif any((r["genome_id"], x) in DROP_R for x in recs):
        assert [x for x in recs if x.startswith("findel_")] == ["findel_REP_70"], recs
        used, note = "0", "record dropped (allele of a related strain)"
    elif any((r["genome_id"], x) in MERGE for x in recs):
        tgt = [MERGE[(r["genome_id"], x)] for x in recs if (r["genome_id"], x) in MERGE][0]
        merged_into[(r["genome_id"], tgt)] = r["records"]
        used, note = "0", f"merged into the site of {tgt} (one haplotype)"
    in_gene = r["location"] in ("giant", "ordinary")    # the site lies inside ONE gene (the frame test's two gene classes)
    if in_gene:
        assert GENES[r["genome_id"]][r["gene"]]["aa"] == int(float(r["gene_aa"])), (r["genome_id"], r["gene"])
    a_sites.append(dict(genome=r["genome_id"], site=r["unit_id"], records=r["records"], source=r["source"], type=r["type"], pos=r["pos"],
                        end=r["end"], event_bp=r["event_bp"], net_bp=r["net_bp"], reads=r["reads"], af=r["af"],
                        location="one gene" if in_gene else "several genes" if r["location"] == "multi" else r["location"],
                        gene=r["gene"], gene_aa=int(float(r["gene_aa"])) if in_gene else "",
                        gene_class=("large" if int(float(r["gene_aa"])) >= LARGE_AA else "other") if in_gene else "",
                        frame_class=r["frame_class"], aa_change=r["aa_change"],
                        mobile=r["mobile"], me_class=r["me_class"], tandem_unit=r["tandem_unit"], tr_unit_bp=r["tr_unit"],
                        tr_units_changed=r["tr_units_changed"], dispersed_copies=r["dispersed_copies"],
                        site_class=site_class(r) if in_gene else "", counted=used, note=note))
for s in a_sites:                                   # the merged record is named on the site that keeps it
    for (g, tgt), extra in merged_into.items():
        if s["genome"] == g and tgt in s["records"].split(","):
            s["note"] = f"also holds {extra} (merged, one haplotype)"
assert len(merged_into) == len(MERGE)
A_F = ["genome", "site", "records", "source", "type", "pos", "end", "event_bp", "net_bp", "reads", "af", "location", "gene", "gene_aa",
       "gene_class", "site_class", "frame_class", "aa_change", "mobile", "me_class", "tandem_unit", "tr_unit_bp", "tr_units_changed",
       "dispersed_copies", "counted", "note"]
write("a_sites", A_F, a_sites)                      # every site of the five genomes (several genes / intergenic: not in a gene class)
IN_GENE = [s for s in a_sites if s["counted"] == "1" and s["location"] == "one gene"]


def coding_bp(genomes, cut_aa):
    """Coding sequence (bp) of the genes of at least cut_aa and of all shorter genes."""
    big = sum(x["bp"] for g in genomes for x in GENES[g].values() if x["aa"] >= cut_aa)
    return big, sum(x["bp"] for g in genomes for x in GENES[g].values()) - big


def test_rows(cut_aa):
    """Per site class: sites in genes of at least cut_aa against sites in all shorter genes, per Mb of coding sequence."""
    eb, es = coding_bp(KEPT_G, cut_aa)
    out = []
    for c in CLASSES:
        kb = sum(s["site_class"] == c and s["gene_aa"] >= cut_aa for s in IN_GENE)
        ks = sum(s["site_class"] == c and s["gene_aa"] < cut_aa for s in IN_GENE)
        bt = binomtest(kb, kb + ks, eb / (eb + es), alternative="two-sided")   # share of a site expected in the long genes under equal rates
        ci = bt.proportion_ci(0.95, method="exact")
        odds = lambda p: (p / (1 - p)) * (es / eb) if p < 1 else float("inf")  # noqa: E731
        out.append(dict(cutoff_aa=cut_aa, site_class=c, large_sites=kb, other_sites=ks, large_mb=round(eb / 1e6, 6), other_mb=round(es / 1e6, 6),
                        rate_ratio=(kb / eb) / (ks / es) if ks else float("inf"), ratio_ci95_low=odds(ci.low), ratio_ci95_high=odds(ci.high),
                        ratio_is_upper_bound=int(kb == 0), p_two_sided=bt.pvalue, test="exact conditional binomial of two Poisson rates"))
    return out


per_genome = []
for g in SCAN_G:
    for cls in ("large", "other"):
        big, small = coding_bp([g], LARGE_AA)
        d = dict(genome=g, gene_class=cls, genes=sum((x["aa"] >= LARGE_AA) == (cls == "large") for x in GENES[g].values()),
                 coding_bp=big if cls == "large" else small, counted=int(g not in DROP_G))
        for c in CLASSES:                           # a dropped genome keeps its own counts here (the dropped record and the merged one stay out)
            d[c] = sum(s["genome"] == g and s["gene_class"] == cls and s["site_class"] == c and
                       (s["counted"] == "1" or s["genome"] in DROP_G and not s["note"].startswith(("record", "merged"))) for s in a_sites)
        per_genome.append(d)
write("a_per_genome", ["genome", "gene_class", "genes", "coding_bp", "counted"] + CLASSES, per_genome)
EXPO = dict(zip(("large", "other"), coding_bp(KEPT_G, LARGE_AA)))
# the coding sequence by gene length (what the sites of panel a are compared with): every gene of the genomes counted, and its
# coding bp summed in bins of the log gene length
BINS_PER_DECADE = 8
a_genes = [dict(genome=g, gid=x["gid"], aa=x["aa"], coding_bp=x["bp"], gene_class="large" if x["aa"] >= LARGE_AA else "other")
           for g in KEPT_G for x in GENES[g].values()]
write("a_genes", ["genome", "gid", "aa", "coding_bp", "gene_class"], a_genes)
cbin = {}
for x in a_genes:
    k = math.floor(math.log10(x["aa"]) * BINS_PER_DECADE + 1e-9)
    cbin.setdefault(k, [0, 0])
    cbin[k][0] += 1
    cbin[k][1] += x["coding_bp"]
write("a_coding_bins", ["bin_low_aa", "bin_high_aa", "genes", "coding_bp"],
      [dict(bin_low_aa=round(10 ** (k / BINS_PER_DECADE), 3), bin_high_aa=round(10 ** ((k + 1) / BINS_PER_DECADE), 3), genes=v[0], coding_bp=v[1])
       for k, v in sorted(cbin.items())])
assert sum(v[1] for v in cbin.values()) == sum(EXPO.values())
tests = test_rows(LARGE_AA)
rates = []
for t in tests:
    for cls in ("large", "other"):
        k, mb = t[f"{cls}_sites"], EXPO[cls] / 1e6
        # exact (Garwood) two-sided 95 % interval of a Poisson rate; with no site its upper end (the 97.5 % bound) is the upper limit drawn
        rates.append(dict(site_class=t["site_class"], gene_class=cls, sites=k, coding_mb=round(mb, 6), per_mb=k / mb,
                          ci95_low=chi2.ppf(0.025, 2 * k) / 2 / mb if k else 0.0, ci95_high=chi2.ppf(0.975, 2 * k + 2) / 2 / mb,
                          upper_limit_only=int(k == 0)))
write("a_rates", ["site_class", "gene_class", "sites", "coding_mb", "per_mb", "ci95_low", "ci95_high", "upper_limit_only"], rates)
T_F = ["site_class", "large_sites", "other_sites", "large_mb", "other_mb", "rate_ratio", "ratio_ci95_low", "ratio_ci95_high",
       "ratio_is_upper_bound", "p_two_sided", "test"]
write("a_tests", T_F, tests)
T = {t["site_class"]: t for t in tests}
# the main window's check of 2026-12-07 (four genomes, large = longer than 30,000 bp)
assert abs(EXPO["large"] / 1e6 - 0.499) < 5e-4 and abs(EXPO["other"] / 1e6 - 6.769) < 5e-4
assert (T["in frame"]["large_sites"], T["in frame"]["other_sites"]) == (4, 6) and abs(T["in frame"]["rate_ratio"] - 9.0) < 0.05
assert abs(T["in frame"]["p_two_sided"] - 0.0033) < 0.00005
assert (T["frame broken"]["large_sites"], T["frame broken"]["other_sites"]) == (2, 10) and abs(T["frame broken"]["rate_ratio"] - 2.7) < 0.05
assert round(T["frame broken"]["p_two_sided"], 2) == 0.20
assert (T["mobile element"]["large_sites"], T["mobile element"]["other_sites"]) == (0, 80) and abs(T["mobile element"]["p_two_sided"] - 0.0064) < 0.00005
for t in tests:
    print("  %-15s large %d / %.3f Mb, other %d / %.3f Mb, ratio %.3g (%.3g to %.3g), P = %.2g" % (
        t["site_class"], t["large_sites"], t["large_mb"], t["other_sites"], t["other_mb"], t["rate_ratio"], t["ratio_ci95_low"],
        t["ratio_ci95_high"], t["p_two_sided"]))
# NOT DRAWN: the same counts at other length cutoffs (genes of at least the cutoff against all shorter genes), a plain table
cut = [t for c in (1000, 1500, 2000, 3000, 5000, 10000) for t in test_rows(c)]
write("a_cutoffs_not_drawn", ["cutoff_aa"] + T_F, cut)
CT = {(t["cutoff_aa"], t["site_class"]): (t["large_sites"], t["other_sites"]) for t in cut}
assert [CT[(c, "in frame")] for c in (1000, 1500, 2000, 3000, 5000, 10000)] == [(9, 1), (9, 1), (8, 2), (6, 4), (5, 5), (4, 6)]
assert all(CT[(c, "frame broken")] == (2, 10) for c in (1000, 1500, 2000, 3000, 5000, 10000))
assert [CT[(c, "mobile element")] for c in (1000, 1500, 2000, 3000, 5000, 10000)] == [(5, 75), (3, 77), (2, 78), (2, 78), (2, 78), (0, 80)]
LARGE_KEPT = {k for k in LARGE if k[0] in KEPT_G}
LARGE_VAR = {(s["genome"], s["gene"]) for s in IN_GENE if s["gene_class"] == "large"}
B_SITES = [s for s in IN_GENE if s["gene_class"] == "large" and s["site_class"] == "in frame"]
write("a_summary", ["key", "value"], [dict(key=k, value=v) for k, v in dict(
    genomes_counted=";".join(KEPT_G), large_gene_longer_than_bp=LARGE_BP, large_gene_min_aa=LARGE_AA, giant_gene_min_bp=GIANT_BP,
    giant_gene_min_aa=GIANT_AA, large_genes_seven_genomes=len(LARGE), giant_genes_seven_genomes=sum(x["bp"] >= GIANT_BP for x in LARGE.values()),
    large_gene_aa_min=min(x["aa"] for x in LARGE.values()), large_gene_aa_max=max(x["aa"] for x in LARGE.values()),
    large_genes_in_genomes_counted=len(LARGE_KEPT), large_genes_with_a_site=len(LARGE_VAR), large_coding_bp=EXPO["large"],
    other_coding_bp=EXPO["other"],
    large_share_of_coding_bp_seven_genomes=round(sum(x["bp"] for x in LARGE.values()) / sum(x["bp"] for g in GENOMES for x in GENES[g].values()), 4),
    in_frame_large_sites=len(B_SITES), in_frame_large_sites_array_units=sum(s["tandem_unit"] == "1" for s in B_SITES),
    sites_in_one_gene_counted=len(IN_GENE), site_gene_aa_min=min(s["gene_aa"] for s in IN_GENE), site_gene_aa_max=max(s["gene_aa"] for s in IN_GENE),
    gene_aa_min=min(x["aa"] for x in a_genes), gene_aa_max_seven_genomes=max(x["aa"] for x in LARGE.values()),
    coding_bins_per_decade=BINS_PER_DECADE, coding_bp_in_genes_shorter_than_the_shortest_gene_with_a_site=sum(
        x["coding_bp"] for x in a_genes if x["aa"] < min(s["gene_aa"] for s in IN_GENE)),
    rate_interval="exact (Garwood) two-sided 95 % interval of a Poisson rate; a class with no site: the upper end of that interval (97.5 % bound)",
    mobile_sites_touching_several_genes_not_assigned=sum(s["counted"] == "1" and s["location"] == "several genes" and s["mobile"] == "1" for s in a_sites)).items()])
assert len(LARGE_KEPT) == 7 and len(LARGE_VAR) == 5
print("  %d large genes in the seven genomes (%d giant); in the four genomes counted %d, %d with at least one site" % (
    len(LARGE), sum(x["bp"] >= GIANT_BP for x in LARGE.values()), len(LARGE_KEPT), len(LARGE_VAR)))

# ---- main panel b ---------------------------------------------------------------------------------------------------
# The in-frame sites of the large genes: exactly the sites counted in the "in frame" class of panel a. A site whose event is
# units of a tandem array of the gene is drawn as an allele map of that array; the other site (an insertion that is no copy of
# any array) as the inserted block between its flanks.
print("main panel b")
partA = {(r["genome_id"], r["record_id"]): r for r in rows(f"{C07}/frame_test/partA_records.tsv", "\t")}
partB = {r["cluster_id"]: r for r in rows(f"{C07}/frame_test/partB_clusters.tsv", "\t")}
AUDIT = {(r["genome_id"], r["record"]): r["verdict"] for r in rows(f"{C07}/verify/verify_records.tsv", "\t")}
UNIT_ID = {(r["genome"], r["record"]): r["unit_id_median"] for r in rows(f"{C07}/repeat_architecture/indel_arrays.tsv", "\t")}
trf = {}                                            # TRF arrays of the genes of the complete genomes, by protein (aa in the gene sense)
for r in rows(f"{C07}/orthologs/trf_arrays.tsv", "\t"):
    trf.setdefault(r["protein"], []).append(r)
_vcf, _fa = {}, {}


def vcf_rec(g, rid):
    if g not in _vcf:
        _vcf[g] = {r["id"]: r for r in vcf_records(find_vcf(f"{RUN}/{g}/{g}"), 0, 10 ** 12)}
    return _vcf[g][rid]


def genome_seq(g):
    if g not in _fa:
        _fa[g] = fasta(f"{F}/batch/mine/genomes/{g}/{g}.fa")
    return _fa[g]


def member(g, name):
    """One record of a site: a Finddel VCF record (frame_test/partA_records.tsv) or a cluster of the CIGAR scan (partB_clusters.tsv)."""
    if name.startswith("findel_"):
        r = partA[(g, name)]
        d = dict(reads=int(r["support"]), af=float(r["af"]), bp=int(r["event_bp"]), source="Finddel VCF", dependent=r["dependent"], pos=int(r["start"]))
    else:
        r = partB[f"{g}|{name}"]
        d = dict(reads=int(r["n_zmw"]), af=float(r["af"]), bp=int(r["len"]), source="CIGAR scan (30 to 499 bp)", dependent="", pos=int(r["pos"]))
    d.update(record=name, type=r["type"], tandem=r["tandem_unit"] == "1", strand=r["gene_strand"], event_aa=int(r["gene_pos_aa"]),
             aa_change=int(r["aa_change"]))
    if d["tandem"]:
        d.update(unit=int(r["tr_unit"]), n=int(float(r["tr_units_changed"])), edits_table=int(float(r["tr_edits"])), array=r["tr_array"],
                 copies=r["tr_array_copies"], pmatch=r["tr_array_pmatch"])
    return d


DIV_WIN, DIV_EDITS = 60, 6                         # a part of an insert that is not a copy of the unit: 60 bp windows with >= 6 edits


def insert_vs_unit(ins, unit, n):
    """The insert against a tandem of the array unit (edlib, infix, so any rotation of the unit): total edits, and the stretch of the
    insert that is not a copy of the unit (the windows of DIV_WIN bp with >= DIV_EDITS edits, merged, cut at their outer edits and
    snapped to an insert end that is closer than one window). Returns (edits, div_start, div_end, div_edits), 0-based half-open."""
    al = edlib.align(ins, unit * (n + 3), mode="HW", task="path")
    pos, ed = 0, []
    for m in re.finditer(r"(\d+)([=XID])", al["cigar"]):
        k, op = int(m.group(1)), m.group(2)
        if op == "D":                               # bases of the unit that the insert lacks
            ed += [min(pos, len(ins) - 1)] * k
            continue
        if op in "XI":
            ed += list(range(pos, pos + k))
        pos += k
    assert pos == len(ins) and len(ed) == al["editDistance"]
    cnt = [0] * (len(ins) + 1)
    for e in ed:
        cnt[e + 1] += 1
    for i in range(len(ins)):
        cnt[i + 1] += cnt[i]
    dense = [i for i in range(0, max(1, len(ins) - DIV_WIN + 1)) if cnt[min(len(ins), i + DIV_WIN)] - cnt[i] >= DIV_EDITS]
    if not dense:
        return al["editDistance"], "", "", 0
    lo, hi = dense[0], min(len(ins), dense[-1] + DIV_WIN)
    inside = [e for e in ed if lo <= e < hi]
    lo, hi = min(inside), max(inside) + 1
    lo = 0 if lo < DIV_WIN else lo
    hi = len(ins) if len(ins) - hi < DIV_WIN else hi
    return al["editDistance"], lo, hi, sum(lo <= e < hi for e in ed)


def best_identity(q, t):
    """Identity of the best local placement of q in t (either strand): 1 - edits / len(q), edlib infix."""
    return 1 - min(edlib.align(x, t, mode="HW")["editDistance"] for x in (q, q[::-1].translate(COMP))) / len(q)


OTHER_SAMPLE = [s for s in a_sites if s["genome"] in DROP_G and s["location"] == "one gene" and s["site_class"] == "in frame" and
                s["gene_aa"] >= LARGE_AA and s["tandem_unit"] == "1"]                    # the same strain in its second sample
LOC_SITES = sorted(B_SITES, key=lambda s: (s["tandem_unit"] != "1", -s["gene_aa"]))       # array sites by gene length, then the other site
assert len(LOC_SITES) == T["in frame"]["large_sites"] == 4, "panel b draws exactly the in-frame sites of the large genes of panel a"
FLANK_NEW = 5000                                    # an inserted sequence is searched in this much sequence on each side of the site
# The read check of the 1,515 bp array of g01830+g00001 (bench/omni_array_1515_read_check.py; shuai 2026-12-15: "仔细检查这些indel找的是否对的，
# 有reads可以跨过吗"): no read spans the variant allele in either sample, so the size in the VCF is the SMALLEST size that fits the
# reads (the extension closes at the first re-entry into the array), and the reads give a lower bound of the added units: 4 in
# susan2_1189_C (= the VCF), 2 in susan_543_C (VCF: 1, which two reads contradict). shuai 2026-12-16: "我觉得还是画出真实的reads表现
# 比较好，不用特意区分哪些是新的哪些是参考的。每个allele一个代表reads": the rows of this locus are ONE READ per allele, drawn as the read
# is (flank, diverged start of a unit, units, where the read ends), from representative_reads.tsv of the check; no box is called
# added or reference, no size is written. A locus without a row in the check has reads that span its alleles or was not checked.
# shuai 2026-12-16 ("这个second sample confusing，去掉吧。以后不提这个indel了"): the record of the same site in the second sample of the
# strain (susan_543_C, in OTHER_SAMPLE) is no row of the panel and is in none of its tables; the panel shows the reference allele
# and the longer allele of susan2_1189_C alone. The read check still holds both genomes (its tables are not a figure).
SECOND_SAMPLE_ROW = False
READ_CHECK = f"{F}/omnitrophota_giant/2026-12-16_array_1515_read_check"
RCHECK = {(r["genome"], r["record"]): r for r in rows(f"{READ_CHECK}/summary.tsv", "\t")}
RCHECK_USED = set()
REP_READS = {}
for r in rows(f"{READ_CHECK}/representative_reads.tsv", "\t"):
    REP_READS.setdefault((r["genome"], r["allele"]), []).append(r)
b_loci, b_alleles, b_units, b_garr = [], [], [], []
for li, s in enumerate(LOC_SITES, 1):
    g = s["genome"]
    ms = [member(g, x) for x in s["records"].split(",")]
    m0 = ms[0]
    fin0 = [m for m in ms if m["record"].startswith("findel_")][0]
    aa = s["gene_aa"]
    L = dict(locus=li, genome=g, gene=s["gene"], gene_aa=aa, giant=int(aa >= GIANT_AA), gene_strand=m0["strand"], taxon=taxon(g)[0],
             taxon_rank=taxon(g)[1], site=s["site"], records=s["records"], event_aa=fin0["event_aa"],
             kind="units of a tandem array" if m0["tandem"] else "sequence that is no copy of an array",
             records_not_drawn=";".join("%s (no read of its own: shares its junction reads with %s)" % (m["record"], m["dependent"])
                                        for m in ms if m["dependent"]))
    garr = sorted(trf.get(f"{g}|{s['gene']}", []), key=lambda r: int(r["aa_start"]))
    if m0["tandem"]:
        assert all((m["array"], m["unit"], m["strand"]) == (m0["array"], m0["unit"], m0["strand"]) for m in ms), s["records"]
        a0, a1 = (int(x) for x in m0["array"].split("-"))
        U, strand = m0["unit"], m0["strand"]
        ref_units = (a1 - a0 + 1) / U
        n_full = int(ref_units + 1e-9)
        frac = ref_units - n_full if ref_units - n_full >= 0.05 else 0.0      # a last unit shorter than 5 % of a unit is not drawn
        ev = [r for r in garr if int(r["unit_nt"]) == U and int(r["aa_start"]) - 2 <= fin0["event_aa"] <= int(r["aa_end"]) + 2]
        assert len(ev) == 1, (s["gene"], U, fin0["event_aa"])
        L.update(array_start=a0, array_end=a1, array_bp=a1 - a0 + 1, unit_bp=U, trf_copies=m0["copies"], trf_pct_match=m0["pmatch"],
                 unit_identity_median=UNIT_ID.get((g, fin0["record"]), ""), ref_units=round(ref_units, 3), full_units_drawn=n_full,
                 partial_unit_drawn=round(frac, 3), partial_unit_side="right" if strand == "+" else "left",
                 mark_aa_start=int(ev[0]["aa_start"]), mark_aa_end=int(ev[0]["aa_end"]))
        b_alleles.append(dict(locus=li, kind="reference", genome=g, units_changed=0, units_total=round(ref_units, 3)))
        groups = {}
        for m in ms:
            if not m["dependent"]:                  # a record without a read of its own is not an allele of this sample
                groups.setdefault((1 if m["type"] == "INS" else -1) * m["n"], []).append((g, m))
        for o in OTHER_SAMPLE if SECOND_SAMPLE_ROW else []:
            if (o["gene_aa"], int(o["tr_unit_bp"])) == (aa, U):
                for x in o["records"].split(","):
                    m = member(o["genome"], x)
                    oa0, oa1 = (int(v) for v in m["array"].split("-"))
                    assert oa1 - oa0 == a1 - a0, "the second sample holds the same reference array"
                    groups.setdefault(("other sample", (1 if m["type"] == "INS" else -1) * m["n"]), []).append((o["genome"], m))
        for key, mem in groups.items():
            fin = [x for x in mem if x[1]["record"].startswith("findel_")]
            gg, m = fin[0] if fin else max(mem, key=lambda x: x[1]["reads"])       # reads and AF: the Finddel record when there is one
            n = key[1] if isinstance(key, tuple) else key
            ma0, ma1 = (int(v) for v in m["array"].split("-"))
            genome_side = "start" if (m["pos"] - ma0) / (ma1 - ma0) < 0.5 else "end"
            side = "left" if (m["strand"] == "+") == (genome_side == "start") else "right"     # gene sense, N-terminus left
            d = dict(locus=li, kind="variant, second sample of the strain" if isinstance(key, tuple) else "variant", genome=gg, units_changed=n,
                     units_total=round(ref_units + n * m["bp"] / (abs(n) * U), 3), records=",".join(x[1]["record"] for x in mem), reads=m["reads"],
                     af=m["af"], reads_from=m["source"], audit=AUDIT.get((gg, m["record"]), "") if fin else "", event_bp=m["bp"],
                     aa_change=m["aa_change"], side=side, edits_to_unit=m["edits_table"], diverged_bp=0, diverged_identity="",
                     diverged_from="", diverged_to="")
            if fin and m["type"] == "INS":         # the insert itself against the unit of the array (the VCF ALT sequence)
                ins = vcf_rec(gg, m["record"])["alt"][1:]
                assert len(ins) == m["bp"]
                unit_seq = genome_seq(gg)[ma0 - 1:ma0 - 1 + U]
                e, lo, hi, de = insert_vs_unit(ins, unit_seq, abs(n))
                assert abs(e - m["edits_table"]) <= 2, (m["record"], e, m["edits_table"])
                d["edits_to_unit"] = e
                if lo != "":
                    if m["strand"] == "-":         # to the gene sense
                        lo, hi = len(ins) - hi, len(ins) - lo
                    d.update(diverged_bp=hi - lo, diverged_identity=round(1 - de / (hi - lo), 3), diverged_from=lo + 1, diverged_to=hi,
                             edits_outside_diverged=e - de)
            chk = RCHECK.get((gg, m["record"]))
            if chk:                                # the size of this allele is a lower bound (no read spans it)
                assert (int(chk["vcf_units"]), int(chk["vcf_insert_bp"]), int(chk["unit_bp"])) == (n, m["bp"], U) and n > 0
                assert int(chk["reads_spanning_variant_allele"]) == 0 and int(chk["units_min"]) >= n
                d.update(units_min=int(chk["units_min"]), units_min_from=chk["units_min_from"], units_min_read=chk["units_min_read"],
                         reads_spanning_allele=0, reads_spanning_reference_allele=int(chk["reads_spanning_array"]),
                         left_junction_variant_reads=int(chk["left_junction_variant_reads"]),
                         left_junction_reference_reads=int(chk["left_junction_reference_reads"]),
                         size_is="lower bound: no read spans the allele (bench/omni_array_1515_read_check.py)")
                RCHECK_USED.add((gg, m["record"]))
            b_alleles.append(d)
    else:                                           # an insertion that is no unit of an array: checked here against its surroundings
        assert not any(m["tandem"] for m in ms) and fin0["type"] == "INS" and s["dispersed_copies"] in ("0", ""), s["records"]
        ins = vcf_rec(g, fin0["record"])["alt"][1:]
        assert len(ins) == fin0["bp"] and len(ins) % 3 == 0
        seq = genome_seq(g)
        near = best_identity(ins, seq[max(0, fin0["pos"] - FLANK_NEW):fin0["pos"] + FLANK_NEW])
        assert near < 0.7, "the insert has no copy beside the site"
        assert not [r for r in garr if int(r["aa_start"]) <= fin0["event_aa"] <= int(r["aa_end"])], "the site lies in no TRF array of the gene"
        L.update(unit_bp="", mark_aa_start=fin0["event_aa"], mark_aa_end=fin0["event_aa"], best_identity_within_5kb=round(near, 3))
        b_alleles.append(dict(locus=li, kind="reference", genome=g, units_changed=0))
        b_alleles.append(dict(locus=li, kind="variant", genome=g, units_changed="", records=s["records"], reads=fin0["reads"], af=fin0["af"],
                              reads_from=fin0["source"], audit=AUDIT.get((g, fin0["record"]), ""), event_bp=fin0["bp"], aa_change=fin0["aa_change"],
                              side="", edits_to_unit="", diverged_bp=0, best_identity_within_5kb=round(near, 3)))
    for r in garr:                                  # every TRF array of the gene, for its bar at whole-gene scale
        b_garr.append(dict(locus=li, aa_start=r["aa_start"], aa_end=r["aa_end"], unit_nt=r["unit_nt"], copies=r["copies"], pct_match=r["pct_match"],
                           event_array=int(m0["tandem"] and int(r["aa_start"]) == L["mark_aa_start"] and int(r["unit_nt"]) == L["unit_bp"])))
    b_loci.append(L)
# rows and boxes; x in box widths from the left edge of the locus (the reference array starts at left_margin)
FLANK_W, NEW_W = 2.0, 2.0                           # the non-array locus: flank stubs and the inserted block, in box widths (a schematic)
STUB_W = 0.5                                        # a row that is one read: its flank is a stub of this width (box widths), the repeat is to scale
READ_KIND = {"left flank": "flanking sequence of the gene", "right flank": "flanking sequence of the gene", "unit": "unit",
             "partial unit": "partial unit", "rest of that unit": "partial unit", "diverged start of a unit": "diverged start of a unit"}
for L in b_loci:
    li = L["locus"]
    al = [x for x in b_alleles if x["locus"] == li]
    ref = al[0]
    var = sorted(al[1:], key=lambda x: (x["kind"] != "variant", -x["reads"]))
    if L["unit_bp"] == "":
        for ri, x in enumerate([ref] + var, 1):
            x["row"] = ri
            boxes = [[0.0, FLANK_W, "flanking sequence of the gene"]]
            if x["kind"] != "reference":
                boxes.append([FLANK_W, FLANK_W + NEW_W, "differing sequence that is no copy of an array"])
            x0 = boxes[-1][1]
            boxes.append([x0, x0 + FLANK_W, "flanking sequence of the gene"])
            for k, b in enumerate(boxes, 1):
                b_units.append(dict(locus=li, row=ri, box=k, x0=round(b[0], 4), x1=round(b[1], 4), kind=b[2]))
        L["left_margin_units"], L["rows"], L["ref_x0"], L["ref_x1"] = 0.0, 1 + len(var), FLANK_W, FLANK_W
        continue
    U, nf, fr = L["unit_bp"], L["full_units_drawn"], L["partial_unit_drawn"]
    if any(x.get("size_is") for x in var):          # the locus of the read check: one representative read per row, as the read is
        assert all(x.get("size_is") for x in var)
        for ri, x in enumerate([ref] + var, 1):
            segs = sorted(REP_READS[(x["genome"], "reference" if x["kind"] == "reference" else "longer")], key=lambda r: int(r["segment"]))
            assert segs[0]["kind"] == "left flank"
            cur, boxes = 0.0, []
            for sg in segs:
                w = STUB_W if sg["kind"].endswith("flank") else int(sg["bp"]) / U
                boxes.append([cur, cur + w, READ_KIND[sg["kind"]]])
                cur += w
            rep_units = sum(int(sg["bp"]) for sg in segs if not sg["kind"].endswith("flank")) / U
            x.update(row=ri, read=segs[0]["read"], read_bp=int(segs[0]["read_bp"]), read_ends=segs[0]["read_ends"], repeat_units_in_read=round(rep_units, 3),
                     row_label="reference allele" if x["kind"] == "reference" else "longer allele")
            for k, bx in enumerate(boxes, 1):
                b_units.append(dict(locus=li, row=ri, box=k, x0=round(bx[0], 4), x1=round(bx[1], 4), kind=bx[2]))
            if x["kind"] == "reference":
                assert [sg["kind"] for sg in segs[1:-1]] == ["unit"] * nf + (["partial unit"] if fr else []) and segs[-1]["kind"] == "right flank"
                L["ref_x0"], L["ref_x1"] = STUB_W, round(STUB_W + rep_units, 4)
        L["left_margin_units"], L["rows"] = STUB_W, 1 + len(var)
        continue
    margin = max([x["event_bp"] / U for x in var if x["units_changed"] > 0 and x["side"] == "left"] + [0.0])
    base, cur = [], margin
    order = (["partial"] if fr and L["partial_unit_side"] == "left" else []) + ["full"] * nf + (["partial"] if fr and L["partial_unit_side"] == "right" else [])
    for o in order:
        w = fr if o == "partial" else 1.0
        base.append([cur, cur + w, "unit" if o == "full" else "partial unit"])
        cur += w
    end = cur
    for ri, x in enumerate([ref] + var, 1):
        x["row"] = ri
        boxes = [list(b) for b in base]
        n = x["units_changed"]
        if n > 0:
            w = x["event_bp"] / U
            x0 = margin - w if x["side"] == "left" else end
            edges = [x0 + k * w / n for k in range(n + 1)]
            if x["diverged_bp"] and x["diverged_from"] == 1:           # the unit with the part that is no copy takes the extra length
                edges = [x0] + [x0 + w - (n - k) for k in range(1, n + 1)]
            elif x["diverged_bp"] and x["diverged_to"] == x["event_bp"]:
                edges = [x0 + k for k in range(n)] + [x0 + w]
            boxes += [[edges[k], edges[k + 1], "differing unit"] for k in range(n)]
            if x["diverged_bp"]:
                boxes.append([x0 + (x["diverged_from"] - 1) / U, x0 + x["diverged_to"] / U, "differing sequence that is not a copy of the unit"])
        elif n < 0:
            full = [b for b in boxes if b[2] == "unit"]
            for b in (full[:-n] if x["side"] == "left" else full[n:]):
                b[2] = "lost unit"
        for k, b in enumerate(sorted(boxes, key=lambda b: (b[2].startswith("differing sequence"), b[0])), 1):
            b_units.append(dict(locus=li, row=ri, box=k, x0=round(b[0], 4), x1=round(b[1], 4), kind=b[2]))
    L["left_margin_units"], L["rows"], L["ref_x0"], L["ref_x1"] = round(margin, 4), 1 + len(var), round(margin, 4), round(end, 4)
# ---- protein domains and TM helices of the genes of the allele maps (shuai 2026-12-08: "why not mark domain in a?") ----
# Pfam 36, hmmsearch --cut_ga (the table of 2026-11-20); the gene cut by the contig origin is its two proteins in gene order.
# label = the short name drawn above the gene (the Pfam id when none is given here)
DOM_LABEL = {"Methyltransf_11": "MTase", "Methyltransf_25": "MTase", "Methyltransf_31": "MTase", "Thioredoxin": "thioredoxin", "He_PIG": "Ig-like",
             "ATPgrasp_YheCD": "ATP-grasp", "Radical_SAM": "radical SAM", "Peptidase_C39": "peptidase C39", "Glucan_synthase": "glucan synthase",
             "TreT_GT1": "GT1", "Glycos_transf_1": "GT1", "PGM_PMM_I": "PGM/PMM", "PGM_PMM_III": "PGM/PMM", "CofD": "CofD", "GPI": "GPI",
             "Fe-ADH_2": "Fe-ADH", "SIS": "SIS"}
TMHMM = "/shared/software/bin/tmhmm"
TM_DIR = f"{C07}/tm_helices"
PFAM = {}
for r in rows(f"{G20}/pfam_giant_domains.tsv", "\t"):
    PFAM.setdefault(r["protein"], []).append(r)
PROT_SEQ = {k.split()[0]: v.rstrip("*") for k, v in fasta_all(f"{G20}/proteins.faa").items()}
os.makedirs(TM_DIR, exist_ok=True)
b_dom, b_tm = [], []
for L in b_loci:
    parts, off, prot = L["gene"].split("+"), 0, ""
    for part in parts:
        pid = f"{L['genome']}|{part}"
        for r in PFAM.get(pid, []):
            b_dom.append(dict(locus=L["locus"], gene=L["gene"], source_protein=part, pfam=r["pfam"], pfam_acc=r["pfam_acc"], i_evalue=r["i_evalue"],
                              score=r["score"], aa_start=int(r["env_from"]) + off, aa_end=int(r["env_to"]) + off, label=DOM_LABEL.get(r["pfam"], r["pfam"])))
        off += len(PROT_SEQ[pid])
        prot += PROT_SEQ[pid]
    assert len(prot) == L["gene_aa"], (L["gene"], len(prot), L["gene_aa"])
    tag = "%s_%s" % (L["genome"], L["gene"].replace("+", "_"))
    if not os.path.exists(f"{TM_DIR}/{tag}.tmhmm_short.txt"):
        with open(f"{TM_DIR}/{tag}.faa", "w") as f:
            f.write(f">{tag}\n{prot}\n")
        out = subprocess.run([TMHMM, "-short", "-workdir", f"{TM_DIR}/wd_{tag}", f"{TM_DIR}/{tag}.faa"], capture_output=True, text=True, check=True).stdout
        with open(f"{TM_DIR}/{tag}.tmhmm_short.txt", "w") as f:
            f.write(out)
    line = open(f"{TM_DIR}/{tag}.tmhmm_short.txt").read().strip().splitlines()[-1]
    assert line.split("\t")[0] == tag and "len=%d" % L["gene_aa"] in line, line[:80]
    hel = [(int(x), int(y)) for x, y in re.findall(r"(\d+)-(\d+)", line.split("Topology=")[1])]
    assert len(hel) == int(re.search(r"PredHel=(\d+)", line).group(1))
    b_tm += [dict(locus=L["locus"], gene=L["gene"], aa_start=x, aa_end=y) for x, y in hel]
    L["pfam_domains"], L["tm_helices"] = sum(d["locus"] == L["locus"] for d in b_dom), len(hel)
b_dom.sort(key=lambda d: (d["locus"], d["aa_start"]))
DOM_F = ["locus", "gene", "source_protein", "pfam", "pfam_acc", "i_evalue", "score", "aa_start", "aa_end", "label"]
TM_F = ["locus", "gene", "aa_start", "aa_end"]
write("b_domains", DOM_F, b_dom)
write("b_tm_helices", TM_F, b_tm)
# shuai 2026-12-08: "panel a 去除中间两个例子，放在附件": the main figure draws the first and the last locus (the 1,515 bp array of the
# giant gene and the sequence that is no copy of an array), supplementary figure 2 the two short-unit arrays between them
SUPP2_GENES = {"g01008", "g00798"}
# shuai 2026-12-15 ("我的意思是删去这个", the gene g00965 of FEN-1322 with its 363 bp difference): the main figure draws the first locus
# alone; the last locus is in no figure (drawn_in "not drawn"), its rows stay in the tables of panel a
NOT_DRAWN_GENES = {"g00965"}
for L in b_loci:
    L["drawn_in"] = ("supplementary figure 2" if L["gene"] in SUPP2_GENES else "not drawn" if L["gene"] in NOT_DRAWN_GENES
                     else "supplementary figure 2")
# shuai 2026-12-17 ("把panel 1 也加入附件，作为附件的第一个panel", then "主图 panel a 放进附件"): locus 1 is the first panel of supplementary figure 2
# and no longer in the main figure
assert sorted(L["locus"] for L in b_loci if L["drawn_in"] == "supplementary figure 2") == [1, 2, 3]
assert not any(L["drawn_in"].startswith("main figure") for L in b_loci)
BAR_SPAN_AA = sorted(L["gene_aa"] for L in b_loci)[-2]     # the gene bars of both figures are at one aa scale: the longest gene is cut here
write("b_alleles", ["locus", "row", "kind", "genome", "units_changed", "units_total", "records", "reads", "af", "reads_from", "audit", "event_bp",
                    "aa_change", "side", "edits_to_unit", "diverged_bp", "diverged_from", "diverged_to", "diverged_identity", "edits_outside_diverged",
                    "best_identity_within_5kb", "row_label", "read", "read_bp", "read_ends", "repeat_units_in_read", "units_min", "size_is",
                    "units_min_from", "units_min_read", "reads_spanning_allele", "reads_spanning_reference_allele", "left_junction_variant_reads",
                    "left_junction_reference_reads"],
      sorted(b_alleles, key=lambda x: (x["locus"], x["row"])))
assert RCHECK_USED == {k for k in RCHECK if SECOND_SAMPLE_ROW or k[0] not in DROP_G}, "every row of the read check (but the second sample's, not drawn) belongs to an allele of panel a"
write("b_loci", ["locus", "genome", "gene", "gene_aa", "giant", "gene_strand", "taxon", "taxon_rank", "site", "records", "records_not_drawn", "kind",
                 "event_aa", "mark_aa_start", "mark_aa_end", "array_start", "array_end", "array_bp", "unit_bp", "trf_copies", "trf_pct_match",
                 "unit_identity_median", "ref_units", "full_units_drawn", "partial_unit_drawn", "partial_unit_side", "left_margin_units", "ref_x0",
                 "ref_x1", "rows", "best_identity_within_5kb", "pfam_domains", "tm_helices", "drawn_in"], b_loci)
write("b_units", ["locus", "row", "box", "x0", "x1", "kind"], b_units)
write("b_gene_arrays", ["locus", "aa_start", "aa_end", "unit_nt", "copies", "pct_match", "event_array"], b_garr)
div = [x for x in b_alleles if x.get("diverged_bp")]
arr = [L for L in b_loci if L["unit_bp"] != ""]
write("b_summary", ["key", "value"], [dict(key=k, value=v) for k, v in dict(
    loci=len(b_loci), array_loci=len(arr), unit_bp_min=min(L["unit_bp"] for L in arr), unit_bp_max=max(L["unit_bp"] for L in arr),
    gene_aa_max=max(L["gene_aa"] for L in b_loci), second_sample_genome=";".join(sorted(DROP_G)), giant_gene_min_aa=GIANT_AA,
    diverged_identity_min=min(x["diverged_identity"] for x in div) if div else "", diverged_window_bp=DIV_WIN, diverged_window_min_edits=DIV_EDITS,
    new_sequence_search_bp_each_side=FLANK_NEW, flank_stub_box_widths=FLANK_W, inserted_block_box_widths=NEW_W,
    gene_bar_span_aa=BAR_SPAN_AA, loci_main_figure=0).items()])
# supplementary figure 2 = the rows of its three loci (locus 1 = main panel a), in the same columns as the tables of panel a (the read rows need them)
S2 = {L["locus"] for L in b_loci}                       # the tables hold all four loci (locus 4 = drawn_in "not drawn"); the plot draws those with drawn_in "supplementary figure 2"
S2_DRAWN = {L["locus"] for L in b_loci if L["drawn_in"] == "supplementary figure 2"}
write("alleles", ["locus", "row", "kind", "genome", "units_changed", "units_total", "records", "reads", "af", "reads_from", "audit", "event_bp",
                  "aa_change", "side", "edits_to_unit", "diverged_bp", "diverged_from", "diverged_to", "diverged_identity", "edits_outside_diverged",
                  "best_identity_within_5kb", "row_label", "read", "read_bp", "read_ends", "repeat_units_in_read", "units_min", "size_is",
                  "units_min_from", "units_min_read", "reads_spanning_allele", "reads_spanning_reference_allele", "left_junction_variant_reads",
                  "left_junction_reference_reads"],
      sorted((x for x in b_alleles if x["locus"] in S2), key=lambda x: (x["locus"], x["row"])), supp="supp2")
write("loci", ["locus", "genome", "gene", "gene_aa", "giant", "gene_strand", "taxon", "taxon_rank", "site", "records", "records_not_drawn", "kind",
               "event_aa", "mark_aa_start", "mark_aa_end", "array_start", "array_end", "array_bp", "unit_bp", "trf_copies", "trf_pct_match",
               "unit_identity_median", "ref_units", "full_units_drawn", "partial_unit_drawn", "partial_unit_side", "left_margin_units", "ref_x0",
               "ref_x1", "rows", "best_identity_within_5kb", "pfam_domains", "tm_helices", "drawn_in"], [L for L in b_loci if L["locus"] in S2], supp="supp2")
write("domains", DOM_F, [d for d in b_dom if d["locus"] in S2], supp="supp2")
write("tm_helices", TM_F, [t for t in b_tm if t["locus"] in S2], supp="supp2")
write("units", ["locus", "row", "box", "x0", "x1", "kind"], [u for u in b_units if u["locus"] in S2], supp="supp2")
write("gene_arrays", ["locus", "aa_start", "aa_end", "unit_nt", "copies", "pct_match", "event_array"], [r for r in b_garr if r["locus"] in S2], supp="supp2")
write("summary", ["key", "value"], [dict(key=k, value=v) for k, v in dict(
    loci=len(S2_DRAWN), gene_bar_span_aa=BAR_SPAN_AA, unit_bp_min=min(L["unit_bp"] for L in b_loci if L["locus"] in S2_DRAWN),
    unit_bp_max=max(L["unit_bp"] for L in b_loci if L["locus"] in S2_DRAWN)).items()], supp="supp2")
for L in b_loci:
    print("  locus %d %s %s (%s aa)%s: %s" % (L["locus"], L["genome"], L["gene"], f"{L['gene_aa']:,}", ", %d bp x %s" % (L["unit_bp"], L["trf_copies"]) if L["unit_bp"] != "" else "", "; ".join(
        "%s%s: %s reads, AF %s, %s%s" % ("second sample " if x["kind"] != "variant" else "", "%+d units" % x["units_changed"] if x["units_changed"] != "" else "+%d bp, no array" % x["event_bp"],
                                         x["reads"], x["af"], x["audit"] or "not audited",
                                         ", %d bp not a copy of the unit (identity %.3f)" % (x["diverged_bp"], x["diverged_identity"]) if x["diverged_bp"] else "")
        for x in b_alleles if x["locus"] == L["locus"] and x["kind"] != "reference")))

# ---- main panel c: findel_DEL_64 inside g00802 (the gene map of the earlier versions) -------------------------------
print("main panel c")
GS, GE = 824360, 870796                            # g00802
LEFT_GENE = [r for r in rows(f"{G20}/genes_susan2_1125_C.tsv", "\t") if r["gid"] == "g00798"][0]
# window drawn: from the first base right of the neighbouring large gene g00798 (16,310 aa, not drawn: shuai 2026-12-07, a second
# large gene beside g00802 confuses the panel), so the left flank is the three small genes between the two; right flank as before
E0, E1 = int(LEFT_GENE["end"]) + 1, 879700
assert E0 == 822204
PROT = f"{F}/bench/figures/omnitrophota_g00802_del64_protein/source_data"
genes = []
for r in rows(f"{G20}/genes_susan2_1125_C.tsv", "\t"):
    s, e = int(r["start"]), int(r["end"])
    if e >= E0 and s <= E1:
        genes.append(dict(gid=r["gid"], start=s, end=e, strand="+" if r["strand"] == "1" else "-", aa=r["aa"],
                          large=int(("susan2_1125_C", r["gid"]) in LARGE), cls="other annotated" if r["gid"] == "g00802" else "flanking gene",
                          bp_left_of_window=max(0, E0 - s), bp_right_of_window=max(0, e - E1)))
assert [x["gid"] for x in genes if x["large"]] == ["g00802"] and genes[0]["gid"] == "g00799"
write("c_genes", ["gid", "start", "end", "strand", "aa", "large", "cls", "bp_left_of_window", "bp_right_of_window"], genes)
recs_c = vcf_records(find_vcf(f"{RUN}/susan2_1125_C/susan2_1125_C"), E0, E1)
write("c_records", REC_F, recs_c)
summ = {r["key"]: r["value"] for r in rows(f"{PROT}/g00802_del64_summary.csv")}
KEPT = int(summ["retained_aa_end"])


def bp(aa_s, aa_e):
    return GS + 3 * (int(aa_s) - 1), GS + 3 * int(aa_e) - 1


dom = []
for r in rows(f"{PROT}/domains.csv"):
    s, e = bp(r["start_aa"], r["end_aa"])
    dom.append(dict(label=r["label"], cls=r["class"], start_aa=r["start_aa"], end_aa=r["end_aa"], weak=r["weak"], start_bp=s, end_bp=e,
                    retained_in_alt=int(int(r["end_aa"]) <= KEPT), supporting_hits=r["supporting_hits"]))
write("c_domains", ["label", "cls", "start_aa", "end_aa", "weak", "start_bp", "end_bp", "retained_in_alt", "supporting_hits"], dom)
tm = []
for r in rows(f"{PROT}/tm_helices.csv"):
    if r["protein"] == "ref":
        s, e = bp(r["start_aa"], r["end_aa"])
        tm.append(dict(start_aa=r["start_aa"], end_aa=r["end_aa"], start_bp=s, end_bp=e, retained_in_alt=int(int(r["end_aa"]) <= KEPT)))
write("c_tm_helices", ["start_aa", "end_aa", "start_bp", "end_bp", "retained_in_alt"], tm)
rep = rows(f"{PROT}/internal_repeats.csv")
write("c_internal_repeats", list(rep[0].keys()), rep)
d64 = [r for r in recs_c if r["id"] == "findel_DEL_64"][0]
aud64 = AUDIT[("susan2_1125_C", "findel_DEL_64")]
summ.update(gene="g00802", gene_start=GS, gene_end=GE, gene_strand="+", window_start=E0, window_end=E1, window_bp=E1 - E0 + 1,
            del_first_base=d64["first_base"], del_last_base=d64["last_base"], del_support=d64["support"], del_af=d64["af"],
            del_filter=d64["filter"], del_audit=aud64, taxon=taxon("susan2_1125_C")[0], taxon_rank=taxon("susan2_1125_C")[1],
            taxonomy="Omnitrophota; Gorgyraeia; genus UBA6249")
# the one aa scale of the figure: the main figure keeps the mm per aa of supplementary figure 2 (the gene bars cut at this length)
write("c_summary", ["key", "value"], [dict(key=k, value=v) for k, v in summ.items()] + [dict(key="gene_bar_span_aa", value=BAR_SPAN_AA)])
assert int(d64["last_base"]) - int(d64["first_base"]) + 1 == int(summ["deleted_bp"]) == 33194 and aud64 == "CREDIBLE"
print("  %d genes, records %s" % (len(genes), ", ".join(r["id"] for r in recs_c)))

# ---- panel c of the figure (shuai 2026-12-15: "这个图是deletion前后的蛋白结构图。作为panel c放进这个主图") -------------------------------
# The input is ONE PDF of three renders in one camera (short protein, the two superimposed, long protein), made outside this project;
# the models are not here. The same day: "去掉中间的叠加图，只留左右两张" (the superimposed render is not drawn and not written: outside
# the shared N-terminal bundle the two models differ where their pLDDT is low, which reads as a change of structure and is not one).
# The renders that are drawn are extracted as they are and cut to the one box that holds the drawing of both.
print("main panel c of the figure: the structure renders")
STRUCT_PDF = f"{F}/omnitrophota_giant/2026-12-15_g00802_breakpoint_structure/g00802_breakpoint_figure.pdf"
STRUCT_MD5 = "79ce18c5f30696f23e025784afe1587a"    # the order of the renders in the file (below) was read by eye for THIS file
STRUCT = [("short_protein", "Short protein", "pLDDT", True), ("superimposed", "Superimposed", "model: short protein, long protein", False),
          ("long_protein", "Long protein", "pLDDT", True)]          # (name, title, what the colours mean, drawn), in the order of the PDF
with open(STRUCT_PDF, "rb") as f:
    assert hashlib.md5(f.read()).hexdigest() == STRUCT_MD5, "another structure PDF: check the order of its renders before drawing it"
# shuai 2026-12-17 ("左边蛋白来自Residues 4,001 - 4,151 右边蛋白来自Residues 4,001 - 4,245"): the residues of g00802 the two renders show
RESIDUES = {"short_protein": (4001, 4151), "long_protein": (4001, 4245)}
RESIDUES_FROM = "stated by shuai 2026-12-17 (the models are not in this project)"
assert RESIDUES["short_protein"][1] == int(summ["alt_aa"]), "the short protein of the render is the whole short allele"
assert RESIDUES["short_protein"][0] <= KEPT < RESIDUES["long_protein"][1], "the long protein's range must run past the breakpoint"
STRUCT_PAD = 10                                     # px of white kept around the drawing
with tempfile.TemporaryDirectory() as td:
    subprocess.run(["pdfimages", "-png", STRUCT_PDF, f"{td}/r"], check=True)
    files = sorted(os.listdir(td))
    assert len(files) == len(STRUCT), files
    ims = [Image.open(f"{td}/{fn}").convert("RGB") for fn in files]
assert len({im.size for im in ims}) == 1, "the three renders must have one size (one camera)"
STRUCT, ims = zip(*[(x, im) for x, im in zip(STRUCT, ims) if x[3]])
RW, RH = ims[0].size
boxes = [ImageChops.difference(im, Image.new("RGB", im.size, "white")).convert("L").point(lambda v: 255 if v > 5 else 0).getbbox() for im in ims]
BX0, BY0 = max(0, min(b[0] for b in boxes) - STRUCT_PAD), max(0, min(b[1] for b in boxes) - STRUCT_PAD)
BX1, BY1 = min(RW, max(b[2] for b in boxes) + STRUCT_PAD), min(RH, max(b[3] for b in boxes) + STRUCT_PAD)
s_rows = []
for i, ((name, title, colour, _), im) in enumerate(zip(STRUCT, ims), 1):
    fn = f"{NAME[False]}_b_{name}.png"
    im.crop((BX0, BY0, BX1, BY1)).save(f"{SD[False]}/{fn}", dpi=(300, 300))
    res0, res1 = RESIDUES[name]
    s_rows.append(dict(panel_order=i, name=name, title=title, residue_start=res0, residue_end=res1, residues_from=RESIDUES_FROM, file=fn, coloured_by=colour, width_px=BX1 - BX0, height_px=BY1 - BY0,
                       render_width_px=RW, render_height_px=RH, crop_x0_px=BX0, crop_y0_px=BY0, render_dpi=300,
                       source_pdf=STRUCT_PDF, source_md5=STRUCT_MD5))
    print(f"  {SD[False]}/{fn}: {BX1 - BX0} x {BY1 - BY0} px")
write("structure_images", ["panel_order", "name", "title", "residue_start", "residue_end", "residues_from", "file", "coloured_by", "width_px", "height_px", "render_width_px", "render_height_px",
                           "crop_x0_px", "crop_y0_px", "render_dpi", "source_pdf", "source_md5"], s_rows)
for fn in sorted(os.listdir(SD[False])):            # a render of an earlier version must not stay beside the current ones
    if fn.startswith(f"{NAME[False]}_b_") and fn.endswith(".png") and fn not in {r["file"] for r in s_rows}:
        os.remove(f"{SD[False]}/{fn}")
        print(f"  removed the stale render {SD[False]}/{fn}")

# ---- not drawn (a supplementary panel until 6165df6): repeat content of the ten large genes ---------------------------------------------------
print("the ten large genes (not drawn)")
MAIN_B = {(L["genome"], L["gene"]): L["locus"] for L in b_loci}
MAIN_B_2ND = {(o["genome"], o["gene"]) for o in OTHER_SAMPLE}                              # the same site in the second sample of the strain
d_genes = []
for r in sorted(rows(f"{C07}/repeat_architecture/giant_genes_summary.tsv", "\t"), key=lambda r: -int(r["aa"])):
    aa, core = int(r["aa"]), float(r["core_aa_combined"])
    if aa < LARGE_AA:
        continue
    assert (r["genome"], r["gid"]) in LARGE
    k = (r["genome"], r["gid"])
    d_genes.append(dict(genome=r["genome"], gid=r["gid"], aa=aa, giant=int(aa >= GIANT_AA), core_aa=core, repeat_aa=round(aa - core, 1),
                        core_frac=float(r["core_frac_combined"]), repeat_frac=round(1 - float(r["core_frac_combined"]), 4),
                        more_than_half_repeat=int(float(r["core_frac_combined"]) < 0.5), core_still_large=int(core >= LARGE_AA),
                        taxon=taxon(r["genome"])[0], taxon_rank=taxon(r["genome"])[1],
                        same_strain_as_susan2_1189_C=r["same_strain_as_1189"], in_frame_site_main_panel_a=int(k in MAIN_B or k in MAIN_B_2ND),
                        deletion_main_panel_b=int(k == ("susan2_1125_C", "g00802"))))
assert len(d_genes) == 10 and sum(d["giant"] for d in d_genes) == 4 and sum(d["in_frame_site_main_panel_a"] for d in d_genes) == 5
write("not_drawn_large_genes", ["genome", "gid", "aa", "giant", "core_aa", "repeat_aa", "core_frac", "repeat_frac", "more_than_half_repeat", "core_still_large",
                  "taxon", "taxon_rank", "same_strain_as_susan2_1189_C", "in_frame_site_main_panel_a", "deletion_main_panel_b"], d_genes, True)
once = [d for d in d_genes if d["same_strain_as_susan2_1189_C"] != "1"]


def rep_stats(gs, tag):
    tot, core = sum(d["aa"] for d in gs), sum(d["core_aa"] for d in gs)
    return {f"genes{tag}": len(gs), f"genes_more_than_half_repeat{tag}": sum(d["more_than_half_repeat"] for d in gs),
            f"genes_core_still_large{tag}": sum(d["core_still_large"] for d in gs), f"sum_aa{tag}": tot, f"sum_core_aa{tag}": round(core),
            f"core_share{tag}": round(core / tot, 4)}


sb_ = dict(rep_stats(d_genes, ""), **rep_stats(once, "_strain_once"))
sb_.update(large_gene_min_aa=LARGE_AA, giant_gene_min_aa=GIANT_AA,
           columns="aa, core_aa_combined, core_frac_combined of repeat_architecture/giant_genes_summary.tsv (TRF arrays and protein self-repeats, each family collapsed to one unit)")
write("not_drawn_large_genes_summary", ["key", "value"], [dict(key=k, value=v) for k, v in sb_.items()], True)
print("  %d large genes: %d more than half repeat, non-repeat core %d of %d aa (%.1f %%), %d still large without their repeats; the strain counted once: %d genes, %d, %.1f %%, %d" % (
    sb_["genes"], sb_["genes_more_than_half_repeat"], sb_["sum_core_aa"], sb_["sum_aa"], 100 * sb_["core_share"], sb_["genes_core_still_large"],
    sb_["genes_strain_once"], sb_["genes_more_than_half_repeat_strain_once"], 100 * sb_["core_share_strain_once"], sb_["genes_core_still_large_strain_once"]))

# ---- supplementary figure: findel_DEL_13, a conjugative element with a large serine recombinase and a 9,476 aa gene ----
print("supplementary figure")
DG = "susan2_1189_C"
P13 = f"{F}/bench/figures/omnitrophota_1189_del13/source_data"       # gene table of the earlier figure of this record (Pfam 36 and proMGE at GA on the pyrodigal genes)
W0, W1 = 794700, 905750                             # window drawn: the element with about 10 kb on each side (whole flanking genes)
r13 = [r for r in vcf_records(find_vcf(f"{RUN}/{DG}/{DG}"), W0, W1) if r["id"] == "findel_DEL_13"]
assert len(r13) == 1
r13 = r13[0]
X0, X1 = int(r13["first_base"]), int(r13["last_base"])
assert (X0, X1) == (804506, 895068) and X1 - X0 + 1 == 90563 and r13["support"] == "3" and r13["filter"] == "PASS"
T4SS_NOTE = "conjugation (type IV secretion: Tra / Trb / T4SS / type II secretion-like Pfam domains)"
CLS13 = {"lsr": "large serine recombinase (LSR)", "tnp": "other recombinase / transposase / IS", "rit": "other recombinase / transposase / IS",
         "t4ss": "conjugation", "flank": "flanking gene"}
g13 = []
for r in rows(f"{P13}/genes.csv"):
    s, e = int(r["start"]), int(r["end"])
    if e < W0 or s > W1:
        continue
    gt = GENES[DG][r["gid"]]
    assert gt["aa"] == int(r["aa"]) and gt["bp"] == e - s + 1, r["gid"]               # the same pyrodigal gene as in the gene table
    whole = s >= X0 and e <= X1
    cls = CLS13.get(r["class"]) or ("other annotated" if r["pfam_ga"] else "unknown")
    if r["class"] == "giant":
        cls = "other annotated"
    g13.append(dict(gid=r["gid"], start=s, end=e, strand=r["strand"], aa=r["aa"], cls=cls, earlier_class=r["class"], pfam_ga=r["pfam_ga"],
                    promge_ga=r["promge_ga"], wholly_inside_deleted=int(whole), overlaps_deleted=int(e >= X0 and s <= X1)))
lsr = [x for x in g13 if x["cls"].startswith("large serine")]
assert len(lsr) == 1 and {"Recombinase", "Resolvase", "Zn_ribbon_recom"} <= set(lsr[0]["pfam_ga"].split(";")), "Resolvase + Recombinase + Zn_ribbon_recom = a large serine recombinase"
big = [x for x in g13 if x["gid"] == "g00738"][0]
assert int(big["aa"]) == 9476 and big["wholly_inside_deleted"] == 1 and int(big["aa"]) < LARGE_AA and (int(big["start"]), int(big["end"])) == (860091, 888521)
write("genes", ["gid", "start", "end", "strand", "aa", "cls", "earlier_class", "pfam_ga", "promge_ga", "wholly_inside_deleted", "overlaps_deleted"], g13, True)
write("records", REC_F, [r13], True)
dpr = rows(f"{P13}/dprA.csv")
write("dprA", list(dpr[0].keys()), dpr, True)
dalt = [r for r in dpr if r["allele"] == "alt"][0]
rel13 = [r for r in rows(f"{RELEASE}/complete_indels_ge500bp.tsv", "\t") if r["genome_id"] == DG and r["record_id"] == "findel_DEL_13"][0]
inside = [x for x in g13 if x["wholly_inside_deleted"]]
write("summary", ["key", "value"], [dict(key=k, value=v) for k, v in dict(
    genome=DG, taxon=taxon(DG)[0], taxon_rank=taxon(DG)[1], window_start=W0, window_end=W1, del_first_base=X0, del_last_base=X1, deleted_bp=X1 - X0 + 1,
    del_support=r13["support"], del_af=r13["af"], del_filter=r13["filter"], del_audit=AUDIT[(DG, "findel_DEL_13")],
    release_sv_class=rel13["sv_class"], release_n_t4ss=rel13["n_t4ss"], release_n_integrase=rel13["n_integrase"],
    genes_wholly_inside=len(inside), genes_conjugation=sum(x["cls"] == "conjugation" for x in inside),
    genes_other_recombinase_transposase=sum(x["cls"].startswith("other recombinase") for x in inside),
    genes_other_annotated=sum(x["cls"] == "other annotated" for x in inside), genes_unknown=sum(x["cls"] == "unknown" for x in inside),
    lsr_gene=lsr[0]["gid"], lsr_aa=lsr[0]["aa"], lsr_start=lsr[0]["start"], lsr_end=lsr[0]["end"], lsr_pfam=lsr[0]["pfam_ga"], lsr_promge=lsr[0]["promge_ga"],
    lsr_bp_beyond_the_deleted_interval=int(lsr[0]["end"]) - X1, cargo_gene=big["gid"], cargo_gene_aa=big["aa"], cargo_gene_start=big["start"],
    cargo_gene_end=big["end"], cargo_gene_pfam=big["pfam_ga"], large_gene_min_aa=LARGE_AA,
    dprA_n_part="g00678", dprA_c_part="g00746", dprA_rebuilt_aa=dalt["aa"], dprA_rebuilt_segments=dalt["genome_start"],
    conjugation_class=T4SS_NOTE, gene_classes_from=f"{P13}/genes.csv (bench/omnitrophota_1189_del13_data.py: Pfam 36 --cut_ga and proMGE --cut_ga)").items()], True)
assert AUDIT[(DG, "findel_DEL_13")] == "CREDIBLE" and rel13["sv_class"] == "ICE_conjugative"
print("  findel_DEL_13 %s-%s (%s bp), %s reads, AF %s, audit %s; %d genes wholly inside (%d conjugation), LSR %s %s aa, cargo gene %s %s aa" % (
    f"{X0:,}", f"{X1:,}", f"{X1 - X0 + 1:,}", r13["support"], r13["af"], AUDIT[(DG, "findel_DEL_13")], len(inside),
    sum(x["cls"] == "conjugation" for x in inside), lsr[0]["gid"], lsr[0]["aa"], big["gid"], big["aa"]))

# a table of an earlier version of a figure must not stay beside the current ones (the plot steps copy the whole folders)
for supp in (False, True, "supp2"):
    for f in sorted(os.listdir(SD[supp])):
        if f.endswith(".csv") and f not in WRITTEN[supp]:
            os.remove(f"{SD[supp]}/{f}")
            print(f"  removed the stale table {SD[supp]}/{f}")
