"""Allele frequencies of the PB LSR integrative elements from read counts, every site on Sacchari_3 (shuai 2026-11-08: "从 reads 出发，
统计支持 allele 的 reads 数，来算比例。而且都以 Sacchari-3 为 ref 算").

Why: the earlier matrix took Finddel record AFs through five genome views and a median, which inherits the assemblies' states where a
sample has no record and cannot see an allele that is only a part of a larger record (module A / B inside the 41-42 kb island INS
against Sacchari_2). Here every read of a sample that crosses a site's DIAGNOSTIC JUNCTION is assigned to the allele it fits, and
the frequency is reads(allele) / reads(all alleles at the junction).

Alleles are sequences: the whole Sacchari_3 with one edit taken from the REF / ALT columns of a Finddel record against Sacchari_3
(cross-sample arm VCFs; INS: ALT[1:] inserted after POS; DEL: POS+1..END removed; REP: POS+1..END replaced by ALT[1:]). The
reference state is Sacchari_3 itself. Each construct carries the coordinate of the site's diagnostic junction in its own frame; a
read crosses it when its alignment covers >= ANCHOR bp on both sides at identity >= MIN_ID. The read's allele is the crossing
construct with the highest alignment score (AS); a tie within AS_TIE = ambiguous (counted in the total, assigned to none). Reads
whose Sacchari_3 alignment is clipped (>= ANCHOR bp) within CLIP_BP of the junction and that no construct explains (no construct
alignment covers >= EXPLAIN bp more of the read than Sacchari_3 did at identity >= MIN_ID) = "other" (an allele not in the table);
clipped reads that a construct explains without crossing a diagnostic junction (e.g. B | tRNA) are uninformative and dropped.

Sites (Sacchari_3 coordinates, 1-based), the junction and the alleles:
  tRNA-Pro 157,908      DEL left end   E025 present (S3) / absent
  tRNA-Arg 173,233      DEL left end   UmuC-IE present (S3) / absent
  tRNA-Gly 207,285      insertion pt   empty (S3) / E011 / E013
  tRNA-Glu 348,574      see below      core only (S3) / core + module A / core + module B / IE-23.5 (REP 313,031-348,574) / empty site (DEL)
  tRNA-Gln(CTG) 385,417 insertion pt   empty (S3) / Defense-ICE
  tRNA-Gln(TTG) 631,419 insertion pt   empty (S3) / Defense-ICE
  tRNA-Asn 676,060      REP left end   resident 8.9 kb element (S3 676,060-684,990: the LSR + 8 ORFs) / NACHT-IE (6.8 kb)
  ychF 936,445          insertion pt   empty (S3) / ychF-IE-A
Not sites: E024 (a tandem unit), E033 / E035 / E037 / E039 (related-strain alleles without an LSR), BND-only sites.

The tRNA-Glu island needs one junction PER ALLELE: the last 7,876 bp of IE-23.5 (before the tRNA) are module B (7,874 bp, identical),
so IE-23.5 = a 15.6 kb element + module B, and the body | tRNA boundary cannot separate it from core + module B. Each island allele
is counted at a junction only it has: empty = flank | tRNA (314,197 in its frame), core only = core | tRNA (348,574), core + A =
A | tRNA (355,669), core + B = core | B (348,574), IE-23.5 = flank' | X (313,031, the left end of the replacement). Reads crossing
B | tRNA alone are uninformative (core + B or IE-23.5): they fit a construct beyond their Sacchari_3 clip and are dropped, not
counted as "other". Everywhere else the junction is the left end of the edit.

usage: python bench/curated_cpr_allele_reads.py <summary dir> [build|count|all] [Sacchari_3|Sacchari_B]   (env finddel; login node, minutes)
Sacchari_B: the same for the B-type species' own sites (SITES_B; outputs allele_reads_B/ and bench/figures/cpr_site_matrix_B/).
outputs: <summary dir>/allele_reads/{constructs.fa, constructs.tsv, allele_reads.tsv, read_assignments.tsv, README.md} and the
figure source data bench/figures/cpr_site_matrix/cpr_site_matrix_source_data.csv (plot: bench/plot_cpr_site_matrix.py)."""
import csv
import os
import subprocess
import sys
from collections import defaultdict

import pysam
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf

S = sys.argv[1]; STEP = sys.argv[2] if len(sys.argv) > 2 else "all"
GENOME = sys.argv[3] if len(sys.argv) > 3 else "Sacchari_3"                  # Sacchari_3 (the PB sites) or Sacchari_B (shuai 2026-11-08 "类似的，画个 Sacchari B 的图")
C = os.path.dirname(os.path.dirname(S.rstrip("/")))                          # curated_cpr/
RUNS = f"{C}/runs/{os.path.basename(S.rstrip('/'))}_xs/{GENOME}"            # the cross-sample arm against the genome
BAMS = f"{C}/bams/{GENOME}"
SUFFIX = "" if GENOME == "Sacchari_3" else "_" + GENOME.split("_")[1]
OUT = f"{S}/allele_reads{SUFFIX}"; os.makedirs(OUT, exist_ok=True)
FIG = f"/groups/banfield/projects/multienv/findel/bench/figures/cpr_site_matrix{SUFFIX}"; os.makedirs(FIG, exist_ok=True)
S3_FA = f"{C}/Sacchari_single/{GENOME}/{GENOME}.fa"                           # the reference genome (named s3 below for both)
MINIMAP2 = os.path.join(os.path.dirname(sys.executable), "minimap2")
ANCHOR = 500; MIN_ID = 0.98; AS_TIE = 20; CLIP_BP = 20; EXPLAIN = 400; WINDOW = 20000; THREADS = 8

# site: (label for the figure, S3 junction position J = the last base before the junction in S3, alleles)
# allele: (id, name, edit, junction rule) ; edit = None (Sacchari_3 as is: the site's J) or (sample, record id, expected REF length, expected
# ALT length); rule "L" = the left end of the edit (POS), "R" = its right end (POS + inserted bp), ("R-", n) = the right end minus n bp
SITES = [
    ("tRNA-Pro(TGG)", 157908, [("E025", "E025", None, None), ("E025_absent", "E025 absent", ("RES_RHZ_22_07_14_D2_R1", "findel_DEL_1", 3266, 1), "L")]),
    ("tRNA-Arg(TCT)", 173233, [("E015", "UmuC-IE", None, None), ("E015_absent", "UmuC-IE absent", ("RES_22_06_09_W1_D1_B", "findel_DEL_4", 10010, 1), "L")]),
    ("tRNA-Gly(GCC)", 207285, [("GLY_empty", "empty site", None, None), ("E011", "E011", ("RES_RHZ_22_07_14_D2_R1", "findel_INS_3", 1, 13388), "L"),
                               ("E013", "E013 (E011 relative)", ("RES_22_06_09_W1_D1_B", "findel_INS_5", 1, 10843), "L")]),
    ("tRNA-Glu(TTC)", 348574, [("GLU_empty", "empty site", ("RES_22_07_14_D1_D1_B", "findel_DEL_2", 34378, 1), "L"), ("E001", "Cu-ICE core only", None, None),
                               ("E020", "core + module A", ("RES_RHZ_22_06_09_W1_R3", "findel_INS_3", 1, 7096), "R"),
                               ("E018", "core + module B", ("RES_22_06_09_W1_D1_B", "findel_INS_6", 1, 7875), "L"),
                               ("E004", "IE-23.5 (15.6 kb + module B)", ("RES_22_10_11_D1_D1_B", "findel_REP_1", 35544, 23495), "L")]),
    ("tRNA-Gln(CTG)", 385417, [("GLN385_empty", "empty site", None, None), ("E002_385", "Defense-ICE", ("RES_RHZ_22_07_05_W1_R2", "findel_INS_5", 1, 26531), "L")]),
    ("tRNA-Gln(TTG)", 631419, [("GLN631_empty", "empty site", None, None), ("E002_631", "Defense-ICE", ("RES_RHZ_22_06_09_W1_R3", "findel_INS_4", 1, 26528), "L")]),
    ("tRNA-Asn(GTT)", 676060, [("E021_resident", "resident 8.9 kb element", None, None), ("E021", "NACHT-IE", ("RES_RHZ_22_07_06_W1_R1", "findel_REP_4", 8931, 6827), "L")]),
    ("ychF", 936445, [("YCHF_empty", "empty site", None, None), ("E006", "ychF-IE-A", ("RES_RHZ_22_09_08_W2_R1", "findel_INS_4", 1, 19518), "L")]),
]
# the figure draws these alleles as columns (empty / absent states are 1 - the site's columns; GLU_empty is written to the CSV, not drawn)
COLUMNS = ["E025", "E015", "E011", "E013", "GLU_empty", "E001", "E020", "E018", "E004", "E002_385", "E002_631", "E021_resident", "E021", "E006"]
# Sacchari_B (B-type species; sites in Sacchari_B coordinates, records of the cross-sample arm against Sacchari_B). The assembly carries E007
# (18.4 kb at tRNA-Gly, with E016 8.8 kb nested at its start: both DELs begin at 280,342) and the 618 bp that typeI-RM-IE replaces at
# tRNA-Lys(CTT); every other LSR element is absent from the assembly (INS). E032 (a 1,266 bp DEL at the tRNA-Asn site, no LSR) is not an
# allele here: reads carrying it align through the junction with a deletion and count as the empty state.
SITES_B = [
    ("tRNA-Lys(TTT)", 109974, [("LYS110_empty", "empty site", None, None), ("E017", "E017 IS", ("RES_RHZ_22_07_06_D2_R1", "findel_INS_3", 1, 8773), "L")]),
    ("tRNA-Pro(TGG)", 138634, [("PRO_empty", "empty site", None, None), ("E022", "E022", ("RES_22_09_08_D1_D1_B", "findel_INS_1", 1, 6050), "L")]),
    ("tRNA-Lys(CTT)", 176102, [("LYS176_empty", "empty site (618 bp)", None, None), ("E012", "typeI-RM-IE", ("RES_RHZ_22_07_14_D2_R1", "findel_REP_6", 618, 12836), "L")]),
    ("tRNA-Gly(GCC)", 280342, [("E007", "E007 with E016 nested", None, None), ("E007_noE016", "E007 without E016", ("RES_22_05_18_D1_D1_B", "findel_DEL_1", 8804, 1), "L"),
                               ("GLY_empty", "empty site", ("RES_RHZ_22_07_14_D2_R1", "findel_DEL_11", 18393, 1), "L")]),
    ("tRNA-Gln(CTG)", 388032, [("GLN_empty", "empty site", None, None), ("E008", "RM-IE", ("RES_RHZ_22_07_14_D2_R1", "findel_INS_13", 1, 17589), "L"),
                               ("E019", "HEPN-IE", ("RES_22_07_14_D1_D1_B", "findel_INS_2", 1, 7139), "L")]),
    ("tRNA-Tyr(GTA)", 513066, [("TYR_empty", "empty site", None, None), ("E014", "E014", ("RES_RHZ_22_10_11_W3_R1", "findel_INS_4", 1, 10087), "L")]),
    ("tRNA-Asn(GTT)", 614045, [("ASN_empty", "empty site", None, None), ("E009", "ABC3C-IE", ("RES_RHZ_22_07_14_D2_R1", "findel_INS_16", 1, 14170), "L")]),
    ("ychF", 854106, [("YCHF_empty", "empty site", None, None), ("E023", "E023", ("RES_RHZ_22_08_02_W3_R1", "findel_INS_1", 1, 5944), "L"),
                      ("E005", "ychF-IE-B", ("RES_RHZ_22_07_14_D2_R1", "findel_INS_21_a2", 1, 21933), "L")]),
]
COLUMNS_B = ["E017", "E022", "E012", "E007", "E007_noE016", "GLY_empty", "E008", "E019", "E014", "E009", "E023", "E005"]
if GENOME == "Sacchari_B": SITES, COLUMNS = SITES_B, COLUMNS_B


def seq(fa): return "".join(l.strip() for l in open(fa) if not l.startswith(">"))


def vcf_record(sample, rid):
    """POS, END, REF, ALT of one record of the cross-sample VCF of <sample> against Sacchari_3."""
    for l in open(find_vcf(f"{RUNS}/{sample}_MG_PACBIO/{sample}_MG_PACBIO")):
        if l.startswith("#"): continue
        f = l.rstrip("\n").split("\t")
        if f[2] == rid:
            info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
            return int(f[1]), int(info.get("END", f[1])), f[3], f[4]
    raise KeyError((sample, rid))


def build():
    """constructs.fa (one contig per site x allele: the whole Sacchari_3 with the edit) + constructs.tsv (junction per construct)."""
    s3 = seq(S3_FA); rows_ = []
    with open(f"{OUT}/constructs.fa", "w") as fa:
        for label, J, alleles in SITES:
            for aid, name, edit, rule in alleles:
                if edit is None: cons, j, body = s3, J, 0
                else:
                    sample, rid, lref, lalt = edit; pos, end, ref, alt = vcf_record(sample, rid)
                    assert len(ref) == lref and len(alt) == lalt, (aid, len(ref), len(alt))
                    assert s3[pos - 1:pos - 1 + len(ref)] == ref, (aid, "REF does not match Sacchari_3 at POS")
                    ins = alt[1:]                                                   # ALT = the padding base at POS + the inserted sequence
                    cons = s3[:pos] + ins + s3[end:] if len(ref) > 1 or ins else s3  # DEL: POS+1..END removed; INS: after POS; REP: both
                    body = len(ins)
                    j = pos if rule == "L" else pos + len(ins) if rule == "R" else pos + len(ins) - rule[1]   # the allele's own junction
                fa.write(f">{aid}\n{cons}\n"); rows_.append(dict(site=label, S3_junction=J, allele=aid, name=name, junction=j, body_bp=body, length=len(cons),
                                                                 source=f"{edit[0]} {edit[1]}" if edit else GENOME))
    with open(f"{OUT}/constructs.tsv", "w") as o:
        w = csv.DictWriter(o, fieldnames=list(rows_[0]), delimiter="\t"); w.writeheader(); w.writerows(rows_)
    # sanity: the junction windows (+- 600 bp) of one site's alleles must differ, or the junction cannot separate them
    with open(f"{OUT}/junction_windows.fa", "w") as fa:
        cons = {}; name = None
        for l in open(f"{OUT}/constructs.fa"):
            if l.startswith(">"): name = l[1:].strip()
            else: cons[name] = l.strip()
        for r in rows_: j = r["junction"]; fa.write(f">{r['allele']}\n{cons[r['allele']][j - 600:j + 600]}\n")
    paf = subprocess.run(f"{MINIMAP2} -c -x asm20 -X -N 50 -p 0.1 {OUT}/junction_windows.fa {OUT}/junction_windows.fa", shell=True, capture_output=True, text=True).stdout
    site_of = {r["allele"]: r["site"] for r in rows_}
    for l in paf.splitlines():
        f = l.split("\t")
        if f[0] != f[5] and site_of[f[0]] == site_of[f[5]] and int(f[10]) >= 1000 and int(f[9]) / int(f[10]) >= MIN_ID:
            print("WARNING: junction windows too similar:", f[0], f[5], f[9], f[10])
    print("constructs:", len(rows_), "->", f"{OUT}/constructs.fa", f"{OUT}/constructs.tsv")


def count():
    cons = [r for r in csv.DictReader(open(f"{OUT}/constructs.tsv"), delimiter="\t")]
    for r in cons: r["junction"] = int(r["junction"]); r["S3_junction"] = int(r["S3_junction"])
    by_site = defaultdict(list)
    for r in cons: by_site[r["site"]].append(r)
    # one constructs FASTA per site
    allc = {}; name = None
    for l in open(f"{OUT}/constructs.fa"):
        if l.startswith(">"): name = l[1:].strip()
        else: allc[name] = l.strip()
    for site, rs in by_site.items():
        with open(f"{OUT}/constructs_{site.replace('(', '_').replace(')', '')}.fa", "w") as fa:
            for r in rs: fa.write(f">{r['allele']}\n{allc[r['allele']]}\n")
    depth = next(r for r in csv.DictReader(open(f"{S}/matrix_depth.tsv"), delimiter="\t") if r["genome_id"] == GENOME)
    samples = sorted(d.replace("_MG_PACBIO", "") for d in os.listdir(BAMS) if d.endswith("_MG_PACBIO"))
    s3 = seq(S3_FA); contig = open(S3_FA).readline()[1:].split()[0]
    counts = []; assigns = []
    for smp in samples:
        bam = pysam.AlignmentFile(f"{BAMS}/{smp}_MG_PACBIO/{GENOME}.nc.bam")
        for site, rs in by_site.items():
            J = rs[0]["S3_junction"]
            # the S3 window: the edited intervals of every allele of the site plus the junction, +- WINDOW
            lo = J; hi = J
            for r in rs:
                if r["source"] != GENOME:
                    pos, end, _, _ = vcf_record(*r["source"].split()); lo = min(lo, pos); hi = max(hi, end)
            reads = {}; clipped = {}                        # clipped: read -> aligned query bp of the Sacchari_3 alignment clipped at the junction
            for a in bam.fetch(contig, max(0, lo - WINDOW), min(len(s3), hi + WINDOW)):
                if a.is_secondary or a.is_unmapped or a.query_sequence is None: continue
                q = a.query_sequence
                if len(q) == a.infer_read_length() and a.query_name not in reads: reads[a.query_name] = q   # full sequence (-Y keeps soft clips)
                # a clip >= ANCHOR within CLIP_BP of the junction in the S3 frame, with >= ANCHOR aligned: this read leaves the reference at the site
                cig = a.cigartuples
                if cig and a.query_alignment_length >= ANCHOR and ((cig[0][0] in (4, 5) and cig[0][1] >= ANCHOR and abs(a.reference_start - J) <= CLIP_BP) or
                                                                    (cig[-1][0] in (4, 5) and cig[-1][1] >= ANCHOR and abs(a.reference_end - J) <= CLIP_BP)):
                    clipped[a.query_name] = max(clipped.get(a.query_name, 0), a.query_alignment_length)
            tag = site.replace('(', '_').replace(')', '')
            fq = f"{OUT}/tmp_{smp}_{tag}.fa"
            with open(fq, "w") as o:
                for n_, q in reads.items(): o.write(f">{n_}\n{q}\n")
            paf = subprocess.run(f"{MINIMAP2} -c -x map-hifi -t {THREADS} --secondary=yes -N 20 -p 0.5 {OUT}/constructs_{tag}.fa {fq}", shell=True, capture_output=True, text=True).stdout if reads else ""
            os.remove(fq)
            junction = {r["allele"]: r["junction"] for r in rs}
            best = defaultdict(list)                         # read -> [(AS, allele, identity, left span, right span)]
            explained = defaultdict(int)                     # read -> most query bp any construct aligns at identity >= MIN_ID
            for l in paf.splitlines():
                f = l.split("\t"); rd, tname, ts, te, m, bl = f[0], f[5], int(f[7]), int(f[8]), int(f[9]), int(f[10])
                j = junction[tname]
                if m / bl >= MIN_ID: explained[rd] = max(explained[rd], int(f[3]) - int(f[2]))
                if ts <= j - ANCHOR and te >= j + ANCHOR and m / bl >= MIN_ID:
                    AS = int(next(x for x in f[12:] if x.startswith("AS:i:"))[5:])
                    best[rd].append((AS, tname, m / bl, j - ts, te - j))
            n_allele = defaultdict(int); n_amb = 0
            for rd, hits in best.items():
                hits.sort(reverse=True)
                if len(hits) > 1 and hits[0][0] - hits[1][0] < AS_TIE: n_amb += 1; assigns.append(dict(sample=smp, site=site, read=rd, allele="ambiguous", AS=hits[0][0], identity=f"{hits[0][2]:.4f}", left=hits[0][3], right=hits[0][4], candidates=",".join(h[1] for h in hits)))
                else: n_allele[hits[0][1]] += 1; assigns.append(dict(sample=smp, site=site, read=rd, allele=hits[0][1], AS=hits[0][0], identity=f"{hits[0][2]:.4f}", left=hits[0][3], right=hits[0][4], candidates=",".join(h[1] for h in hits)))
            other = [rd for rd, span in clipped.items() if rd not in best and explained[rd] < span + EXPLAIN]   # no construct explains the clipped tail
            for rd in other: assigns.append(dict(sample=smp, site=site, read=rd, allele="other", AS="", identity="", left="", right="", candidates=f"S3 aligned {clipped[rd]}, best construct {explained[rd]}"))
            total = sum(n_allele.values()) + n_amb + len(other)
            for r in rs:
                counts.append(dict(sample=smp, site=site, S3_junction=J, allele=r["allele"], name=r["name"], reads=n_allele[r["allele"]], reads_total=total,
                                   frequency=f"{n_allele[r['allele']] / total:.3f}" if total else "", ambiguous=n_amb, other=len(other), depth_S3=depth[smp + "_MG_PACBIO"]))
        bam.close()
        print(smp, "done", flush=True)
    with open(f"{OUT}/allele_reads.tsv", "w") as o:
        w = csv.DictWriter(o, fieldnames=list(counts[0]), delimiter="\t"); w.writeheader(); w.writerows(counts)
    with open(f"{OUT}/read_assignments.tsv", "w") as o:
        w = csv.DictWriter(o, fieldnames=list(assigns[0]), delimiter="\t"); w.writeheader(); w.writerows(assigns)
    # figure source data: one row per sample x column allele
    with open(f"{FIG}/cpr_site_matrix_source_data.csv", "w") as o:
        w = csv.DictWriter(o, fieldnames=["kind", "row", "element", "name", "ref_pos", "site", "state", "frequency", "reads", "reads_total", "ambiguous", "other"]); w.writeheader()
        for aid in COLUMNS:
            for c in counts:
                if c["allele"] == aid: w.writerow(dict(kind="sample_all", row=c["sample"], element=aid, name=c["name"], ref_pos=c["S3_junction"], site=c["site"], state=c["depth_S3"],
                                                        frequency=c["frequency"], reads=c["reads"], reads_total=c["reads_total"], ambiguous=c["ambiguous"], other=c["other"]))
    print("allele_reads:", f"{OUT}/allele_reads.tsv", "| assignments:", f"{OUT}/read_assignments.tsv", "| figure CSV:", f"{FIG}/cpr_site_matrix_source_data.csv")
    tot_amb = sum(c["ambiguous"] for c in counts if c["allele"] == COLUMNS[0]); print("reads assigned:", len([a for a in assigns if a["allele"] not in ("ambiguous", "other")]), "| ambiguous:", len([a for a in assigns if a["allele"] == "ambiguous"]), "| other:", len([a for a in assigns if a["allele"] == "other"]))


if STEP in ("build", "all"): build()
if STEP in ("count", "all"): count()
