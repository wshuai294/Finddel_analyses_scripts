#!/usr/bin/env python
"""Source data of the figure of the two haplotypes of the his-operon locus of susan_1353_L (shuai 2026-11-23: "画一个这个位点
两种单倍型的示意图 基因标出来"); plot: bench/plot_his_locus_haplotypes.py. Background: ladder/reports/his_locus_susan2_2026-11-23.md.

Haplotypes (coordinates relative to the insertion site: x = 0 is the last base before the site, 1-based closed):
  empty    = host contig susan_1353_L 431481 + [-LEFT+1, RIGHT_EMPTY]  (left flank | 859 bp LAGLIDADG | R1)
  inserted = susan2 contig 3043_L 85590 + [-LEFT+1, end of contig]    (left flank | 11,017 bp his element | 859 bp | R2)
Genes: pyrodigal (meta) on each haplotype sequence; Pfam 36 (--cut_ga) and KOfam (each KO's adaptive threshold, best KO)
with pyhmmer; tRNA: tRNAscan-SE -B. Segments, the two SNPs that separate the haplotypes (from the read check) and the
per-read junction support of susan2 and susan (every read of each sample mapped to <locus dir>/ref.fa by <locus dir>/map.sh;
a junction counts when a primary or supplementary alignment crosses it with >= 300 bp on both sides; identity = matches /
(matches + mismatches + indel bases)).
Writes <out>/source_data/{genes,segments,snps,junction_reads}.csv and the haplotype FASTA.
usage (env finddel): python bench/his_locus_haplotypes_data.py <out dir> [threads]
"""
import csv
import os
import re
import subprocess
import sys

import pyhmmer
import pyrodigal
import pysam

OUT = sys.argv[1]
CPU = int(sys.argv[2]) if len(sys.argv) > 2 else 12
SD = f"{OUT}/source_data"
os.makedirs(SD, exist_ok=True)
F = "/groups/banfield/projects/multienv/findel"
LOC = f"{F}/bench/his_locus_susan2_2026-11-23"
HOST = f"{F}/batch/linear/genomes/susan_1353_L/susan_1353_L.fa"
S2 = "CoronaMine_BoilerAditFilter_2500nm_15_12_2024_PB_3043_L"
S1 = "CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_91882_L"
SITE_HOST, SITE_S2, INS, SHARED = 431481, 85590, 11019, 859   # INS = the insert on 3043_L (85591-96609; 11,017 bp in the
# Finddel record, 99.89 %: small indels); SHARED = tRNA-Leu(CAG) + LAGLIDADG + tRNA-Leu(GAG), identical but one base
LEFT, RIGHT_EMPTY = 6000, 12000
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
KOFAM = "/shared/db/kegg/kofam/latest"
TRNASCAN = "/home/shuaiw/miniconda3/envs/bakta_env/bin/tRNAscan-SE"

ref = {r.name: r.sequence for r in pysam.FastxFile(f"{LOC}/ref.fa")}
host = "".join(r.sequence for r in pysam.FastxFile(HOST))
hap = {"empty": (host[SITE_HOST - LEFT:SITE_HOST + RIGHT_EMPTY], -LEFT + 1),
       "inserted": (ref[S2][SITE_S2 - LEFT:], -LEFT + 1)}
with open(f"{SD}/haplotypes.fa", "w") as fo:
    for h, (s, x0) in hap.items():
        fo.write(f">{h} first_base_x={x0}\n{s}\n")
# check: the shared parts are what the assembly comparison said
assert hap["empty"][0][:LEFT] == host[SITE_HOST - LEFT:SITE_HOST]
e_right = hap["empty"][0][LEFT:LEFT + SHARED]
i_right = hap["inserted"][0][LEFT + INS:LEFT + INS + SHARED]
assert sum(a != b for a, b in zip(e_right, i_right)) == 1, "the 859 bp differ by one SNP"
KEG = f"{F}/release/metabolism_indels_2026-11-16/work/ko/ko00001.keg"
SYM = {ln.split()[1]: ln.split(None, 2)[2].split(";")[0] for ln in open(KEG) if ln.startswith("D      ")}

# genes
gf = pyrodigal.GeneFinder(meta=True)
genes, prot = [], {}
for h, (s, x0) in hap.items():
    for i, g in enumerate(gf.find_genes(s.encode())):
        pid = f"{h}_{i + 1:03d}"
        prot[pid] = g.translate().rstrip("*")
        genes.append(dict(haplotype=h, protein=pid, start=g.begin + x0 - 1, end=g.end + x0 - 1,
                          strand="+" if g.strand == 1 else "-", aa=len(prot[pid]),
                          partial="yes" if g.partial_begin or g.partial_end else "no"))
al = pyhmmer.easel.Alphabet.amino()
blk = pyhmmer.easel.DigitalSequenceBlock(al, [pyhmmer.easel.TextSequence(name=p.encode(), sequence=s).digitize(al)
                                              for p, s in prot.items()])


def nm(x):
    return x.decode() if isinstance(x, bytes) else x


def classify(g):
    """Category and short label of a gene, from its KO symbol and Pfam domains."""
    d = set(g["pfam"].split(";")) - {""}
    sym = g["gene_symbol"]
    if sym.startswith("his"):
        return "his", sym
    if sym == "HARS":   # histidyl-tRNA synthetase paralog in front of a short hisG: the HisG regulatory subunit HisZ
        return "his", "hisZ (HisRS-like)"
    if d & {"Recombinase", "Zn_ribbon_recom"}:
        if "Resolvase" not in d and g["segment"] == "his_element":
            return "recombinase", f"LSR C-term part {g['aa']} aa"
        return "recombinase", f"LSR {g['aa']} aa" if g["aa"] >= 450 else f"serine recombinase {g['aa']} aa"
    if d == {"Resolvase"}:   # the his element's LSR is split: Resolvase ORF + Recombinase / Zn_ribbon ORF
        return "recombinase", f"LSR N-term part {g['aa']} aa"
    if "His_biosynth" in d:
        return "his", "His_biosynth domain"
    if d & {"Aminotran_1_2", "Aminotran_5"}:
        return "his", "aminotransferase"
    if "PNK3P" in d:
        return "his", "HAD phosphatase"
    if d & {"rve", "DDE_Tnp_1", "DDE_Tnp_4", "DDE_5", "HTH_Tnp_1", "Y1_Tnp"} or "transposase" in g["ko_definition"]:
        n = "Y1_Tnp" if "Y1_Tnp" in d else next((x for x in ("rve", "DDE_Tnp_1", "DDE_Tnp_4", "HTH_Tnp_1") if x in d), "")
        return "transposase", f"transposase {n}".strip()
    if d & {"TraG-D_C", "TrwB_AAD_bind", "T4SS-DNA_transf"}:
        return "mobilization", "VirD4 / TraG (T4CP)"
    if "Replic_Relax" in d:
        return "mobilization", "relaxase"
    if "LAGLIDADG_3" in d:
        return "homing", "LAGLIDADG endonuclease"
    if g["segment"] == "left_flank":
        lab = sym or {"Trigger_N": "tig", "Pro_isomerase": "PPIase", "CAP": "CAP domain", "Methyltransf_23": "methyltransferase",
                      "DUF5660": "DUF5660"}.get(next(iter(sorted(d))) if d else "", "")
        for k, v in (("Trigger_N", "tig"), ("Methyltransf_23", "methyltransferase")):
            if k in d:
                lab = v
        return "host", lab
    if d:
        return "other", {"Trp_repressor": "TrpR-like", "PLDc_2": "PLD nuclease", "NTP_transf_3": "NTP transferase",
                         "DUF2958": "DUF2958"}.get(sorted(d)[0], sorted(d)[0].split("_")[0] if sorted(d)[0].startswith("HTH") else sorted(d)[0])
    return "none", ""


pf = {}
with pyhmmer.plan7.HMMFile(PFAM) as hf:
    for hits in pyhmmer.hmmsearch(hf, blk, cpus=CPU, bit_cutoffs="gathering"):
        for h in hits.included:
            for d in h.domains.included:
                pf.setdefault(nm(h.name), []).append((d.env_from, nm(hits.query.name)))
thr = {}
for r in csv.DictReader(open(f"{KOFAM}/metadata/ko_list"), delimiter="\t"):
    if r["threshold"] != "-":
        thr[r["knum"]] = (float(r["threshold"]), r["score_type"], r["definition"])
ko = {}
with pyhmmer.plan7.HMMFile(f"{KOFAM}/hmm/kofam.all.hmm") as hf:
    for hits in pyhmmer.hmmsearch((h for h in hf if nm(h.name) in thr), blk, cpus=CPU, E=1e-3):
        k = nm(hits.query.name)
        t, st, de = thr[k]
        for h in hits:
            sc = h.score if st == "full" else max((d.score for d in h.domains), default=0.0)
            if sc >= t and (nm(h.name) not in ko or sc > ko[nm(h.name)][1]):
                ko[nm(h.name)] = (k, sc, de)
for g in genes:
    p = g["protein"]
    g["pfam"] = ";".join(dict.fromkeys(n for _, n in sorted(pf.get(p, []))))
    k = ko.get(p)
    g["ko"], g["ko_definition"] = (k[0], k[2]) if k else ("", "")
    g["gene_symbol"] = SYM.get(k[0], "").split(",")[0].strip() if k else ""
    # segment of the gene
    s, e = g["start"], g["end"]
    if g["haplotype"] == "empty":
        g["segment"] = "left_flank" if e <= 0 else ("shared_859" if s <= SHARED and e <= SHARED + 200 else "R1")
    else:
        g["segment"] = ("left_flank" if e <= 0 else "his_element" if e <= INS + 100 else
                        "shared_859" if s <= INS + SHARED and e <= INS + SHARED + 200 else "R2")
    g["category"], g["label"] = classify(g)
cols = ["haplotype", "protein", "start", "end", "strand", "aa", "partial", "segment", "gene_symbol", "ko", "ko_definition", "pfam",
        "category", "label"]
with open(f"{SD}/genes.csv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols)
    w.writeheader()
    w.writerows(genes)
# tRNAs
trna = []
for h, (s, x0) in hap.items():
    fa = f"{SD}/.{h}.fa"
    open(fa, "w").write(f">{h}\n{s}\n")
    o = f"{SD}/trnascan_{h}.txt"
    if os.path.exists(o):
        os.remove(o)   # tRNAscan-SE asks on stdin before overwriting
    subprocess.run([TRNASCAN, "-B", "-q", "--brief", "-o", o, fa], check=True, stdout=subprocess.DEVNULL, stdin=subprocess.DEVNULL)
    os.remove(fa)
    for ln in open(o):
        f = ln.split("\t")
        if len(f) > 5 and f[2].strip().isdigit():
            a, b = int(f[2]), int(f[3])
            trna.append(dict(haplotype=h, feature="tRNA", start=min(a, b) + x0 - 1, end=max(a, b) + x0 - 1,
                             strand="+" if a < b else "-", note=f"tRNA-{f[4].strip()}({f[5].strip()}) score {f[8].strip()}"))
seg = [dict(haplotype="empty", feature="left_flank", start=-LEFT + 1, end=0, strand=".", note="host susan_1353_L"),
       dict(haplotype="empty", feature="shared_859", start=1, end=SHARED, strand=".", note="tRNA-Leu(CAG) + LAGLIDADG + tRNA-Leu(GAG); identical in both haplotypes but 1 base"),
       dict(haplotype="empty", feature="R1", start=SHARED + 1, end=RIGHT_EMPTY, strand=".", note="host right side (window end)"),
       dict(haplotype="inserted", feature="left_flank", start=-LEFT + 1, end=0, strand=".", note="susan2 3043_L, 99.97 % to host over 81 kb"),
       dict(haplotype="inserted", feature="his_element", start=1, end=INS, strand=".", note="findel_INS_42"),
       dict(haplotype="inserted", feature="shared_859", start=INS + 1, end=INS + SHARED, strand=".", note=""),
       dict(haplotype="inserted", feature="R2", start=INS + SHARED + 1, end=len(hap["inserted"][0]) - LEFT, strand=".",
            note="to the end of contig 3043_L")]
with open(f"{SD}/segments.csv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=["haplotype", "feature", "start", "end", "strand", "note"])
    w.writeheader()
    w.writerows(seg + trna)
# the SNPs between the haplotypes next to the site (host_empty 0-based 29854 and 30252 of ref.fa, junction after 30000)
W = 30000
with open(f"{SD}/snps.csv", "w", newline="") as fo:
    w = csv.writer(fo)
    w.writerow(["snp", "x_empty", "x_inserted", "base_empty", "base_inserted"])
    he, hi = ref["host_empty"], ref["host_inserted"]
    for p in (29854, 30252):
        xe = p - W + 1
        xi = xe if xe <= 0 else xe + INS
        bi = hap["inserted"][0][xi + LEFT - 1]
        w.writerow([f"snp_{xe}", xe, xi, he[p], bi])
# per-read junction support
JUN = [("empty_site", "host_empty", 30000, 30000),
       ("ins_left", "host_inserted", 30000, 30000), ("ins_left", S2, 85590, 85590), ("ins_left", S1, 2467, 2467),
       ("ins_right_end", "host_inserted", 41017, 41017), ("ins_right_end", S2, 96609, 96609), ("ins_right_end", S1, 13484, 13484),
       ("empty_into_R1", "host_empty", 30859, 30859), ("ins_into_R2", S2, 97468, 97468), ("ins_into_R2", S1, 14343, 14343)]
FL = 300


def ident(a):
    m = x = g = 0
    for op, n in a.cigartuples:
        if op == 7:
            m += n
        elif op == 8:
            x += n
        elif op in (1, 2):
            g += n
    return m / max(1, m + x + g)


with open(f"{SD}/junction_reads.csv", "w", newline="") as fo:
    w = csv.writer(fo)
    w.writerow(["sample", "junction", "read", "identity", "reference", "ref_start", "ref_end", "min_anchor_bp"])
    for smp in ("susan2", "susan"):
        best = {}
        b = pysam.AlignmentFile(f"{LOC}/{smp}.bam")
        for j, r, lp, rp in JUN:
            for a in b.fetch(r, lp - FL, rp + FL):
                if a.is_secondary or a.reference_start > lp - FL or a.reference_end < rp + FL:
                    continue
                i = ident(a)
                k = (j, a.query_name)
                if k not in best or i > best[k][0]:
                    best[k] = (i, r, a.reference_start + 1, a.reference_end, min(lp - a.reference_start, a.reference_end - rp))
        for (j, rd), (i, r, s, e, an) in sorted(best.items()):
            w.writerow([smp, j, rd, f"{i:.4f}", r, s, e, an])
        print(smp, {j: sum(1 for (jj, _), v in best.items() if jj == j and v[0] >= 0.995) for j in dict.fromkeys(x[0] for x in JUN)})
for g in genes:
    if g["gene_symbol"] or g["pfam"]:
        print(g["haplotype"], g["segment"], g["start"], g["end"], g["strand"], g["aa"], g["gene_symbol"], g["pfam"])
print("tRNA", trna)
