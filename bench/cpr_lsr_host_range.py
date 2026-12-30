#!/usr/bin/env python
"""Host range of the CPR LSR elements of the mine (shuai 2026-11-11): is one element found in more than one CPR genome?

Elements = the non-redundant complete InDels (>= 500 bp) of the mine (CoronaMine) CPR genomes whose representative
carries a large serine recombinase (bench/cpr_indel_stats_data.py; clusters at >= 95 % identity / >= 80 % of both).
Three views:
  1. as InDel records: the genomes (and genome clusters, ANI >= 99 %) that hold a record of the cluster
  2. as sequence: every copy of the representative in the two whole CoronaMine assemblies (all contigs, binned or
     not), in the non-mine CPR genomes of the release and in the sequences of all CPR InDel records
     (minimap2 -x asm20 -c --secondary=yes -N 1000 -p 0.05; a locus = colinear alignments of one element on one
     contig and strand within 10 kb; identity = matches / alignment block; kept at identity >= MIN_ID (default 0.99)
     and element coverage >= MIN_COV (default 0.20; shuai 2026-11-11: the identity must be high, the coverage may be
     low), full length = coverage >= 0.80. Because a part of an element can be a nested IS, every copy also carries
     lsr_gene_cov = the fraction of the element's LSR gene(s) inside the aligned part)
  3. whose contig: the 20 kb on each side of a copy are mapped (asm20) to the 95 CPR genomes of the release;
     carrier = the genomes of the carrier genome clusters. host_relation:
       carrier_locus            the copy is the InDel itself (overlaps a DEL / REP record of the cluster)
       carrier_second_site      another place of a carrier genome
       same_species             flanks >= 50 % aligned to a carrier at >= 95 % identity (other contig of the population)
       other_panel_species      the contig is / maps to (>= 50 % at >= 95 %) a panel genome that is no carrier
       related_species          >= 20 % or >= 5 kb of the flanks aligned to a carrier (identity < 95 % or partial)
       unrelated_organism       >= 10 kb of flank and < 2 kb of it aligned to a carrier
       ambiguous                the rest (short flank or 2-5 kb aligned)
       no_flank                 < 2 kb of contig outside the copy
     copy_gc / flank_gc are the G+C fractions of the copy and of its flanks (a copy whose flanks differ in G+C from the
     carrier genome is in another organism whatever the label of the contig; contig labels are GTDB-Tk per contig)
     and tRNAscan-SE -B on +-300 bp of both ends of every copy outside the carrier species (tRNA 3' end within 30 bp
     of the copy end = the copy sits at that tRNA).

Writes <out>/copies.tsv (one row per copy), <out>/elements_host_range.tsv (one row per element), work files under
<out>/work. usage (env finddel; tRNAscan-SE from bakta_env):
  python bench/cpr_lsr_host_range.py <out dir> [threads=8] [min identity=0.99] [min coverage=0.20]
"""
import collections
import csv
import os
import subprocess
import sys

import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + "/cpr_elements")
from pattern_common import classify_protein  # noqa: E402

OUT = sys.argv[1]
THREADS = int(sys.argv[2]) if len(sys.argv) > 2 else 8
F = "/groups/banfield/projects/multienv/findel"
REL = f"{F}/release/complete_indels_2026-11-11"
ST = f"{F}/release/cpr_indel_stats_2026-11-11"
SRC = f"{F}/bench/figures/cpr_indel_stats_slide/cpr_indel_stats_source_data.csv"
GCL = f"{F}/loot_release/2026-11-11/cpr_genome_clusters.tsv"
OLD = f"{F}/cpr_elements/2026-11-09/catalogue.tsv"
ASM = {"susan": ("/home/shuaiw/methylation/curation/data/susan/CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_scaffold.fa",
                 f"{F}/results/susan_nc/gtdb_out/gtdbtk.all.summary.tsv"),
       "susan2": ("/groups/banfield/projects/environmental/coronamine/2024/assembly.d/CoronaMine_BoilerAditFilter_2500nm_15_12_2024_PB_HighMem/"
                  "CoronaMine_BoilerAditFilter_2500nm_15_12_2024_PB_scaffold.fa", f"{F}/results/susan2/gtdb_out/gtdbtk.all.summary.tsv")}
TRNASCAN = "/home/shuaiw/miniconda3/envs/bakta_env/bin/tRNAscan-SE"
MIN_ID = float(sys.argv[3]) if len(sys.argv) > 3 else 0.99
MIN_COV = float(sys.argv[4]) if len(sys.argv) > 4 else 0.20
FULL = 0.80
FL, W = 20000, 300
WD = f"{OUT}/work"
os.makedirs(WD, exist_ok=True)


def sh(cmd):
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")


def tsv(p, delim="\t"):
    return list(csv.DictReader(open(p), delimiter=delim))


def gc(s):
    s = s.upper()
    return round((s.count("G") + s.count("C")) / max(1, len(s)), 3)


def union(iv):
    tot, ce = 0, -1
    for s, e in sorted(iv):
        if s > ce:
            tot += e - s
            ce = e
        elif e > ce:
            tot += e - ce
            ce = e
    return tot


# ---- elements, carriers, genomes
recs = tsv(SRC, ",")
rel = {r["record_uid"]: r for r in tsv(f"{REL}/complete_indels_ge500bp.tsv") if r["host_group"] == "CPR"}
rid = {r["record_uid"]: r["rec"] for r in tsv(f"{ST}/records.tsv")}
old = {f"{r['genome_id']}|{r['id']}": r["element_id"] for r in tsv(OLD)}
genomes = [r for r in tsv(f"{REL}/genomes.tsv") if r["host_group"] == "CPR"]
ginfo = {r["genome_id"]: r for r in genomes}
contig2genome = {r["contig"]: r["genome_id"] for r in genomes}
gcl = {r["genome_id"]: r["representative"] for r in tsv(GCL)}
members = collections.defaultdict(list)
for r in recs:
    members[r["element"]].append(r)
lsr = [e for e, m in members.items() if any(r["is_representative"] == "1" and r["class_in_element"] == "LSR" for r in m)
       and any(r["habitat"].startswith("mine") for r in m)]
rep = {e: next(r for r in members[e] if r["is_representative"] == "1") for e in lsr}
carriers = {e: {r["genome_id"] for r in members[e]} for e in lsr}
carrier_cl = {e: {gcl[g] for g in carriers[e]} for e in lsr}
carrier_sp = {e: {g for g in gcl if gcl[g] in carrier_cl[e]} for e in lsr}          # every genome of the carrier clusters
print(f"mine CPR LSR elements {len(lsr)}; in 1 genome {sum(len(carriers[e]) == 1 for e in lsr)}, in 2 or more {sum(len(carriers[e]) > 1 for e in lsr)}, "
      f"in 2 or more genome clusters (ANI < 99 %) {sum(len(carrier_cl[e]) > 1 for e in lsr)}")

seq, name = {}, None
for line in open(f"{ST}/work/seq_primary.fna"):
    if line[0] == ">":
        name = line[1:].strip().split("|")[-1]
        seq[name] = []
    else:
        seq[name].append(line.strip())
seq = {k: "".join(v) for k, v in seq.items()}
elen = {e: len(seq[e]) for e in lsr}
with open(f"{WD}/lsr_elements.fna", "w") as o:
    for e in lsr:
        o.write(f">{e}\n{seq[e]}\n")

# ---- the LSR gene(s) of every representative, in element coordinates (1-based closed)
pf = collections.defaultdict(set)
for line in open(f"{ST}/mob.domtbl"):
    if line[0] != "#":
        f = line.split()
        pf[f[0]].add(f[3])
lsr_iv = collections.defaultdict(list)
for g in tsv(f"{ST}/context_genes.tsv"):
    if g["rec"] in elen and g["class"] == "in_element":
        if classify_protein(sorted(pf.get(g["protein"], ())), int(g["aa_len"]))[0] in ("LSR", "LSR_fragment"):
            lsr_iv[g["rec"]].append((max(1, int(g["start"])), min(elen[g["rec"]], int(g["end"]))))
print("elements with an LSR gene interval:", sum(1 for e in lsr if lsr_iv[e]), "of", len(lsr))


def lsr_cov(e, qiv):
    """fraction of the LSR gene bases of element e inside the aligned query intervals (0-based half-open)"""
    tot = cov = 0
    for a, b in lsr_iv[e]:
        tot += b - a + 1
        cov += union([(max(a - 1, s), min(b, t)) for s, t in qiv if min(b, t) > max(a - 1, s)])
    return round(cov / tot, 3) if tot else ""


# ---- targets: the two mine assemblies, the non-mine CPR genomes, the InDel record sequences
other = f"{WD}/cpr_genomes_not_mine.fna"
panel = f"{WD}/cpr_genomes_all.fna"
if not os.path.exists(panel):
    with open(other, "w") as o, open(panel, "w") as p:
        for r in genomes:
            fa = pysam.FastaFile(r["genome_fasta"])
            for c in fa.references:
                s = fa.fetch(c)
                p.write(f">{r['genome_id']}|{c}\n{s}\n")
                if not r["habitat"].startswith("mine"):
                    o.write(f">{r['genome_id']}|{c}\n{s}\n")
targets = {"susan": ASM["susan"][0], "susan2": ASM["susan2"][0], "cpr_other": other, "records": f"{ST}/work/seq_primary.fna"}
for t, fa in targets.items():
    if not os.path.exists(f"{WD}/hits_{t}.paf"):
        sh(f"minimap2 -x asm20 -c --secondary=yes -N 1000 -p 0.05 -I 16G -t {THREADS} {fa} {WD}/lsr_elements.fna > {WD}/hits_{t}.paf.tmp 2> {WD}/hits_{t}.log "
           f"&& mv {WD}/hits_{t}.paf.tmp {WD}/hits_{t}.paf")

# ---- loci
loci = []
for t in targets:
    al = collections.defaultdict(list)
    for line in open(f"{WD}/hits_{t}.paf"):
        f = line.split("\t")
        al[(f[0], f[5], f[4])].append((int(f[7]), int(f[8]), int(f[2]), int(f[3]), int(f[9]), int(f[10]), int(f[6])))
    for (e, contig, strand), a in al.items():
        a.sort()
        groups, cur = [], [a[0]]
        for x in a[1:]:
            p = cur[-1]
            colinear = (x[2] >= p[2] - 200) if strand == "+" else (x[3] <= p[3] + 200)
            if x[0] - p[1] <= 10000 and colinear:
                cur.append(x)
            else:
                groups.append(cur)
                cur = [x]
        groups.append(cur)
        for g in groups:
            cov = union([(x[2], x[3]) for x in g]) / elen[e]
            ident = sum(x[4] for x in g) / sum(x[5] for x in g)
            if cov >= MIN_COV and ident >= MIN_ID:
                qiv = [(x[2], x[3]) for x in g]
                loci.append(dict(element=e, target=t, contig=contig, contig_len=g[0][6], strand=strand, start=min(x[0] for x in g) + 1,
                                 end=max(x[1] for x in g), element_cov=round(cov, 3), identity=round(ident, 4), full_length=int(cov >= FULL),
                                 element_start=min(x[2] for x in g) + 1, element_end=max(x[3] for x in g), aligned_bp=union(qiv),
                                 lsr_gene_cov=lsr_cov(e, qiv)))
# one copy per place: of the loci of one element that overlap on a contig keep the one with the largest coverage
loci.sort(key=lambda x: (x["element"], x["target"], x["contig"], -x["element_cov"], -x["identity"]))
kept = []
for x in loci:
    if not any(k["element"] == x["element"] and k["target"] == x["target"] and k["contig"] == x["contig"] and
               min(k["end"], x["end"]) - max(k["start"], x["start"]) > 0.5 * min(k["end"] - k["start"], x["end"] - x["start"]) for k in kept[-200:]):
        kept.append(x)
loci = kept
print("loci kept", len(loci), collections.Counter(x["target"] for x in loci))

# ---- whose contig
gt = {}
for t, (_, g) in ASM.items():
    for r in tsv(g):
        gt[r["user_genome"]] = r["classification"]
fas = {t: pysam.FastaFile(fa) for t, fa in targets.items() if t != "records"}
ggc = {}
for r in genomes:
    f_ = pysam.FastaFile(r["genome_fasta"])
    ggc[r["genome_id"]] = gc("".join(f_.fetch(c) for c in f_.references))
rec_iv = collections.defaultdict(list)                       # carrier contig -> intervals of the element's DEL / REP records
for e in lsr:
    for r in members[e]:
        x = rel[r["record_uid"]]
        if x["type"] != "INS":
            rec_iv[(e, x["contig"])].append((int(x["vcf_pos"]) + 1, int(x["end"])))
with open(f"{WD}/flanks.fna", "w") as o:
    for i, x in enumerate(loci):
        x["i"] = i
        x["flank_bp"] = 0
        x["copy_gc"] = x["flank_gc"] = ""
        if x["target"] == "records":
            continue
        fa = fas[x["target"]]
        s, e_ = x["start"] - 1, x["end"]
        x["copy_gc"] = gc(fa.fetch(x["contig"], s, e_))
        fseq = ""
        for side, a, b in (("L", max(0, s - FL), s), ("R", e_, min(x["contig_len"], e_ + FL))):
            if b - a >= 200:
                fs_ = fa.fetch(x["contig"], a, b)
                o.write(f">{i}|{side}\n{fs_}\n")
                x["flank_bp"] += b - a
                fseq += fs_
        x["flank_gc"] = gc(fseq) if fseq else ""
if True:                                                      # the loci depend on the thresholds: never cached
    sh(f"minimap2 -x asm20 -c --secondary=yes -N 50 -p 0.1 -t {THREADS} {panel} {WD}/flanks.fna > {WD}/flanks.paf.tmp 2> {WD}/flanks.log && mv {WD}/flanks.paf.tmp {WD}/flanks.paf")
fl = collections.defaultdict(lambda: collections.defaultdict(list))        # locus -> genome -> (side, qs, qe, match, block, ts, te)
for line in open(f"{WD}/flanks.paf"):
    f = line.split("\t")
    i, side = f[0].split("|")
    fl[int(i)][f[5].split("|")[0]].append((side, int(f[2]), int(f[3]), int(f[9]), int(f[10]), int(f[7]), int(f[8])))


def flank_stat(i, gs):
    best = ("", 0.0, 0.0)
    for g in gs:
        a = fl[i].get(g)
        if a:
            cov = sum(union([(x[1], x[2]) for x in a if x[0] == s]) for s in "LR") / max(1, loci[i]["flank_bp"])
            ident = sum(x[3] for x in a) / sum(x[4] for x in a)
            if cov > best[1]:
                best = (g, cov, ident)
    return best


for x in loci:
    e = x["element"]
    x.update(element_len=elen[e], element_old_id=old.get(rep[e]["record_uid"], ""), carrier_genomes=";".join(sorted(carriers[e])),
             carrier_class=rep[e]["tax_class"], carrier_tRNA=rep[e]["tRNA"] if rep[e]["tRNA_junction_class"] == "3prime_end_of_tRNA" else "",
             contig_genome="", contig_taxonomy="", flank_carrier="", flank_carrier_frac="", flank_carrier_identity="",
             flank_panel="", flank_panel_frac="", flank_panel_identity="", tRNA_at_copy_end="")
    if x["target"] == "records":
        g = x["contig"].split("|")[1]
        x["contig_genome"] = g
        x["contig_taxonomy"] = ginfo[g]["taxonomy"]
        continue                                             # host_relation of a record: set below from its cluster
    c = x["contig"].split("|")[-1]
    g = x["contig"].split("|")[0] if "|" in x["contig"] else contig2genome.get(c, "")
    x["contig_genome"] = g
    x["contig_taxonomy"] = ginfo[g]["taxonomy"] if g else gt.get(c, "")
    bc = flank_stat(x["i"], carrier_sp[e])
    bp = flank_stat(x["i"], [k for k in ginfo if k not in carrier_sp[e]])
    x.update(flank_carrier=bc[0], flank_carrier_frac=round(bc[1], 3), flank_carrier_identity=round(bc[2], 4),
             flank_panel=bp[0], flank_panel_frac=round(bp[1], 3), flank_panel_identity=round(bp[2], 4))
    if g in carrier_sp[e]:
        hit = any(min(b, x["end"]) - max(a, x["start"]) > 0.5 * min(b - a, x["end"] - x["start"]) for a, b in rec_iv.get((e, c), []))
        x["host_relation"] = "carrier_locus" if hit else "carrier_second_site"
    elif g:
        x["host_relation"] = "other_panel_species"
    elif x["flank_bp"] < 2000:
        x["host_relation"] = "no_flank"
    elif bc[1] >= 0.5 and bc[2] >= 0.95:
        x["host_relation"] = "same_species"
    elif bp[1] >= 0.5 and bp[2] >= 0.95 and bp[1] > bc[1]:
        x["host_relation"] = "other_panel_species"
    elif bc[1] >= 0.2 or bc[1] * x["flank_bp"] >= 5000:
        x["host_relation"] = "related_species"
    elif x["flank_bp"] >= 10000 and bc[1] * x["flank_bp"] < 2000:
        x["host_relation"] = "unrelated_organism"
    else:
        x["host_relation"] = "ambiguous"

# records target: relation by the genome cluster of the record's genome
cl_of_rec = {rid[r["record_uid"]]: r["element"] for r in recs}
for x in loci:
    if x["target"] == "records":
        g = x["contig_genome"]
        r_ = x["contig"].split("|")[-1]
        x["host_relation"] = ("record_of_the_cluster" if cl_of_rec.get(r_) == x["element"] else
                              "record_other_cluster_same_species" if g in carrier_sp[x["element"]] else "record_other_species")

# ---- tRNA at the ends of the copies outside the carrier species
FOREIGN = {"related_species", "other_panel_species", "unrelated_organism", "ambiguous"}
with open(f"{WD}/copy_ends.fna", "w") as o:
    for x in loci:
        if x["host_relation"] in FOREIGN:
            fa = fas[x["target"]]
            for side, p in (("s", x["start"]), ("e", x["end"])):
                a, b = max(0, p - 1 - W), min(x["contig_len"], p + W)
                if b - a >= 100:
                    x["win_" + side] = a
                    o.write(f">{x['i']}_{side}\n{fa.fetch(x['contig'], a, b)}\n")
if True:
    if os.path.getsize(f"{WD}/copy_ends.fna"):
        sh(f"cd {WD} && rm -f copy_ends.trna.tmp && {TRNASCAN} -B -q --thread {THREADS} -o copy_ends.trna.tmp copy_ends.fna > copy_ends.trna.log 2>&1; mv copy_ends.trna.tmp copy_ends.trna")
    else:
        open(f"{WD}/copy_ends.trna", "w").close()
tr = collections.defaultdict(list)
for line in open(f"{WD}/copy_ends.trna"):
    f = line.split()
    if len(f) >= 9 and f[2].isdigit():
        i, side = f[0].rsplit("_", 1)
        tr[int(i)].append((side, int(f[2]), int(f[3]), f"tRNA-{f[4]}({f[5]})"))
for x in loci:
    out = []
    for side, b, e_, nm in tr.get(x["i"], []):
        end3 = x["win_" + side] + e_                       # contig coordinate (1-based) of the tRNA 3' end
        p = x["start"] if side == "s" else x["end"]
        if abs(end3 - p) <= 30:
            out.append(f"{nm}@{'start' if side == 's' else 'end'}{end3 - p:+d}")
    x["tRNA_at_copy_end"] = ";".join(sorted(set(out)))
    aa = {t.split("(")[0] for t in out}                     # same amino acid / same anticodon as the tRNA of the carrier site
    ct = x["carrier_tRNA"]
    x["same_tRNA_as_carrier"] = "" if not (out and ct) else ("same_anticodon" if any(t.split("@")[0] == ct for t in out) else
                                                             "same_amino_acid" if ct.split("(")[0] in aa else "other_tRNA")
    x["carrier_genome_gc"] = ggc[sorted(carriers[x["element"]])[0]]

cols = ["element", "element_old_id", "element_len", "carrier_genomes", "carrier_class", "carrier_tRNA", "target", "contig", "contig_len", "strand", "start", "end",
        "element_start", "element_end", "aligned_bp", "element_cov", "identity", "full_length", "lsr_gene_cov", "host_relation", "contig_genome", "contig_taxonomy", "flank_bp", "flank_carrier", "flank_carrier_frac",
        "flank_carrier_identity", "flank_panel", "flank_panel_frac", "flank_panel_identity", "copy_gc", "flank_gc", "carrier_genome_gc", "tRNA_at_copy_end",
        "same_tRNA_as_carrier"]
with open(f"{OUT}/copies.tsv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=cols, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    w.writerows(sorted(loci, key=lambda x: (x["element"], x["target"], x["contig"], x["start"])))

STRONG = {"other_panel_species", "unrelated_organism"}
# ---- per element
rows = []
for e in lsr:
    L = [x for x in loci if x["element"] == e]
    c = collections.Counter(x["host_relation"] for x in L)
    fo = [x for x in L if x["host_relation"] in FOREIGN]
    rows.append(dict(element=e, element_old_id=old.get(rep[e]["record_uid"], ""), representative=rep[e]["record_uid"], length=elen[e],
                     tax_class=rep[e]["tax_class"], carrier_tRNA=rep[e]["tRNA"] if rep[e]["tRNA_junction_class"] == "3prime_end_of_tRNA" else "",
                     records=len(members[e]), record_genomes=len(carriers[e]), record_genome_clusters=len(carrier_cl[e]),
                     **{k: c.get(k, 0) for k in ("carrier_locus", "carrier_second_site", "same_species", "related_species", "other_panel_species",
                                                 "unrelated_organism", "ambiguous", "no_flank", "record_other_cluster_same_species", "record_other_species")},
                     other_organism_copies=sum(x["host_relation"] in STRONG for x in L),
                     other_organism_copies_with_LSR_gene=sum(x["host_relation"] in STRONG and x["lsr_gene_cov"] != "" and x["lsr_gene_cov"] >= 0.8 for x in L),
                     other_organism_copies_full_length=sum(x["host_relation"] in STRONG and x["full_length"] for x in L),
                     foreign_copies_with_LSR_gene=sum(x["host_relation"] in FOREIGN and x["lsr_gene_cov"] != "" and x["lsr_gene_cov"] >= 0.8 for x in L),
                     other_organism_max_identity=max((x["identity"] for x in L if x["host_relation"] in STRONG), default=""),
                     other_organism_tRNA=";".join(sorted({x["same_tRNA_as_carrier"] for x in L if x["host_relation"] in STRONG and x["same_tRNA_as_carrier"]})),
                     foreign_copies=len(fo), foreign_max_identity=max((x["identity"] for x in fo), default=""),
                     foreign_contigs=";".join(sorted({f"{x['target']}:{x['contig'].split('_PB_')[-1]}" for x in fo})),
                     foreign_tRNA=";".join(sorted({x["tRNA_at_copy_end"] for x in fo if x["tRNA_at_copy_end"]}))))
with open(f"{OUT}/elements_host_range.tsv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
print(f"copies (identity >= {MIN_ID}, coverage >= {MIN_COV}) by relation:", dict(collections.Counter(x["host_relation"] for x in loci)))
print("elements with a copy outside the carrier species (related / other panel / unrelated / ambiguous):", sum(1 for r in rows if r["foreign_copies"]), "of", len(rows))
print("   of which the copy holds the LSR gene (>= 80 % of it):", sum(1 for r in rows if r["foreign_copies_with_LSR_gene"]))
print("elements with a copy in an organism that does not align to the carrier or in another panel species:", sum(1 for r in rows if r["other_organism_copies"]),
      "| with the LSR gene:", sum(1 for r in rows if r["other_organism_copies_with_LSR_gene"]), "| full length:", sum(1 for r in rows if r["other_organism_copies_full_length"]))
print("written:", f"{OUT}/copies.tsv", f"{OUT}/elements_host_range.tsv")
