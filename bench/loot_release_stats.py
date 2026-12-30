#!/usr/bin/env python
"""LOOT RNA on the current release, step 2 (shuai 2026-11-11: "这个数据去重了吗？能否在现在数据上再统计一遍"): the
statistics of bench/loot_slide_data.py redone on every genome of a release, with two dereplications.

Input: <out>/chunks/chunk_*.tbl (cmsearch --cut_ga RF03000 on every release genome, bench/loot_release_prep.py +
scripts/run_loot_release_scan_slurm.sh) and the release's genomes.tsv.
Steps
  genes     pyrodigal (meta) on every CPR genome and on every other genome with a LOOT hit; Pfam 36 --cut_ga with the
            mobility subset; large serine recombinase (LSR) = pattern_common.classify_protein (LSR or LSR_fragment)
  genomes   skani triangle on the CPR genomes; single linkage at ANI >= 99 % and aligned fraction >= 80 % of both;
            one representative (the longest) per cluster. The nulls are taken on the representatives.
  loci      every LOOT hit with its +-2 kb context, oriented on the LOOT; the element catalogue's edge rule
            (bench/cpr_elements/cluster_elements.py: minimap2 asm20, identity >= 0.95, coverage >= 0.80 of both,
            single linkage) makes the distinct loci; representative = the hit with the highest bit score
  per locus the nearest LSR, the nearest ORF on each side (rule of loot/seam/batch_strand_switch.py: an ORF that
            covers the whole LOOT is skipped, the ORF at the LOOT 3' end counts as the gene after it)
  structure the distinct LOOT sequences aligned to the model (cmalign), statistics per consensus position, drawn on
            the RNAplot layout of the Rfam consensus
Writes into <figure dir> the three source data CSVs of bench/plot_loot_slide.py and loot_slide_meta.json; the work
files stay in <out>.
usage (env finddel; hmmsearch / cmalign of bakta_env, minimap2 of finddel, skani): python bench/loot_release_stats.py <release dir> <out dir> <figure dir> [threads=8]
"""
import collections
import csv
import glob
import json
import os
import re
import subprocess
import sys
from multiprocessing.pool import ThreadPool

import pyrodigal
import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + "/cpr_elements")
from pattern_common import classify_protein  # noqa: E402

REL, OUT, FIG = sys.argv[1], sys.argv[2], sys.argv[3]
T = int(sys.argv[4]) if len(sys.argv) > 4 else 8
F = "/groups/banfield/projects/multienv/findel"
BAK = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
FND = "/home/shuaiw/miniconda3/envs/finddel/bin"
CM = f"{F}/cpr_elements/2026-11-09/pattern/RF03000.cm"
MOB = f"{F}/release/ie_sites_2026-11-11/work/mob.hmm"
PS = f"{F}/bench/figures/loot_structure/loot_consensus_structure.ps"
CTX = 2000
os.makedirs(f"{OUT}/work", exist_ok=True)
os.makedirs(FIG, exist_ok=True)
RC = str.maketrans("ACGTacgt", "TGCAtgca")

G = {r["genome_id"]: r for r in csv.DictReader(open(f"{REL}/genomes.tsv"), delimiter="\t")}
tbls = sorted(glob.glob(f"{OUT}/chunks/chunk_*.tbl"))
assert len(tbls) == len(glob.glob(f"{OUT}/chunks/chunk_*.fna")), "the scan is not complete"
hits = []
for t in tbls:
    for line in open(t):
        if line[0] == "#":
            continue
        f = line.split()
        b, e = sorted((int(f[7]), int(f[8])))
        hits.append(dict(genome=f[0], b=b, e=e, strand=f[9], bits=float(f[14])))
by_group = collections.Counter(G[h["genome"]]["host_group"] for h in hits)
scanned = collections.Counter(r["host_group"] for r in G.values())
print("genomes scanned", dict(scanned), "| LOOT hits", dict(by_group))

# ---- genes
want = sorted({g for g, r in G.items() if r["host_group"] == "CPR"} | {h["genome"] for h in hits})
fas = {}


def seq_of(g):
    if g not in fas:
        fa = pysam.FastaFile(G[g]["genome_fasta"])
        fas[g] = fa.fetch(fa.references[0]).upper()
    return fas[g]


# Incremental (2026-11-16): genes are called and searched only for the genomes orfs.faa does not hold yet, and
# appended. For a release that grew, copy orfs.faa and orfs.mob.domtbl of the earlier run into <out> first.
done = set()
if os.path.exists(f"{OUT}/orfs.faa"):
    done = {line[1:].rsplit("|", 3)[0] for line in open(f"{OUT}/orfs.faa") if line[0] == ">"}
todo = [g for g in want if g not in done]
print(f"genomes to call genes on: {len(todo)} (already in orfs.faa: {len(done)})")
if todo:
    gf = pyrodigal.GeneFinder(meta=True)

    def call(g):
        return g, [(x.begin, x.end, "+" if x.strand == 1 else "-", x.translate().rstrip("*")) for x in gf.find_genes(seq_of(g).encode())]
    with ThreadPool(T) as pool, open(f"{OUT}/orfs.add.faa", "w") as o:
        for g, gl in pool.imap(call, todo):
            if not gl:                                   # a genome without a gene still counts as done
                continue
            for i, (b, e, st, aa) in enumerate(gl, 1):
                o.write(f">{g}|{i}|{b}-{e}|{st}\n{aa}\n")
    subprocess.run([f"{BAK}/hmmsearch", "--cut_ga", "--cpu", str(T), "--domtblout", f"{OUT}/orfs.add.domtbl", "-o", "/dev/null", MOB, f"{OUT}/orfs.add.faa"], check=True)
    with open(f"{OUT}/orfs.mob.domtbl", "a") as o:       # the table first: a rerun after a crash here calls the genes again
        o.write(open(f"{OUT}/orfs.add.domtbl").read())
    with open(f"{OUT}/orfs.faa", "a") as o:
        o.write(open(f"{OUT}/orfs.add.faa").read())
    os.remove(f"{OUT}/orfs.add.faa"); os.remove(f"{OUT}/orfs.add.domtbl")
genes = collections.defaultdict(list)
for line in open(f"{OUT}/orfs.faa"):
    if line[0] == ">":
        n = line[1:].strip()
        g, i, co, st = n.rsplit("|", 3)
        b, e = map(int, co.split("-"))
        genes[g].append((b, e, st, n))
for g in genes:
    genes[g].sort()
pf = collections.defaultdict(set)
for line in open(f"{OUT}/orfs.mob.domtbl"):
    if line[0] != "#":
        f = line.split()
        pf[f[0]].add(f[3])
lsr = collections.defaultdict(list)
for g, gl in genes.items():
    for b, e, st, n in gl:
        if classify_protein(sorted(pf.get(n, ())), (e - b + 1) // 3 - 1)[0] in ("LSR", "LSR_fragment"):
            lsr[g].append((b, e, st, n))
cpr = sorted(g for g, r in G.items() if r["host_group"] == "CPR")
print(f"genomes with genes {len(genes)}, ORFs {sum(len(v) for v in genes.values())}, CPR genomes {len(cpr)}, LSR genes in CPR {sum(len(lsr[g]) for g in cpr)}")

# ---- genome dereplication (CPR)
if not os.path.exists(f"{OUT}/skani_cpr.tsv"):
    with open(f"{OUT}/work/cpr_fasta.list", "w") as o:
        for g in cpr:
            o.write(G[g]["genome_fasta"] + "\n")
    subprocess.run(["/shared/software/bin/skani", "triangle", "-l", f"{OUT}/work/cpr_fasta.list", "-t", str(T), "-E", "--medium", "-o", f"{OUT}/skani_cpr.tsv.tmp"], check=True)
    os.rename(f"{OUT}/skani_cpr.tsv.tmp", f"{OUT}/skani_cpr.tsv")
path2g = {G[g]["genome_fasta"]: g for g in cpr}
par = {g: g for g in cpr}


def find(x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


for r in csv.DictReader(open(f"{OUT}/skani_cpr.tsv"), delimiter="\t"):
    if float(r["ANI"]) >= 99 and float(r["Align_fraction_ref"]) >= 80 and float(r["Align_fraction_query"]) >= 80:
        par[find(path2g[r["Ref_file"]])] = find(path2g[r["Query_file"]])
clusters = collections.defaultdict(list)
for g in cpr:
    clusters[find(g)].append(g)
rep_of = {}
for members in clusters.values():
    rep = max(members, key=lambda g: int(G[g]["genome_length"]))
    for g in members:
        rep_of[g] = rep
reps = sorted(set(rep_of.values()))
with open(f"{OUT}/cpr_genome_clusters.tsv", "w") as o:
    o.write("genome_id\trepresentative\tcluster_size\tdataset\ttax_class\n")
    for g in cpr:
        o.write(f"{g}\t{rep_of[g]}\t{sum(1 for x in cpr if rep_of[x] == rep_of[g])}\t{G[g]['dataset']}\t{G[g]['tax_class']}\n")
print(f"CPR genomes {len(cpr)} -> {len(reps)} representatives at ANI >= 99 % (clusters of size > 1: {sum(1 for m in clusters.values() if len(m) > 1)})")

# ---- loci: context of every hit, clustered by sequence
chits = [h for h in hits if G[h["genome"]]["host_group"] == "CPR"]
for i, h in enumerate(sorted(chits, key=lambda h: (h["genome"], h["b"])), 1):
    h["id"] = f"L{i:04d}"
    s = seq_of(h["genome"])
    c = s[max(0, h["b"] - 1 - CTX):h["e"] + CTX]
    h["ctx"] = c if h["strand"] == "+" else c.translate(RC)[::-1]
    lo = s[h["b"] - 1:h["e"]]
    h["seq"] = lo if h["strand"] == "+" else lo.translate(RC)[::-1]
with open(f"{OUT}/work/seq_primary.fna", "w") as o, open(f"{OUT}/work/records_all.tsv", "w") as t:
    t.write("source\tgenome_id\tsample\tid\tfilter\n")
    for h in chits:
        o.write(f">rel|{h['genome']}|x|{h['id']}\n{h['ctx']}\n")
        t.write(f"rel\t{h['genome']}\tx\t{h['id']}\tPASS\n")
env = dict(os.environ, PATH=f"{FND}:{os.environ['PATH']}")
subprocess.run([f"{FND}/python", f"{HERE}/cpr_elements/cluster_elements.py", OUT, str(T)], check=True, env=env)
cl = {}
for r in csv.DictReader(open(f"{OUT}/work/clusters_single.tsv"), delimiter="\t"):
    cl[r["name"].split("|")[-1]] = r["cluster"].split("|")[-1]
grp = collections.defaultdict(list)
for h in chits:
    grp[cl[h["id"]]].append(h)
flip = {"+": "-", "-": "+"}
ARR = {("-", "+"): "divergent", ("+", "+"): "codirectional_with_LOOT", ("-", "-"): "codirectional_against_LOOT", ("+", "-"): "convergent"}
loci = []
for members in grp.values():
    h = max(members, key=lambda x: (x["bits"], x["genome"] in reps))
    g, b, e, st = h["genome"], h["b"], h["e"], h["strand"]
    best = None
    for gb, ge, gs, n in lsr[g]:
        d = 0 if (gb <= e and ge >= b) else min(abs(gb - e), abs(b - ge))
        if best is None or d < best[0]:
            best = (d, gs, n)
    mid = (b + e) / 2
    os_ = genes[g]
    cover = [o for o in os_ if o[0] <= b and o[1] >= e]
    left = max((o for o in os_ if (o[0] + o[1]) / 2 < mid and o not in cover), key=lambda o: o[1], default=None)
    right = min((o for o in os_ if (o[0] + o[1]) / 2 >= mid and o not in cover), key=lambda o: o[0], default=None)
    if not left or not right:
        continue
    if st == "+":
        up, dn, ups, dns, upgap, dngap = left, right, left[2], right[2], b - left[1] - 1, right[0] - e - 1
    else:
        up, dn, ups, dns, upgap, dngap = right, left, flip[right[2]], flip[left[2]], right[0] - e - 1, b - left[1] - 1
    loci.append(dict(genome=g, contig=G[g]["contig"], loot_begin=b, loot_end=e, loot_strand=st, bits=h["bits"],
                     nearest_LSR=best[2] if best else "", nearest_LSR_distance_bp=best[0] if best else "",
                     LSR_strand_relative_to_LOOT=("same" if best[1] == st else "opposite") if best else "",
                     upstream_gene_strand_relative_to_LOOT=ups, upstream_gene_aa=(up[1] - up[0] + 1) // 3 - 1, upstream_gap_bp=upgap,
                     downstream_gene_strand_relative_to_LOOT=dns, downstream_gene_aa=(dn[1] - dn[0] + 1) // 3 - 1, downstream_gap_bp=dngap,
                     arrangement=ARR[(ups, dns)], inside_orf=len(cover), n_hits=len(members), n_genomes=len({m["genome"] for m in members}),
                     n_genome_clusters=len({rep_of[m["genome"]] for m in members}), dataset=G[g]["dataset"], tax_class=G[g]["tax_class"],
                     member_hits=";".join(f"{m['genome']}:{m['b']}" for m in members)))
loci.sort(key=lambda r: (r["genome"], r["loot_begin"]))
with open(f"{FIG}/loot_slide_loci_source_data.csv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(loci[0]))
    w.writeheader()
    w.writerows(loci)
print(f"CPR LOOT hits {len(chits)} -> {len(loci)} distinct loci; arrangements {dict(collections.Counter(r['arrangement'] for r in loci))}")

# ---- nulls on the representative genomes
nul = []
for win in (5000, 10000, 15000):
    tot = hit = 0
    for g in reps:
        n = int(G[g]["genome_length"])
        iv = [(b, e) for b, e, _, _ in lsr[g]]
        for s in range(1, max(2, n - 2 * win - 120), 1000):
            tot += 1
            hit += any(b <= s + 2 * win + 120 and e >= s for b, e in iv)
    k = sum(1 for r in loci if r["nearest_LSR_distance_bp"] != "" and int(r["nearest_LSR_distance_bp"]) <= win)
    nul.append(dict(test="LSR_within", parameter=f"{win} bp", observed_k=k, observed_n=len(loci), null_k=hit, null_n=tot,
                    null_definition=f"genome windows (1 kb step) of the {len(reps)} representative CPR genomes as wide as LOOT +- the distance, holding an LSR gene"))
pair, pair150 = collections.Counter(), collections.Counter()
for g in reps:
    gl = genes[g]
    for a, b in zip(gl, gl[1:]):
        k = "divergent" if (a[2], b[2]) == ("-", "+") else "convergent" if (a[2], b[2]) == ("+", "-") else "codirectional"
        pair[k] += 1
        if b[0] - a[1] - 1 >= 150:
            pair150[k] += 1
kdiv = sum(1 for r in loci if r["arrangement"] == "divergent")
for name, c in (("all adjacent gene pairs", pair), ("adjacent gene pairs with an intergenic gap >= 150 bp", pair150)):
    nul.append(dict(test="flanking_genes_divergent", parameter=name, observed_k=kdiv, observed_n=len(loci), null_k=c["divergent"], null_n=sum(c.values()),
                    null_definition="adjacent gene pairs of the representative CPR genomes, left gene on the minus and right gene on the plus strand"))
with open(f"{FIG}/loot_slide_null_source_data.csv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(nul[0]))
    w.writeheader()
    w.writerows(nul)
for r in nul:
    print(r["test"], r["parameter"], f"{r['observed_k']} / {r['observed_n']}", f"null {r['null_k']} / {r['null_n']} = {r['null_k'] / r['null_n']:.4f}")

# ---- structure
uniq = {}
for h in chits:
    uniq.setdefault(h["seq"], h["id"])
with open(f"{OUT}/work/loot_distinct.fna", "w") as o:
    for s, i in uniq.items():
        o.write(f">{i}\n{s}\n")
subprocess.run([f"{BAK}/cmalign", "--outformat", "Pfam", "-o", f"{OUT}/work/loot_distinct.stk", CM, f"{OUT}/work/loot_distinct.fna"], check=True, stdout=subprocess.DEVNULL)
txt = open(PS).read()
seq = re.search(r"/sequence \{ \(\\\n(.*?)\\\n\) \} def", txt, re.S).group(1).replace("\\\n", "").strip()
coor = [tuple(map(float, m)) for m in re.findall(r"\[(-?[\d.]+) (-?[\d.]+)\]", txt[txt.index("/coor ["):txt.index("] def", txt.index("/coor ["))])]
pairs = [tuple(map(int, m)) for m in re.findall(r"\[(\d+) (\d+)\]", txt[txt.index("/pairs ["):txt.index("] def", txt.index("/pairs ["))])]
aln, rf = {}, ""
for line in open(f"{OUT}/work/loot_distinct.stk"):
    if line.startswith("#=GC RF"):
        rf += line.split(None, 2)[2].rstrip("\n")
    elif line.strip() and line[0] != "#" and not line.startswith("//"):
        n, s = line.split()
        aln[n] = aln.get(n, "") + s
cols = [i for i, c in enumerate(rf) if c not in ".~"]
assert len(cols) == len(seq) == len(coor), (len(cols), len(seq), len(coor))
partner = {}
for i, j in pairs:
    partner[i], partner[j] = j, i
WC = {"AU", "UA", "GC", "CG"}
CAN = WC | {"GU", "UG"}
MINP = max(10, len(aln) // 2)
srows = []
for k, col in enumerate(cols, 1):
    nts = [s[col].upper() for s in aln.values() if s[col] not in "-.~"]
    top = collections.Counter(nts).most_common(1)[0] if nts else ("", 0)
    row = dict(position=k, consensus_nt=seq[k - 1], x=coor[k - 1][0], y=coor[k - 1][1], partner=partner.get(k, ""), n_sequences_with_nt=len(nts),
               most_common_nt=top[0], most_common_nt_frac=round(top[1] / len(nts), 3) if nts else "", pair_n="", pair_canonical_frac="",
               pair_wc_types="", pair_class="unpaired", n_sequences=len(aln))
    if k in partner:
        c2 = cols[partner[k] - 1]
        pr = [(s[col] + s[c2]).upper() for s in aln.values() if s[col] not in "-.~" and s[c2] not in "-.~"]
        can = sum(p in CAN for p in pr) / len(pr) if pr else 0
        types = sorted({p if k < partner[k] else p[::-1] for p in pr if p in WC})
        row.update(pair_n=len(pr), pair_canonical_frac=round(can, 3), pair_wc_types=";".join(types),
                   pair_class=("covarying" if (len(pr) >= MINP and can >= 0.9 and len(types) >= 2) else "conserved_pair" if (len(pr) >= MINP and can >= 0.9) else "other_pair"))
    srows.append(row)
with open(f"{FIG}/loot_slide_structure_source_data.csv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(srows[0]))
    w.writeheader()
    w.writerows(srows)
pc = collections.Counter(r["pair_class"] for r in srows if r["partner"] != "" and r["position"] < r["partner"])
other = {k: v for k, v in scanned.items() if k != "CPR"}
meta = dict(genomes_scanned=dict(scanned), loot_hits_by_host_group=dict(by_group), cpr_genomes=len(cpr), cpr_representatives=len(reps),
            cpr_hits=len(chits), distinct_loci=len(loci), distinct_loot_sequences=len(aln), pair_classes=dict(pc),
            subtitle=(f"{len(loci)} distinct loci ({len(chits)} hits) in {len(cpr)} CPR genomes ({len(reps)} at < 99 % ANI); "
                      + ("no hit" if not sum(v for k, v in by_group.items() if k != "CPR") else f"{sum(v for k, v in by_group.items() if k != 'CPR')} hits")
                      + f" in {sum(other.values()):,} other genomes"))
json.dump(meta, open(f"{FIG}/loot_slide_meta.json", "w"), indent=1)
print(json.dumps(meta, indent=1))
