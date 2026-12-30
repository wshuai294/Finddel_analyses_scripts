#!/usr/bin/env python
"""Do the large serine recombinases (LSR) and type IV secretion systems (T4SS) of the CPR genomes occur together?
(shuai 2026-11-11: "CPR genome 里面，LSR 和 T4SS 是否经常一起出现？使用类似 LOOT RNA 和 LSR 的分析".)

The frame is the LOOT / LSR analysis of bench/loot_release_stats.py, on the same genomes, genes and dereplication:
  genomes   the CPR genomes of a release of bench/release_complete_indels.py (one circular contig each); the nulls are
            taken on one representative per 99 % ANI cluster (<loot dir>/cpr_genome_clusters.tsv)
  genes     <loot dir>/orfs.faa (pyrodigal meta); LSR = pattern_common.classify_protein on the Pfam 36 mobility subset
            (<loot dir>/orfs.mob.domtbl), LSR or LSR_fragment, exactly as in the LOOT analysis
  T4SS      hmmsearch of the 125 CONJScan profiles (MacSyFinder model package, each profile's own gathering score,
            profile coverage >= 0.5 as in MacSyFinder) and of 70 Pfam 36 conjugation families (--cut_ga). One role
            per protein:
              virb4          CONJScan virb4
              t4cp           CONJScan t4cp1 / t4cp2 (best profile of the protein), or Pfam T4SS-DNA_transf / TrwB_AAD_bind
              relaxase       CONJScan MOB*, or Pfam Relaxase / MobA_MobL / Mob_Pre / TrwC / TraI_2 / MobL
              relaxase_like  Pfam Replic_Relax alone
              mpf            another mating-pair-formation profile (VirB2, VirB3-like, VirB6, ...) or Pfam family
              pilin_like     Pfam T4SS_pilin alone: support, never a seed (six per CPR genome)
            NOT T4SS genes: VirB11 / T2SSE ATPases (the type IV pilus PilB / PilT of every CPR genome), FtsK_SpoIIIE /
            tcpA (the cell-division FtsK), AAA_10, P-loop_TraG, TraG-D_C or SLT alone.
  loci      T4SS genes of a genome chained when <= 10 genes apart (circular); pilin_like genes within 10 genes join.
            MPF locus = holds a virb4; T4CP locus = a t4cp without virb4; else relaxase / mpf_only.
  tests     distance of every locus to the nearest LSR gene (0 when the LSR is inside the span). Null: the locus placed
            uniformly on its own circular genome (the LSR genes fixed); the count within a distance is Poisson-binomial,
            the p value exact. The same with the roles swapped (every LSR against the fixed T4SS loci).
  elements  the non-redundant Finddel elements of the CPR genomes (the CPR rows of <fig3_elements.csv>, each on its chosen
            record, rows of <ie dir>/records.tsv; bench/element_filter.py; NOT <ie dir>/elements.tsv, the cluster seeds):
            the genes >= 50 % inside the element take the same roles; element class (LSR / tyrosine / ...) against
            T4SS content.
Writes into <out dir>: t4ss_genes.tsv, t4ss_loci.tsv, per_genome.tsv, lsr_genes.tsv, tests.tsv, elements_t4ss.tsv,
elements_summary.tsv, summary.json.
usage (env finddel; hmmsearch of bakta_env):
  python bench/cpr_t4ss_lsr.py <release dir> <loot dir> <ie dir> <out dir> <fig3_elements.csv> [threads=6]
"""
import hashlib
import collections
import csv
import glob
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + "/cpr_elements")
from pattern_common import classify_protein  # noqa: E402
import element_filter  # noqa: E402

REL, LOOT, IE, OUT, ELEMENTS = sys.argv[1:6]
T = int(sys.argv[6]) if len(sys.argv) > 6 else 6
BAK = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
CONJ = os.path.expanduser("~/.macsyfinder/models/CONJScan/profiles")
GAP = 10                                  # genes between two members of one locus
DIST = (0, 5000, 10000, 15000, 25000)
os.makedirs(f"{OUT}/work", exist_ok=True)

PF_NAMES = """CagE_TrbE_VirB TraC_F_IV AAA_10 T4SS-DNA_transf TrwB_AAD_bind TraG-D_C TraD_N P-loop_TraG TraG_N VirB3 VirB7
VirB8 CagX TrbI TrbL TrbL_2 TrbL_3 TrbL_4 TrbL_5 TrbC T4SS_pilin T4SS T4SS_CagC TraE TraK TraK_2 TraL TraU TraV TraW_N
TrbC_Ftype TrbI_Ftype TraF TraF_2 F_T4SS_TraN P_T4SS_TraN TraH TraH_2 TpcC TcpC-like_C CtnDOT_TraJ TraL_transposon
Transposon_TraM TraO TraQ_transposon TrbE TrbH TrbK TrbM Relaxase Relaxase_C Relaxase_M MobA_MobL MobL Mob_Pre
Mobilization_B MobC TrwC TraI_2 TraI_2_C TraI_2B TraI_C T4SS_TraI ssDNA_TraI_N Replic_Relax VirD1 T2SSE FtsK_SpoIIIE
TcpE SLT""".split()
PF_T4CP = {"T4SS-DNA_transf", "TrwB_AAD_bind"}
PF_RELAX = {"Relaxase", "MobA_MobL", "Mob_Pre", "TrwC", "TraI_2", "MobL", "T4SS_TraI"}
PF_NOT = {"T2SSE", "FtsK_SpoIIIE", "AAA_10", "P-loop_TraG", "TraG-D_C", "SLT", "T4SS_pilin", "Replic_Relax", "TraD_N",
          "TraG_N", "MobC", "Relaxase_C", "Relaxase_M", "TraI_2_C", "TraI_2B", "TraI_C", "ssDNA_TraI_N", "Mobilization_B"} | PF_T4CP | PF_RELAX
CJ_NOT = {"T_virB11", "tcpA"}          # PilB / PilT-like and FtsK-like ATPases
# Fixed database size (-Z) of every search whose hits are kept or dropped by an E-value (here CONJScan -E 1e-3; in
# bench/cpr_t4ss_matrix_genes.py the Pfam rescue and phmmer searches, which read this value from summary.json). Mechanism: an
# E-value scales with the number of searched sequences, so without a fixed Z the same protein passes or fails with the
# composition of the searched set (R48059_017, Pfam TrbL, 17 bits: E 0.0016 among 9,831 proteins, 0.00095 among 5,870).
# 9831 = the proteins of the unfiltered element set of release 2026-12-22, at which the thresholds were set and the calls
# read. The --cut_ga searches are bit-score rules and need no Z. NOT applied to the genome-wide CONJScan search: its calls
# were read at the size of the genome protein set (at 9831 more weak hits pass and the genome tables change).
SEARCH_Z = 9831


def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


# ---- profiles
if not os.path.exists(f"{OUT}/work/pfam_t4ss.hmm"):
    open(f"{OUT}/work/pfam_t4ss.names", "w").write("\n".join(PF_NAMES) + "\n")
    with open(f"{OUT}/work/pfam_t4ss.hmm.tmp", "w") as o:
        subprocess.run([f"{BAK}/hmmfetch", "-f", PFAM, f"{OUT}/work/pfam_t4ss.names"], check=True, stdout=o)
    os.rename(f"{OUT}/work/pfam_t4ss.hmm.tmp", f"{OUT}/work/pfam_t4ss.hmm")
if not os.path.exists(f"{OUT}/work/conjscan.hmm"):         # the package mixes HMMER3/b and 3/f files: convert each
    with open(f"{OUT}/work/conjscan.hmm.tmp", "w") as o:
        for f in sorted(glob.glob(f"{CONJ}/*.hmm")):
            subprocess.run([f"{BAK}/hmmconvert", f], check=True, stdout=o)
    os.rename(f"{OUT}/work/conjscan.hmm.tmp", f"{OUT}/work/conjscan.hmm")
GA = {}
for line in open(f"{OUT}/work/conjscan.hmm"):
    if line.startswith("NAME"):
        nm = line.split()[1]
    elif line.startswith("GA"):
        GA[nm] = float(line.split()[1])


def made_from(out, *inputs):
    """True when `out` exists and was made from these inputs (paths are read, other strings taken as they are): the key
    stands in `out`.key. A work folder made for another record set or another option is searched again, not reused
    (2026-12-28: the element set went from the cluster seeds to the chosen records, and the E-value searches got -Z)."""
    h = hashlib.sha1()
    for x in inputs:
        h.update(open(x, "rb").read() if os.path.exists(x) else x.encode())
    made_from.key = h.hexdigest()
    return os.path.exists(out) and os.path.exists(out + ".key") and open(out + ".key").read().strip() == made_from.key


def mark(out):
    open(out + ".key", "w").write(made_from.key + "\n")


def search(faa, tag):
    for hmm, opt, name in ((f"{OUT}/work/pfam_t4ss.hmm", ["--cut_ga"], "pfam_t4ss"), (f"{OUT}/work/conjscan.hmm", ["-E", "1e-3"] + (["-Z", str(SEARCH_Z)] if tag == "elements_" else []), "conjscan")):
        out = f"{OUT}/{tag}{name}.domtbl"
        # the element search follows the record set and the options; the genome search is a fixed set of the release
        if not (made_from(out, faa, " ".join(opt)) if tag == "elements_" else os.path.exists(out)):
            subprocess.run([f"{BAK}/hmmsearch"] + opt + ["--cpu", str(T), "--domtblout", out + ".tmp", "-o", "/dev/null", hmm, faa], check=True)
            os.rename(out + ".tmp", out)
            if tag == "elements_":
                mark(out)
    pf, cj = collections.defaultdict(dict), collections.defaultdict(dict)
    for line in open(f"{OUT}/{tag}pfam_t4ss.domtbl"):
        if line[0] != "#":
            f = line.split()
            pf[f[0]][f[3]] = max(pf[f[0]].get(f[3], 0.0), float(f[7]))
    cov = collections.defaultdict(float)
    for line in open(f"{OUT}/{tag}conjscan.domtbl"):
        if line[0] != "#":
            f = line.split()
            if float(f[7]) >= GA[f[3]]:
                cov[(f[0], f[3])] = max(cov[(f[0], f[3])], (int(f[16]) - int(f[15]) + 1) / int(f[5]))
                cj[f[0]][f[3]] = float(f[7])
    for (p, k), c in cov.items():
        if c < 0.5:
            del cj[p][k]
    return pf, cj


def role_of(p, pf, cj):
    """(role, evidence) of one protein; role None when it is no T4SS gene."""
    c = {k: v for k, v in cj.get(p, {}).items() if k not in CJ_NOT}
    d = pf.get(p, {})
    ev = ";".join([f"CONJScan:{k}({v:.0f})" for k, v in sorted(c.items(), key=lambda x: -x[1])]
                  + [f"Pfam:{k}({v:.0f})" for k, v in sorted(d.items(), key=lambda x: -x[1])])
    if c:
        top = max(c, key=c.get)
        if top == "virb4":
            return "virb4", ev
        if top in ("t4cp1", "t4cp2"):
            return "t4cp", ev
        if top.startswith("MOB"):
            return "relaxase", ev
        return "mpf", ev
    if set(d) & PF_T4CP:
        return "t4cp", ev
    if set(d) & PF_RELAX:
        return "relaxase", ev
    if set(d) - PF_NOT:
        return "mpf", ev
    if "Replic_Relax" in d:
        return "relaxase_like", ev
    if "T4SS_pilin" in d:
        return "pilin_like", ev
    return None, ev


SEED = ("virb4", "t4cp", "relaxase", "relaxase_like", "mpf")

# ---- genomes, genes, LSR
G = {r["genome_id"]: r for r in tsv(f"{REL}/genomes.tsv") if r["host_group"] == "CPR"}
rep_of = {r["genome_id"]: r["representative"] for r in tsv(f"{LOOT}/cpr_genome_clusters.tsv")}
cpr = sorted(G)
assert set(cpr) == set(rep_of), "the LOOT dereplication covers another genome set"
reps = sorted(set(rep_of.values()))
genes = collections.defaultdict(list)
for line in open(f"{LOOT}/orfs.faa"):
    if line[0] == ">":
        n = line[1:].strip()
        g, i, co, st = n.rsplit("|", 3)
        if g in G:
            b, e = map(int, co.split("-"))
            genes[g].append((b, e, st, n))
mob = collections.defaultdict(set)
for line in open(f"{LOOT}/orfs.mob.domtbl"):
    if line[0] != "#":
        f = line.split()
        mob[f[0]].add(f[3])
lsr = collections.defaultdict(list)
for g in cpr:
    genes[g].sort()
    for i, (b, e, st, n) in enumerate(genes[g]):
        k = classify_protein(sorted(mob.get(n, ())), (e - b + 1) // 3 - 1)[0]
        if k in ("LSR", "LSR_fragment"):
            lsr[g].append((b, e, st, n, i, k))
pf, cj = search(f"{LOOT}/orfs.faa", "")
role = {}
for g in cpr:
    for b, e, st, n in genes[g]:
        r, ev = role_of(n, pf, cj)
        if r:
            role[n] = (r, ev)


def circ_dist(a, b, n):
    """Distance between two closed intervals on a circle of length n (0 when they overlap); an interval may run past n."""
    return min(max(0, b[0] + k - a[1], a[0] - b[1] - k) for k in (-n, 0, n))


# ---- loci
loci, grows = [], []
for g in cpr:
    gl, n = genes[g], int(G[g]["genome_length"])
    seeds = [i for i, x in enumerate(gl) if role.get(x[3], ("",))[0] in SEED]
    pil = [i for i, x in enumerate(gl) if role.get(x[3], ("",))[0] == "pilin_like"]
    groups = []
    for i in seeds:
        if groups and i - groups[-1][-1] <= GAP:
            groups[-1].append(i)
        else:
            groups.append([i])
    if len(groups) > 1 and groups[0][0] + len(gl) - groups[-1][-1] <= GAP:      # the circle closes
        groups[0] = groups.pop() + groups[0]
    for k, grp in enumerate(groups, 1):
        mem = list(grp)
        for i in pil:                                             # pilin-like genes within GAP genes of a member join
            if any(min(abs(i - j), len(gl) - abs(i - j)) <= GAP for j in grp):
                mem.append(i)
        wrap = grp[0] > grp[-1]
        mem.sort(key=lambda i: (i < grp[0]) if wrap else 0)
        order = sorted(mem) if not wrap else sorted([i for i in mem if i >= grp[0]]) + sorted([i for i in mem if i < grp[0]])
        b, e = gl[order[0]][0], gl[order[-1]][1]
        roles = collections.Counter(role[gl[i][3]][0] for i in mem)
        kind = "MPF" if roles["virb4"] else "T4CP" if roles["t4cp"] else "relaxase" if (roles["relaxase"] or roles["relaxase_like"]) else "mpf_only"
        span = (b, e) if b <= e else (b, e + n)
        best = None
        for lb, le, ls, ln, li, lk in lsr[g]:
            d = circ_dist(span, (lb, le), n)
            gd = 0 if li in range(min(order), max(order) + 1) and not wrap else min(min(abs(li - j), len(gl) - abs(li - j)) for j in order)
            if best is None or d < best[0]:
                best = (d, gd, ln, ls, lk)
        lid = f"{g}|T{k}"
        loci.append(dict(locus=lid, genome=g, representative=rep_of[g], is_representative_genome=int(rep_of[g] == g), begin=b, end=e,
                         width_bp=span[1] - span[0] + 1, kind=kind, n_genes=len(mem), n_virb4=roles["virb4"], n_t4cp=roles["t4cp"],
                         n_relaxase=roles["relaxase"], n_relaxase_like=roles["relaxase_like"], n_mpf=roles["mpf"], n_pilin_like=roles["pilin_like"],
                         conjugative_like=int(bool(roles["virb4"] and roles["t4cp"] and (roles["relaxase"] or roles["relaxase_like"]))),
                         nearest_LSR=best[2] if best else "", nearest_LSR_distance_bp=best[0] if best else "",
                         nearest_LSR_distance_genes=best[1] if best else "", nearest_LSR_kind=best[4] if best else "",
                         tax_class=G[g]["tax_class"], dataset=G[g]["dataset"], habitat=G[g]["habitat"],
                         genes=";".join(f"{gl[i][3].split('|')[1]}:{role[gl[i][3]][0]}" for i in order)))
        for i in order:
            b_, e_, st_, n_ = gl[i]
            grows.append(dict(genome=g, locus=lid, gene_index=i + 1, begin=b_, end=e_, strand=st_, aa=(e_ - b_ + 1) // 3 - 1, role=role[n_][0], evidence=role[n_][1], protein=n_))
    inl = {r["protein"] for r in grows if r["genome"] == g}
    for i in pil:                                                 # the pilin-like genes outside every locus
        b_, e_, st_, n_ = gl[i]
        if n_ not in inl:
            grows.append(dict(genome=g, locus="", gene_index=i + 1, begin=b_, end=e_, strand=st_, aa=(e_ - b_ + 1) // 3 - 1, role="pilin_like", evidence=role[n_][1], protein=n_))


def write(path, rows):
    with open(path, "w", newline="") as o:
        w = csv.DictWriter(o, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


write(f"{OUT}/t4ss_loci.tsv", loci)
write(f"{OUT}/t4ss_genes.tsv", grows)
lrows = []
for g in cpr:
    n = int(G[g]["genome_length"])
    for lb, le, ls, ln, li, lk in lsr[g]:
        best = None
        for r in loci:
            if r["genome"] == g:
                sp = (r["begin"], r["end"] if r["begin"] <= r["end"] else r["end"] + n)
                d = circ_dist(sp, (lb, le), n)
                if best is None or d < best[0]:
                    best = (d, r["locus"], r["kind"])
        lrows.append(dict(genome=g, is_representative_genome=int(rep_of[g] == g), protein=ln, begin=lb, end=le, strand=ls, kind=lk,
                          nearest_T4SS_locus=best[1] if best else "", nearest_T4SS_kind=best[2] if best else "",
                          nearest_T4SS_distance_bp=best[0] if best else ""))
write(f"{OUT}/lsr_genes.tsv", lrows)
pg = []
for g in cpr:
    lc = [r for r in loci if r["genome"] == g]
    pg.append(dict(genome=g, representative=rep_of[g], is_representative_genome=int(rep_of[g] == g), tax_class=G[g]["tax_class"], habitat=G[g]["habitat"],
                   genome_length=G[g]["genome_length"], n_genes=len(genes[g]), n_LSR=sum(1 for x in lsr[g] if x[5] == "LSR"),
                   n_LSR_fragment=sum(1 for x in lsr[g] if x[5] == "LSR_fragment"),
                   n_virb4=sum(r["n_virb4"] for r in lc), n_t4cp=sum(r["n_t4cp"] for r in lc), n_relaxase=sum(r["n_relaxase"] for r in lc),
                   n_relaxase_like=sum(r["n_relaxase_like"] for r in lc), n_mpf=sum(r["n_mpf"] for r in lc),
                   n_pilin_like=sum(1 for r in grows if r["genome"] == g and r["role"] == "pilin_like"),
                   n_MPF_loci=sum(1 for r in lc if r["kind"] == "MPF"), n_T4CP_loci=sum(1 for r in lc if r["kind"] == "T4CP"),
                   n_relaxase_loci=sum(1 for r in lc if r["kind"] == "relaxase"), n_mpf_only_loci=sum(1 for r in lc if r["kind"] == "mpf_only"),
                   n_conjugative_like_loci=sum(r["conjugative_like"] for r in lc)))
write(f"{OUT}/per_genome.tsv", pg)


# ---- tests: uniform placement of the moving feature on its own circular genome, the other feature fixed
def p_near(width, n, fixed, d):
    """Fraction of the n start positions at which an interval of this width lies within d bp of a fixed interval."""
    iv = []
    for b, e in fixed:
        lo, hi = b - d - width + 1, e + d
        if hi - lo + 1 >= n:
            return 1.0
        lo %= n
        hi = lo + (e + d - (b - d - width + 1))
        iv.append((lo, min(hi, n - 1)))
        if hi >= n:
            iv.append((0, hi - n))
    iv.sort()
    tot, cur = 0, None
    for lo, hi in iv:
        if cur and lo <= cur[1] + 1:
            cur[1] = max(cur[1], hi)
        else:
            if cur:
                tot += cur[1] - cur[0] + 1
            cur = [lo, hi]
    if cur:
        tot += cur[1] - cur[0] + 1
    return min(1.0, tot / n)


def pb_tail(ps, k):
    """P(X >= k) of a Poisson-binomial with success probabilities ps."""
    dist = [1.0]
    for p in ps:
        new = [0.0] * (len(dist) + 1)
        for i, v in enumerate(dist):
            new[i] += v * (1 - p)
            new[i + 1] += v * p
        dist = new
    return sum(dist[k:])


tests = []
lsr_iv = {g: [(x[0], x[1]) for x in lsr[g]] for g in cpr}
for sel, name in ((lambda r: True, "all T4SS loci"), (lambda r: r["kind"] == "MPF", "MPF loci (with VirB4)"),
                  (lambda r: r["kind"] == "T4CP", "T4CP loci (coupling protein, no VirB4)"),
                  (lambda r: r["kind"] in ("relaxase", "mpf_only"), "relaxase / mpf-only loci")):
    for gset, gname in ((reps, "representative genomes"), (cpr, "all genomes")):
        rr = [r for r in loci if sel(r) and r["genome"] in set(gset)]
        for d in DIST:
            obs = sum(1 for r in rr if r["nearest_LSR_distance_bp"] != "" and r["nearest_LSR_distance_bp"] <= d)
            ps = [p_near(r["width_bp"], int(G[r["genome"]]["genome_length"]), lsr_iv[r["genome"]], d) for r in rr]
            tests.append(dict(moving=name, fixed="LSR genes", genomes=gname, n_genomes=len(gset), distance_bp=d, observed=obs, n=len(rr),
                              expected=round(sum(ps), 2), enrichment=round(obs / sum(ps), 2) if sum(ps) else "", p_upper=f"{pb_tail(ps, obs):.3g}"))
for sel, name in ((lambda r: True, "all T4SS loci"), (lambda r: r["kind"] == "MPF", "MPF loci (with VirB4)"),
                  (lambda r: r["kind"] == "T4CP", "T4CP loci (coupling protein, no VirB4)")):
    for gset, gname in ((reps, "representative genomes"), (cpr, "all genomes")):
        fixed = collections.defaultdict(list)
        for r in loci:
            if sel(r):
                n = int(G[r["genome"]]["genome_length"])
                fixed[r["genome"]].append((r["begin"], r["end"] if r["begin"] <= r["end"] else r["end"] + n))
        mv = [(g, x) for g in gset for x in lsr[g]]
        for d in DIST:
            obs, ps = 0, []
            for g, x in mv:
                n = int(G[g]["genome_length"])
                obs += any(circ_dist(sp, (x[0], x[1]), n) <= d for sp in fixed[g])
                ps.append(p_near(x[1] - x[0] + 1, n, fixed[g], d) if fixed[g] else 0.0)
            tests.append(dict(moving="LSR genes", fixed=name, genomes=gname, n_genomes=len(gset), distance_bp=d, observed=obs, n=len(mv),
                              expected=round(sum(ps), 2), enrichment=round(obs / sum(ps), 2) if sum(ps) else "", p_upper=f"{pb_tail(ps, obs):.3g}"))
write(f"{OUT}/tests.tsv", tests)

# ---- Finddel elements of the CPR genomes
el = element_filter.record_rows(tsv(f"{IE}/records.tsv"),
                                [r for r in csv.DictReader(open(ELEMENTS)) if r["host_group"] == "CPR"])
recs = {r["rec"] for r in el}
gin = collections.defaultdict(list)
for x in tsv(f"{IE}/context_genes.tsv"):
    if x["rec"] in recs and x["class"] == "in_element":
        gin[x["rec"]].append(x["protein"])
want = {p for v in gin.values() for p in v}
with open(f"{OUT}/work/element_proteins.faa.tmp", "w") as o:      # written every time: the proteins of THIS record set
    keep = False
    for line in open(f"{IE}/context_proteins.faa"):
        if line[0] == ">":
            keep = line[1:].split()[0] in want
        if keep:
            o.write(line)
os.rename(f"{OUT}/work/element_proteins.faa.tmp", f"{OUT}/work/element_proteins.faa")
epf, ecj = search(f"{OUT}/work/element_proteins.faa", "elements_")
erows = []
for r in el:
    rl = collections.defaultdict(list)
    for p in gin[r["rec"]]:
        k, ev = role_of(p, epf, ecj)
        if k:
            rl[k].append(f"{p}[{ev}]")
    seedn = sum(len(rl[k]) for k in SEED)
    content = ("conjugative_like" if rl["virb4"] and rl["t4cp"] and (rl["relaxase"] or rl["relaxase_like"]) else "MPF" if rl["virb4"]
               else "T4CP" if rl["t4cp"] else "relaxase" if (rl["relaxase"] or rl["relaxase_like"]) else "mpf_only" if rl["mpf"] else "none")
    erows.append(dict(rec=r["rec"], element=r["element"], record_uid=r["record_uid"], genome_id=r["genome_id"], type=r["type"], length=r["length"], filter=r["filter"],
                      tax_class=r["tax_class"], habitat=r["habitat"], class_in_element=r["class_in_element"], class_with_flank_edge=r["class_with_flank_edge"],
                      tRNA=r["tRNA"], tRNA_junction_class=r["tRNA_junction_class"], n_genes_in=r["n_genes_in"], cluster_records=r["cluster_records"],
                      t4ss_content=content, n_t4ss_genes=seedn, n_virb4=len(rl["virb4"]), n_t4cp=len(rl["t4cp"]), n_relaxase=len(rl["relaxase"]),
                      n_relaxase_like=len(rl["relaxase_like"]), n_mpf=len(rl["mpf"]), n_pilin_like=len(rl["pilin_like"]),
                      release_conjugation_genes_in=r["conjugation_genes_in"], release_carrier=r["carrier"],
                      t4ss_genes=";".join(x for k in SEED + ("pilin_like",) for x in rl[k])))
write(f"{OUT}/elements_t4ss.tsv", erows)
es = []
for lo, hi, lab in ((0, 10**9, "all sizes"), (5000, 10**9, ">= 5 kb"), (10000, 10**9, ">= 10 kb")):
    for cls in ("LSR", "tyrosine_recombinase", "small_serine_recombinase", "DDE_IS_transposase", "none"):
        rr = [r for r in erows if r["class_in_element"] == cls and lo <= int(r["length"]) < hi]
        c = collections.Counter(r["t4ss_content"] for r in rr)
        es.append(dict(size=lab, class_in_element=cls, n_elements=len(rr), any_T4SS_gene=len(rr) - c["none"], conjugative_like=c["conjugative_like"],
                       MPF_no_relaxase=c["MPF"], T4CP=c["T4CP"], relaxase=c["relaxase"], mpf_only=c["mpf_only"]))
write(f"{OUT}/elements_summary.tsv", es)

# ---- summary
rl_ = [r for r in loci if r["is_representative_genome"]]
summ = dict(
    search_z=SEARCH_Z,
    cpr_genomes=len(cpr), representatives=len(reps),
    genomes_with_virb4=sum(1 for r in pg if r["n_virb4"]), representatives_with_virb4=sum(1 for r in pg if r["n_virb4"] and r["is_representative_genome"]),
    genomes_with_t4cp=sum(1 for r in pg if r["n_t4cp"]), genomes_with_relaxase=sum(1 for r in pg if r["n_relaxase"]),
    genomes_with_LSR=sum(1 for r in pg if r["n_LSR"] + r["n_LSR_fragment"]),
    representatives_with_LSR=sum(1 for r in pg if (r["n_LSR"] + r["n_LSR_fragment"]) and r["is_representative_genome"]),
    lsr_genes=len(lrows), lsr_genes_representatives=sum(r["is_representative_genome"] for r in lrows),
    role_proteins=dict(collections.Counter(v[0] for v in role.values())),
    loci_all=dict(collections.Counter(r["kind"] for r in loci)), loci_representatives=dict(collections.Counter(r["kind"] for r in rl_)),
    conjugative_like_loci_all=sum(r["conjugative_like"] for r in loci), conjugative_like_loci_representatives=sum(r["conjugative_like"] for r in rl_),
    virb4_per_genome=dict(collections.Counter(r["n_virb4"] for r in pg)),
    pilin_like_in_loci=sum(1 for r in grows if r["role"] == "pilin_like" and r["locus"]), pilin_like_total=sum(1 for r in grows if r["role"] == "pilin_like"),
    elements=len(erows))
json.dump(summ, open(f"{OUT}/summary.json", "w"), indent=1)
print(json.dumps(summ, indent=1))
print("\nmoving\tfixed\tgenomes\tdistance\tobserved / n\texpected\tenrichment\tp")
for t in tests:
    print(t["moving"], t["fixed"], t["genomes"], t["distance_bp"], f"{t['observed']} / {t['n']}", t["expected"], t["enrichment"], t["p_upper"], sep="\t")
print()
for r in es:
    print("\t".join(f"{k}={v}" for k, v in r.items()))
