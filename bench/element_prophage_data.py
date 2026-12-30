#!/usr/bin/env python
"""Prophages among the elements and a gene-sharing network of them (shuai 2026-11-18: "How many are prophages, what
characterizes these prophages, and can a network be built from them?").

Elements = the non-redundant elements of Figure 2 (panel_b_events.csv: set == survey, element_rep == 1; an element = a complete
InDel >= 500 bp with a mobility gene inside, one per sequence cluster), as in bench/element_amg_stats.py.

Groups (never merged silently):
  prophage          finddel annotate class prophage (rule R2: >= 3 virion genes incl. a terminase, portal or major capsid,
                    judged on bakta names + the carrier HMMs, so a prophage can have 0 hits of the 3 carrier.hmm hallmark profiles)
  phage_satellite   class phage_satellite (rule R1b, finddel/satellite.py)
  phage_like_other  carrier == phage_like (>= 2 hallmark hits of terL / portal / capsid) in a class other than the two above
Steps (every step writes its file into <out>/work and is skipped when the file exists; delete it to redo):
  1  element sequences (context.fna cut at left_flank, element_len), no flanks
  2  CheckV end_to_end on the phage-set elements (checkv quality, completeness, viral / host genes, AAI closest database genome)
  3  PHROG annotation (pyhmmer, same Z / E cut-off as bench/phage_phrog_search.py) of the in_element proteins of the phage set
  4  mmseqs protein clusters of the in_element proteins of prophage + phage_satellite elements (the network nodes)
  5  gene-sharing network, vConTACT2 sense: for every pair of elements the hypergeometric probability of sharing >= k clusters,
     score = -log10(P x number of pairs), edge when score >= 1; connected components; MCL communities (inflation 2.0)
  6  tests of the network: edges within the same phylum / genus / habitat vs label permutation; cross-habitat / cross-phylum edges
Output in <out dir>: prophage_elements.tsv, prophage_summary.tsv (counts and rates), prophage_compare.tsv (feature by class),
  prophage_clusters.tsv (the records / genomes / samples / habitats of each cluster), nodes.tsv, edges.tsv, protein_clusters.tsv,
  components.tsv, network_tests.tsv, cross_edges.tsv, hubs.tsv, odd_prophages.tsv, run.log, work/
usage: python bench/element_prophage_data.py <out dir> [<panel_b_events.csv>]     (env finddel; checkv, mmseqs, mcl from /shared/software/bin)
"""
import collections
import csv
import math
import os
import random
import re
import subprocess
import sys
import time

OUT = sys.argv[1]
ROOT = "/groups/banfield/projects/multienv/findel"
HERE = os.path.dirname(os.path.abspath(__file__))
EV = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "figures/paper_final/fig2_indel_landscape/source_data/panel_b_events.csv")
IE = f"{ROOT}/release/indel_mobility_gene_2026-11-16_sides"
CI = f"{ROOT}/release/complete_indels_2026-11-16/complete_indels_ge500bp.tsv"
AMG = f"{ROOT}/release/element_amg_2026-11-18/element_amg_elements.tsv"
PHROG = f"{ROOT}/db/phrog/pharokka_v1.11.0_databases"
CHECKV_DB = f"{ROOT}/db/checkv_v1.5/checkv-db-v1.5"  # the copy in /shared/db/checkv is group-restricted (genome_db unreadable): downloaded 2026-11-18 from portal.nersc.gov/CheckV
BIN = "/shared/software/bin"
THREADS = 8
SEED = 1
N_PERM = 10000
MMSEQS = dict(sens="7.5", evalue="1e-3", cov="0.5", cov_mode="0", min_id="0.25")  # see PARAMS in the report
SIG = 1.0  # vConTACT2 significance score threshold
MCL_I = "2.0"  # vConTACT2 default inflation
VIRION_CATS = {"head and packaging", "connector", "tail"}
csv.field_size_limit(10 ** 9)
os.makedirs(f"{OUT}/work", exist_ok=True)
LOG = open(f"{OUT}/run.log", "a")


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def tsv(fn, delim="\t"):
    return list(csv.DictReader(open(fn), delimiter=delim))


def write(fn, rows, cols=None):
    cols = cols or list(rows[0])
    with open(f"{OUT}/{fn}", "w") as fo:
        w = csv.DictWriter(fo, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    log(f"wrote {fn}: {len(rows)} rows")


def med(v):
    v = sorted(v)
    return v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2 if v else float("nan")


def quant(v, q):
    v = sorted(v)
    if not v:
        return float("nan")
    p = q * (len(v) - 1)
    lo = int(p)
    return v[lo] + (v[min(lo + 1, len(v) - 1)] - v[lo]) * (p - lo)


def rank_sum_p(x, y):
    """Two-sided Mann-Whitney U, normal approximation with tie correction (no scipy in env finddel)."""
    n1, n2 = len(x), len(y)
    if n1 < 3 or n2 < 3:
        return float("nan")
    allv = sorted([(v, 0) for v in x] + [(v, 1) for v in y])
    ranks, i, tie = {}, 0, 0.0
    r1 = 0.0
    while i < len(allv):
        j = i
        while j < len(allv) and allv[j][0] == allv[i][0]:
            j += 1
        rk = (i + j + 1) / 2
        t = j - i
        tie += t ** 3 - t
        r1 += rk * sum(1 for k in range(i, j) if allv[k][1] == 0)
        i = j
    u = r1 - n1 * (n1 + 1) / 2
    n = n1 + n2
    sd = math.sqrt(n1 * n2 / 12 * ((n + 1) - tie / (n * (n - 1))))
    if sd == 0:
        return float("nan")
    z = (u - n1 * n2 / 2) / sd
    return math.erfc(abs(z) / math.sqrt(2))


def sh(cmd, **kw):
    log("$", cmd)
    t = time.time()
    subprocess.run(cmd, shell=True, check=True, **kw)
    log(f"  done in {time.time() - t:.0f} s")


# ---------------------------------------------------------------- tables
def load():
    ev = tsv(EV, ",")
    evk = {(e["record_uid"], e["side"]): e for e in ev}
    reps = [e for e in ev if e["set"] == "survey" and e["element_rep"] == "1"]
    rec = tsv(f"{IE}/records.tsv")
    recd = {r["rec"]: r for r in rec}
    reck = {(r["record_uid"], r["side"]): r for r in rec}
    # habitat of the records: Figure 2 names where the record is in panel_b, else the release string normalised
    vote = collections.defaultdict(collections.Counter)
    for r in rec:
        e = evk.get((r["record_uid"], r["side"]))
        if e:
            vote[r["habitat"]][e["habitat"]] += 1
    hmap = {k: v.most_common(1)[0][0] for k, v in vote.items()}
    for r in rec:
        r["habitat_fig"] = hmap.get(r["habitat"]) or re.sub(r"\s*\(.*$", "", r["habitat"].replace("_", " "))
    ci = {r["record_uid"]: r for r in tsv(CI)}
    amg = {r["element"]: r for r in tsv(AMG)}
    return reps, recd, reck, ci, amg, rec


def group_of(e, r):
    if e["sv_class"] == "prophage":
        return "prophage"
    if e["sv_class"] == "phage_satellite":
        return "phage_satellite"
    if r["carrier"] == "phage_like":
        return "phage_like_other"
    return ""


# ---------------------------------------------------------------- 1 sequences, 2 checkv
def cut_sequences(recs):
    meta = {m["rec"]: m for m in tsv(f"{IE}/context_meta.tsv")}
    want, seqs, cur, buf = set(recs), {}, None, []
    for l in open(f"{IE}/context.fna"):
        if l[0] == ">":
            if cur in want:
                seqs[cur] = "".join(buf)
            cur, buf = l[1:].strip(), []
        elif cur in want:
            buf.append(l.strip())
    if cur in want:
        seqs[cur] = "".join(buf)
    out = {}
    for k, s in seqs.items():
        m = meta[k]
        lf, n = int(m["left_flank"]), int(m["element_len"])
        out[k] = s[lf:lf + n]  # 0-based slice of the 1-based closed element interval [1, n] after lf flank bases
    return out


def run_checkv(seqs):
    fa = f"{OUT}/work/phage_set_elements.fna"
    if not os.path.exists(fa):
        with open(fa, "w") as fo:
            for k in sorted(seqs):
                fo.write(f">{k}\n{seqs[k]}\n")
    qs = f"{OUT}/work/checkv/quality_summary.tsv"
    if not os.path.exists(qs):
        sh(f"{BIN}/checkv end_to_end {fa} {OUT}/work/checkv -d {CHECKV_DB} -t {THREADS} > {OUT}/work/checkv.log 2>&1")
    q = {r["contig_id"]: r for r in tsv(qs)}
    comp = {r["contig_id"]: r for r in tsv(f"{OUT}/work/checkv/completeness.tsv")}
    return q, comp


# ---------------------------------------------------------------- 3 PHROG
def phrog_annotation(prot_ids):
    best_fn = f"{OUT}/work/phrog.best.tsv"
    if not os.path.exists(best_fn):
        fa = f"{OUT}/work/network_proteins.faa"
        if not os.path.exists(fa):
            seqs = read_proteins(prot_ids)
            with open(fa, "w") as fo:
                for k in sorted(seqs):
                    fo.write(f">{k}\n{seqs[k]}\n")
        # the search of bench/phage_phrog_search.py, 8 threads, all profiles in one part
        sh(f"{sys.executable} {HERE}/phage_phrog_search.py search --faa {fa} --out {OUT}/work/phrog --part 0/1 --threads {THREADS}")
        sh(f"{sys.executable} {HERE}/phage_phrog_search.py merge --out {OUT}/work/phrog")
    return {r["protein"]: r for r in tsv(best_fn)}


def read_proteins(ids):
    ids, seqs, cur, buf = set(ids), {}, None, []
    for l in open(f"{IE}/context_proteins.faa"):
        if l[0] == ">":
            if cur in ids:
                seqs[cur] = "".join(buf)
            cur, buf = l[1:].strip().split()[0], []
        elif cur in ids:
            buf.append(l.strip())
    if cur in ids:
        seqs[cur] = "".join(buf)
    return seqs


# ---------------------------------------------------------------- 4 mmseqs clusters
def protein_clusters():
    fa = f"{OUT}/work/network_proteins.faa"
    tab = f"{OUT}/work/pc_clusters.tsv"
    if not os.path.exists(tab):
        w = f"{OUT}/work/mmseqs"
        os.makedirs(w, exist_ok=True)
        m = MMSEQS
        sh(f"{BIN}/mmseqs createdb {fa} {w}/db -v 1 && {BIN}/mmseqs cluster {w}/db {w}/clu {w}/tmp -s {m['sens']} -e {m['evalue']} "
           f"-c {m['cov']} --cov-mode {m['cov_mode']} --min-seq-id {m['min_id']} --threads {THREADS} -v 1 && "
           f"{BIN}/mmseqs createtsv {w}/db {w}/db {w}/clu {tab} --threads {THREADS} -v 1")
    mem = collections.defaultdict(list)
    for l in open(tab):
        a, b = l.rstrip("\n").split("\t")
        mem[a].append(b)
    return mem  # representative -> members (the representative is its own member)


# ---------------------------------------------------------------- 5 network
def lchoose(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hyper_sf(k, T, a, b):
    """P(X >= k), X ~ Hypergeometric(universe T, a draws, b successes): sharing >= k clusters by chance."""
    lo, hi = max(k, a + b - T), min(a, b)
    if lo > hi:
        return 0.0 if k > hi else 1.0
    lt = lchoose(T, a)
    terms = [lchoose(b, i) + lchoose(T - b, a - i) - lt for i in range(lo, hi + 1)]
    mx = max(terms)
    return min(1.0, math.exp(mx) * sum(math.exp(t - mx) for t in terms))


def components(nodes, edges):
    par = {n: n for n in nodes}

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for a, b in edges:
        par[f(a)] = f(b)
    comp = collections.defaultdict(list)
    for n in nodes:
        comp[f(n)].append(n)
    return sorted(comp.values(), key=lambda c: (-len(c), c[0]))


def mcl(nodes, edge_w):
    abc = f"{OUT}/work/edges.abc"
    with open(abc, "w") as fo:
        for (a, b), w in edge_w.items():
            fo.write(f"{a}\t{b}\t{w}\n")
    sh(f"{BIN}/mcl {abc} --abc -I {MCL_I} -o {OUT}/work/mcl.out -V all -te {THREADS} > {OUT}/work/mcl.log 2>&1")
    cl = [l.split() for l in open(f"{OUT}/work/mcl.out")]
    seen = {n for c in cl for n in c}
    cl += [[n] for n in nodes if n not in seen]
    return sorted(cl, key=lambda c: (-len(c), c[0]))


# ---------------------------------------------------------------- tests
def perm_test(nodes_lab, edges, name, rng, within=None):
    """Fraction of edges whose two nodes share a label vs the same fraction after permuting the labels among the nodes
    (within strata of `within` when given). Edges with an unknown label (empty string) on either side are left out."""
    ids = [n for n in nodes_lab if nodes_lab[n]]
    es = [(a, b) for a, b in edges if nodes_lab.get(a) and nodes_lab.get(b)]
    if not es:
        return None
    obs = sum(nodes_lab[a] == nodes_lab[b] for a, b in es) / len(es)
    strata = collections.defaultdict(list)
    for n in ids:
        strata[within[n] if within else 0].append(n)
    sims = []
    for _ in range(N_PERM):
        lab = dict(nodes_lab)
        for s in strata.values():
            v = [nodes_lab[n] for n in s]
            rng.shuffle(v)
            for n, x in zip(s, v):
                lab[n] = x
        sims.append(sum(lab[a] == lab[b] for a, b in es) / len(es))
    mu = sum(sims) / len(sims)
    p_hi = (1 + sum(s >= obs for s in sims)) / (N_PERM + 1)
    return dict(test=name, edges_tested=len(es), observed_same=f"{obs:.4f}", expected_same=f"{mu:.4f}", sd=f"{(sum((s - mu) ** 2 for s in sims) / len(sims)) ** .5:.4f}",
                enrichment=f"{obs / mu:.2f}" if mu else "NA", p_greater=f"{p_hi:.4g}", permutations=N_PERM)


def main():
    t0 = time.time()
    rng = random.Random(SEED)
    reps, recd, reck, ci, amg, allrec = load()
    log(f"elements {len(reps)}; records in the release {len(allrec)}")
    cnt = collections.Counter(e["sv_class"] for e in reps)
    log("elements by class:", dict(cnt))
    elems = {}
    for e in reps:
        r = reck[(e["record_uid"], e["side"])]
        e["_r"] = r
        e["group"] = group_of(e, r)
        elems[e["element"]] = e
    phage = [e for e in reps if e["group"]]
    log("groups among elements:", dict(collections.Counter(e["group"] for e in phage)))
    log("prophage class x carrier:", dict(collections.Counter((e["_r"]["carrier"]) for e in reps if e["group"] == "prophage")))

    # ---- counts and rates
    def count_rows(scope, rows):
        out = []
        for by in ("all", "habitat", "host_group", "tax_phylum", "mobility_gene", "side"):
            groups = collections.defaultdict(list)
            for x in rows:
                groups["all" if by == "all" else x[by]].append(x)
            for lv, rs in sorted(groups.items(), key=lambda kv: -len(kv[1])):
                n = len(rs)
                p = sum(x["group"] == "prophage" for x in rs)
                s = sum(x["group"] == "phage_satellite" for x in rs)
                o = sum(x["group"] == "phage_like_other" for x in rs)
                big = sum(int(x["length"]) >= 10000 for x in rs)
                out.append(dict(scope=scope, by=by, level=lv or "NA", n_total=n, n_ge10kb=big, n_prophage=p, pct_prophage=f"{100 * p / n:.2f}",
                                pct_prophage_of_ge10kb=f"{100 * p / big:.2f}" if big else "NA", n_phage_satellite=s, pct_phage_satellite=f"{100 * s / n:.2f}",
                                n_phage_like_other=o, pct_phage_like_other=f"{100 * o / n:.2f}"))
        return out

    rows_el = [dict(habitat=e["habitat"], host_group=e["host_group"], tax_phylum=e["_r"]["tax_phylum"], mobility_gene=e["mobility_gene"],
                    side=e["side"], length=e["element_bp"], group=e["group"]) for e in reps]
    rows_rec = []
    for r in allrec:
        e = {"sv_class": r["findel_sv_class"]}
        rows_rec.append(dict(habitat=r["habitat_fig"], host_group=r["host_group"], tax_phylum=r["tax_phylum"], mobility_gene=r["class_in_element"],
                             side=r["side"], length=r["length"], group=group_of(e, r)))
    rows_surv = [x for x, r in zip(rows_rec, allrec) if r["dataset"] not in ("phage", "mock", "isolate")]
    summ = count_rows("elements_nonredundant", rows_el) + count_rows("records_all", rows_rec) + count_rows("records_survey_datasets", rows_surv)
    write("prophage_summary.tsv", summ)
    tot = [x for x in summ if x["by"] == "all"]
    for x in tot:
        log("  ", x["scope"], {k: x[k] for k in ("n_total", "n_prophage", "pct_prophage", "n_phage_satellite", "n_phage_like_other")})

    # ---- sequences + checkv (phage set)
    seqs = cut_sequences([e["element"] for e in phage])
    bad = [k for k, s in seqs.items() if len(s) != int(elems[k]["element_bp"])]
    log(f"element sequences cut: {len(seqs)} / {len(phage)}; length differs from element_bp in {len(bad)}")
    q, comp = run_checkv(seqs)

    # ---- network nodes = prophage + phage_satellite elements; proteins in the element
    genes = collections.defaultdict(list)
    ngenes_all = collections.defaultdict(int)
    nodes_set = {e["element"] for e in phage}
    for g in tsv(f"{IE}/context_genes.tsv"):
        if g["rec"] in nodes_set and g["class"] == "in_element":
            genes[g["rec"]].append(g)
    net_nodes = [e["element"] for e in reps if e["group"] in ("prophage", "phage_satellite")]
    prot_ids = [g["protein"] for n in net_nodes for g in genes[n]]
    ph = phrog_annotation(prot_ids)
    log(f"PHROG hits: {len(ph)} of {len(prot_ids)} network proteins")
    phrog_info = {}
    for r in csv.reader(open(f"{PHROG}/phrog_annot_v4.tsv"), delimiter="\t"):
        r = [x.strip() for x in r]
        if r and r[0].isdigit():
            phrog_info[f"phrog_{r[0]}"] = (r[2], r[3])
    # the other phage-set elements (phage_like_other) get PHROG composition too: search them in the same file would need a rerun,
    # so composition is reported for the network nodes only

    # ---- protein clusters
    pcm = protein_clusters()
    prot2pc, pc_members = {}, {}
    for i, (rep, mem) in enumerate(sorted(pcm.items(), key=lambda kv: (-len(kv[1]), kv[0]))):
        pc = f"PC{i + 1:05d}"
        pc_members[pc] = mem
        for p in mem:
            prot2pc[p] = pc
    prot2el = {g["protein"]: n for n in net_nodes for g in genes[n]}
    pcs_of = {n: collections.Counter(prot2pc[g["protein"]] for g in genes[n]) for n in net_nodes}
    pc_nodes = collections.defaultdict(set)
    for n in net_nodes:
        for pc in pcs_of[n]:
            pc_nodes[pc].add(n)
    T = len(pc_members)
    log(f"protein clusters: {T} from {len(prot2pc)} proteins; in >= 2 elements: {sum(len(v) >= 2 for v in pc_nodes.values())}")

    # annotation of each PC: plurality category among members with a PHROG hit
    pc_rows = []
    pc_cat, pc_ann = {}, {}
    for pc, mem in pc_members.items():
        cats, anns = collections.Counter(), collections.Counter()
        for p in mem:
            if p in ph:
                cats[ph[p]["category"]] += 1
                anns[ph[p]["annot"]] += 1
        pc_cat[pc] = cats.most_common(1)[0][0] if cats else "no PHROG hit"
        pc_ann[pc] = anns.most_common(1)[0][0] if anns else "NA"
        els = sorted({prot2el[p] for p in mem})
        pc_rows.append(dict(cluster=pc, members=len(mem), n_elements=len(els), elements=",".join(els), annotated_members=sum(p in ph for p in mem),
                            phrog_category=pc_cat[pc], phrog_annotation=pc_ann[pc], phrog=collections.Counter(ph[p]["phrog"] for p in mem if p in ph).most_common(1)[0][0] if cats else "NA",
                            representative_protein=sorted(mem)[0]))
    write("protein_clusters.tsv", pc_rows)

    # pairwise sharing, hypergeometric significance
    sets = {n: set(pcs_of[n]) for n in net_nodes}
    n_pairs = len(net_nodes) * (len(net_nodes) - 1) // 2
    pair_k = collections.Counter()
    for pc, ns in pc_nodes.items():
        ns = sorted(ns)
        for i in range(len(ns)):
            for j in range(i + 1, len(ns)):
                pair_k[(ns[i], ns[j])] += 1
    edges_all = []
    for (a, b), k in pair_k.items():
        p = hyper_sf(k, T, len(sets[a]), len(sets[b]))
        sc = -math.log10(max(p * n_pairs, 1e-300))
        edges_all.append(dict(a=a, b=b, shared=k, n_a=len(sets[a]), n_b=len(sets[b]), p=p, score=sc,
                              jaccard=k / len(sets[a] | sets[b]), shared_frac_smaller=k / min(len(sets[a]), len(sets[b]))))
    edges = sorted((e for e in edges_all if e["score"] >= SIG), key=lambda e: -e["score"])
    log(f"pairs {n_pairs}; pairs sharing >= 1 cluster {len(pair_k)}; significant edges (score >= {SIG}) {len(edges)}; "
        f"of them shared == 1: {sum(e['shared'] == 1 for e in edges)}")
    edge_pairs = [(e["a"], e["b"]) for e in edges]
    comps = components(net_nodes, edge_pairs)
    comm = mcl(net_nodes, {(e["a"], e["b"]): f"{e['score']:.4f}" for e in edges})
    node_comp = {n: i + 1 for i, c in enumerate(comps) for n in c}
    node_comm = {n: i + 1 for i, c in enumerate(comm) for n in c}
    deg = collections.Counter()
    for a, b in edge_pairs:
        deg[a] += 1
        deg[b] += 1

    # ---- cluster-level statistics (records of each element's sequence cluster)
    members = collections.defaultdict(list)
    for r in allrec:
        members[r["cluster"]].append(r)
    cl_rows = []
    for e in reps:
        if not e["group"]:
            continue
        ms = members.get(e["_r"]["cluster"], [e["_r"]])
        cl_rows.append(dict(element=e["element"], group=e["group"], cluster=e["_r"]["cluster"], n_records=len(ms),
                            n_genomes=len({m["genome_id"] for m in ms}), n_samples=len({ci[m["record_uid"]]["sample"] for m in ms if m["record_uid"] in ci}),
                            n_habitats=len({m["habitat_fig"] for m in ms}), habitats=";".join(sorted({m["habitat_fig"] for m in ms})),
                            n_host_phyla=len({m["tax_phylum"] for m in ms if m["tax_phylum"]}), host_phyla=";".join(sorted({m["tax_phylum"] for m in ms if m["tax_phylum"]})),
                            n_host_genera=len({m["tax_genus"] for m in ms if m["tax_genus"]}), n_inserted=sum(m["side"] == "inserted" for m in ms),
                            n_removed=sum(m["side"] == "removed" for m in ms)))
    write("prophage_clusters.tsv", cl_rows)
    clr = {r["element"]: r for r in cl_rows}

    # ---- per-element rows
    prow = []
    for e in phage:
        n, r = e["element"], e["_r"]
        c = ci.get(e["record_uid"], {})
        qq, cc = q.get(n, {}), comp.get(n, {})
        cats = collections.Counter()
        ng = len(genes[n])
        nhit = 0
        if n in nodes_set and e["group"] != "phage_like_other":
            for g in genes[n]:
                h = ph.get(g["protein"])
                if h:
                    nhit += 1
                    cats[h["category"]] += 1
        a = amg.get(n, {})
        row = dict(element=n, group=e["group"], record_uid=e["record_uid"], side=e["side"], type=e["type"], habitat=e["habitat"],
                   host_group=e["host_group"], tax_phylum=r["tax_phylum"], tax_class=r["tax_class"], tax_genus=r["tax_genus"], genome_id=r["genome_id"],
                   sample=c.get("sample", ""), element_bp=e["element_bp"], af=e["af"], filter=e["filter"], support=c.get("support", ""),
                   read_identity_median=c.get("read_identity_median", ""), mobility_gene=e["mobility_gene"], promge_subfamilies=r["promge_subfamilies_in"],
                   n_integrase=c.get("n_integrase", ""), n_genes_in=e["n_genes_in"], virion_hallmark_genes=r["virion_genes_in"], carrier=r["carrier"],
                   conjugation_genes=r["conjugation_genes_in"], tRNA=r["tRNA"], tRNA_junction_class=r["tRNA_junction_class"], att_core_len=r["att_core_len"],
                   checkv_quality=qq.get("checkv_quality", ""), checkv_completeness=qq.get("completeness", ""), checkv_method=qq.get("completeness_method", ""),
                   checkv_contamination=qq.get("contamination", ""), checkv_viral_genes=qq.get("viral_genes", ""), checkv_host_genes=qq.get("host_genes", ""),
                   checkv_gene_count=qq.get("gene_count", ""), checkv_aai_top_hit=cc.get("aai_top_hit", ""), checkv_aai_id=cc.get("aai_id", ""),
                   checkv_aai_af=cc.get("aai_af", ""), checkv_aai_confidence=cc.get("aai_confidence", ""), checkv_aai_completeness=cc.get("aai_completeness", ""),
                   n_phrog_genes=ng if e["group"] != "phage_like_other" else "", n_phrog_hit=nhit if e["group"] != "phage_like_other" else "",
                   frac_no_phrog=f"{1 - nhit / ng:.3f}" if ng and e["group"] != "phage_like_other" else "")
        for cat in sorted(set(v[1] for v in phrog_info.values())):
            row["cat_" + re.sub(r"\W+", "_", cat)] = cats.get(cat, 0) if e["group"] != "phage_like_other" else ""
        row.update(n_virion_category_genes=sum(cats[c_] for c_ in VIRION_CATS) if e["group"] != "phage_like_other" else "",
                   n_metabolism_genes=a.get("n_metabolism_genes", ""), n_candidate_amg=a.get("n_candidate_genes", ""), n_phage_amg=a.get("n_phage_amg", ""),
                   metabolism_genes=a.get("metabolism_genes", ""), cluster_records=clr[n]["n_records"], cluster_genomes=clr[n]["n_genomes"],
                   cluster_samples=clr[n]["n_samples"], cluster_habitats=clr[n]["n_habitats"], cluster_habitat_list=clr[n]["habitats"],
                   cluster_host_phyla=clr[n]["n_host_phyla"], cluster_host_genera=clr[n]["n_host_genera"],
                   network_degree=deg.get(n, "") if n in node_comp else "", network_component=node_comp.get(n, ""), network_mcl=node_comm.get(n, ""))
        prow.append(row)
    write("prophage_elements.tsv", prow)

    # ---- feature summary by group (counts of categories, quartiles of numbers, known relatives by CheckV AAI)
    def fl(x):
        try:
            return float(x)
        except (TypeError, ValueError):
            return None

    srows = []
    for g in ("prophage", "phage_satellite", "phage_like_other"):
        v = [r for r in prow if r["group"] == g]
        n = len(v)
        for k in ("side", "type", "mobility_gene", "promge_subfamilies", "tRNA_junction_class", "carrier", "checkv_quality", "checkv_method",
                  "checkv_aai_confidence", "tax_phylum", "habitat"):
            for lv, c in collections.Counter(r[k] or "none" for r in v).most_common():
                srows.append(dict(group=g, feature=k, kind="count", level=lv, n=c, of=n, value=f"{100 * c / n:.1f}%"))
        for k in ("element_bp", "af", "n_genes_in", "att_core_len", "checkv_completeness", "checkv_viral_genes", "checkv_host_genes", "checkv_contamination",
                  "checkv_aai_id", "checkv_aai_af", "frac_no_phrog", "n_virion_category_genes", "n_metabolism_genes", "cluster_records", "cluster_genomes",
                  "cluster_samples", "cluster_habitats", "network_degree"):
            x = [fl(r[k]) for r in v if fl(r[k]) is not None]
            if x:
                srows.append(dict(group=g, feature=k, kind="number", level=f"median {med(x):.4g}; IQR {quant(x, .25):.4g}-{quant(x, .75):.4g}; range {min(x):.4g}-{max(x):.4g}", n=len(x), of=n,
                                  value=f"{med(x):.4g}"))
        for k in ("tRNA", "virion_hallmark_genes", "n_phage_amg"):
            c = sum(1 for r in v if r[k] not in ("", "0", 0))
            srows.append(dict(group=g, feature=k + " non-empty", kind="count", level="yes", n=c, of=n, value=f"{100 * c / n:.1f}%"))
        for k, lab in (("cluster_records", ">= 2 records"), ("cluster_genomes", ">= 2 genomes"), ("cluster_samples", ">= 2 samples"), ("cluster_habitats", ">= 2 habitats"),
                       ("cluster_host_phyla", ">= 2 host phyla")):
            c = sum(1 for r in v if (fl(r[k]) or 0) >= 2)
            srows.append(dict(group=g, feature="same prophage seen in", kind="count", level=lab, n=c, of=n, value=f"{100 * c / n:.1f}%"))
        for idt, af in ((30, 0), (50, 50), (70, 50), (90, 50)):
            c = sum(1 for r in v if (fl(r["checkv_aai_id"]) or 0) >= idt and (fl(r["checkv_aai_af"]) or 0) >= af)
            srows.append(dict(group=g, feature="known relative (CheckV closest database genome)", kind="count", level=f"AAI >= {idt}% over >= {af}% of genes", n=c, of=n,
                              value=f"{100 * c / n:.1f}%"))
        c = sum(1 for r in v if r["checkv_aai_top_hit"] not in ("", "NA"))
        srows.append(dict(group=g, feature="known relative (CheckV closest database genome)", kind="count", level="any AAI hit", n=c, of=n, value=f"{100 * c / n:.1f}%"))
    write("prophage_features_summary.tsv", srows)

    # odd prophages: no carrier.hmm hallmark hit although class prophage (the mechanism is the annotate rule, not the HMMs)
    odd = [dict(element=r["element"], record_uid=r["record_uid"], element_bp=r["element_bp"], carrier=r["carrier"], virion_hallmark_genes=r["virion_hallmark_genes"],
                n_virion_category_genes_phrog=r["n_virion_category_genes"], checkv_quality=r["checkv_quality"], checkv_viral_genes=r["checkv_viral_genes"],
                checkv_host_genes=r["checkv_host_genes"], mobility_gene=r["mobility_gene"], habitat=r["habitat"], tax_phylum=r["tax_phylum"])
           for r in prow if r["group"] == "prophage" and not r["virion_hallmark_genes"]]
    if odd:
        write("odd_prophages.tsv", odd)

    # ---- compare features by class (all elements)
    cl_of = {e["element"]: (e["group"] if e["group"] == "prophage" else e["sv_class"]) for e in reps}
    feat = {}
    for e in reps:
        feat.setdefault("element_bp", {})[e["element"]] = float(e["element_bp"])
        if e["af"]:
            feat.setdefault("af", {})[e["element"]] = float(e["af"])
        feat.setdefault("n_genes_in", {})[e["element"]] = float(e["n_genes_in"])
        feat.setdefault("cluster_records", {})[e["element"]] = float(e["_r"]["cluster_records"])
    comp_rows = []
    pv = {k: [v for n, v in d.items() if cl_of[n] == "prophage"] for k, d in feat.items()}
    for k, d in feat.items():
        for cls in sorted({cl_of[n] for n in d}, key=lambda c: -sum(1 for n in d if cl_of[n] == c)):
            v = [x for n, x in d.items() if cl_of[n] == cls]
            comp_rows.append(dict(feature=k, element_class=cls, n=len(v), median=f"{med(v):.4g}", q1=f"{quant(v, .25):.4g}", q3=f"{quant(v, .75):.4g}",
                                  min=f"{min(v):.4g}", max=f"{max(v):.4g}",
                                  p_vs_prophage=f"{rank_sum_p(v, pv[k]):.3g}" if cls != "prophage" else "NA"))
    write("prophage_compare.tsv", comp_rows)

    # ---- nodes, edges, components
    node_rows = []
    for n in net_nodes:
        r = next(x for x in prow if x["element"] == n)
        node_rows.append(dict(element=n, group=r["group"], habitat=r["habitat"], host_group=r["host_group"], tax_phylum=r["tax_phylum"], tax_class=r["tax_class"],
                              tax_genus=r["tax_genus"], side=r["side"], type=r["type"], element_bp=r["element_bp"], af=r["af"], mobility_gene=r["mobility_gene"],
                              checkv_quality=r["checkv_quality"], checkv_completeness=r["checkv_completeness"], n_genes=len(genes[n]), n_protein_clusters=len(sets[n]),
                              degree=deg.get(n, 0), component=node_comp[n], mcl_community=node_comm[n], singleton=int(deg.get(n, 0) == 0)))
    write("nodes.tsv", node_rows)
    nd = {r["element"]: r for r in node_rows}
    edge_rows = []
    for e in edges:
        a, b = nd[e["a"]], nd[e["b"]]
        edge_rows.append(dict(a=e["a"], b=e["b"], shared_clusters=e["shared"], n_clusters_a=e["n_a"], n_clusters_b=e["n_b"], p_hypergeom=f"{e['p']:.3e}",
                              score=f"{e['score']:.3f}", jaccard=f"{e['jaccard']:.4f}", shared_frac_of_smaller=f"{e['shared_frac_smaller']:.4f}",
                              same_phylum=int(a["tax_phylum"] == b["tax_phylum"]), same_genus=int(bool(a["tax_genus"]) and a["tax_genus"] == b["tax_genus"]),
                              same_habitat=int(a["habitat"] == b["habitat"]), same_mcl=int(a["mcl_community"] == b["mcl_community"]),
                              groups=f"{a['group']}-{b['group']}"))
    write("edges.tsv", edge_rows)

    comp_rows = []
    for level, cl in (("component", comps), ("mcl", comm)):
        for i, c in enumerate(cl):
            cs = collections.Counter(pc for n in c for pc in sets[n])
            top = [(pc, k) for pc, k in cs.most_common(5) if len(c) == 1 or k >= 2]
            comp_rows.append(dict(level=level, id=i + 1, n_members=len(c), n_prophage=sum(nd[n]["group"] == "prophage" for n in c),
                                  n_satellite=sum(nd[n]["group"] == "phage_satellite" for n in c), members=",".join(c),
                                  host_phyla=";".join(f"{k}:{v}" for k, v in collections.Counter(nd[n]["tax_phylum"] for n in c).most_common()),
                                  habitats=";".join(f"{k}:{v}" for k, v in collections.Counter(nd[n]["habitat"] for n in c).most_common()),
                                  genera=";".join(f"{k}:{v}" for k, v in collections.Counter(nd[n]["tax_genus"] or "NA" for n in c).most_common(6)),
                                  top_shared_clusters=";".join(f"{pc}[{pc_cat[pc]}: {pc_ann[pc]}]x{k}" for pc, k in top) if len(c) > 1 else ""))
    write("components.tsv", comp_rows)

    # ---- tests
    tests = []
    lab = lambda key: {n: nd[n][key] for n in net_nodes}
    for key, name in (("tax_phylum", "same host phylum"), ("tax_genus", "same host genus"), ("habitat", "same habitat"), ("host_group", "same host group")):
        t = perm_test(lab(key), edge_pairs, name, rng)
        if t:
            tests.append(t)
    sig2 = [(e["a"], e["b"]) for e in edges if e["shared"] >= 2]
    for key, name in (("tax_phylum", "same host phylum"), ("habitat", "same habitat")):
        t = perm_test(lab(key), sig2, name + " (edges sharing >= 2 clusters)", rng)
        if t:
            tests.append(t)
    t = perm_test(lab("habitat"), edge_pairs, "same habitat given phylum (permuted within phylum)", rng, within=lab("tax_phylum"))
    tests.append(t)
    t = perm_test(lab("tax_phylum"), edge_pairs, "same phylum given habitat (permuted within habitat)", rng, within=lab("habitat"))
    tests.append(t)
    # only the largest component membership of mcl: same MCL community as same habitat / phylum
    write("network_tests.tsv", tests)
    for t in tests:
        log("  ", t)

    # ---- cross edges with the clusters behind them
    cross = []
    for e in edge_rows:
        a, b = nd[e["a"]], nd[e["b"]]
        if e["same_habitat"] and e["same_phylum"]:
            continue
        shared = sorted(sets[e["a"]] & sets[e["b"]])
        cats = collections.Counter(pc_cat[pc] for pc in shared)
        cross.append(dict(a=e["a"], b=e["b"], habitat_a=a["habitat"], habitat_b=b["habitat"], phylum_a=a["tax_phylum"], phylum_b=b["tax_phylum"],
                          genus_a=a["tax_genus"], genus_b=b["tax_genus"], cross_habitat=int(not e["same_habitat"]), cross_phylum=int(not e["same_phylum"]),
                          shared_clusters=e["shared_clusters"], score=e["score"], n_virion_cat_clusters=sum(cats[c_] for c_ in VIRION_CATS),
                          n_integration_clusters=cats.get("integration and excision", 0), n_unknown_or_nohit_clusters=cats.get("unknown function", 0) + cats.get("no PHROG hit", 0),
                          category_counts=";".join(f"{k}:{v}" for k, v in cats.most_common()),
                          shared_cluster_list=";".join(f"{pc}[{pc_cat[pc]}: {pc_ann[pc]}]" for pc in shared)))
    write("cross_edges.tsv", sorted(cross, key=lambda r: -float(r["score"])) or [dict(a="")])
    ch = [x for x in cross if x["cross_habitat"]]
    cp = [x for x in cross if x["cross_phylum"]]
    log(f"edges linking different habitats {len(ch)}, different phyla {len(cp)}; of the cross-habitat edges with a virion-category cluster shared: "
        f"{sum(int(x['n_virion_cat_clusters']) > 0 for x in ch)}; cross-phylum: {sum(int(x['n_virion_cat_clusters']) > 0 for x in cp)}")

    # ---- hubs
    hub = sorted(pc_rows, key=lambda r: -int(r["n_elements"]))[:60]
    write("hubs.tsv", [dict(cluster=h["cluster"], n_elements=h["n_elements"], members=h["members"], phrog_category=h["phrog_category"],
                            phrog_annotation=h["phrog_annotation"], pct_of_nodes=f"{100 * int(h['n_elements']) / len(net_nodes):.1f}") for h in hub])
    log(f"network: nodes {len(net_nodes)} ({sum(nd[n]['group'] == 'prophage' for n in net_nodes)} prophage, "
        f"{sum(nd[n]['group'] == 'phage_satellite' for n in net_nodes)} satellite), edges {len(edges)}, components {len(comps)} "
        f"(largest {len(comps[0])}), singletons {sum(len(c) == 1 for c in comps)}, MCL communities {len(comm)} "
        f"(>= 2 members: {sum(len(c) > 1 for c in comm)}); wall {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
