#!/usr/bin/env python
"""Step 2: non-redundant elements by SEQUENCE (never by size).

All-vs-all minimap2 (-x asm20 -c, both strands, all secondary hits kept) of the primary sequences of the catalogue records
(work/seq_primary.fna). A pair is an edge when, over all its alignments, identity (matches / alignment block) >= 0.95 and
the union of aligned intervals covers >= 0.80 of BOTH sequences. Single-linkage components = elements (primary result);
a greedy longest-PASS-first clustering (a member must have an edge to the representative) is computed as a comparison.
Writes work/pairs.tsv (every edge), work/clusters_single.tsv and work/clusters_greedy.tsv (name, cluster, representative).
usage: python cluster_elements.py <out dir> [threads]
"""
import csv
import subprocess
import sys
from collections import defaultdict

OUT = sys.argv[1]
THREADS = sys.argv[2] if len(sys.argv) > 2 else "12"
MIN_ID, MIN_COV = 0.95, 0.80


def union_len(iv):
    iv.sort()
    tot, cur_s, cur_e = 0, None, None
    for s, e in iv:
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                tot += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        tot += cur_e - cur_s
    return tot


def overlap(iv, s, e):
    return sum(max(0, min(e, b) - max(s, a)) for a, b in iv)


def main():
    fa = f"{OUT}/work/seq_primary.fna"
    length, order = {}, []
    name = None
    for line in open(fa):
        if line[0] == ">":
            name = line[1:].strip()
            length[name] = 0
            order.append(name)
        else:
            length[name] += len(line.strip())
    paf = f"{OUT}/work/allvsall.paf"
    with open(paf, "w") as fh:
        subprocess.run(["minimap2", "-x", "asm20", "-c", "-X", "-N", "5000", "-p", "0.01", "-t", THREADS, fa, fa],
                       stdout=fh, stderr=open(f"{OUT}/work/allvsall.log", "w"), check=True)
    # per pair, keep a ONE-TO-ONE set of alignments: longest first, an alignment is dropped when more than half of it
    # lies on query or target bases already used. Without this a short sequence that is one unit of a tandem array
    # covers the whole array by repeated hits (coverage by union of hits would reach 1.0 for both).
    hits = defaultdict(list)
    for line in open(paf):
        f = line.split("\t")
        q, t = f[0], f[5]
        if q == t:
            continue
        if q < t:
            hits[(q, t)].append((int(f[2]), int(f[3]), int(f[7]), int(f[8]), int(f[9]), int(f[10])))
        else:
            hits[(t, q)].append((int(f[7]), int(f[8]), int(f[2]), int(f[3]), int(f[9]), int(f[10])))
    agg = {}
    for key, hl in hits.items():
        hl.sort(key=lambda h: -h[5])
        accq, acct, m, blk = [], [], 0, 0
        for qs, qe, ts, te, mm, bl in hl:
            if overlap(accq, qs, qe) > 0.5 * (qe - qs) or overlap(acct, ts, te) > 0.5 * (te - ts):
                continue
            accq.append((qs, qe))
            acct.append((ts, te))
            m += mm
            blk += bl
        agg[key] = [m, blk, accq, acct]
    edges = {}
    with open(f"{OUT}/work/pairs.tsv", "w") as fh:
        fh.write("a\tb\tidentity\tcov_a\tcov_b\tlen_a\tlen_b\n")
        for (a, b), (m, blk, ia, ib) in agg.items():
            ident = m / blk if blk else 0
            ca, cb = union_len(ia) / length[a], union_len(ib) / length[b]
            if ident >= MIN_ID and ca >= MIN_COV and cb >= MIN_COV:
                edges[(a, b)] = (ident, ca, cb)
                fh.write(f"{a}\t{b}\t{ident:.4f}\t{ca:.3f}\t{cb:.3f}\t{length[a]}\t{length[b]}\n")
    adj = defaultdict(set)
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    # single linkage
    comp, seen = {}, set()
    for n in order:
        if n in seen:
            continue
        stack, members = [n], []
        seen.add(n)
        while stack:
            x = stack.pop()
            members.append(x)
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        for x in members:
            comp[x] = n
    # representative priority: PASS first, then length (records_all.tsv gives the filter)
    flt = {}
    for r in csv.DictReader(open(f"{OUT}/work/records_all.tsv"), delimiter="\t"):
        flt[f"{r['source']}|{r['genome_id']}|{r['sample']}|{r['id']}"] = r["filter"]
    prio = lambda n: (flt.get(n) != "PASS", -length[n], n)  # noqa: E731
    # greedy
    gcl = {}
    for n in sorted(order, key=prio):
        if n in gcl:
            continue
        gcl[n] = n
        for y in adj[n]:
            if y not in gcl:
                gcl[y] = n
    for fn, cl in (("single", comp), ("greedy", gcl)):
        with open(f"{OUT}/work/clusters_{fn}.tsv", "w") as fh:
            fh.write("name\tcluster\tlength\n")
            for n in order:
                fh.write(f"{n}\t{cl[n]}\t{length[n]}\n")
    print("sequences", len(order), "edges", len(edges), "single-linkage clusters", len(set(comp.values())),
          "greedy clusters", len(set(gcl.values())))


if __name__ == "__main__":
    main()
