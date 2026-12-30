"""Genome clusters of the 1,082 phage genomes of the batch phage set (phage InDel landscape, shuai 2026-11-12:
"numbers in different phage types"; taxonomy cannot type them, 1,081 are Caudoviricetes and 20 have a family).

Two levels from one all-vs-all blastn (dc-megablast, so pairs near 70 % identity are still aligned):
  vOTU              ANI >= 95 % over >= 85 % of the shorter genome (the MIUViG species line; CheckV's anicalc /
                    aniclust method: HSPs of a pair pooled, coverage = union of the aligned intervals, ANI = the
                    length-weighted identity; greedy from the longest genome). The dereplication unit: one phage
                    assembled in several samples is one vOTU.
  genus-like group  intergenomic similarity >= 70 % (the VIRIDIC genus line): identical aligned bases of both
                    directions over the sum of the two lengths; single linkage. An approximation of VIRIDIC from
                    dc-megablast HSPs, good for grouping, not a taxonomic assignment.

Stages (env finddel):
  fasta    <out>/genomes.fna from batch/phage/manifest.tsv (then the blast job of scripts/run_phage_landscape_slurm.sh)
  cluster  <out>/blast.tsv -> <out>/pairs.tsv (every pair with ANI, coverage both ways, similarity) and
           <out>/genome_clusters.tsv (genome, length, votu, votu_size, genus_group, genus_group_size)
usage: python bench/phage_genome_clusters.py fasta|cluster [--out DIR]
"""
import argparse, collections, csv, os

R = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()
ap.add_argument("stage", choices=("fasta", "cluster"))
ap.add_argument("--out", default=f"{R}/phage_indels/2026-11-12/clusters")
ap.add_argument("--manifest", default=f"{R}/batch/phage/manifest.tsv")
a = ap.parse_args()


def stage_fasta():
    os.makedirs(a.out, exist_ok=True)
    n = 0
    with open(f"{a.out}/genomes.fna", "w") as fh:
        for m in csv.DictReader(open(a.manifest), delimiter="\t"):
            seq = "".join(l.strip() for l in open(f"{R}/batch/phage/genomes/{m['genome_id']}/{m['genome_id']}.fa") if l[0] != ">")
            fh.write(f">{m['genome_id']}\n{seq}\n")
            n += 1
    print(f"{n} genomes -> {a.out}/genomes.fna")


def union_len(iv):
    iv.sort()
    tot, end = 0, 0
    for s, e in iv:
        if e > end:
            tot += e - max(s, end)
            end = e
    return tot


def stage_cluster():
    length = {m["genome_id"]: int(m["length"]) for m in csv.DictReader(open(a.manifest), delimiter="\t")}
    # (query, target) -> HSPs (query interval, target interval, identity, alignment length)
    hsp = collections.defaultdict(list)
    for line in open(f"{a.out}/blast.tsv"):
        f = line.split("\t")
        q, t = f[0], f[1]
        if q == t:
            continue
        qs, qe, ts, te = int(f[6]), int(f[7]), int(f[8]), int(f[9])
        hsp[(q, t)].append((min(qs, qe) - 1, max(qs, qe), min(ts, te) - 1, max(ts, te), float(f[2]), int(f[3])))
    pair = {}
    for (q, t), hs in hsp.items():
        aln = sum(h[5] for h in hs)
        ani = sum(h[4] * h[5] for h in hs) / aln
        qcov = union_len([(h[0], h[1]) for h in hs]) / length[q]
        tcov = union_len([(h[2], h[3]) for h in hs]) / length[t]
        pair[(q, t)] = (ani, qcov, tcov)
    names = sorted(length, key=lambda g: (-length[g], g))
    # vOTU: greedy centroids, longest first; a member is covered >= 85 % (its own length) at ANI >= 95 %
    votu = {}
    for g in names:
        if g in votu:
            continue
        votu[g] = g
        for m in names:
            if m in votu:
                continue
            best = None
            for key, cov_i in (((m, g), 1), ((g, m), 2)):     # member as query (qcov) or as target (tcov)
                if key in pair:
                    ani, cov = pair[key][0], pair[key][cov_i]
                    if best is None or cov > best[1]:
                        best = (ani, cov)
            if best and best[0] >= 95.0 and best[1] >= 0.85:
                votu[m] = g
    # genus-like: similarity = identical aligned bases of both directions / (len a + len b), single linkage
    parent = {g: g for g in names}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    rows = []
    done = set()
    for (q, t) in pair:
        if (t, q) in done:
            continue
        done.add((q, t))
        a1 = pair[(q, t)]
        a2 = pair.get((t, q), (0.0, 0.0, 0.0))
        ident = a1[0] / 100 * a1[1] * length[q] + a2[0] / 100 * a2[1] * length[t]
        sim = ident / (length[q] + length[t])
        rows.append((q, t, a1[0], a1[1], a1[2], a2[0], a2[1], sim))
        if sim >= 0.70:
            parent[find(q)] = find(t)
    vsize = collections.Counter(votu.values())
    gsize = collections.Counter(find(g) for g in names)
    with open(f"{a.out}/pairs.tsv", "w") as fh:
        fh.write("a\tb\tani_ab\tcov_a\tcov_b_by_a\tani_ba\tcov_b\tsimilarity\n")
        for r in sorted(rows, key=lambda r: -r[7]):
            fh.write("\t".join(str(round(x, 4)) if isinstance(x, float) else x for x in r) + "\n")
    with open(f"{a.out}/genome_clusters.tsv", "w") as fh:
        fh.write("genome_id\tlength\tvotu\tvotu_size\tgenus_group\tgenus_group_size\n")
        for g in names:
            fh.write(f"{g}\t{length[g]}\t{votu[g]}\t{vsize[votu[g]]}\t{find(g)}\t{gsize[find(g)]}\n")
    print(f"{len(names)} genomes, {len(pair)} aligned ordered pairs")
    print(f"vOTUs: {len(vsize)} ({sum(1 for v in vsize.values() if v > 1)} with > 1 genome, largest {max(vsize.values())})")
    print(f"genus-like groups: {len(gsize)} ({sum(1 for v in gsize.values() if v > 1)} with > 1 genome, "
          f"{sum(1 for v in gsize.values() if v >= 5)} with >= 5, largest {max(gsize.values())})")


if __name__ == "__main__":
    {"fasta": stage_fasta, "cluster": stage_cluster}[a.stage]()
