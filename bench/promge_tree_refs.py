"""Tree references and nearest known recombinases from the full proMGE recombinase database
(bench/promge_recombinase_db.py + scripts/run_promge_cluster_slurm.sh), for bench/indel_recombinase_tree.py --refs.

For one family (serine | tyrosine):
  clusters   <family>.<mode>50_cluster.tsv + recombinases.tsv -> clusters table: members, MGE-type counts (a nested MGE
             counts as `nested`), majority type and its share, top phylum, majority subfamily.
  nearest    mmseqs easy-search of OUR genes (<tree dir>/<family>_recombinase.faa) against every proMGE recombinase of
             the family: per gene the best hit (identity, coverage, MGE type, species) -> nearest_<family>.tsv, binned
             known (>= 90 % identity) / related (50-90 %) / novel (< 50 % or no hit); the top-5 hits' clusters go on
             the tree.
  refs       references of the tree = backbone (representatives of the --backbone largest clusters; --backbone 0 =
             EVERY cluster, singletons included: the largest clusters alone favour the well-sequenced clades) + the clusters of
             every tip's top-5 hits -> <out>/refs_proteins.faa + refs_genes.tsv in the format --refs reads. A
             reference's element type = the majority MGE type of its cluster (written with its share in the table).
usage: python bench/promge_tree_refs.py <serine|tyrosine> [--mode fast] [--backbone 1000] [--out DIR]   (env finddel; mmseqs)
"""
import argparse, collections, csv, os, subprocess

D = "/groups/banfield/projects/multienv/findel/db/promge/recombinases"
W = "/groups/banfield/projects/multienv/findel/batch/runs/2026-11-05_a2a5675/indel5k_recombinase_tree"
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("family", choices=["serine", "tyrosine"]); ap.add_argument("--mode", default="fast")
ap.add_argument("--backbone", type=int, default=1000); ap.add_argument("--topk", type=int, default=5)
ap.add_argument("--out", default=None); ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 12)))
a = ap.parse_args()
fam, tag = a.family, f"{a.family}.{a.mode}50"
out = a.out or f"{W}/promge_refs_full_{a.mode}"; os.makedirs(out, exist_ok=True)

meta = {}
for r in csv.DictReader(open(f"{D}/recombinases.tsv"), delimiter="\t"):
    if r["family"] == fam:
        meta[r["protein"]] = r
mtype = lambda r: "nested" if ";" in r["mge_category"] else r["mge_category"]
rep_of, members = {}, collections.defaultdict(list)
for l in open(f"{D}/clusters/{tag}_cluster.tsv"):
    rep, m = l.rstrip("\n").split("\t"); rep_of[m] = rep; members[rep].append(m)
clu = {}
with open(f"{out}/clusters_{fam}.tsv", "w") as o:
    o.write("cluster\tn\tmajority_type\tmajority_share\ttype_counts\ttop_phylum\tsubfamily\n")
    for rep, ms in members.items():
        tc = collections.Counter(mtype(meta[m]) for m in ms)
        ph = collections.Counter(meta[m]["phylum"] for m in ms).most_common(1)[0][0]
        sf = collections.Counter(meta[m]["subfamily"] for m in ms).most_common(1)[0][0]
        t, n = tc.most_common(1)[0]
        clu[rep] = dict(n=len(ms), type=t, share=round(n / len(ms), 3), phylum=ph, subfamily=sf)
        o.write(f"{rep}\t{len(ms)}\t{t}\t{n / len(ms):.3f}\t{';'.join(f'{k}:{v}' for k, v in tc.most_common())}\t{ph}\t{sf}\n")
sizes = sorted((c["n"] for c in clu.values()), reverse=True)
print(f"{fam}: {len(meta)} proteins, {len(clu)} clusters at 50 % ({a.mode}); singletons {sum(1 for s in sizes if s == 1)}; "
      f"clusters >= 10 members {sum(1 for s in sizes if s >= 10)}; one MGE type in "
      f"{sum(1 for c in clu.values() if c['share'] == 1 and c['n'] >= 10)} of the >= 10-member clusters", flush=True)

# nearest known recombinase of every gene of ours
q = f"{W}/{fam}_recombinase.faa"; m8 = f"{out}/ours_vs_promge_{fam}.m8"
subprocess.run(f"mmseqs easy-search {q} {D}/{fam}.faa {m8} {out}/tmp_search_{fam} -s 7.5 --max-seqs 300 -e 1e-5 "
               f"--threads {a.threads} --format-output query,target,fident,alnlen,qcov,tcov,evalue,bits > {out}/search_{fam}.log 2>&1",
               shell=True, check=True)
hits = collections.defaultdict(list)
for l in open(m8):
    c = l.rstrip("\n").split("\t"); hits[c[0]].append((float(c[7]), c[1], float(c[2]), float(c[4]), float(c[5])))
queries = [l[1:].split()[0] for l in open(q) if l.startswith(">")]
keep, bins = set(), collections.Counter()
with open(f"{out}/nearest_{fam}.tsv", "w") as o:
    o.write("gene\tbin\tbest_hit\tidentity\tqcov\ttcov\thit_mge_type\thit_species\thit_subfamily\thit_cluster\tcluster_n\t"
            "cluster_majority_type\tcluster_majority_share\n")
    for g in queries:
        hs = sorted(hits.get(g, []), reverse=True)
        if not hs:
            bins["novel"] += 1; o.write(f"{g}\tnovel\t\t\t\t\t\t\t\t\t\t\t\n"); continue
        _, t, idn, qc, tc_ = hs[0]; m = meta[t]; c = clu[rep_of[t]]
        b = "known" if idn >= 0.9 and qc >= 0.8 else "related" if idn >= 0.5 and qc >= 0.8 else "novel"
        bins[b] += 1
        o.write("\t".join(map(str, [g, b, t, idn, qc, tc_, mtype(m), m["species"], m["subfamily"], rep_of[t], c["n"],
                                    c["type"], c["share"]])) + "\n")
        seen = []
        for _, t2, *_ in hs:
            if rep_of[t2] not in seen:
                seen.append(rep_of[t2])
            if len(seen) == a.topk:
                break
        keep.update(seen)
print(f"{fam}: nearest known recombinase of {len(queries)} genes: {dict(bins)}", flush=True)

backbone = [r for r, _ in sorted(clu.items(), key=lambda kv: -kv[1]["n"])[:a.backbone if a.backbone > 0 else None]]
n_bb = len(backbone); refs = list(dict.fromkeys(backbone + sorted(keep)))
print(f"{fam}: {n_bb} backbone clusters (smallest has {clu[backbone[-1]]['n']} members) + "
      f"{len(refs) - n_bb} more from the neighbours = {len(refs)} references", flush=True)
want = set(refs); seqs, name = {}, None
for l in open(f"{D}/{fam}.faa"):
    if l[0] == ">":
        name = l[1:].strip() if l[1:].strip() in want else None
    elif name:
        seqs[name] = l.strip()
mode = "a" if os.path.exists(f"{out}/refs_genes.tsv") and fam == "tyrosine" else "w"
with open(f"{out}/refs_proteins.faa", mode) as fo, open(f"{out}/refs_genes.tsv", mode) as to:
    cols = ["ref_id", "family", "subfamily", "species", "mge_category", "phylum", "klass", "mge_length", "aa", "cluster_id",
            "cell_size", "cluster_majority_share", "role"]
    if mode == "w":
        to.write("\t".join(cols) + "\n")
    for r in refs:
        m, c = meta[r], clu[r]
        fo.write(f">{r}\n{seqs[r]}\n")
        to.write("\t".join(map(str, [r, f"{fam}_recombinase", c["subfamily"], m["species"], c["type"], m["phylum"], m["class"],
                                    m["mge_length"], m["aa"], r, c["n"], c["share"],
                                    "backbone" if r in set(backbone) else "neighbour"])) + "\n")
