#!/usr/bin/env python
"""Tree of the large serine recombinases (LSR) of the InDels of Figure 2, all habitats (Figure 3 panel c).

shuai 2026-11-13: the all-habitat serine recombinase tree, dereplicated, "和 figure 2 口径一致" (>= 500 bp instead of
the >= 5 kb of bench/derep_serine_tree.py). The steps of that script, on the events of Figure 2:

  events   the counted events of the survey set (bench/indel_landscape_data.py: panel_b_events.csv = INS / DEL sides
           >= 500 bp with a mobility gene inside, a REP = an INS + a DEL, AF < 1, prokaryote genomes, depth >= 5x)
  gene     the LSR of an event = a gene >= 50 % inside it that pattern_common.classify_protein calls "LSR" (Resolvase +
           Recombinase domains, or a Resolvase protein >= 350 aa; not the fragments, not the small serine recombinases:
           an event that Figure 2 classes as LSR on a fragment alone gives no tip, the number is printed);
           when an event holds several (nested modules), the one nearest to an end of the event, the gene that
           integrates the event as a whole
  derep    mmseqs easy-cluster, identity >= --min-id (0.95), coverage >= 0.8 of both; one representative per cluster
  align    catalytic domain only: hmmalign --trim against Pfam Resolvase, match columns, a sequence filling < 50 % of
           them dropped (the reason is in indel_recombinase_tree.domain_alignment)
  tree     FastTreeMP -lg -gamma, midpoint root (Bio.Phylo)
A tip = one representative; its host group and integration site are those of its member events (records.tsv of
bench/release_ie_classify.py on the same folder): host = the host group when all members agree, else "mixed";
site = tRNA 3' end / inside a gene / intergenic of the majority of the members (n per class kept).

--min-genes N (default 0 = all; the paper uses 3, shuai 2026-12-28): the rule of bench/element_filter.py (the elements
whose representative has >= N genes, their events with >= N genes), applied AFTER the dereplication, so that the
representative proteins and tip ids do not change: the other events are dropped, the per-tip columns count the kept
events only, a cluster without one disappears. tips.faa stays unfiltered (the input of mmseqs).

Writes <out>/: lsr_events.tsv (one row per event with an LSR), tips.faa, reps.faa, lsr_reps.trim.aln, lsr_tree.nwk,
lsr_tree.rooted.nwk, lsr_tree_tips.csv (one row per tip).
usage (env sv_bench): python bench/fig3_lsr_tree.py <sides dir> <panel_b_events.csv> <out dir> [--min-id 0.95] [--threads 8] [--min-genes N]
"""
import argparse, collections, csv, os, subprocess, sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, f"{HERE}/cpr_elements")
sys.path.insert(1, HERE)
from pattern_common import classify_protein  # noqa: E402
import element_filter  # noqa: E402

MMSEQS = "/home/shuaiw/miniconda3/envs/eggnog/bin/mmseqs"
HMMALIGN = "/home/shuaiw/miniconda3/envs/bakta_env/bin/hmmalign"
FASTTREE = "/home/shuaiw/miniconda3/envs/dgr/bin/FastTreeMP"
RESOLVASE = "/groups/banfield/projects/multienv/findel/db/promge/hmm/Resolvase.hmm"
csv.field_size_limit(10 ** 9)


def tsv(p, d="\t"):
    return list(csv.DictReader(open(p), delimiter=d))


def fasta(fn):
    out, name = {}, None
    for l in open(fn):
        if l[0] == ">":
            name = l[1:].split()[0]
            out[name] = []
        else:
            out[name].append(l.strip())
    return {k: "".join(v) for k, v in out.items()}


def run(cmd):
    print("run:", cmd, flush=True)
    subprocess.run(cmd, shell=True, check=True)


def site_type(r):
    if r["tRNA_junction_class"] == "3prime_end_of_tRNA":
        return "tRNA 3' end"
    return "inside a gene" if r["gene_covering_junction"] else "intergenic"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sides"); ap.add_argument("events"); ap.add_argument("out")
    ap.add_argument("--min-id", type=float, default=0.95); ap.add_argument("--threads", default="8")
    ap.add_argument("--min-genes", type=int, default=0, help="keep elements with >= N genes (bench/element_filter.py)")
    a = ap.parse_args()
    S, O = a.sides, a.out
    os.makedirs(O, exist_ok=True)
    ev = {(r["record_uid"], r["side"]): r for r in tsv(a.events, ",") if r["set"] == "survey"}
    recs = {(r["record_uid"], r["side"]): r for r in tsv(f"{S}/records.tsv")}
    assert set(ev) <= set(recs), "events without a row in records.tsv"
    pf = collections.defaultdict(set)
    for line in open(f"{S}/mob.domtbl"):
        if line[0] != "#":
            f = line.split()
            pf[f[0]].add(f[3])
    elen = {m["rec"]: int(m["element_len"]) for m in tsv(f"{S}/context_meta.tsv")}
    genes = collections.defaultdict(list)
    for g in tsv(f"{S}/context_genes.tsv"):
        if g["class"] == "in_element":
            genes[g["rec"]].append(g)
    prot = fasta(f"{S}/context_proteins.faa")

    rows = []
    for k, e in ev.items():
        r = recs[k]
        lsr = [g for g in genes[r["rec"]]
               if classify_protein(sorted(pf.get(g["protein"], ())), int(g["aa_len"]))[0] == "LSR"]
        if not lsr:
            continue
        n = elen[r["rec"]]                      # gene coordinates count from the first base of the event
        g = min(lsr, key=lambda g: min(abs(int(g["start"]) - 1), abs(n - int(g["end"]))))
        rows.append(dict(protein=g["protein"], record_uid=k[0], side=k[1], type=e["type"], event_bp=e["event_bp"],
                         mobility_gene=e["mobility_gene"], element=e["element"], genome_id=e["genome_id"],
                         sample=e["sample"], habitat=e["habitat"], host_group=e["host_group"], phylum=r["tax_phylum"],
                         lsr_aa=g["aa_len"], lsr_genes_in_event=len(lsr),
                         dist_to_event_end=min(abs(int(g["start"]) - 1), abs(n - int(g["end"]))),
                         tRNA=r["tRNA"], tRNA_junction_class=r["tRNA_junction_class"], site_type=site_type(r)))
    assert all(r["mobility_gene"] == "LSR" for r in rows), "an event with an LSR gene that Figure 2 did not class as LSR"
    n_lsr_events = sum(e["mobility_gene"] == "LSR" for e in ev.values())
    # Figure 2 calls an event LSR also when it holds only an LSR fragment (release_ie_classify.py); those have no tip
    print(f"{n_lsr_events} LSR events in Figure 2: {len(rows)} with a full-length LSR gene, {n_lsr_events - len(rows)} "
          f"with an LSR fragment only (not in the tree)")
    with open(f"{O}/tips.faa", "w") as fo:
        for r in rows:
            fo.write(f">{r['protein']}\n{prot[r['protein']]}\n")

    pre = f"{O}/derep"
    run(f"{MMSEQS} easy-cluster {O}/tips.faa {pre} {O}/tmp_mmseqs --min-seq-id {a.min_id} -c 0.8 --cov-mode 0 "
        f"--threads {a.threads} -v 1 > {O}/mmseqs.log 2>&1 && rm -rf {O}/tmp_mmseqs")
    rep_of = {}
    for l in open(f"{pre}_cluster.tsv"):
        rep, mem = l.rstrip("\n").split("\t")
        rep_of[mem] = rep
    for r in rows:
        r["tip"] = rep_of[r["protein"]]
    if a.min_genes > 0:                         # after the dereplication: the tip ids stay those of the unfiltered run
        e = pd.read_csv(a.events, low_memory=False, dtype={"sample": str})
        kept_ev = element_filter.representatives(e[e.set == "survey"], a.min_genes)
        kept_ev = set(zip(kept_ev.record_uid, kept_ev.side))
        n0 = len(rows)
        rows = [r for r in rows if (r["record_uid"], r["side"]) in kept_ev]
        print(f"--min-genes {a.min_genes}: {len(rows)} of {n0} events with an LSR are kept (>= {a.min_genes} genes, of a kept element)")
    with open(f"{O}/lsr_events.tsv", "w", newline="") as fo:
        w = csv.DictWriter(fo, list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    reps = sorted({r["tip"] for r in rows})
    with open(f"{O}/reps.faa", "w") as fo:
        for t in reps:
            fo.write(f">{t}\n{prot[t]}\n")

    # catalytic-domain alignment (indel_recombinase_tree.domain_alignment)
    run(f"{HMMALIGN} --trim --amino --outformat afa -o {O}/lsr_reps.aln {RESOLVASE} {O}/reps.faa")
    kept, dropped = {}, []
    for n, s in fasta(f"{O}/lsr_reps.aln").items():
        m = "".join(c for c in s if c == "-" or c.isupper())
        (kept.__setitem__(n, m) if sum(c != "-" for c in m) >= 0.5 * len(m) else dropped.append(n))
    with open(f"{O}/lsr_reps.trim.aln", "w") as fo:
        for n, m in kept.items():
            fo.write(f">{n}\n{m}\n")
    open(f"{O}/lsr_reps.dropped.txt", "w").write("".join(f"{n}\n" for n in dropped))
    run(f"OMP_NUM_THREADS={a.threads} {FASTTREE} -lg -gamma {O}/lsr_reps.trim.aln > {O}/lsr_tree.nwk 2> {O}/fasttree.log")
    from Bio import Phylo
    tree = Phylo.read(f"{O}/lsr_tree.nwk", "newick")
    tree.root_at_midpoint()
    Phylo.write(tree, f"{O}/lsr_tree.rooted.nwk", "newick")

    by_tip = collections.defaultdict(list)
    for r in rows:
        by_tip[r["tip"]].append(r)
    tips = []
    for t in reps:
        m = by_tip[t]
        hg = collections.Counter(x["host_group"] for x in m)
        st = collections.Counter(x["site_type"] for x in m)
        tr = collections.Counter(x["tRNA"] for x in m if x["site_type"] == "tRNA 3' end")
        tips.append(dict(tip=t, in_tree=int(t in kept), host_group=next(iter(hg)) if len(hg) == 1 else "mixed",
                         host_groups="; ".join(f"{k} {v}" for k, v in hg.most_common()),
                         site_type=st.most_common(1)[0][0], site_types="; ".join(f"{k} {v}" for k, v in st.most_common()),
                         tRNA="; ".join(f"{k} {v}" for k, v in tr.most_common()),
                         events=len(m), elements=len({x["element"] for x in m}), genomes=len({x["genome_id"] for x in m}),
                         habitats="; ".join(f"{k} {v}" for k, v in collections.Counter(x["habitat"] for x in m).most_common()),
                         phylum="; ".join(sorted({x["phylum"] for x in m})), lsr_aa=len(prot[t])))
    with open(f"{O}/lsr_tree_tips.csv", "w", newline="") as fo:
        w = csv.DictWriter(fo, list(tips[0])); w.writeheader(); w.writerows(tips)
    it = [t for t in tips if t["in_tree"]]
    print(f"{len(rows)} events with an LSR ({len({r['element'] for r in rows})} non-redundant elements) -> {len(reps)} "
          f"representatives at {a.min_id:.0%} identity -> {len(it)} tips ({len(dropped)} dropped: catalytic domain < 50 %); "
          f"alignment {len(next(iter(kept.values())))} columns")
    print("tips by host group:", dict(collections.Counter(t["host_group"] for t in it)))
    print("tips by site:", dict(collections.Counter(t["site_type"] for t in it)))
    print("tips whose members disagree on the site:", sum(";" in t["site_types"] for t in it))


if __name__ == "__main__":
    main()
