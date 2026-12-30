#!/usr/bin/env python
"""Protein tree of ALL large serine recombinases (LSR) of the circular complete genomes of release complete_indels_2026-11-20
(2,469 genomes, all host groups), the LSRs of the InDels included (shuai 2026-11-21).

The InDel LSR tree of Figure 3 (bench/fig3_lsr_tree.py, 445 tips) only holds LSRs that sit on an InDel. An inserted element
is absent from the reference genome, so its LSR is missing from a genome-wide gene scan and has to be added; an LSR on a
removed element is in the reference and is the same gene as a genome-scan gene. This script merges the two sources, then
follows the method of fig3_lsr_tree.py unchanged.

Inputs (read-only; F = /groups/banfield/projects/multienv/findel)
  genes     F/lsr_genome_census/2026-11-21/genes.tsv (bench/lsr_genome_census.py: pyrodigal genes of every genome, Pfam
            Resolvase / Recombinase / Zn_ribbon_recom, pattern_common.classify_protein); rows with kind == LSR
  indels    F/release/fig3_lsr_tree_2026-11-20/{lsr_events.tsv, tips.faa, lsr_tree_tips.csv} (the 707 InDel LSRs, the
            current tips), F/release/indel_mobility_gene_2026-11-20_sides/context_genes.tsv (gene coordinates counted from
            the first base of the event), F/release/complete_indels_2026-11-20/complete_indels_ge500bp.tsv (genome interval
            of every record)
Steps (all run in one call)
  a genes   every LSR gene of genes.tsv, source = "genome".
  b merge   an InDel LSR of the REMOVED side (DEL / REP) lies in the reference: its genome interval = event start + gene
            start - 1 .. event start + gene end - 1. It is the same gene as a genome LSR gene of the same genome that
            overlaps that interval when the proteins agree (identical, or identity >= 0.98 over the longer protein, or >= 0.95
            over the shorter one: two gene calls of one locus may differ in the start site; the rule of
            bench/cpr_all_lsr_set.step_merge). The genome gene gets in_indel = 1 and the record ids. A removed-side LSR without
            a match becomes an "indel_only" entry (unmatched_removed = 1, reason in merge_unmatched.tsv). An INSERTED-side LSR
            is not in the reference: always a new "indel_only" entry, never merged with a genome gene (even an identical
            paralog). at_tRNA of an indel_only entry = (site_type == "tRNA 3' end") of its event.
  c derep   mmseqs easy-cluster --min-seq-id 0.95 -c 0.8 --cov-mode 0 (the Figure 3 rule) over all entries. Representative =
            the entry that holds a CURRENT tip (in_tree = 1 in lsr_tree_tips.csv; a merged entry holds the InDel protein
            names, so the current name is still found) with the most InDel events in the old tree (the others are listed in
            current_tips); a cluster without a current tip: the mmseqs representative. The tip keeps the current tip's name;
            otherwise it is the gene id (genome|index|begin-end|strand) or, for an indel_only entry, the InDel protein name.
  d tree    hmmalign --trim --amino against Resolvase.hmm (catalytic domain), match columns only, a sequence filling < 50 % of
            the columns dropped (lsr_all.dropped.txt), FastTreeMP -lg -gamma, midpoint root (Bio.Phylo).
  e tips    lsr_tree_tips.tsv, one row per representative.
  f hosts   host_stats.tsv / nested_tips.tsv: (1) Fitch parsimony changes of CPR vs not CPR over the tips of the rooted tree
            (mixed tips: run once as CPR and once as not CPR), null = labels shuffled over the tips, 10,000 permutations,
            seed 1; (2) maximal clades with >= 10 tips and >= 85 % of one state (a mixed tip counts as not CPR here) with
            their FastTree stem support and the minority tips nested in them; (3) the nested tips by status.
Excluded samples (asthma_*, pozobravo_1*, RES_22_07_11_W2_D1_B_MG_PACBIO) must not occur in any input: asserted.

usage (env sv_bench): python bench/all_genome_lsr_tree.py [--out F/all_genome_lsr_tree/2026-11-21] [--threads 12]
Outputs in --out: genes.tsv, lsr_all.faa, merge_unmatched.tsv, members.tsv, reps.faa, lsr_all.aln, lsr_all.trim.aln,
lsr_all.dropped.txt, lsr_tree.nwk, lsr_tree.rooted.nwk, lsr_tree_tips.tsv, host_stats.tsv, nested_tips.tsv, clades.tsv.
"""
import argparse
import collections
import csv
import difflib
import os
import random
import subprocess
import sys

import numpy as np

F = "/groups/banfield/projects/multienv/findel"
ENVS = "/home/shuaiw/miniconda3/envs"
MMSEQS = f"{ENVS}/eggnog/bin/mmseqs"
HMMALIGN = f"{ENVS}/bakta_env/bin/hmmalign"
FASTTREE = f"{ENVS}/dgr/bin/FastTreeMP"
RESOLVASE = f"{F}/db/promge/hmm/Resolvase.hmm"
CENSUS = f"{F}/lsr_genome_census/2026-11-21"
OLD = f"{F}/release/fig3_lsr_tree_2026-11-20"
SIDES = f"{F}/release/indel_mobility_gene_2026-11-20_sides"
REL = f"{F}/release/complete_indels_2026-11-20"
OLD_CPR_RUN = f"{F}/cpr_all_lsr/2026-11-16/genes.tsv"
EXCLUDED = ("asthma_", "pozobravo_1", "RES_22_07_11_W2_D1_B_MG_PACBIO")
csv.field_size_limit(10 ** 9)


def tsv(p, d="\t"):
    return list(csv.DictReader(open(p), delimiter=d))


def write_tsv(p, rows, cols=None):
    cols = cols or list(rows[0])
    with open(p, "w", newline="") as fo:
        w = csv.DictWriter(fo, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def fasta(fn):
    out, name = {}, None
    for line in open(fn):
        if line[0] == ">":
            name = line[1:].split()[0]
            out[name] = []
        else:
            out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


def write_fa(p, d):
    with open(p, "w") as fo:
        for k, v in d.items():
            fo.write(f">{k}\n{v}\n")


def run(cmd):
    print("run:", cmd, flush=True)
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")


def identity(a, b):
    """Matching residues / longer length (cpr_all_lsr_set.identity); only used for near-identical pairs."""
    if a == b:
        return 1.0
    if min(len(a), len(b)) / max(len(a), len(b)) < 0.95:
        return 0.0
    m = difflib.SequenceMatcher(None, a, b, autojunk=False)
    return sum(x.size for x in m.get_matching_blocks()) / max(len(a), len(b))


def identity_short(a, b):
    """Matching residues / shorter length (a different start site of one locus)."""
    if a == b:
        return 1.0
    m = difflib.SequenceMatcher(None, a, b, autojunk=False)
    return sum(x.size for x in m.get_matching_blocks()) / min(len(a), len(b))


def assert_not_excluded(names, what):
    bad = [n for n in names if n.startswith(EXCLUDED) or n in EXCLUDED]
    assert not bad, f"excluded sample in {what}: {bad[:5]}"


def counts(c):
    return "; ".join(f"{k} {v}" for k, v in collections.Counter(c).most_common())


# ------------------------------------------------------------------------------------------------ a, b: genes + merge
def build_genes(W):
    gen = [r for r in tsv(f"{CENSUS}/genes.tsv") if r["kind"] == "LSR"]
    assert_not_excluded([r["sample"] for r in gen] + [r["genome"] for r in gen], "genes.tsv")
    genomes = {r["genome_id"]: r for r in tsv(f"{REL}/genomes.tsv")}
    assert len(genomes) == 2469, len(genomes)
    assert_not_excluded(list(genomes) + [g["sample"] for g in genomes.values()], "genomes.tsv")
    assert all(r["genome"] in genomes for r in gen)
    by_g = collections.defaultdict(list)
    for r in gen:
        by_g[r["genome"]].append(r)

    ev = tsv(f"{OLD}/lsr_events.tsv")
    assert_not_excluded([e["genome_id"] for e in ev] + [e["sample"] for e in ev], "lsr_events.tsv")
    prot = fasta(f"{OLD}/tips.faa")
    cg = {g["protein"]: g for g in tsv(f"{SIDES}/context_genes.tsv") if g["class"] == "in_element"}
    rec = {r["record_uid"]: r for r in tsv(f"{REL}/complete_indels_ge500bp.tsv")}
    old_cpr = collections.Counter()
    unmatched, matched_to = [], {}
    for e in ev:
        p = e["protein"]
        assert len(prot[p]) == int(e["lsr_aa"]), p
        e["match"] = None
        if e["side"] != "removed":
            continue
        r, g = rec[e["record_uid"]], cg[p]
        assert r["type"] in ("DEL", "REP"), r["type"]
        gb, ge = int(r["start"]) + int(g["start"]) - 1, int(r["start"]) + int(g["end"]) - 1
        n_ev = int(r["end"]) - int(r["start"]) + 1      # a gene may cross a boundary (part cross_left / cross_right), >= 50 % inside
        inside = min(int(g["end"]), n_ev) - max(int(g["start"]), 1) + 1
        assert inside >= 0.5 * (int(g["end"]) - int(g["start"]) + 1), (p, g, r["start"], r["end"])
        cand = [c for c in by_g[e["genome_id"]] if int(c["begin"]) <= ge and int(c["end"]) >= gb]
        same = [c for c in cand if identity(c["seq"], prot[p]) >= 0.98 or identity_short(c["seq"], prot[p]) >= 0.95]
        if same:
            e["match"] = max(same, key=lambda c: min(int(c["end"]), ge) - max(int(c["begin"]), gb))["gene"]
            continue
        anyid = [c for c in by_g[e["genome_id"]] if identity(c["seq"], prot[p]) >= 0.98]
        if cand:
            why = f"overlapping genome LSR gene(s) differ in protein ({len(cand)})"
        elif anyid:
            why = f"no genome LSR gene overlaps {gb}-{ge}; an identical-protein LSR gene exists elsewhere at {anyid[0]['begin']}-{anyid[0]['end']}"
        else:
            why = f"no genome LSR gene overlaps {gb}-{ge} (gene call differs or not called LSR)"
        # what the census called there (LSR_fragment / small_SR)
        other = [o for o in OTHER_SR.get(e["genome_id"], []) if int(o["begin"]) <= ge and int(o["end"]) >= gb]
        if other:
            why += "; genome scan kind there: " + ", ".join(f"{o['kind']} {o['begin']}-{o['end']} {o['aa']} aa" for o in other)
        unmatched.append(dict(protein=p, record_uid=e["record_uid"], genome=e["genome_id"], host_group=e["host_group"],
                              type=e["type"], genome_interval=f"{gb}-{ge}", aa=e["lsr_aa"], reason=why))

    rows, by_gene = [], {}
    for r in gen:
        row = dict(gene=r["gene"], source="genome", genome=r["genome"], sample=r["sample"], habitat=r["habitat"],
                   host_group=r["host_group"], phylum=r["phylum"], **{"class": r["class"]}, begin=r["begin"], end=r["end"],
                   strand=r["strand"], aa=r["aa"], in_indel=0, n_records=0, records="", indel_proteins="", indel_types="",
                   unmatched_removed=0, at_tRNA=int(r["at_tRNA"]), tRNA=r["tRNA"], convergent=r["convergent"], site_type="",
                   seq=r["seq"])
        rows.append(row)
        by_gene[r["gene"]] = row
    for e in sorted(ev, key=lambda x: x["protein"]):
        p = e["protein"]
        if e["match"]:
            row = by_gene[e["match"]]
        else:
            g = genomes[e["genome_id"]]
            row = dict(gene=p, source="indel_only", genome=e["genome_id"], sample=e["sample"], habitat=e["habitat"],
                       host_group=e["host_group"], phylum=e["phylum"], **{"class": g["tax_class"]}, begin="", end="",
                       strand="", aa=len(prot[p]), in_indel=1, n_records=0, records="", indel_proteins="", indel_types="",
                       unmatched_removed=int(e["side"] == "removed"), at_tRNA=int(e["site_type"] == "tRNA 3' end"),
                       tRNA=e["tRNA"], convergent="", site_type=e["site_type"], seq=prot[p])
            rows.append(row)
        row["in_indel"] = 1
        row["n_records"] += 1
        sep = ";" if row["records"] else ""
        row["records"] += f"{sep}{e['record_uid']}:{e['side']}"
        row["indel_proteins"] += f"{sep}{p}"
        row["indel_types"] += f"{sep}{e['type']}/{e['side']}"
        if not row["site_type"]:
            row["site_type"] = e["site_type"]
    cols = ["gene", "source", "genome", "sample", "habitat", "host_group", "phylum", "class", "begin", "end", "strand", "aa",
            "in_indel", "n_records", "records", "indel_proteins", "indel_types", "unmatched_removed", "at_tRNA", "tRNA",
            "convergent", "site_type", "seq"]
    write_tsv(f"{W}/genes.tsv", rows, cols)
    write_fa(f"{W}/lsr_all.faa", {r["gene"]: r["seq"] for r in rows})
    write_tsv(f"{W}/merge_unmatched.tsv", unmatched or [dict(protein="")])
    # printed summary
    print("\n== entries by source x host group")
    tab = collections.Counter((r["source"], r["host_group"]) for r in rows)
    for k in sorted(tab):
        print("  ", k, tab[k])
    ng = sum(r["source"] == "genome" for r in rows)
    print(f"genome genes {ng} (in an InDel: {sum(r['source'] == 'genome' and r['in_indel'] for r in rows)}); indel_only "
          f"{sum(r['source'] == 'indel_only' for r in rows)} (removed-side without a match {len(unmatched)}); total {len(rows)}")
    side = collections.Counter(e["side"] for e in ev)
    print(f"InDel LSRs {len(ev)} {dict(side)}; merged into a genome gene {sum(bool(e['match']) for e in ev)} "
          f"(removed side {side['removed']}, unmatched {len(unmatched)})")
    print("unmatched removed-side reasons:", dict(collections.Counter(
        "overlapping gene differs in protein" if "differ in protein" in u["reason"] else
        "identical protein elsewhere" if "elsewhere" in u["reason"] else "no genome LSR gene there" for u in unmatched)))
    print("genome scan kind at the unmatched loci:", dict(collections.Counter(
        u["reason"].split("genome scan kind there: ")[1].split(" ")[0] if "genome scan kind" in u["reason"] else "none (not called)"
        for u in unmatched)))
    print("unmatched by host group:", dict(collections.Counter(u["host_group"] for u in unmatched)))
    multi = [r for r in rows if r["source"] == "genome" and r["n_records"] > 1]
    print(f"genome genes carried by > 1 InDel record: {len(multi)}")
    # CPR sanity check against the 2026-11-16 run
    if os.path.exists(OLD_CPR_RUN):
        o = tsv(OLD_CPR_RUN)
        og = sum(r["source"] == "genome" for r in o)
        oi = sum(r["source"] == "indel_only" for r in o)
        cg_ = sum(r["source"] == "genome" and r["host_group"] == "CPR" for r in rows)
        ci = sum(r["source"] == "indel_only" and r["host_group"] == "CPR" for r in rows)
        print(f"CPR sanity: 2026-11-16 run {og} genome + {oi} indel_only = {len(o)}; this run {cg_} genome + {ci} indel_only = {cg_ + ci}")
    return rows, ev


OTHER_SR = {}


def load_other_sr():
    for r in tsv(f"{CENSUS}/genes.tsv"):
        if r["kind"] != "LSR":
            OTHER_SR.setdefault(r["genome"], []).append(r)


# ------------------------------------------------------------------------------------------------ c, d, e
def derep_align_tree(W, rows, T):
    seq = {r["gene"]: r["seq"] for r in rows}
    byg = {r["gene"]: r for r in rows}
    cur = {r["tip"]: r for r in tsv(f"{OLD}/lsr_tree_tips.csv", ",") if r["in_tree"] == "1"}
    assert len(cur) == 445, len(cur)
    prot_entry = {}
    for r in rows:
        for p in r["indel_proteins"].split(";"):
            if p:
                prot_entry[p] = r["gene"]
    assert set(cur) <= set(prot_entry), "current tips missing from the entries"
    run(f"{MMSEQS} easy-cluster {W}/lsr_all.faa {W}/derep {W}/tmp_mmseqs --min-seq-id 0.95 -c 0.8 --cov-mode 0 "
        f"--threads {T} -v 1 > {W}/mmseqs.log 2>&1 && rm -rf {W}/tmp_mmseqs")
    cl = collections.defaultdict(list)
    for line in open(f"{W}/derep_cluster.tsv"):
        rep, mem = line.rstrip("\n").split("\t")
        cl[rep].append(mem)
    assert sum(map(len, cl.values())) == len(rows)
    tipname, members, tips_of = {}, {}, {}
    for rep, ms in cl.items():
        c = sorted(((int(cur[p]["events"]), p) for m in ms for p in byg[m]["indel_proteins"].split(";") if p in cur),
                   key=lambda x: (-x[0], x[1]))
        if c:
            tip, ent = c[0][1], prot_entry[c[0][1]]
            tips_of[tip] = [p for _, p in c]
        else:
            ent = rep
            tip = ent if byg[ent]["source"] == "genome" else byg[ent]["indel_proteins"].split(";")[0]
            tips_of[tip] = []
        tipname[tip], members[tip] = ent, ms
    assert len(tipname) == len(cl)
    reps = {t: seq[e] for t, e in tipname.items()}
    write_fa(f"{W}/reps.faa", reps)
    write_tsv(f"{W}/members.tsv", [dict(gene=m, tip=t, rep_entry=tipname[t]) for t, ms in members.items() for m in ms])
    print(f"\n{len(rows)} entries -> {len(reps)} clusters at 95 % identity / 0.8 coverage; "
          f"{sum(1 for t in reps if t in cur)} carry a current tip name, "
          f"{sum(len(v) > 1 for v in tips_of.values())} merge several current tips")

    run(f"{HMMALIGN} --trim --amino --outformat afa -o {W}/lsr_all.aln {RESOLVASE} {W}/reps.faa")
    kept, dropped = {}, []
    for n, s in fasta(f"{W}/lsr_all.aln").items():
        m = "".join(c for c in s if c == "-" or c.isupper())
        (kept.__setitem__(n, m) if sum(c != "-" for c in m) >= 0.5 * len(m) else dropped.append(n))
    write_fa(f"{W}/lsr_all.trim.aln", kept)
    open(f"{W}/lsr_all.dropped.txt", "w").write("".join(f"{n}\n" for n in dropped))
    run(f"OMP_NUM_THREADS={T} {FASTTREE} -lg -gamma {W}/lsr_all.trim.aln > {W}/lsr_tree.nwk 2> {W}/fasttree.log")
    from Bio import Phylo
    tree = Phylo.read(f"{W}/lsr_tree.nwk", "newick")
    tree.root_at_midpoint()
    Phylo.write(tree, f"{W}/lsr_tree.rooted.nwk", "newick")
    ncol = len(next(iter(kept.values())))
    print(f"alignment {len(kept)} sequences x {ncol} columns; dropped (catalytic domain < 50 %): {len(dropped)}")

    # tips table
    tips = []
    for t in reps:
        ms = [byg[m] for m in members[t]]
        hg = collections.Counter(m["host_group"] for m in ms)
        nat = sum(int(m["at_tRNA"]) for m in ms)
        nin = sum(int(m["in_indel"]) for m in ms)
        tips.append(dict(
            tip=t, in_tree=int(t in kept), n_genes=len(ms), n_genomes=len({m["genome"] for m in ms}),
            n_genome_genes=sum(m["source"] == "genome" for m in ms), n_indel_only=sum(m["source"] == "indel_only" for m in ms),
            n_in_indel=nin, status="InDel" if nin else "genome only",
            host_group=next(iter(hg)) if len(hg) == 1 else "mixed", host_groups=counts(m["host_group"] for m in ms),
            phyla=counts(m["phylum"] for m in ms), classes=counts(m["class"] for m in ms),
            habitats=counts(m["habitat"] for m in ms), n_at_tRNA=nat, at_tRNA=int(nat * 2 > len(ms)),
            in_current_tree=int(t in cur), current_tips=";".join(tips_of[t]), aa=len(reps[t]),
            rep_entry=tipname[t], seq=reps[t]))
    write_tsv(f"{W}/lsr_tree_tips.tsv", tips)
    return tips, kept, dropped, cur, tips_of


# ------------------------------------------------------------------------------------------------ f: host statistics
def fitch_perm(tree_children, order, leaf_idx, labels, perms):
    """Fitch changes for `perms` label vectors at once. labels: (n_perm, n_tips) of 1 (CPR) / 2 (not)."""
    st, cost = {}, np.zeros(labels.shape[0], dtype=np.int64)
    for n in order:                              # post-order
        ch = tree_children[n]
        if not ch:
            st[n] = labels[:, leaf_idx[n]]
            continue
        a = st[ch[0]]
        for c in ch[1:]:
            b = st[c]
            inter = a & b
            bad = inter == 0
            cost += bad
            a = np.where(bad, a | b, inter)
        st[n] = a
    return cost


def host_stats(W, tips, nperm=10000, seed=1):
    from Bio import Phylo
    tree = Phylo.read(f"{W}/lsr_tree.rooted.nwk", "newick")
    info = {t["tip"]: t for t in tips if t["in_tree"]}
    ids, children, order, leaf_idx = {}, {}, [], {}
    parent, ntips, ncpr, support = {}, {}, {}, {}

    def walk(c, par):
        i = len(ids)
        ids[id(c)] = i
        parent[i] = par
        children[i] = []
        for ch in c.clades:
            children[i].append(walk(ch, i))
        if not c.clades:
            assert c.name in info, c.name
            leaf_idx[i] = len(leaf_idx)
            ids[i] = c.name
        order.append(i)
        support[i] = c.confidence
        return i

    import sys as _s
    _s.setrecursionlimit(100000)
    root = walk(tree.root, None)
    names = [None] * len(leaf_idx)
    for i, k in leaf_idx.items():
        names[k] = ids[i]
    n = len(names)
    hg = [info[x]["host_group"] for x in names]
    is_cpr = np.array([h == "CPR" for h in hg])
    is_mixed = np.array([h == "mixed" for h in hg])
    out = []
    rng = np.random.default_rng(seed)
    for variant, cprmask in (("mixed as CPR", is_cpr | is_mixed), ("mixed as not CPR", is_cpr)):
        lab = np.where(cprmask, 1, 2).astype(np.int64)
        obs = int(fitch_perm(children, order, leaf_idx, lab[None, :], 1)[0])
        null = []
        for _ in range(nperm // 1000):
            perms = np.stack([rng.permutation(lab) for _ in range(1000)])
            null.append(fitch_perm(children, order, leaf_idx, perms, 1000))
        null = np.concatenate(null)
        p = (1 + int((null <= obs).sum())) / (1 + len(null))
        out.append(dict(test=f"Fitch changes CPR vs not CPR ({variant})", n_tips=n, n_CPR=int(cprmask.sum()),
                        observed=obs, null_mean=round(float(null.mean()), 2), null_min=int(null.min()),
                        null_max=int(null.max()), permutations=len(null), p_le=p))
    # clades
    def tip_leaves(i, memo={}):
        if i in memo:
            return memo[i]
        r = [leaf_idx[i]] if i in leaf_idx else [x for c in children[i] for x in tip_leaves(c)]
        memo[i] = r
        return r
    cprm = is_cpr                                     # mixed counts as not CPR for the clades
    clades = []
    for i in children:
        if i in leaf_idx:
            continue
        lv = tip_leaves(i)
        if len(lv) < 10:
            continue
        nc = int(cprm[lv].sum())
        for state, cnt in (("CPR", nc), ("not CPR", len(lv) - nc)):
            if cnt >= 0.85 * len(lv):
                clades.append(dict(node=i, state=state, n_tips=len(lv), n_state=cnt, frac=round(cnt / len(lv), 3),
                                   stem_support=support[i], leaves=lv))
    qual = {(c["node"], c["state"]) for c in clades}
    maxi = []
    for c in clades:
        a, anc = parent[c["node"]], False
        while a is not None:
            if (a, c["state"]) in qual:
                anc = True
                break
            a = parent[a]
        if not anc:
            maxi.append(c)
    maxi.sort(key=lambda c: -c["n_tips"])
    crow, nested = [], []
    for k, c in enumerate(maxi, 1):
        cid = f"clade{k}"
        want = (lambda x: cprm[x]) if c["state"] == "CPR" else (lambda x: not cprm[x])
        mino = [x for x in c["leaves"] if not want(x)]
        crow.append(dict(clade=cid, majority=c["state"], n_tips=c["n_tips"], n_majority=c["n_state"], frac=c["frac"],
                         stem_support=c["stem_support"], n_minority=len(mino),
                         minority_genome_only=sum(info[names[x]]["status"] == "genome only" for x in mino),
                         majority_genome_only=sum(info[names[x]]["status"] == "genome only" for x in c["leaves"] if want(x)),
                         host_groups=counts(hg[x] for x in c["leaves"])))
        for x in mino:
            t = info[names[x]]
            nested.append(dict(clade=cid, clade_majority=c["state"], tip=names[x], host_group=t["host_group"],
                               phylum=t["phyla"], status=t["status"], n_genes=t["n_genes"], in_current_tree=t["in_current_tree"]))
    write_tsv(f"{W}/clades.tsv", crow or [dict(clade="")])
    write_tsv(f"{W}/nested_tips.tsv", nested or [dict(clade="")])
    write_tsv(f"{W}/host_stats.tsv", out)
    print("\n== host statistics")
    for o in out:
        print(o)
    for r in crow:
        print(r)
    non = [x for x in nested if x["clade_majority"] == "CPR"]
    print(f"nested non-CPR tips in CPR-majority clades: {len(non)}; genome only {sum(x['status'] == 'genome only' for x in non)}, "
          f"InDel {sum(x['status'] == 'InDel' for x in non)}; by host group {dict(collections.Counter(x['host_group'] for x in non))}")
    nn = [x for x in nested if x["clade_majority"] == "not CPR"]
    print(f"nested CPR tips in not-CPR-majority clades: {len(nn)}; genome only {sum(x['status'] == 'genome only' for x in nn)}")
    return out, crow, nested


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=f"{F}/all_genome_lsr_tree/2026-11-21")
    ap.add_argument("--threads", default="12")
    a = ap.parse_args()
    W = a.out
    os.makedirs(W, exist_ok=True)
    load_other_sr()
    rows, ev = build_genes(W)
    tips, kept, dropped, cur, tips_of = derep_align_tree(W, rows, a.threads)
    T = [t for t in tips if t["in_tree"]]
    print("\n== summary")
    print("entries by source:", dict(collections.Counter(r["source"] for r in rows)))
    print(f"clusters {len(tips)}, tips in the tree {len(T)}, dropped {len(dropped)}")
    print("tips by host group:", dict(collections.Counter(t["host_group"] for t in T)))
    kept_cur = sum(t["in_current_tree"] for t in T)
    print(f"tips with a current tip name {kept_cur} of {len(cur)} current tips; new tips {len(T) - kept_cur}")
    print("current tips not kept by name:", len(cur) - kept_cur, "(merged into another current tip's cluster:",
          sum(len(v) - 1 for v in tips_of.values() if len(v) > 1), ")")
    print("new tips by host group:", dict(collections.Counter(t["host_group"] for t in T if not t["in_current_tree"])))
    print("tips by host group x status:", dict(collections.Counter((t["host_group"], t["status"]) for t in T)))
    print("tips at a tRNA 3' end (majority):", sum(t["at_tRNA"] for t in T))
    host_stats(W, tips)


if __name__ == "__main__":
    main()
