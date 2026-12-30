#!/usr/bin/env python
"""Catalytic-domain tree of EVERY serine recombinase - small and large - carried by an InDel of a release, and the
placement of the staphylococcal cassette chromosome recombinases (ccrA / ccrB / ccrC of SCC / SCCmec) in it relative
to the CPR elements' LSRs (shuai 2026-12-06: "build a tree for all the indels that have serine recombinase (small and
large), and see if there is relationship between CPR and these SCCmec").

Why the catalytic domain and not the whole protein: a small serine recombinase (resolvase / invertase, ~180-250 aa) and
a large one (LSR: catalytic domain + Recombinase / Zn_ribbon_recom DNA-binding domain, 350-650 aa) are homologous ONLY
over the ~146-column Pfam Resolvase domain. A full-length alignment of the two classes together has no meaning; the
full-length LSR-only tree is bench/all_genome_lsr_fulltree.py (910 tips, IQ-TREE). This tree is the one that can hold
both classes, so it is the one that can ask whether ccr sits inside or outside the CPR LSR clades.

Gene set (no new computation on the genomes: the release's side analysis already called and searched every gene of
every element plus 5 kb of flank on each side)
  sides   F/release/indel_mobility_gene_<date>_sides/: context_genes.tsv (one row per gene: rec, protein, start, end,
          strand relative to the first base of the event, part, class, aa_len), context_proteins.faa, mob.domtbl
          (hmmsearch --cut_ga, mobility families of full Pfam 36), promge.domtbl (proMGE / TRdb subfamilies),
          records.tsv (one row per record x side: host_group, phylum, genus, habitat, type, length, class_in_element).
  rule    a gene is this element's serine recombinase when it carries a Pfam Resolvase domain (the catalytic domain of
          the serine family) and class == in_element (the house rule: >= 50 % of the CDS inside the element). A gene
          that crosses a boundary (part = cross_left / cross_right) is kept only when its Resolvase ENVELOPE lies
          inside the element (the catalytic-domain rule of bench/indel_recombinase_tree.py, 2026-11-09): a C-terminal
          LSR fragment hanging into the element is not the element's recombinase.
  class   pattern_common.classify_protein: LSR (Resolvase + Recombinase, or >= 350 aa), LSR_fragment (Zn_ribbon_recom
          or Recombinase without a full-length Resolvase protein), small_SR (Resolvase only, < 350 aa).
  names   the product names of the release's own annotation (annotation_folder/sv_genes.tsv of the record's genome),
          joined to a gene by >= 50 % coordinate overlap on the same strand; a gene whose product says "cassette
          chromosome recombinase" is a ccr gene. Independent of that, every gene is searched against the two ccr
          references of the reference set (CLS_CcrB2, CLS_CcrC1), so a ccr gene is recognised by homology as well.

References (refs): the 76 LSR references of cpr_all_lsr/2026-11-16/refs.faa (CLS_* classic serine integrases, among
them CLS_CcrB2 and CLS_CcrC1 of SCCmec types II and V, DUR_* the Durrant 2023 set) plus a phylum-spread sample of the
proMGE serine recombinases (db/promge/recombinases: --refs-per-subfamily per serine subfamily, round robin over
phyla, deterministic), which is what brings reference SMALL serine recombinases (TnpR, ser_tn, ser_ce) into the tree.

Steps (usage at the bottom)
  genes   -> genes.tsv, genes.faa, genes_dropped.tsv (Resolvase genes refused, with the reason)
  names   -> names.tsv (product name per gene from the release annotation), merged into genes.tsv
  refs    -> refs.faa (the reference set), refs.tsv (its metadata)
  derep   -> mmseqs easy-cluster --min-seq-id 0.95 -c 0.8: members.tsv, reps.faa (one tip per cluster; the tip keeps
             every member's metadata, so a cluster of several records is one tip with several host groups)
  align   -> hmmalign --trim --amino against Pfam Resolvase, match columns only, a sequence filling < 50 % of them
             dropped (align_dropped.txt): align.aln, align.trim.aln
  preview -> FastTreeMP -lg -gamma (same-day tree), midpoint rooted: preview.nwk
  tree    -> the IQ-TREE command for scripts/run_indel_serine_tree_slurm.sh (-m LG+G4 -bb 1000 -alrt 1000)
  root    -> <treefile> <out.nwk>: tip names back, midpoint root
  stats   -> <rooted.nwk> <out dir>: where ccr sits. (1) the maximal clades >= 10 tips with >= 85 % of one state
             (CPR vs not CPR), their stem support and the minority tips nested in them (the rule of
             bench/all_genome_lsr_fulltree.py, imported); (2) per ccr tip: its sister group, the smallest clade with
             support >= 0.8 holding it and that clade's composition, the 10 nearest tips by patristic distance, the
             nearest CPR tip and its distance; (3) the same distances for every CPR tip (the null: how far a CPR LSR
             normally sits from its nearest CPR neighbour), so "ccr is close to CPR" is a number, not an impression;
             (4) whether any CPR tip falls inside the smallest clade holding all ccr tips.
  figdata -> <rooted.nwk> <fig dir> [stats dir]: the source data of bench/plot_indel_serine_tree.py: the tree as a
             node table (indel_serine_tree_source_data.csv) and the distances (..._distances_source_data.csv).
  report  -> report.md: the tables of stats in reading order.

usage (env sv_bench): python bench/indel_serine_tree.py genes|names|refs|derep|align|preview|tree|root|stats|figdata|report
                             [--work W] [--sides D] [--release D] [--threads 12] [--refs-per-subfamily 30]
"""
import argparse
import collections
import csv
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, f"{HERE}/cpr_elements")
from pattern_common import classify_protein  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
ENVS = "/home/shuaiw/miniconda3/envs"
MMSEQS = f"{ENVS}/eggnog/bin/mmseqs"
HMMALIGN = f"{ENVS}/bakta_env/bin/hmmalign"
FASTTREE = f"{ENVS}/dgr/bin/FastTreeMP"
TRIMAL = "/shared/software/bin/trimal"
RESOLVASE = f"{F}/db/promge/hmm/Resolvase.hmm"
LSR_REFS = f"{F}/cpr_all_lsr/2026-11-16/refs.faa"
PROMGE = f"{F}/db/promge/recombinases"
W_DEFAULT = f"{F}/indel_serine_tree/2026-12-06"
SIDES_DEFAULT = f"{F}/release/indel_mobility_gene_2026-11-24_sides"
RELEASE_DEFAULT = f"{F}/release/complete_indels_2026-11-24"
CCR_REFS = ("CLS_CcrB2", "CLS_CcrC1")


def tsv(fn):
    with open(fn) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fasta(fn, wanted=None):
    out, name = {}, None
    for line in open(fn):
        if line[0] == ">":
            name = line[1:].split()[0]
            if wanted is None or name in wanted:
                out[name] = []
            else:
                name = None
        elif name is not None:
            out[name].append(line.strip())
    return {k: "".join(v).rstrip("*") for k, v in out.items()}


def write_fa(fn, seqs):
    with open(fn, "w") as fo:
        for k, v in seqs.items():
            fo.write(f">{k}\n{v}\n")


def write_tsv(fn, header, rows):
    with open(fn, "w", newline="") as fo:
        w = csv.writer(fo, delimiter="\t")
        w.writerow(header)
        w.writerows(rows)
    print(f"{fn}: {len(rows)} rows")


def sh(cmd, **kw):
    print("run:", cmd, flush=True)
    subprocess.run(cmd, shell=True, check=True, **kw)


def domtbl(fn, families=None):
    """{protein: [(hmm, score, env_from, env_to)]} of a hmmsearch --domtblout."""
    out = collections.defaultdict(list)
    for line in open(fn):
        if line.startswith("#"):
            continue
        f = line.split()
        if families is None or f[3] in families:
            out[f[0]].append((f[3], float(f[13]), int(f[19]), int(f[20])))
    return out


# ---------------------------------------------------------------- genes

def gene_nt_span(start, end, strand, env_from, env_to):
    """nt interval (relative to the event, as context_genes counts) of an aa envelope of one CDS."""
    if strand == "+":
        return start + 3 * (env_from - 1), start + 3 * env_to - 1
    return end - 3 * env_to + 1, end - 3 * (env_from - 1)


def step_genes(a):
    W = a.work
    os.makedirs(W, exist_ok=True)
    recs = {r["rec"]: r for r in tsv(f"{a.sides}/records.tsv")}
    mob = domtbl(f"{a.sides}/mob.domtbl")
    pro = domtbl(f"{a.sides}/promge.domtbl")
    keep, dropped, wanted = [], [], set()
    with open(f"{a.sides}/context_genes.tsv") as fh:
        for g in csv.DictReader(fh, delimiter="\t"):
            dom = mob.get(g["protein"])
            if not dom or not any(d[0] == "Resolvase" for d in dom):
                continue
            rec = recs[g["rec"]]
            pf = sorted({d[0] for d in dom})
            aa = int(g["aa_len"])
            ssr, _tyr, isf = classify_protein(pf, aa)
            res = max((d for d in dom if d[0] == "Resolvase"), key=lambda d: d[1])
            lo, hi = gene_nt_span(int(g["start"]), int(g["end"]), g["strand"], res[2], res[3])
            inside = lo >= 1 and hi <= int(rec["length"])
            row = dict(
                protein=g["protein"], rec=g["rec"], record_uid=rec["record_uid"], ssr=ssr or "", aa=aa,
                pfam=";".join(pf), promge=max(pro.get(g["protein"], [("", 0, 0, 0)]), key=lambda d: d[1])[0],
                start=g["start"], end=g["end"], strand=g["strand"], part=g["part"], gene_class=g["class"],
                catalytic_inside=int(inside), resolvase_score=f"{res[1]:.1f}",
                dataset=rec["dataset"], habitat=rec["habitat"], host_group=rec["host_group"],
                tax_phylum=rec["tax_phylum"], tax_class=rec["tax_class"], tax_genus=rec["tax_genus"],
                genome_id=rec["genome_id"], type=rec["type"], side=rec["side"], filter=rec["filter"],
                length=rec["length"], size_class=rec["size_class"], class_in_element=rec["class_in_element"],
                tRNA=rec.get("tRNA", ""), findel_sv_class=rec.get("findel_sv_class", ""),
            )
            if g["class"] != "in_element":
                row["reason"] = f"class {g['class']}"
                dropped.append(row)
            elif g["part"] and not inside:
                row["reason"] = "boundary-crossing gene, Resolvase envelope outside the element"
                dropped.append(row)
            elif not ssr:
                row["reason"] = f"classify_protein: no serine class ({row['pfam']})"
                dropped.append(row)
            else:
                keep.append(row)
                wanted.add(g["protein"])
    cols = [c for c in keep[0] if c != "reason"]
    write_tsv(f"{W}/genes.tsv", cols, [[r[c] for c in cols] for r in keep])
    write_tsv(f"{W}/genes_dropped.tsv", cols + ["reason"], [[r[c] for c in cols] + [r["reason"]] for r in dropped])
    write_fa(f"{W}/genes.faa", fasta(f"{a.sides}/context_proteins.faa", wanted))
    print("by class:", collections.Counter(r["ssr"] for r in keep))
    print("by host group:", collections.Counter(r["host_group"] for r in keep))


# ---------------------------------------------------------------- names

def step_names(a):
    """Product name of every selected gene from the release's own annotation (annotation_folder/sv_genes.tsv)."""
    W = a.work
    genes = tsv(f"{W}/genes.tsv")
    folders = {}
    for r in tsv(f"{a.release}/genomes.tsv"):
        folders[r["genome_id"]] = r["annotation_folder"]
    by_genome = collections.defaultdict(list)
    for g in genes:
        by_genome[g["genome_id"]].append(g)
    out, hit = [], 0
    for genome, gl in sorted(by_genome.items()):
        fn = f"{folders.get(genome, '')}/sv_genes.tsv"
        ann = collections.defaultdict(list)
        if os.path.exists(fn):
            with open(fn) as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    ann[r["sv_id"]].append(r)
        for g in gl:
            rid = g["record_uid"].split("|")[-1]
            lo, hi = int(g["start"]), int(g["end"])
            best, bov = None, 0
            for r in ann.get(rid, []):
                ov = min(hi, int(r["end"])) - max(lo, int(r["start"])) + 1
                if ov > bov and r["strand"] == g["strand"]:
                    best, bov = r, ov
            ok = best is not None and bov >= 0.5 * (hi - lo + 1)
            hit += ok
            out.append([g["protein"], g["record_uid"], best["gene"] if ok else "", best["product"] if ok else "",
                        best.get("markers", "") if ok else "", f"{bov}" if ok else "0"])
    write_tsv(f"{W}/names.tsv", ["protein", "record_uid", "gene", "product", "markers", "overlap_bp"], out)
    print(f"annotation product joined for {hit} / {len(genes)} genes")
    ccr = [r for r in out if "cassette chromosome" in r[3].lower()]
    print(f"ccr genes (product 'cassette chromosome'): {len(ccr)}")
    for r in ccr:
        print("  ", r[1], r[2], r[3])


# ---------------------------------------------------------------- refs

def step_refs(a):
    W = a.work
    refs = fasta(LSR_REFS)
    meta = [[k, "LSR reference (cpr_all_lsr/2026-11-16)", "", "", str(len(v))] for k, v in sorted(refs.items())]
    rows = [r for r in tsv(f"{PROMGE}/recombinases.tsv") if r["family"] == "serine" and r["subfamily"]
            and r["subfamily"].startswith("ser_")]   # a serine-family row whose subfamily is huh_y1 / cas1 is not one
    bysub = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in rows:
        bysub[r["subfamily"]][r["phylum"] or "?"].append(r)
    pick = []
    for sub, byph in sorted(bysub.items()):
        for ph in byph:
            byph[ph].sort(key=lambda r: r["protein"])
        order, i = sorted(byph), 0
        while len([p for p in pick if p["subfamily"] == sub]) < a.refs_per_subfamily and order:
            ph = order[i % len(order)]
            if byph[ph]:
                pick.append(byph[ph].pop(0))
            else:
                order.remove(ph)
                continue
            i += 1
    want = {r["protein"] for r in pick}
    seqs = fasta(f"{PROMGE}/serine.faa", want)
    for r in pick:
        if r["protein"] not in seqs:
            continue
        name = f"PRO_{r['subfamily']}_{r['protein'].split('#')[-1]}_{len(meta):04d}"
        refs[name] = seqs[r["protein"]]
        meta.append([name, f"proMGE {r['subfamily']}", r["species"], r["phylum"], r["aa"]])
    write_fa(f"{W}/refs.faa", refs)
    write_tsv(f"{W}/refs.tsv", ["name", "source", "species", "phylum", "aa"], meta)
    print("reference subfamilies:", collections.Counter(m[1] for m in meta))


# ---------------------------------------------------------------- derep

def step_derep(a):
    W = a.work
    os.makedirs(f"{W}/tmp_mmseqs", exist_ok=True)
    sh(f"{MMSEQS} easy-cluster {W}/genes.faa {W}/derep {W}/tmp_mmseqs --min-seq-id 0.95 -c 0.8 --cov-mode 0 "
       f"--threads {a.threads} > {W}/mmseqs.log 2>&1")
    cl = collections.defaultdict(list)
    for line in open(f"{W}/derep_cluster.tsv"):
        rep, mem = line.split()
        cl[rep].append(mem)
    genes = {g["protein"]: g for g in tsv(f"{W}/genes.tsv")}
    names = {}
    if os.path.exists(f"{W}/names.tsv"):
        names = {r["protein"]: r for r in tsv(f"{W}/names.tsv")}
    rows = []
    for rep, mem in sorted(cl.items()):
        gl = [genes[m] for m in mem]
        prods = sorted({names[m]["product"] for m in mem if names.get(m, {}).get("product")})
        gnames = sorted({names[m]["gene"] for m in mem if names.get(m, {}).get("gene")})
        rows.append([rep, len(mem), ";".join(sorted(mem)),
                     ";".join(sorted({g["ssr"] for g in gl})),
                     ";".join(f"{k}:{v}" for k, v in sorted(collections.Counter(g["host_group"] for g in gl).items())),
                     ";".join(sorted({g["tax_phylum"] for g in gl})),
                     ";".join(sorted({g["tax_genus"] for g in gl if g["tax_genus"]})),
                     ";".join(sorted({g["dataset"] for g in gl})),
                     ";".join(sorted({g["habitat"] for g in gl})),
                     ";".join(sorted({g["type"] for g in gl})),
                     ";".join(sorted({g["record_uid"] for g in gl})),
                     genes[rep]["aa"], ";".join(gnames), ";".join(prods),
                     int(any("cassette chromosome recombinase" in p.lower() for p in prods))])
    write_tsv(f"{W}/members.tsv", ["tip", "n_members", "members", "ssr", "host_groups", "phyla", "genera", "datasets",
                                   "habitats", "types", "records", "aa", "genes", "products", "is_ccr"], rows)
    write_fa(f"{W}/reps.faa", fasta(f"{W}/genes.faa", set(cl)))
    print(f"{len(genes)} genes -> {len(cl)} clusters")


# ---------------------------------------------------------------- align / trees

def step_align(a):
    W = a.work
    reps = fasta(f"{W}/reps.faa")
    refs = fasta(f"{W}/refs.faa")
    both = {**reps, **refs}
    ids = {k: f"t{i:04d}" for i, k in enumerate(sorted(both), 1)}
    write_tsv(f"{W}/names_tips.tsv", ["id", "tip", "is_ref", "aa"],
              [[ids[k], k, int(k in refs), len(v)] for k, v in sorted(both.items())])
    write_fa(f"{W}/align.faa", {ids[k]: v for k, v in sorted(both.items())})
    sh(f"{HMMALIGN} --trim --amino --outformat afa -o {W}/align.raw.aln {RESOLVASE} {W}/align.faa")
    aln = fasta(f"{W}/align.raw.aln")
    cols = [i for i, c in enumerate(next(iter(aln.values()))) if c.isupper() or c == "-"]
    match = {k: "".join(v[i] for i in cols) for k, v in aln.items()}
    ncol = len(cols)
    drop = [k for k, s in match.items() if sum(c != "-" for c in s) < 0.5 * ncol]
    rev = {v: k for k, v in ids.items()}
    open(f"{W}/align_dropped.txt", "w").write("".join(f"{k}\t{rev[k]}\n" for k in drop))
    write_fa(f"{W}/align.aln", match)
    write_fa(f"{W}/align.trim.aln", {k: v for k, v in match.items() if k not in drop})
    print(f"{len(match)} sequences x {ncol} match columns; {len(drop)} dropped (< 50 % filled) -> "
          f"{len(match) - len(drop)} tips")


def step_preview(a):
    W = a.work
    sh(f"OMP_NUM_THREADS={a.threads} {FASTTREE} -lg -gamma {W}/align.trim.aln > {W}/preview.treefile "
       f"2> {W}/preview.fasttree.log")
    step_root(a, f"{W}/preview.treefile", f"{W}/preview.nwk")


def step_tree(a):
    print(f"submit: sbatch scripts/run_indel_serine_tree_slurm.sh {a.work}\n"
          f"iqtree -s {a.work}/align.trim.aln -m LG+G4 -bb 1000 -alrt 1000 -nt <threads> "
          f"-pre {a.work}/iqtree")


def step_root(a, treefile, out):
    from Bio import Phylo
    names = {r["id"]: r["tip"] for r in tsv(f"{a.work}/names_tips.tsv")}
    t = Phylo.read(treefile, "newick")
    for c in t.get_terminals():
        c.name = names.get(c.name, c.name)
    # one support value per node, 0..1, as FastTree writes it: an IQ-TREE label "SH-aLRT/UFBoot" becomes UFBoot / 100
    # (the rule of bench/all_genome_lsr_fulltree.py; both values stay in iqtree.treefile)
    for c in t.get_nonterminals():
        if c.name and "/" in c.name:
            c.confidence = round(float(c.name.split("/")[1]) / 100, 3)
            c.name = None
    t.root_at_midpoint()
    Phylo.write(t, out, "newick")
    print(f"rooted (midpoint): {out}, {len(t.get_terminals())} tips")


# ---------------------------------------------------------------- stats

def tree_graph(t):
    """{node: [(neighbour, branch length)]} of a Bio.Phylo tree (distances along a tree are unique paths)."""
    g = collections.defaultdict(list)
    for c in t.find_clades(order="level"):
        for k in c.clades:
            L = k.branch_length or 0.0
            g[id(c)].append((k, L))
            g[id(k)].append((c, L))
    return g


def dists_from(t, g, src):
    """Patristic distance from one node to every tip, by one depth-first walk (O(nodes))."""
    out, stack, seen = {}, [(src, 0.0)], {id(src)}
    while stack:
        node, d = stack.pop()
        if node.is_terminal():
            out[node.name] = d
        for nb, L in g[id(node)]:
            if id(nb) not in seen:
                seen.add(id(nb))
                stack.append((nb, d + L))
    return out


def support(c):
    try:
        v = float(c.confidence) if c.confidence is not None else None
    except (TypeError, ValueError):
        v = None
    return v


def step_stats(a, rooted, outdir):
    from Bio import Phylo
    sys.path.insert(0, HERE)
    from all_genome_lsr_fulltree import host_clades, node_sets  # the clade rule of the full-length LSR tree

    os.makedirs(outdir, exist_ok=True)
    W = a.work
    mem = {r["tip"]: r for r in tsv(f"{W}/members.tsv")}
    refs = {r["name"]: r for r in tsv(f"{W}/refs.tsv")}
    t = Phylo.read(rooted, "newick")
    tips = t.get_terminals()
    names = {c.name for c in tips}

    def host(tip):
        if tip in refs:
            return "reference"
        hg = [h.split(":")[0] for h in mem[tip]["host_groups"].split(";")]
        return hg[0] if len(set(hg)) == 1 else "mixed"

    def ssr(tip):
        return mem[tip]["ssr"] if tip in mem else ("reference " + refs[tip]["source"].split()[-1])

    cpr = {c.name for c in tips if host(c.name) == "CPR"}
    ccr = {c.name for c in tips if mem.get(c.name, {}).get("is_ccr") == "1"} | {r for r in CCR_REFS if r in names}
    write_tsv(f"{outdir}/tree_tips.tsv",
              ["tip", "is_ref", "host_group", "is_ccr", "ssr", "n_members", "phyla", "genera_or_species",
               "habitats_or_source", "genes", "products", "records"],
              [[c.name, int(c.name in refs), host(c.name), int(c.name in ccr), ssr(c.name),
                mem[c.name]["n_members"] if c.name in mem else "",
                mem[c.name]["phyla"] if c.name in mem else refs[c.name]["phylum"],
                mem[c.name]["genera"] if c.name in mem else refs[c.name]["species"],
                mem[c.name]["habitats"] if c.name in mem else refs[c.name]["source"],
                mem[c.name]["genes"] if c.name in mem else "",
                mem[c.name]["products"] if c.name in mem else "",
                mem[c.name]["records"] if c.name in mem else ""] for c in tips])

    nodes = node_sets(t)
    byset = {}
    for c, s in nodes:
        byset.setdefault(s, c)
    clades = host_clades(nodes, cpr)
    write_tsv(f"{outdir}/clades.tsv",
              ["clade", "majority", "n_tips", "frac_majority", "stem_support", "n_CPR", "n_ccr", "ssr_classes",
               "host_groups"],
              [[f"clade{i}", st, len(s), round((len(s & cpr) if st == "CPR" else len(s) - len(s & cpr)) / len(s), 3),
                support(c) if support(c) is not None else "", len(s & cpr), len(s & ccr),
                ";".join(f"{k}:{v}" for k, v in sorted(collections.Counter(ssr(x) for x in s).items())),
                ";".join(f"{k}:{v}" for k, v in sorted(collections.Counter(host(x) for x in s).items()))]
               for i, (st, s, c) in enumerate(clades, 1)])

    g = tree_graph(t)
    tip_by_name = {c.name: c for c in tips}

    def nearest(tip, pool):
        d = dists_from(t, g, tip_by_name[tip])
        cand = sorted((v, k) for k, v in d.items() if k != tip and k in pool)
        return cand

    rows = []
    for x in sorted(ccr):
        d = dists_from(t, g, tip_by_name[x])
        allc = sorted((v, k) for k, v in d.items() if k != x)
        near = "; ".join(f"{k}[{host(k)},{ssr(k)},{v:.2f}]" for v, k in allc[:10])
        ncpr = next(((v, k) for v, k in allc if k in cpr), (float("nan"), ""))
        nref = next(((v, k) for v, k in allc if k in refs), (float("nan"), ""))
        parent = min((s for s in byset if x in s and len(s) >= 2), key=len)
        sup = min((s for s in byset if x in s and len(s) >= 2 and (support(byset[s]) or 0) >= 0.8),
                  key=len, default=None)
        rows.append([x, host(x), ssr(x), mem.get(x, {}).get("records", refs.get(x, {}).get("source", "")),
                     len(parent),
                     ";".join(f"{k}:{v}" for k, v in sorted(collections.Counter(host(y) for y in parent - {x}).items())),
                     ";".join(sorted(parent - {x})[:6]),
                     len(sup) if sup else "", support(byset[sup]) if sup else "",
                     ";".join(f"{k}:{v}" for k, v in sorted(collections.Counter(host(y) for y in sup).items()))
                     if sup else "", len(sup & cpr) if sup else "",
                     f"{ncpr[0]:.3f}", ncpr[1], f"{nref[0]:.3f}", nref[1], near])
    write_tsv(f"{outdir}/ccr_placement.tsv",
              ["ccr_tip", "host_group", "ssr", "records_or_source", "parent_clade_tips", "parent_composition",
               "parent_other_tips", "supported_clade_tips", "supported_clade_support", "supported_clade_composition",
               "supported_clade_CPR_tips", "dist_nearest_CPR", "nearest_CPR_tip", "dist_nearest_reference",
               "nearest_reference", "ten_nearest_tips"], rows)

    null = []
    for x in sorted(cpr):
        d = dists_from(t, g, tip_by_name[x])
        allc = sorted((v, k) for k, v in d.items() if k != x)
        nn = allc[0]
        ncpr = next(((v, k) for v, k in allc if k in cpr), (float("nan"), ""))
        nccr = next(((v, k) for v, k in allc if k in ccr), (float("nan"), ""))
        null.append([x, f"{nn[0]:.3f}", nn[1], host(nn[1]), f"{ncpr[0]:.3f}", ncpr[1], f"{nccr[0]:.3f}", nccr[1]])
    write_tsv(f"{outdir}/cpr_neighbour_null.tsv",
              ["cpr_tip", "dist_nearest_tip", "nearest_tip", "nearest_tip_host", "dist_nearest_CPR", "nearest_CPR",
               "dist_nearest_ccr", "nearest_ccr"], null)

    allccr = min((s for s in byset if ccr <= s), key=len)
    import statistics
    dcpr = sorted(float(r[6]) for r in null)
    with open(f"{outdir}/summary.txt", "w") as fo:
        def say(line):
            print(line)
            fo.write(line + "\n")
        say(f"tree {rooted}: {len(tips)} tips, {len(set(refs) & names)} references, CPR {len(cpr)}, ccr {len(ccr)}")
        say(f"ssr classes: {dict(collections.Counter(ssr(c.name) for c in tips))}")
        say(f"ccr tips: {sorted(ccr)}")
        say(f"smallest clade holding every ccr tip: {len(allccr)} tips, "
            f"{dict(collections.Counter(host(y) for y in allccr))}, support "
            f"{support(byset[allccr])}, CPR tips inside: {len(allccr & cpr)}")
        for st, s, c in clades:
            if s & ccr:
                say(f"ccr falls in {st}-majority clade of {len(s)} tips (support {support(c)}), "
                    f"CPR inside {len(s & cpr)}")
        say(f"distance of every CPR tip to the nearest ccr tip: median {statistics.median(dcpr):.2f}, "
            f"min {dcpr[0]:.2f} ({null[[float(r[6]) for r in null].index(dcpr[0])][0]}), max {dcpr[-1]:.2f}")
        dself = sorted(float(r[4]) for r in null if r[4] != "nan")
        say(f"distance of every CPR tip to its nearest CPR tip: median {statistics.median(dself):.2f}, "
            f"min {dself[0]:.2f}, max {dself[-1]:.2f}")


def step_figdata(a, rooted, outdir):
    """Source data of bench/plot_indel_serine_tree.py: the rooted tree as a node table (one row per node, with every
    value plotted for a tip) and the distance table (one row per CPR tip and per ccr tip)."""
    from Bio import Phylo
    sys.path.insert(0, HERE)
    from all_genome_lsr_fulltree import host_clades, node_sets

    os.makedirs(outdir, exist_ok=True)
    W = a.work
    S = os.path.dirname(rooted) + "/stats" if not a.rest[2:] else a.rest[2]
    tips = {r["tip"]: r for r in tsv(f"{S}/tree_tips.tsv")}
    t = Phylo.read(rooted, "newick")
    cpr = {k for k, r in tips.items() if r["host_group"] == "CPR"}
    clade_of, clade_rows = {}, []
    for i, (st, s, c) in enumerate(host_clades(node_sets(t), cpr), 1):
        if st != "CPR":
            continue
        name = f"CPR clade {len(clade_rows) + 1}"
        clade_rows.append((name, len(s), len(s & cpr), support(c)))
        for x in s:
            clade_of[x] = name
    cinfo = {n: (k, m, sup) for n, k, m, sup in clade_rows}
    ids, rows = {}, []
    for c in t.find_clades(order="preorder"):
        ids[id(c)] = len(ids)
    parent = {}
    for c in t.find_clades(order="preorder"):
        for k in c.clades:
            parent[id(k)] = ids[id(c)]
    for c in t.find_clades(order="preorder"):
        r = tips.get(c.name) if c.is_terminal() else None
        gene = ""
        if r and r["is_ccr"] == "1":
            gene = r["genes"] if r["genes"] else c.name.replace("CLS_", "")
        cl = clade_of.get(c.name, "") if r else ""
        rows.append([ids[id(c)], parent.get(id(c), ""), c.branch_length or 0.0,
                     support(c) if (not c.is_terminal() and support(c) is not None) else "",
                     int(c.is_terminal()), c.name if r else "",
                     r["host_group"] if r else "", r["ssr"] if r else "", r["is_ref"] if r else "",
                     r["is_ccr"] if r else "", gene, r["n_members"] if r else "", r["phyla"] if r else "",
                     r["genera_or_species"] if r else "", r["habitats_or_source"] if r else "",
                     r["products"] if r else "", r["records"] if r else "", cl,
                     cinfo[cl][0] if cl else "", cinfo[cl][1] if cl else "", cinfo[cl][2] if cl else ""])
    write_tsv_csv(f"{outdir}/indel_serine_tree_source_data.csv",
                  ["node", "parent", "branch_length", "support_ufboot", "is_tip", "tip", "host_group", "ssr", "is_ref",
                   "is_ccr", "ccr_gene", "n_members", "phyla", "genera_or_species", "habitats_or_source", "products",
                   "records", "cpr_clade", "cpr_clade_tips", "cpr_clade_cpr_tips", "cpr_clade_support"], rows)
    d = []
    for r in tsv(f"{S}/cpr_neighbour_null.tsv"):
        d.append(["CPR tip", r["cpr_tip"], r["dist_nearest_CPR"], r["nearest_CPR"], r["dist_nearest_ccr"],
                  r["nearest_ccr"], "", "", ""])
    ident = {}
    if os.path.exists(f"{W}/ccr_vs_cpr/hits.m8"):
        for line in open(f"{W}/ccr_vs_cpr/hits.m8"):
            f = line.split("\t")
            q = f[0].rsplit("_", 1)[0]
            if q not in ident or float(f[11]) > ident[q][2]:
                ident[q] = (f[1], float(f[2]), float(f[11]), int(f[3]))
    for r in tsv(f"{S}/ccr_placement.tsv"):
        i = ident.get(r["ccr_tip"])
        d.append(["ccr tip", r["ccr_tip"], r["dist_nearest_CPR"], r["nearest_CPR_tip"], "", "",
                  i[0] if i else "", f"{i[1]:.3f}" if i else "", i[3] if i else ""])
    write_tsv_csv(f"{outdir}/indel_serine_tree_distances_source_data.csv",
                  ["kind", "tip", "dist_nearest_CPR", "nearest_CPR", "dist_nearest_ccr", "nearest_ccr",
                   "best_CPR_protein_hit", "best_CPR_aa_identity", "aligned_aa"], d)


def write_tsv_csv(fn, header, rows):
    with open(fn, "w", newline="") as fo:
        w = csv.writer(fo)
        w.writerow(header)
        w.writerows(rows)
    print(f"{fn}: {len(rows)} rows")


def step_report(a, outdir):
    W = a.work
    with open(f"{outdir}/report.md", "w") as fo:
        fo.write("# Serine recombinases (small and large) of the release's InDels: catalytic-domain tree\n\n")
        fo.write(f"Built by `bench/indel_serine_tree.py`; work dir `{W}`.\n\n")
        for fn, title in [("summary.txt", "Summary"), ("clades.tsv", "CPR / not-CPR clades (>= 10 tips, >= 85 %)"),
                          ("ccr_placement.tsv", "Placement of every ccr tip")]:
            p = f"{outdir}/{fn}"
            if os.path.exists(p):
                fo.write(f"## {title}\n\n```\n{open(p).read()}```\n\n")
    print(f"{outdir}/report.md")


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices="genes names refs derep align preview tree root stats figdata report".split())
    ap.add_argument("rest", nargs="*")
    ap.add_argument("--work", default=W_DEFAULT)
    ap.add_argument("--sides", default=SIDES_DEFAULT)
    ap.add_argument("--release", default=RELEASE_DEFAULT)
    ap.add_argument("--threads", default="12")
    ap.add_argument("--refs-per-subfamily", type=int, default=30)
    a = ap.parse_args()
    if a.step == "root":
        step_root(a, *a.rest)
    elif a.step == "stats":
        step_stats(a, *a.rest)
    elif a.step == "figdata":
        step_figdata(a, *a.rest[:2])
    elif a.step == "report":
        step_report(a, *a.rest)
    else:
        globals()[f"step_{a.step}"](a)


if __name__ == "__main__":
    main()
