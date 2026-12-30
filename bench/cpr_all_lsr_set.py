#!/usr/bin/env python
"""The COMPLETE set of large serine recombinases (LSR) of the CPR genomes: every LSR gene annotated anywhere on the CPR
genomes of release 2026-11-16 plus the LSRs carried only by an InDel (an INS element is not in the reference genome),
dereplicated, aligned, with a preview tree and the inputs of the final IQ-TREE run (shuai 2026-11-16).

Steps (python bench/cpr_all_lsr_set.py <step> [<step> ...] [--work W] [--threads 12]; env finddel, `tree` midpoint root
calls Biopython of env sv_bench; `all` = trna genes merge derep align tree tips):
  trna    tRNAscan-SE -B of every genome (env bakta_env) into W/trna/<genome>.trna.out; outputs of the 2026-11-11 run
          (cpr_genome_tree/2026-11-11/trna) are copied, the missing genomes are run. The output file is removed before
          every run (tRNAscan-SE prompts forever and writes tens of GB of log when it exists).
  genes   the rule of bench/cpr_t4ss_lsr.py on all CPR genomes (input/cpr_genomes.tsv): pyrodigal meta genes
          (id = genome|index|begin-end|strand, 1-based closed, protein without the stop), hmmsearch --cut_ga of the
          Pfam 36 models Resolvase, Recombinase, Zn_ribbon_recom (hmmfetch of /shared/db/pfam/36/Pfam-A.hmm; the only
          models classify_protein reads for the serine recombinase class), pattern_common.classify_protein. class LSR
          = a tip; LSR_fragment and small_SR go to genome_sr_other.tsv (not in the tree).
  merge   the InDel LSRs (host_group CPR of release/fig3_lsr_tree_2026-11-16/lsr_events.tsv = the 348 LSR genes of
          lsr_rna_scar/2026-11-16/input/lsr_genes.tsv: protein sequence from fig3 tips.faa, coordinates / element /
          LOOT from the lsr_rna_scar tables) are matched to the genome genes. An LSR on the REMOVED side of a DEL / REP
          lies in the reference: it is the same gene as a genome gene when the genome LSR gene overlaps its genome
          interval (genome_start + ctx offset) and the proteins are identical (or >= 0.98 identity over the longer protein, or
          >= 0.95 over the shorter one: two gene calls of one locus may differ in the start site); it then carries in_indel=1 and the record ids, source=genome. An LSR of an
          INSERTED side is not in the reference: new entry, source=indel_only (it is never merged with a genome gene,
          even an identical paralog elsewhere in the genome). A removed-side LSR with no matching genome gene is also
          an indel_only entry (flagged unmatched_removed=1, reason in merge_unmatched.tsv).
          Writes genes.tsv (one row per gene, metadata see `genes_columns`), lsr_all.faa, genome_sr_other.tsv.
  derep   mmseqs easy-cluster 0.95 identity, coverage 0.8 of both (cov-mode 0; the Figure 3 rule) of lsr_all.faa:
          members.tsv (gene, cluster representative), reps.faa; reps_allvsall.m8 = mmseqs easy-search (-s 7.5, -e 1e-3)
          of all representatives and the reference proteins against each other (query target fident alnlen qcov
          tcov evalue bits).
  align   CPR representatives >= 350 aa + the reference tips (CLS_* classical LSRs, DUR_* the 70 tested LSRs of
          Durrant 2023, prefix kept; tree_refs.faa of curated_cpr/.../recombinase_tree/outgroup): mafft L-INS-i
          (--localpair --maxiterate 1000), trimAl -gt 0.5, sequences filling < 50 % of the kept columns dropped (listed
          in align_dropped.txt) and the alignment re-trimmed without them. Writes align.faa (input), align.raw.aln,
          align.trim.aln.
  tree    FastTreeMP -lg -gamma on align.trim.aln -> preview.nwk, preview.rooted.nwk (midpoint). The final tree is
          scripts/run_cpr_all_lsr_tree_slurm.sh (IQ-TREE 3).
  tips    tips.tsv: one row per representative with member counts and aggregated metadata.
Outputs in W (default /groups/banfield/projects/multienv/findel/cpr_all_lsr/2026-11-16). Prints the counts.
"""
import argparse
import collections
import csv
import difflib
import os
import shutil
import subprocess
import sys
from multiprocessing.pool import ThreadPool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + "/cpr_elements")
from pattern_common import classify_protein  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
ENVS = "/home/shuaiw/miniconda3/envs"
BAK = f"{ENVS}/bakta_env/bin"
MMSEQS = f"{ENVS}/eggnog/bin/mmseqs"
FASTTREE = f"{ENVS}/dgr/bin/FastTreeMP"
SVPY = f"{ENVS}/sv_bench/bin/python"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
SR_MODELS = ["Resolvase", "Recombinase", "Zn_ribbon_recom"]
INP = f"{F}/lsr_rna_scar/2026-11-16/input"
FIG3 = f"{F}/release/fig3_lsr_tree_2026-11-16"
REL = f"{F}/release/complete_indels_2026-11-16"
REFS = f"{F}/curated_cpr/summary/2026-11-06_50c1fe7/recombinase_tree/outgroup/tree_refs.faa"
OLD_TRNA = f"{F}/cpr_genome_tree/2026-11-11/trna"
OLD_LSR = f"{F}/cpr_t4ss_lsr/2026-11-11/lsr_genes.tsv"
LSR_TRNA = 300            # gene 3' end within this many bp of a tRNA 3' end (cpr_genome_tree_data.py)
MIN_AA = 350              # representatives in the tree
csv.field_size_limit(10 ** 9)


def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def write_tsv(p, rows, cols=None):
    cols = cols or list(rows[0])
    with open(p, "w", newline="") as o:
        w = csv.DictWriter(o, cols, delimiter="\t", extrasaction="ignore")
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
    with open(p, "w") as o:
        for k, v in d.items():
            o.write(f">{k}\n{v}\n")


def sh(cmd):
    print("run:", cmd, flush=True)
    subprocess.run(cmd, shell=True, check=True)


# ---------------------------------------------------------------------------------------------------- inputs
def genomes():
    g = tsv(f"{INP}/cpr_genomes.tsv")
    full = {r["genome_id"]: r for r in tsv(f"{REL}/genomes.tsv")}
    for r in g:
        f = full[r["genome_id"]]
        for k in ("tax_order", "tax_family", "tax_genus", "taxonomy"):
            r[k] = f[k]
    return g


def seq_of(fa):
    s = fasta(fa)
    assert len(s) == 1, f"{fa}: {len(s)} contigs (the rule expects one circular contig)"
    return next(iter(s.values()))


# ---------------------------------------------------------------------------------------------------- trna
def step_trna(W, T):
    """--genomes FILE (2026-11-24): a table with genome_id and genome_fasta (e.g. a release's genomes.tsv; rows with host_group other than
    CPR are skipped) replaces the CPR genome list of input/cpr_genomes.tsv; --old-trna DIR: outputs copied from there (default unchanged)."""
    os.makedirs(f"{W}/trna", exist_ok=True)
    todo = []
    rows = [r for r in tsv(GENOMES) if r.get("host_group", "CPR") == "CPR"] if GENOMES else genomes()
    for r in rows:
        out = f"{W}/trna/{r['genome_id']}.trna.out"
        if os.path.exists(out):
            continue
        old = f"{OLD_TRNA_DIR}/{r['genome_id']}.trna.out"
        if os.path.exists(old):
            shutil.copy(old, out)
        else:
            todo.append((r["genome_id"], r["genome_fasta"], out))

    def run(x):
        gid, fa, out = x
        tmp = f"{W}/trna/{gid}.tmp"
        if os.path.exists(tmp):
            os.remove(tmp)                       # tRNAscan-SE prompts when its output exists
        subprocess.run([f"{BAK}/tRNAscan-SE", "-B", "-q", "--thread", "2", "-o", tmp, fa], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        os.rename(tmp, out)
    with ThreadPool(max(1, T // 2)) as p:
        list(p.imap_unordered(run, todo))
    print(f"tRNAscan-SE: {len(todo)} genomes run, {len(os.listdir(W + '/trna'))} files in {W}/trna")


def read_trna(W, gid):
    """[(name, start, end, strand, 3' end)], 1-based closed (cpr_genome_tree_data.read_trna)."""
    out = []
    for line in open(f"{W}/trna/{gid}.trna.out"):
        p = [x.strip() for x in line.rstrip("\n").split("\t")]
        if len(p) < 9 or not p[1].isdigit():
            continue
        b, e = int(p[2]), int(p[3])
        out.append((f"tRNA-{p[4]}({p[5]})", min(b, e), max(b, e), "+" if b < e else "-", e))
    return out


# ---------------------------------------------------------------------------------------------------- genes
def step_genes(W, T):
    import pyrodigal
    os.makedirs(f"{W}/work", exist_ok=True)
    G = genomes()
    hmm = f"{W}/work/sr.hmm"
    if not os.path.exists(hmm):
        open(f"{W}/work/sr.names", "w").write("\n".join(SR_MODELS) + "\n")
        sh(f"{BAK}/hmmfetch -f {PFAM} {W}/work/sr.names > {hmm}.tmp && mv {hmm}.tmp {hmm}")
    gf = pyrodigal.GeneFinder(meta=True)

    def call(r):
        s = seq_of(r["genome_fasta"])
        return r["genome_id"], [(x.begin, x.end, "+" if x.strand == 1 else "-", x.translate().rstrip("*"))
                                for x in gf.find_genes(s.encode())]
    n_orf = 0
    names = {}
    with ThreadPool(T) as p, open(f"{W}/work/orfs.faa", "w") as o:
        for g, gl in p.imap(call, G):
            for i, (b, e, st, aa) in enumerate(gl, 1):
                n = f"{g}|{i}|{b}-{e}|{st}"
                o.write(f">{n}\n{aa}\n")
                names[n] = aa
                n_orf += 1
    sh(f"{BAK}/hmmsearch --cut_ga --cpu {T} --domtblout {W}/work/sr.domtbl -o /dev/null {hmm} {W}/work/orfs.faa")
    dom = collections.defaultdict(dict)
    for line in open(f"{W}/work/sr.domtbl"):
        if line[0] != "#":
            f = line.split()
            dom[f[0]][f[3]] = max(dom[f[0]].get(f[3], 0.0), float(f[7]))
    rows = []
    for n, aa in names.items():
        if n not in dom:
            continue
        g, i, co, st = n.rsplit("|", 3)
        b, e = map(int, co.split("-"))
        k = classify_protein(sorted(dom[n]), (e - b + 1) // 3 - 1)[0]
        if k:
            rows.append(dict(genome=g, gene=n, begin=b, end=e, strand=st, aa=len(aa), kind=k,
                             pfam=";".join(f"{d}({s:.0f})" for d, s in sorted(dom[n].items(), key=lambda x: -x[1])),
                             seq=aa))
    write_tsv(f"{W}/genome_sr_genes.tsv", rows)
    cnt = collections.Counter(r["kind"] for r in rows)
    print(f"{len(G)} genomes, {n_orf} ORFs; serine-recombinase-domain genes {dict(cnt)}")
    old = [r for r in tsv(OLD_LSR) if r["kind"] == "LSR"]
    have = {r["gene"] for r in rows if r["kind"] == "LSR"}
    print(f"2026-11-11 lsr_genes.tsv: {len(old)} LSR genes (95 genomes), same gene id called LSR now: "
          f"{sum(r['protein'] in have for r in old)}")


# ---------------------------------------------------------------------------------------------------- merge
def identity(a, b):
    """Global identity of two proteins by difflib (matching blocks / longer length); only used for near-identical pairs."""
    if a == b:
        return 1.0
    if min(len(a), len(b)) / max(len(a), len(b)) < 0.95:
        return 0.0
    m = difflib.SequenceMatcher(None, a, b, autojunk=False)
    return sum(x.size for x in m.get_matching_blocks()) / max(len(a), len(b))


def identity_short(a, b):
    """Matching residues / length of the SHORTER protein (two gene calls of one locus may differ in the start site)."""
    if a == b:
        return 1.0
    m = difflib.SequenceMatcher(None, a, b, autojunk=False)
    return sum(x.size for x in m.get_matching_blocks()) / min(len(a), len(b))


def tail(W, gid, strand, b, e, L):
    """(tRNA name, tRNA strand, distance, at_tRNA, convergent) of the nearest tRNA 3' end to a gene's 3' end."""
    stop = e if strand == "+" else b
    best = None
    for t in read_trna(W, gid):
        d = abs(stop - t[4])
        d = min(d, L - d)
        if best is None or d < best[0]:
            best = (d, t)
    if best is None:
        return "", "", "", 0, ""
    d, t = best
    return t[0], t[3], d, int(d <= LSR_TRNA), int(t[3] != strand)


def step_merge(W, T):
    G = {r["genome_id"]: r for r in genomes()}
    sr = tsv(f"{W}/genome_sr_genes.tsv")
    lsr = [r for r in sr if r["kind"] == "LSR"]
    write_tsv(f"{W}/genome_sr_other.tsv", [r for r in sr if r["kind"] != "LSR"],
              ["genome", "gene", "begin", "end", "strand", "aa", "kind", "pfam", "seq"])
    by_g = collections.defaultdict(list)
    for r in lsr:
        by_g[r["genome"]].append(r)
    # InDel side
    ev = {r["protein"]: r for r in tsv(f"{FIG3}/lsr_events.tsv") if r["host_group"] == "CPR"}
    prot = fasta(f"{FIG3}/tips.faa")
    el = {r["rec"]: r for r in tsv(f"{INP}/elements.tsv")}
    lg = {r["protein"]: r for r in tsv(f"{INP}/lsr_genes.tsv")}
    loot = collections.defaultdict(list)
    for r in tsv(f"{INP}/loot_ga.tsv"):
        if r["where"] == "element":
            loot[r["rec"]].append(r)
    assert set(ev) == set(lg), "fig3 events and lsr_rna_scar lsr_genes cover different proteins"
    for p, r in ev.items():
        assert len(prot[p]) == int(r["lsr_aa"]) == int(lg[p]["aa_len"]), p
    gene_of_indel, unmatched = {}, []
    for p, e in sorted(ev.items()):
        g, x, E = lg[p], el[lg[p]["rec"]], None
        gid = e["genome_id"]
        match, why = None, ""
        if e["side"] == "removed":
            off = int(x["genome_start"]) - int(x["el_ctx_start"])
            gb, ge = off + int(g["ctx_start"]), off + int(g["ctx_end"])
            cand = [c for c in by_g[gid] if int(c["begin"]) <= ge and int(c["end"]) >= gb]
            same = [c for c in cand if identity(c["seq"], prot[p]) >= 0.98 or identity_short(c["seq"], prot[p]) >= 0.95]
            if same:
                match = max(same, key=lambda c: min(int(c["end"]), ge) - max(int(c["begin"]), gb))
            else:
                anyid = [c for c in by_g[gid] if identity(c["seq"], prot[p]) >= 0.98]
                why = (f"no genome LSR gene overlaps {gb}-{ge}" + (f" with the same protein; an identical-protein LSR "
                       f"gene exists elsewhere at {anyid[0]['begin']}-{anyid[0]['end']}" if anyid else
                       " ; no genome LSR gene with this protein (gene call differs or not called LSR)"))
                if cand:
                    why = f"overlapping genome LSR gene(s) differ in protein ({len(cand)})"
                unmatched.append(dict(protein=p, record_uid=e["record_uid"], genome=gid, side=e["side"],
                                      genome_interval=f"{gb}-{ge}", reason=why))
        gene_of_indel[p] = match
    # genes table
    rows, by_gene = [], {}
    meta = {"genome": 0}
    for r in lsr:
        row = dict(gene=r["gene"], source="genome", genome=r["genome"], begin=r["begin"], end=r["end"], strand=r["strand"],
                   aa=r["aa"], pfam=r["pfam"], in_indel=0, n_records=0, records="", proteins="", indel_types="",
                   element_len="", element_class="", unmatched_removed=0, tRNA="", tRNA_strand="", tRNA_distance="",
                   at_tRNA=0, convergent_with_tRNA="", site_type="", loot_n="", loot_bits="", seq=r["seq"])
        rows.append(row)
        by_gene[r["gene"]] = row
    n_indel_only = 0
    for p, e in sorted(ev.items()):
        g, x = lg[p], el[lg[p]["rec"]]
        m = gene_of_indel[p]
        if m is not None:
            row = by_gene[m["gene"]]
        else:
            gid = e["genome_id"]
            row = dict(gene=f"{gid}|{p}|indel_only", source="indel_only", genome=gid, begin="", end="", strand=g["strand"],
                       aa=len(prot[p]), pfam="", in_indel=1, n_records=0, records="", proteins="", indel_types="",
                       element_len="", element_class="", unmatched_removed=int(e["side"] == "removed"), tRNA=e["tRNA"],
                       tRNA_strand="", tRNA_distance="", at_tRNA=int(e["site_type"] == "tRNA 3' end"),
                       convergent_with_tRNA="", site_type=e["site_type"], loot_n="", loot_bits="", seq=prot[p])
            rows.append(row)
            n_indel_only += 1
        row["in_indel"] = 1
        row["n_records"] += 1
        row["records"] += (";" if row["records"] else "") + f"{e['record_uid']}:{e['side']}"
        row["proteins"] += (";" if row["proteins"] else "") + p
        row["indel_types"] += (";" if row["indel_types"] else "") + f"{x['type']}/{e['side']}"
        row["element_len"] += (";" if row["element_len"] else "") + x["element_len"]
        row["element_class"] += (";" if row["element_class"] else "") + f"{x['type']}:{x['filter']}"
        lo = loot.get(g["rec"], [])
        if lo:
            row["loot_n"] = (int(row["loot_n"] or 0)) + len(lo)
            row["loot_bits"] = max(float(row["loot_bits"] or 0), max(float(h["bits"]) for h in lo))
        if row["source"] == "genome" and not row["site_type"]:
            row["site_type"] = e["site_type"]
    # tRNA, taxonomy
    for row in rows:
        G_ = G[row["genome"]]
        row["habitat"], row["tax_class"] = G_["habitat"], G_["tax_class"]
        row["tax_order"], row["tax_family"], row["tax_genus"] = G_["tax_order"], G_["tax_family"], G_["tax_genus"]
        if row["source"] == "genome":
            t, ts, d, at, conv = tail(W, row["genome"], row["strand"], int(row["begin"]), int(row["end"]),
                                      int(G_["genome_length"]))
            row.update(tRNA=t, tRNA_strand=ts, tRNA_distance=d, at_tRNA=at, convergent_with_tRNA=conv)
    for row in rows:
        row["loot_n"] = row["loot_n"] if row["loot_n"] != "" else ""
    cols = ["gene", "source", "genome", "habitat", "tax_class", "tax_order", "tax_family", "tax_genus", "begin", "end",
            "strand", "aa", "pfam", "in_indel", "n_records", "records", "proteins", "indel_types", "element_len",
            "element_class", "unmatched_removed", "at_tRNA", "tRNA", "tRNA_strand", "tRNA_distance",
            "convergent_with_tRNA", "site_type", "loot_n", "loot_bits"]
    write_tsv(f"{W}/genes.tsv", rows, cols)
    write_fa(f"{W}/lsr_all.faa", {r["gene"]: r["seq"] for r in rows})
    write_tsv(f"{W}/merge_unmatched.tsv", unmatched or [dict(protein="", record_uid="", genome="", side="",
                                                              genome_interval="", reason="")])
    ng = sum(r["source"] == "genome" for r in rows)
    ni = sum(r["source"] == "genome" and r["in_indel"] for r in rows)
    print(f"genome LSR genes {ng}, of which in an InDel {ni}; indel-only genes {n_indel_only} "
          f"(of these removed-side without a genome match {len(unmatched)}); total {len(rows)}; "
          f"InDel LSR genes {len(ev)} -> merged into genome genes {len(ev) - n_indel_only}")
    nsid = collections.Counter(e["side"] for p, e in ev.items() if gene_of_indel[p] is not None)
    print("InDel genes matched to a genome gene by side:", dict(nsid))
    old = [r for r in tsv(OLD_LSR) if r["kind"] == "LSR"]
    have = {r["gene"] for r in rows if r["source"] == "genome"}
    print(f"2026-11-11 LSR genes recovered in genes.tsv: {sum(r['protein'] in have for r in old)} / {len(old)}")
    c = collections.Counter(r["genome"] for r in rows if r["source"] == "genome")
    n0 = len(G) - len(c)
    v = sorted(c.values())
    print(f"genome genes per genome (genomes with >= 1: {len(c)}, with 0: {n0}): min {v[0] if n0 == 0 else 0} "
          f"median {sorted(list(v) + [0] * n0)[len(G) // 2]} max {v[-1]}; top5 {c.most_common(5)}")


# ---------------------------------------------------------------------------------------------------- derep
def step_derep(W, T):
    refs = {k: v for k, v in fasta(REFS).items() if k.startswith(("CLS_", "DUR_"))}
    write_fa(f"{W}/refs.faa", refs)
    sh(f"{MMSEQS} easy-cluster {W}/lsr_all.faa {W}/derep {W}/tmp_mmseqs --min-seq-id 0.95 -c 0.8 --cov-mode 0 "
       f"--threads {T} -v 1 > {W}/mmseqs_derep.log 2>&1 && rm -rf {W}/tmp_mmseqs")
    allp = fasta(f"{W}/lsr_all.faa")
    rep_of = {}
    for line in open(f"{W}/derep_cluster.tsv"):
        r, m = line.rstrip("\n").split("\t")
        rep_of[m] = r
    assert set(rep_of) == set(allp)
    write_tsv(f"{W}/members.tsv", [dict(gene=g, rep=rep_of[g]) for g in allp])
    reps = sorted(set(rep_of.values()))
    write_fa(f"{W}/reps.faa", {r: allp[r] for r in reps})
    write_fa(f"{W}/reps_refs.faa", {**{r: allp[r] for r in reps}, **refs})
    sh(f"{MMSEQS} easy-search {W}/reps_refs.faa {W}/reps_refs.faa {W}/reps_allvsall.m8 {W}/tmp_mmseqs -s 7.5 -e 1e-3 "
       f"--max-seqs 5000 --threads {T} -v 1 --format-output query,target,fident,alnlen,qcov,tcov,evalue,bits "
       f"> {W}/mmseqs_allvsall.log 2>&1 && rm -rf {W}/tmp_mmseqs")
    print(f"{len(allp)} genes -> {len(reps)} representatives at 95 % identity / 0.8 coverage; "
          f"{len(refs)} reference proteins; all-vs-all rows {sum(1 for _ in open(W + '/reps_allvsall.m8'))}")


# ---------------------------------------------------------------------------------------------------- align
def trim(aln, out, drop=()):
    sh(f"trimal -in {aln} -out {out} -gt 0.5")


def step_align(W, T):
    reps = fasta(f"{W}/reps.faa")
    refs = fasta(f"{W}/refs.faa")
    keep = {k: v for k, v in reps.items() if len(v) >= MIN_AA}
    write_fa(f"{W}/align.faa", {**keep, **refs})
    print(f"alignment input: {len(keep)} CPR representatives >= {MIN_AA} aa (of {len(reps)}) + {len(refs)} references")
    sh(f"mafft --localpair --maxiterate 1000 --thread {T} --reorder --quiet {W}/align.faa > {W}/align.raw.aln 2> {W}/mafft.log")
    trim(f"{W}/align.raw.aln", f"{W}/align.trim0.aln")
    a = fasta(f"{W}/align.trim0.aln")
    ncol = len(next(iter(a.values())))
    drop = [k for k, s in a.items() if sum(c != "-" for c in s) < 0.5 * ncol]
    open(f"{W}/align_dropped.txt", "w").write("".join(f"{k}\n" for k in drop))
    raw = fasta(f"{W}/align.raw.aln")
    write_fa(f"{W}/align.raw2.aln", {k: v for k, v in raw.items() if k not in drop})
    trim(f"{W}/align.raw2.aln", f"{W}/align.trim.aln")
    b = fasta(f"{W}/align.trim.aln")
    nc = len(next(iter(b.values())))
    low = [k for k, s in b.items() if sum(c != "-" for c in s) < 0.5 * nc]
    print(f"trimAl -gt 0.5: {len(a)} sequences x {ncol} columns; dropped {len(drop)} (< 50 % of columns): "
          f"{drop[:10]}{'...' if len(drop) > 10 else ''}; re-trimmed without them: {len(b)} sequences x {nc} columns; "
          f"{len(low)} of them still < 50 % ({low[:5]})")


# ---------------------------------------------------------------------------------------------------- tree
def step_tree(W, T):
    sh(f"OMP_NUM_THREADS={T} {FASTTREE} -lg -gamma {W}/align.trim.aln > {W}/preview.nwk 2> {W}/preview.fasttree.log")
    code = ("import sys\nfrom Bio import Phylo\nt = Phylo.read(sys.argv[1], 'newick')\nt.root_at_midpoint()\n"
            "Phylo.write(t, sys.argv[2], 'newick')\n")
    subprocess.run([SVPY, "-c", code, f"{W}/preview.nwk", f"{W}/preview.rooted.nwk"], check=True)
    print("preview tree:", f"{W}/preview.rooted.nwk", "tips", sum(1 for c in open(f"{W}/preview.nwk").read() if c == ","), "+ 1")


# ---------------------------------------------------------------------------------------------------- tips
def agg(c, n=None):
    return "; ".join(f"{k} {v}" for k, v in c.most_common(n))


def step_tips(W, T):
    genes = {r["gene"]: r for r in tsv(f"{W}/genes.tsv")}
    mem = collections.defaultdict(list)
    for r in tsv(f"{W}/members.tsv"):
        mem[r["rep"]].append(genes[r["gene"]])
    tree_tips = set(fasta(f"{W}/align.trim.aln"))
    refs = fasta(f"{W}/refs.faa")
    rows = []
    for rep, m in sorted(mem.items()):
        tr = collections.Counter(x["tRNA"] for x in m if x["at_tRNA"] == "1" and x["tRNA"])
        rows.append(dict(tip=rep, reference=0, in_tree=int(rep in tree_tips), aa=genes[rep]["aa"], n_genes=len(m),
                         n_genomes=len({x["genome"] for x in m}), n_in_indel=sum(x["in_indel"] == "1" for x in m),
                         n_indel_only=sum(x["source"] == "indel_only" for x in m),
                         n_at_tRNA=sum(x["at_tRNA"] == "1" for x in m),
                         tRNA_majority=tr.most_common(1)[0][0] if tr else "", tRNA_counts=agg(tr),
                         n_loot=sum(1 for x in m if x["loot_n"] not in ("", "0")),
                         habitats=agg(collections.Counter(x["habitat"] for x in m)),
                         classes=agg(collections.Counter(x["tax_class"] for x in m)),
                         orders=agg(collections.Counter(x["tax_order"] for x in m)),
                         site_types=agg(collections.Counter(x["site_type"] for x in m if x["site_type"])),
                         rep_genome=genes[rep]["genome"], members=";".join(x["gene"] for x in m)))
    for k, v in refs.items():
        rows.append(dict(tip=k, reference=1, in_tree=int(k in tree_tips), aa=len(v), n_genes=0, n_genomes=0))
    write_tsv(f"{W}/tips.tsv", rows, list(rows[0]) + [])
    print(f"tips.tsv: {len(rows)} rows ({sum(r['in_tree'] for r in rows)} in the alignment / tree)")


GENOMES, OLD_TRNA_DIR = "", OLD_TRNA
STEPS = dict(trna=step_trna, genes=step_genes, merge=step_merge, derep=step_derep, align=step_align, tree=step_tree,
             tips=step_tips)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("steps", nargs="+")
    ap.add_argument("--work", default=f"{F}/cpr_all_lsr/2026-11-16")
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--genomes", default="", help="trna step: genome table (genome_id, genome_fasta[, host_group]) instead of input/cpr_genomes.tsv")
    ap.add_argument("--old-trna", default=OLD_TRNA, help="trna step: folder whose <genome_id>.trna.out files are copied instead of rerun")
    a = ap.parse_args()
    GENOMES, OLD_TRNA_DIR = a.genomes, a.old_trna
    os.makedirs(a.work, exist_ok=True)
    for s in (list(STEPS) if a.steps == ["all"] else a.steps):
        print(f"== {s}", flush=True)
        STEPS[s](a.work, a.threads)
