#!/usr/bin/env python
"""Which CPR large-serine-recombinase (LSR) integrative elements also occur in a NON-CPR genome (release 2026-11-24)?

Assembly-level screen (no read verification: a block shows the sequence is present in the partner's ASSEMBLY, it does
not show that the partner assembly is free of a chimeric join; see the `flanks_shared` test).

Usage (env sv_bench; login node, <= 6 threads, resumable: a step whose output exists is skipped, --force redoes it)
    python bench/cpr_lsr_element_partners.py all  [--out OUT] [--threads 6] [--force]
    python bench/cpr_lsr_element_partners.py queries | targets | map | blocks | flanks | protein | controls | pairs
OUT defaults to /groups/banfield/projects/multienv/findel/cpr_host_screen/2026-11-24_lsr_elements.

Steps and method
  queries  The query set = rows of bench/figures/fig3_cpr_indels_2026-11-24/fig3_elements.csv with host_group == CPR and
           class_in_element == LSR (non-redundant elements with a mobility gene). The element sequence is cut from
           context.fna of the sides folder (left_flank .. left_flank + element_len) and checked against the release fna
           (`<record_uid>`, REP: `<record_uid>|removed` / `|inserted`). LSR genes: a protein is an LSR when its Pfam hits in
           mob.domtbl (GA cut-off) satisfy pattern_common.classify_protein (Recombinase, or Resolvase + Zn_ribbon_recom, or
           Resolvase with >= 350 aa; LSR_fragment, e.g. Recombinase alone on a short protein, is kept because the sides
           folder's class_in_element counts it as LSR; lsr_genes.tsv has the lsr_kind). Gene coordinates of context_genes.tsv are 1-based, counted
           from the first base of the element (`start` = 1 is the element's first base; negative / 0 = left flank; > element_len
           = right flank); `part` is `cross_left` / `cross_right` for a gene that runs over an element end, `class` is
           `in_element`, `flank_edge` (flank gene next to the element) or `flank`. A new element = its representative
           record's genome_id is not in release 2026-11-20 genomes.tsv. is_new is written to queries.tsv.
  targets  T1ins / T3ins = the INSERTED alleles (INS, REP inserted side) of the release records of non-CPR / CPR genomes (an
           inserted allele is not in the genome FASTA; coordinates of a block there are allele coordinates).
           T1 = every non-CPR genome of the release (genome_fasta), T2 = linear contigs of the manifests batch/linear*,
           phylum not Patescibacteria(ota), cut with samtools faidx (indexes kept under OUT/idx, source folders untouched),
           T3 = the CPR genomes of the release (context: does the element also occur in another CPR family). Excluded
           samples (asthma_*, pozobravo_1*, RES_22_07_11_W2_D1_B_MG_PACBIO) and category chicken_gut are never read.
           targets.tsv lists every usable target, targets_unusable.tsv every dropped manifest row and why.
  map      minimap2 -cx asm20 --secondary=yes -N 50 -p 0.1 (the default -p 0.8 hides sibling chains), target contigs as QUERIES
           against an index of the element sequences (PAF per group in OUT/paf). asm20 loses homologs below ~80-85 %.
  blocks   alignments >= 500 columns, merged per (element, target contig, strand) when < 2 kb apart on BOTH sequences (greedy
           over target position); identity = sum(matches) / sum(alignment columns); kept: element extent >= 1 kb and identity
           >= 0.85. Per block: element coverage (union of aligned element intervals / element length), lsr_gene_cov
           (aligned fraction of the element's LSR gene bases), reaches_both_ends (within 200 bp), target coordinates (1-based
           closed; PAF starts are 0-based and get +1 once), target taxonomy / habitat / same sample, overlap with Finddel
           records of the target genome (complete_indels_ge500bp.tsv start / end; DEL and REP use the interval, an INS only
           counts as `ins_site_in_block`), `target_record_lsr` (an overlapping record whose class_in_element is LSR), IS-like
           flag (no LSR in the block and (block < 3 kb or transposase-domain genes fill >= 50 % of it)) and `noncoding`
           (genes cover < 20 % of the block element extent). tRNAscan-SE -B on +-300 bp of both ends of each best copy with
           element coverage >= 0.5: a tRNA 3' end within 30 bp of the copy end = integrated at that tRNA.
  flanks   for the best block of each (element, partner) with element coverage >= 0.5: 10 kb of target sequence outside each
           end of the copy (extended by the element part the copy lacks, so the window starts where the element end would
           be; oriented as the element) are aligned (minimap2 -cx asm20) to 10 kb of the CPR genome on each side of the
           element site (genome interval from complete_indels_ge500bp.tsv). Either side with >= 1 kb aligned at >= 85 % =
           `flanks_shared` (a mislabelled CPR-like contig or chimeric join, not a second organism). GC of copy / flanks.
  protein  mmseqs easy-search -s 7.5 of the LSR proteins of the CPR query elements against the LSR proteins of all non-CPR
           records of the release (class_in_element == LSR); best hit per element, all pairs >= 80 % id and >= 70 % coverage
           of both.
  controls CPR-side blocks of families F1 / F2 / F4 of the 2026-11-16 screen mapped to T1 (positive controls; F1 is fixed in
           its CPR genomes, so it is not an InDel record and cannot be in the element table).
  pairs    one row per (element, partner genome) from the nucleotide blocks of T1 / T2 plus protein-only pairs.
           Grade A: LSR gene in block, identity >= 95 %, element coverage >= 0.8, partner a release _C genome (T1), flanks not
           shared. B: exactly one of these five missing (`missing` says which). C: the rest, and every IS-like / noncoding block
           (an IS only is not an integrative-element sharing) and protein-only pairs. `known` = the pair appears in
           ladder/reports/cpr_host_by_shared_element_evidence_2026-11-21.md (pair table) or
           cpr_cross_phylum_shared_blocks_2026-11-16.tsv (full genome ids; in the md table also the short `<n>_C` ids of both
           genomes in one row). same_sample and `partner_copy_is_record` are extra columns, not grade conditions.
Outputs in OUT: queries.tsv, queries.fa, lsr_genes.tsv, targets.tsv, targets_unusable.tsv, paf/*.paf, blocks.tsv,
pairs.tsv, protein_best_hits.tsv, protein_pairs_ge80.tsv, elements_summary.tsv, flank_tests.tsv, trna_windows.tsv.
All coordinates 1-based closed.
"""
import argparse
import collections
import csv
import hashlib
import os
import re
import subprocess
import sys

import pandas as pd
import pysam

F = "/groups/banfield/projects/multienv/findel"
REL = f"{F}/release/complete_indels_2026-11-24"
REL_OLD = f"{F}/release/complete_indels_2026-11-20"
SIDES = f"{F}/release/indel_mobility_gene_2026-11-24_sides"
ELEMENTS = f"{F}/bench/figures/fig3_cpr_indels_2026-11-24/fig3_elements.csv"
MANIFESTS = [f"{F}/batch/linear/manifest.tsv", f"{F}/batch/linear_other/manifest.tsv",
             f"{F}/batch/linear_other_rice/manifest.tsv"]
REP1 = "/home/shuaiw/Finddel/ladder/reports/cpr_host_by_shared_element_evidence_2026-11-21.md"
REP2 = "/home/shuaiw/Finddel/ladder/reports/cpr_cross_phylum_shared_blocks_2026-11-16.tsv"
ENV = "/home/shuaiw/miniconda3/envs"
MINIMAP2 = f"{ENV}/finddel/bin/minimap2"
SAMTOOLS = f"{ENV}/finddel/bin/samtools"
MMSEQS = "/shared/software/bin/mmseqs"
TRNASCAN = f"{ENV}/bakta_env/bin/tRNAscan-SE"
OUT_DEFAULT = f"{F}/cpr_host_screen/2026-11-24_lsr_elements"
EXCLUDED = ("asthma_", "pozobravo_1", "RES_22_07_11_W2_D1_B_MG_PACBIO")
CPR_PHYLA = {"Patescibacteria", "Patescibacteriota"}
TNP_RE = re.compile(r"DDE|^rve|Tnp|Transposase|IstB|DUF772|IS110|HTH_Tnp")
csv.field_size_limit(10 ** 9)


def excluded(*names):
    return any(str(n).startswith(EXCLUDED) for n in names)


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def need(path, force):
    """True when the step has to run."""
    return force or not os.path.exists(path)


def rc(s):
    return s.translate(str.maketrans("ACGTacgtN", "TGCAtgcaN"))[::-1]


def gc(s):
    s = s.upper()
    n = sum(s.count(b) for b in "ACGT")
    return round((s.count("G") + s.count("C")) / n, 4) if n else float("nan")


class Fa:
    """pysam FastaFile cache; .fai kept under OUT/idx so source folders are never written."""
    def __init__(self, out):
        self.dir = f"{out}/idx"
        os.makedirs(self.dir, exist_ok=True)
        self.h = {}

    def index(self, path):
        fai = f"{self.dir}/{hashlib.md5(path.encode()).hexdigest()}.fai"
        if not os.path.exists(fai):
            subprocess.run([SAMTOOLS, "faidx", "--fai-idx", fai, path], check=True)
        return fai

    def open(self, path):
        if path not in self.h:
            self.h[path] = pysam.FastaFile(path, filepath_index=self.index(path))
        return self.h[path]

    def fetch(self, path, contig, s, e):
        """1-based closed, clipped to the contig; returns (seq, s, e) after clipping."""
        f = self.open(path)
        L = f.get_reference_length(contig)
        s, e = max(1, s), min(L, e)
        if e < s:
            return "", s, e
        return f.fetch(contig, s - 1, e), s, e


def sh(cmd, **kw):
    log("RUN", cmd if isinstance(cmd, str) else " ".join(cmd))
    return subprocess.run(cmd, check=True, stdin=subprocess.DEVNULL, **kw)


# ----------------------------------------------------------------------------------------------------------------
# shared tables
def read_tsv(path, **kw):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, quoting=csv.QUOTE_NONE, **kw)


def genomes_table():
    g = read_tsv(f"{REL}/genomes.tsv")
    g = g[~g["sample"].map(excluded) & ~g["genome_id"].map(excluded)]
    g = g[(g["dataset"] != "chicken_gut") & ~g["habitat"].str.contains("chicken_gut")]
    return g.reset_index(drop=True)


def classify_lsr(pf, aa):
    """pattern_common.classify_protein, serine-recombinase part: 'LSR', 'LSR_fragment' or '' (class_in_element of the sides
    folder counts both LSR and LSR_fragment as LSR)."""
    s = set(pf)
    if (s & {"Recombinase"}) or ("Zn_ribbon_recom" in s and "Resolvase" in s) or ("Resolvase" in s and aa >= 350):
        return "LSR" if (("Recombinase" in s and "Resolvase" in s) or aa >= 350) else "LSR_fragment"
    if "Zn_ribbon_recom" in s:
        return "LSR_fragment"
    return ""


def load_genes():
    g = read_tsv(f"{SIDES}/context_genes.tsv")
    for c in ("start", "end", "aa_len"):
        g[c] = g[c].astype(int)
    dom = collections.defaultdict(set)
    with open(f"{SIDES}/mob.domtbl") as fh:
        for ln in fh:
            if ln[0] == "#":
                continue
            t = ln.split()
            dom[t[0]].add(t[3])
    g["pfam"] = g["protein"].map(lambda p: ";".join(sorted(dom.get(p, ()))))
    g["lsr_kind"] = [classify_lsr(dom.get(p, ()), a) for p, a in zip(g["protein"], g["aa_len"])]
    g["is_lsr"] = g["lsr_kind"] != ""
    return g


# ----------------------------------------------------------------------------------------------------------------
def step_queries(out, force):
    q_tsv, lsr_tsv = f"{out}/queries.tsv", f"{out}/lsr_genes.tsv"
    if not (need(q_tsv, force) or need(lsr_tsv, force) or need(f"{out}/queries.fa", force)):
        return
    fa = Fa(out)
    el = pd.read_csv(ELEMENTS, dtype=str, keep_default_na=False)
    el = el[(el.host_group == "CPR") & (el.class_in_element == "LSR") & ~el["sample"].map(excluded)]
    log("query rows", len(el))
    rec = read_tsv(f"{SIDES}/records.tsv")
    meta = read_tsv(f"{SIDES}/context_meta.tsv").set_index("rec")
    key = {(r.record_uid, r.side): r for r in rec.itertuples()}
    gen = genomes_table().set_index("genome_id")
    old = set(read_tsv(f"{REL_OLD}/genomes.tsv")["genome_id"])
    genes = load_genes()
    lsr = genes[genes.is_lsr & genes.part.isin(["", "cross_left", "cross_right"]) & (genes["class"] == "in_element")].copy()
    ctx = f"{SIDES}/context.fna"
    relfna = f"{REL}/complete_indels_ge500bp.fna"
    rows, seqs, bad = [], [], 0
    lsr_by_rec = {k: v for k, v in lsr.groupby("rec")}
    for r in el.itertuples():
        rr = key[(r.record_uid, r.side)]
        meta_r = meta.loc[rr.rec]
        lf, elen = int(meta_r.left_flank), int(meta_r.element_len)
        seq = fa.fetch(ctx, rr.rec, lf + 1, lf + elen)[0]
        hdr = r.record_uid if r.record_type != "REP" else f"{r.record_uid}|{r.side}"
        ref = fa.open(relfna).fetch(hdr)
        if ref.upper() != seq.upper():
            bad += 1
            log("WARNING element sequence differs between context.fna and release fna:", hdr)
            seq = ref
        eid = r.element
        if eid != rr.rec:
            log("note: element id", eid, "differs from rec", rr.rec)
        gg = genes_in(lsr_by_rec.get(rr.rec), elen)
        gr = gen.loc[r.genome_id]
        rows.append(dict(element=eid, rec=rr.rec, record_uid=r.record_uid, side=r.side, record_type=r.record_type,
                         genome_id=r.genome_id, sample=r.sample, habitat=r.habitat, tax_phylum=gr.tax_phylum,
                         tax_class=gr.tax_class, tax_family=gr.tax_family, tax_genus=gr.tax_genus,
                         element_len=elen, tRNA=r.tRNA, tRNA_junction_class=r.tRNA_junction_class,
                         is_new=int(r.genome_id not in old), n_lsr_genes=len(gg),
                         lsr_genes=";".join(f"{a}-{b}({s})" for a, b, s, _ in gg), event_bp=r.event_bp))
        seqs.append((eid, seq))
    pd.DataFrame(rows).to_csv(q_tsv, sep="\t", index=False)
    with open(f"{out}/queries.fa", "w") as fh:
        for n, s in seqs:
            fh.write(f">{n}\n{s}\n")
    # all LSR genes of all records (CPR and non-CPR), used by the protein step and the block step
    keep = lsr[["rec", "protein", "start", "end", "strand", "aa_len", "pfam", "lsr_kind"]]
    keep.to_csv(lsr_tsv, sep="\t", index=False)
    log(f"queries {len(rows)} (new {sum(r['is_new'] for r in rows)}), context/release sequence mismatches {bad}")


def genes_in(df, elen):
    """LSR genes of one record clipped to the element: [(start, end, strand, aa_len)]."""
    if df is None:
        return []
    return [(max(1, r.start), min(elen, r.end), r.strand, r.aa_len) for r in df.itertuples()]


# ----------------------------------------------------------------------------------------------------------------
def step_targets(out, force):
    tpath = f"{out}/targets.tsv"
    if not need(tpath, force):
        return
    fa = Fa(out)
    gen = genomes_table()
    rows, bad = [], []
    for r in gen.itertuples():
        cls = "T3" if r.host_group == "CPR" else "T1"
        typ = "_C" if r.genome_id.endswith("_C") else ("_L" if r.genome_id.endswith("_L") else "other")
        if not os.path.exists(r.genome_fasta):
            bad.append((cls, r.genome_id, "genome_fasta missing"))
            continue
        rows.append(dict(tclass=cls, genome_id=r.genome_id, sample=r.sample, habitat=r.habitat, fasta=r.genome_fasta,
                         contig=r.contig, length=r.genome_length, host_group=r.host_group, tax_phylum=r.tax_phylum,
                         tax_class=r.tax_class, tax_family=r.tax_family, tax_genus=r.tax_genus, type=typ))
    hab = {r["sample"]: r["habitat"] for r in rows}
    for m in MANIFESTS:
        mf = read_tsv(m)
        for r in mf.itertuples():
            if excluded(r.sample, r.genome_id, r.contig):
                bad.append(("T2", r.genome_id, "excluded sample"))
                continue
            ph = r.phylum.replace("p__", "")
            if ph in CPR_PHYLA:
                bad.append(("T2", r.genome_id, "CPR phylum"))
                continue
            if not os.path.exists(r.ref_fa):
                bad.append(("T2", r.genome_id, "ref_fa missing"))
                continue
            try:
                f = fa.open(r.ref_fa)
            except Exception as e:  # noqa
                bad.append(("T2", r.genome_id, f"ref_fa unreadable: {e}"))
                continue
            if r.contig not in f.references:
                bad.append(("T2", r.genome_id, "contig not in ref_fa"))
                continue
            tax = dict(x.split("__", 1) for x in r.classification.split(";") if "__" in x)
            rows.append(dict(tclass="T2", genome_id=r.genome_id, sample=r.sample, habitat=hab.get(r.sample, "NA"),
                             fasta=r.ref_fa, contig=r.contig, length=r.length, host_group="linear_" + r.category,
                             tax_phylum=ph, tax_class=tax.get("c", ""), tax_family=tax.get("f", ""),
                             tax_genus=tax.get("g", ""), type="_L"))
    # Inserted alleles of Finddel records (INS, REP inserted side) are NOT in the reference FASTA of their genome: an element
    # that is polymorphic in a partner is only visible through them (found as the mechanism behind LSR protein hits at 94 %
    # to wwtp_slu1_9_C without any nucleotide block). They are extra targets T1ins (non-CPR) / T3ins (CPR genomes).
    relfna = f"{REL}/complete_indels_ge500bp.fna"
    gmeta = {r["genome_id"]: r for r in rows if r["tclass"] in ("T1", "T3")}
    rtype = read_tsv(f"{REL}/complete_indels_ge500bp.tsv", usecols=["record_uid", "type"]).set_index("record_uid")["type"]
    f_rel = fa.open(relfna)
    n_ins = collections.Counter()
    fhs = {c: open(f"{out}/{c}.fa", "w") for c in ("T1ins", "T3ins")}
    for name in f_rel.references:
        uid = name[:-len("|inserted")] if name.endswith("|inserted") else name
        if not (name.endswith("|inserted") or rtype.get(uid) == "INS"):
            continue
        gid, rest = name.split("|", 1)
        if gid not in gmeta:
            continue
        cls = gmeta[gid]["tclass"] + "ins"
        sq = f_rel.fetch(name)
        fhs[cls].write(f">{gid}|{rest}\n{sq}\n")
        n_ins[cls] += 1
        m = dict(gmeta[gid])
        m.update(tclass=cls, fasta=f"{out}/{cls}.fa", contig=rest, length=len(sq))
        rows.append(m)
    for fh in fhs.values():
        fh.close()
    log("inserted alleles", dict(n_ins))
    df = pd.DataFrame(rows)
    df.insert(0, "tname", df.genome_id + "|" + df.contig)
    df.to_csv(tpath, sep="\t", index=False)
    pd.DataFrame(bad, columns=["tclass", "genome_id", "reason"]).to_csv(f"{out}/targets_unusable.tsv", sep="\t", index=False)
    log("targets", df.tclass.value_counts().to_dict(), "unusable", collections.Counter(b[2] for b in bad))


# ----------------------------------------------------------------------------------------------------------------
def fasta_stream(df, fa, out_fh):
    """Write the targets of df to out_fh as FASTA with header genome_id|contig (T1 / T3: whole file; T2: cut contigs)."""
    for fasta, grp in df.groupby("fasta", sort=False):
        if grp.tclass.iloc[0].endswith("ins"):
            with open(fasta) as fh:  # headers already genome_id|record
                for ln in fh:
                    out_fh.write(ln)
        elif grp.tclass.iloc[0] == "T2":
            names = dict(zip(grp.contig, grp.genome_id))
            ctgs = list(names)
            fai = fa.index(fasta)
            for i in range(0, len(ctgs), 100):
                p = subprocess.run([SAMTOOLS, "faidx", "--fai-idx", fai, fasta] + ctgs[i:i + 100],
                                   capture_output=True, text=True, check=True)
                for ln in p.stdout.splitlines(True):
                    if ln[0] == ">":
                        c = ln[1:].split()[0]
                        ln = f">{names[c]}|{c}\n"
                    out_fh.write(ln)
        else:
            gid = grp.genome_id.iloc[0]
            with open(fasta) as fh:
                for ln in fh:
                    if ln[0] == ">":
                        ln = f">{gid}|{ln[1:].split()[0]}\n"
                    out_fh.write(ln)


def step_map(out, threads, force):
    os.makedirs(f"{out}/paf", exist_ok=True)
    mmi = f"{out}/queries.mmi"
    if need(mmi, force):
        sh([MINIMAP2, "-x", "asm20", "-d", mmi, f"{out}/queries.fa"])
    t = read_tsv(f"{out}/targets.tsv")
    fa = Fa(out)
    # chunks of ~250 Mb of target sequence per PAF so that a killed run resumes
    groups, cur, size, k = [], [], 0, 0
    ins_rows = {}
    for r in t.itertuples(index=False):
        if r.tclass.endswith("ins"):
            ins_rows.setdefault(r.tclass, r)
            continue
        cur.append(r)
        size += int(r.length)
        if size > 250_000_000:
            groups.append(cur); cur, size = [], 0
    if cur:
        groups.append(cur)
    groups += [[r] for r in ins_rows.values()]  # one chunk per inserted-allele file (streamed whole)
    for i, g in enumerate(groups):
        df = pd.DataFrame(g)
        paf = f"{out}/paf/chunk{i:03d}.paf"
        if os.path.exists(paf) and not force:
            continue
        tmp = paf + ".tmp"
        cmd = [MINIMAP2, "-cx", "asm20", "--secondary=yes", "-N", "50", "-p", "0.1", "-t", str(threads), mmi, "-"]
        log("chunk", i, len(df), "targets", df.tclass.value_counts().to_dict())
        with open(tmp, "w") as po:
            p = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=po, text=True)
            try:
                fasta_stream(df, fa, p.stdin)
            finally:
                p.stdin.close()
            if p.wait() != 0:
                raise SystemExit("minimap2 failed on chunk %d" % i)
        os.replace(tmp, paf)


# ----------------------------------------------------------------------------------------------------------------
def union_len(iv):
    iv = sorted(iv)
    tot, cs, ce = 0, None, None
    for s, e in iv:
        if cs is None or s > ce + 1:
            if cs is not None:
                tot += ce - cs + 1
            cs, ce = s, e
        else:
            ce = max(ce, e)
    if cs is not None:
        tot += ce - cs + 1
    return tot


def overlap_len(iv, s, e):
    return union_len([(max(a, s), min(b, e)) for a, b in iv if min(b, e) >= max(a, s)])


def parse_paf(path):
    with open(path) as fh:
        for ln in fh:
            t = ln.rstrip("\n").split("\t")
            if int(t[10]) < 500:
                continue
            yield (t[0], int(t[1]), int(t[2]) + 1, int(t[3]), t[4], t[5], int(t[6]), int(t[7]) + 1, int(t[8]),
                   int(t[9]), int(t[10]))


def merge_blocks(alns):
    """alns: tuples of parse_paf for one (element, target contig, strand), merged when < 2 kb apart on both."""
    alns = sorted(alns, key=lambda a: a[2])
    blocks = []
    for a in alns:
        _, tl, ts, te, strand, el, elen, es, ee, mt, cols = a
        placed = False
        if blocks:
            b = blocks[-1]
            gt = ts - b["te"] - 1
            ge = max(es - b["ee"] - 1, b["es"] - ee - 1)
            if gt <= 2000 and ge <= 2000:
                b["te"] = max(b["te"], te); b["ts"] = min(b["ts"], ts)
                b["es"] = min(b["es"], es); b["ee"] = max(b["ee"], ee)
                b["m"] += mt; b["c"] += cols; b["eiv"].append((es, ee)); b["tiv"].append((ts, te))
                placed = True
        if not placed:
            blocks.append(dict(tlen=tl, ts=ts, te=te, strand=strand, element=el, elen=elen, es=es, ee=ee, m=mt, c=cols,
                               eiv=[(es, ee)], tiv=[(ts, te)]))
    return blocks


def step_blocks(out, force):
    bpath = f"{out}/blocks.tsv"
    if not need(bpath, force):
        return
    q = read_tsv(f"{out}/queries.tsv").set_index("element")
    t = read_tsv(f"{out}/targets.tsv").set_index("tname")
    lg = read_tsv(f"{out}/lsr_genes.tsv")
    lg["start"], lg["end"] = lg["start"].astype(int), lg["end"].astype(int)
    lsr_by_rec = {k: [(max(1, r.start), r.end) for r in v.itertuples()] for k, v in lg.groupby("rec")}
    genes = load_genes()
    genes = genes[genes["rec"].isin(set(q.rec)) & (genes["class"] == "in_element")]
    gene_by_rec = {k: list(zip(v.start, v.end, v.pfam)) for k, v in genes.groupby("rec")}
    ci = read_tsv(f"{REL}/complete_indels_ge500bp.tsv", usecols=["record_uid", "genome_id", "type", "start", "end"])
    rec_all = read_tsv(f"{SIDES}/records.tsv", usecols=["record_uid", "side", "class_in_element"])
    lsr_uid = set(rec_all[rec_all.class_in_element == "LSR"].record_uid)
    lsr_ins = set(rec_all[(rec_all.class_in_element == "LSR") & (rec_all.side == "inserted")].record_uid)
    recs_by_genome = collections.defaultdict(list)
    for r in ci.itertuples():
        recs_by_genome[r.genome_id].append((r.record_uid, r.type, int(r.start), int(r.end)))
    raw = collections.defaultdict(list)
    import glob
    for p in sorted(glob.glob(f"{out}/paf/chunk*.paf")):
        for a in parse_paf(p):
            raw[(a[5], a[0], a[4])].append(a)
    rows = []
    for (el, tn, strand), alns in raw.items():
        gid = tn.split("|", 1)[0]
        if tn not in t.index:
            raise SystemExit(f"PAF target {tn} not in targets.tsv")
        tr, qr = t.loc[tn], q.loc[el]
        if tr.genome_id == qr.genome_id:
            continue  # the element's own genome
        for b in merge_blocks(alns):
            if b["ee"] - b["es"] + 1 < 1000 or b["m"] / b["c"] < 0.85:
                continue
            elen = int(qr.element_len)
            cov = union_len(b["eiv"]) / elen
            gl = [(s, min(e, elen)) for s, e in lsr_by_rec.get(qr.rec, [])]
            gb = sum(e - s + 1 for s, e in gl)
            lcov = sum(overlap_len(b["eiv"], s, e) for s, e in gl) / gb if gb else 0.0
            ext = b["ee"] - b["es"] + 1
            tn_cov = sum(overlap_len(b["eiv"], max(1, s), e) for s, e, pf in gene_by_rec.get(qr.rec, [])
                         if any(TNP_RE.search(x) for x in pf.split(";")))
            allg = [(max(1, s), e) for s, e, _ in gene_by_rec.get(qr.rec, [])]
            gene_frac = overlap_len(allg, b["es"], b["ee"]) / ext if ext else 0
            lsr_in = int(lcov >= 0.8)
            is_like = int(not lsr_in and (ext < 3000 or tn_cov / ext >= 0.5))
            # Finddel records of the target genome overlapping the copy (T1 / T3 genomes)
            ovl, rec_lsr, ins_in = [], 0, 0
            if tr.tclass.endswith("ins"):  # the target IS an inserted allele of a Finddel record
                uid = tn[:-len("|inserted")] if tn.endswith("|inserted") else tn
                ovl, ins_in, rec_lsr = [f"{tn}[allele]"], 1, int(uid in lsr_ins)
            for uid, typ, s, e in ([] if tr.tclass.endswith("ins") else recs_by_genome.get(tr.genome_id, [])):
                if typ == "INS":
                    if b["ts"] <= s <= b["te"]:
                        ins_in = 1
                        ovl.append(f"{uid}[INS_site]")
                elif min(e, b["te"]) >= max(s, b["ts"]):
                    f = (min(e, b["te"]) - max(s, b["ts"]) + 1) / (b["te"] - b["ts"] + 1)
                    ovl.append(f"{uid}[{typ},{f:.2f}]")
                    if f >= 0.5 and uid in lsr_uid:
                        rec_lsr = 1
            rows.append(dict(
                element=el, partner=tr.genome_id, tclass=tr.tclass, target_contig=tr.contig, strand=strand,
                target_start=b["ts"], target_end=b["te"], target_len=b["tlen"], elem_start=b["es"], elem_end=b["ee"],
                element_len=elen, aligned_cols=b["c"], identity=round(b["m"] / b["c"], 5), elem_cov=round(cov, 4),
                reaches_both_ends=int(b["es"] <= 200 and b["ee"] >= elen - 200), lsr_gene_cov=round(lcov, 4),
                lsr_in_block=lsr_in, is_like=is_like, noncoding=int(gene_frac < 0.2), gene_frac=round(gene_frac, 3),
                partner_phylum=tr.tax_phylum, partner_class=tr.tax_class, partner_genus=tr.tax_genus,
                partner_host_group=tr.host_group, partner_type=tr.type, partner_habitat=tr.habitat,
                partner_sample=tr["sample"], cpr_genome=qr.genome_id, cpr_sample=qr["sample"],
                same_sample=int(tr["sample"] == qr["sample"]),
                target_records=";".join(ovl), target_record_lsr=rec_lsr, ins_site_in_block=ins_in))
    df = pd.DataFrame(rows)
    df = df.sort_values(["element", "partner", "aligned_cols"], ascending=[True, True, False])
    df.to_csv(bpath, sep="\t", index=False)
    log("blocks", len(df), df.tclass.value_counts().to_dict())


# ----------------------------------------------------------------------------------------------------------------
def best_blocks(bl):
    """best block (most aligned columns) per (element, partner) over T1 / T1ins / T2."""
    return bl[bl.tclass.isin(["T1", "T1ins", "T2"])].sort_values("aligned_cols", ascending=False).drop_duplicates(["element", "partner"])


def step_flanks(out, force):
    fpath, tpath = f"{out}/flank_tests.tsv", f"{out}/trna_windows.tsv"
    if not (need(fpath, force) or need(tpath, force)):
        return
    fa = Fa(out)
    bl = read_tsv(f"{out}/blocks.tsv")
    for c in ("target_start", "target_end", "elem_start", "elem_end", "element_len", "aligned_cols"):
        bl[c] = bl[c].astype(int)
    for c in ("identity", "elem_cov"):
        bl[c] = bl[c].astype(float)
    bb = best_blocks(bl)
    bb = bb[bb.elem_cov >= 0.5]
    q = read_tsv(f"{out}/queries.tsv").set_index("element")
    tt = read_tsv(f"{out}/targets.tsv")
    t = tt[tt.tclass.isin(["T1", "T2"])].set_index("genome_id")  # genome FASTA + contig of every partner genome
    gen = genomes_table().set_index("genome_id")
    ci = read_tsv(f"{REL}/complete_indels_ge500bp.tsv", usecols=["record_uid", "start", "end"]).set_index("record_uid")
    tmpd = f"{out}/flank_tmp"
    os.makedirs(tmpd, exist_ok=True)
    rows, wins = [], []
    for r in bb.itertuples():
        qr, tr = q.loc[r.element], t.loc[r.partner]
        fasta, contig = tr.fasta, tr.contig
        if r.tclass == "T1ins":
            # the copy is an inserted allele: copy = allele coordinates; flanks / tRNA windows come from the partner genome at
            # the record's site (INS: after base s0; REP: around its removed interval s0..e0)
            tname = f"{r.partner}|{r.target_contig}"
            tseq = fa.fetch(f"{out}/T1ins.fa", tname, r.target_start, r.target_end)[0]
            uid = r.target_contig[:-len("|inserted")] if r.target_contig.endswith("|inserted") else r.target_contig
            uid = f"{r.partner}|{uid}"
            ps, pe = int(ci.loc[uid, "start"]), int(ci.loc[uid, "end"])
            if ps == pe:
                gl, gr_ = fa.fetch(fasta, contig, ps - 9999, ps)[0], fa.fetch(fasta, contig, ps + 1, ps + 10000)[0]
            else:
                gl, gr_ = fa.fetch(fasta, contig, ps - 10000, ps - 1)[0], fa.fetch(fasta, contig, pe + 1, pe + 10000)[0]
            tL, tR = (gl, gr_) if r.strand == "+" else (rc(gr_), rc(gl))
            bounds = (("start", ps), ("end", pe))
        else:
            tseq, ts, te = fa.fetch(fasta, contig, r.target_start, r.target_end)
            missL, missR = r.elem_start - 1, r.element_len - r.elem_end
            if r.strand == "-":
                missL, missR = missR, missL
            # target windows in target orientation: before the copy (target start side) and after it
            w1 = fa.fetch(fasta, contig, ts - missL - 10000, ts - 1 - missL)
            w2 = fa.fetch(fasta, contig, te + 1 + missR, te + missR + 10000)
            if r.strand == "+":
                tL, tR = w1[0], w2[0]
            else:
                tL, tR = rc(w2[0]), rc(w1[0])
            bounds = (("start", ts), ("end", te))
        # CPR flanks from the genome interval of the record
        gr = gen.loc[qr.genome_id]
        s0, e0 = int(ci.loc[qr.record_uid, "start"]), int(ci.loc[qr.record_uid, "end"])
        if qr.record_type == "INS" or qr.side == "inserted" and s0 == e0:
            cL = fa.fetch(gr.genome_fasta, gr.contig, s0 - 9999, s0)[0]
            cR = fa.fetch(gr.genome_fasta, gr.contig, s0 + 1, s0 + 10000)[0]
        else:
            cL = fa.fetch(gr.genome_fasta, gr.contig, s0 - 10000, s0 - 1)[0]
            cR = fa.fetch(gr.genome_fasta, gr.contig, e0 + 1, e0 + 10000)[0]
        res = {}
        for side, a, b in (("L", tL, cL), ("R", tR, cR)):
            res[side] = flank_align(tmpd, f"{r.element}_{r.partner}_{side}", a, b)
        shared = int(any(v[0] >= 1000 and v[1] >= 0.85 for v in res.values()))
        rows.append(dict(element=r.element, partner=r.partner, tflank_L_len=len(tL), tflank_R_len=len(tR),
                         cflank_L_len=len(cL), cflank_R_len=len(cR),
                         L_aligned=res["L"][0], L_identity=res["L"][1], R_aligned=res["R"][0], R_identity=res["R"][1],
                         flanks_shared=shared, gc_copy=gc(tseq), gc_target_flanks=gc(tL + tR), gc_cpr_flanks=gc(cL + cR)))
        # tRNA windows: +-300 bp around both copy ends (target orientation, absolute coordinates)
        for tag, c in bounds:
            s, e = max(1, c - 300), c + 300
            seq, s, e = fa.fetch(fasta, contig, s, e)
            wins.append(dict(element=r.element, partner=r.partner, end=tag, boundary=c, win_start=s, win_end=e,
                             seq=seq, strand=r.strand, contig=contig))
    pd.DataFrame(rows).to_csv(fpath, sep="\t", index=False)
    # tRNAscan-SE -B on all windows at once
    wfa = f"{out}/trna_windows.fa"
    with open(wfa, "w") as fh:
        for i, w in enumerate(wins):
            fh.write(f">w{i}\n{w['seq']}\n")
    res_f = f"{out}/trna_windows.scan.txt"
    env = dict(os.environ, PATH=f"{os.path.dirname(TRNASCAN)}:" + os.environ["PATH"])
    if os.path.exists(res_f):
        # tRNAscan-SE asks "Overwrite / Append / Quit" when the output exists and spins at 100 % CPU on a closed stdin
        os.remove(res_f)
    sh([TRNASCAN, "-B", "-q", "-o", res_f, wfa], env=env)
    hits = collections.defaultdict(list)
    with open(res_f) as fh:
        for ln in fh:
            t_ = ln.split()
            if len(t_) < 9 or not t_[0].startswith("w"):
                continue
            hits[int(t_[0][1:])].append((int(t_[2]), int(t_[3]), t_[4], t_[5]))
    outw = []
    for i, w in enumerate(wins):
        best = None
        for b_, e_, typ, ac in hits.get(i, []):
            plus = b_ < e_
            end3 = (w["win_start"] + max(b_, e_) - 1) if plus else (w["win_start"] + min(b_, e_) - 1)
            d = abs(end3 - w["boundary"])
            if best is None or d < best[0]:
                best = (d, f"tRNA-{typ}({ac})", "+" if plus else "-")
        outw.append(dict(element=w["element"], partner=w["partner"], end=w["end"], boundary=w["boundary"],
                         trna=best[1] if best else "", trna_3p_dist=best[0] if best else "",
                         at_trna_3p=int(bool(best) and best[0] <= 30)))
    pd.DataFrame(outw).to_csv(tpath, sep="\t", index=False)
    log("flank tests", len(rows), "shared", sum(r["flanks_shared"] for r in rows))


def flank_align(tmpd, tag, a, b):
    """(aligned columns, identity) of target flank a (query) vs CPR flank b (reference), asm20, alignments >= 300 columns."""
    if len(a) < 500 or len(b) < 500:
        return (0, 0.0)
    fa_, fb = f"{tmpd}/{tag}.q.fa", f"{tmpd}/{tag}.r.fa"
    open(fa_, "w").write(f">q\n{a}\n")
    open(fb, "w").write(f">r\n{b}\n")
    p = subprocess.run([MINIMAP2, "-cx", "asm20", "-t", "1", fb, fa_], capture_output=True, text=True, check=True)
    m = c = 0
    for ln in p.stdout.splitlines():
        t = ln.split("\t")
        if int(t[10]) >= 300:
            m += int(t[9]); c += int(t[10])
    os.remove(fa_); os.remove(fb)
    return (c, round(m / c, 4) if c else 0.0)


# ----------------------------------------------------------------------------------------------------------------
def step_protein(out, threads, force):
    if not (need(f"{out}/protein_best_hits.tsv", force)):
        return
    q = read_tsv(f"{out}/queries.tsv")
    lg = read_tsv(f"{out}/lsr_genes.tsv")
    rec = read_tsv(f"{SIDES}/records.tsv")
    rinfo = rec.set_index("rec")
    qrecs = set(q.rec)
    other = set(rec[(rec.class_in_element == "LSR") & (rec.host_group != "CPR") & ~rec.genome_id.map(excluded)].rec)
    want = {}
    for r in lg.itertuples():
        if r.rec in qrecs:
            want[r.protein] = ("q", r.rec)
        elif r.rec in other:
            want[r.protein] = ("t", r.rec)
    qf, tf = f"{out}/lsr_cpr.faa", f"{out}/lsr_noncpr.faa"
    with open(f"{SIDES}/context_proteins.faa") as fh, open(qf, "w") as fq, open(tf, "w") as ft:
        cur = None
        for ln in fh:
            if ln[0] == ">":
                pid = ln[1:].split()[0]
                cur = None
                if pid in want:
                    cur = fq if want[pid][0] == "q" else ft
                    ln = f">{want[pid][1]}|{pid}\n"
            if cur is not None:
                cur.write(ln)
    tmp = f"{out}/mmseqs_tmp"
    raw = f"{out}/protein_all_hits.m8"
    sh([MMSEQS, "easy-search", qf, tf, raw, tmp, "-s", "7.5", "--threads", str(threads), "-e", "1e-5",
        "--max-seqs", "500", "--format-output", "query,target,pident,qcov,tcov,evalue,bits,qlen,tlen"])
    h = pd.read_csv(raw, sep="\t", names=["query", "target", "pident", "qcov", "tcov", "evalue", "bits", "qlen", "tlen"])
    h["element"] = h["query"].str.split("|").str[0]
    h["trec"] = h["target"].str.split("|").str[0]
    ri = rinfo
    for c, src in (("partner", "genome_id"), ("partner_phylum", "tax_phylum"), ("partner_class", "tax_class"),
                   ("partner_genus", "tax_genus"), ("partner_habitat", "habitat"), ("partner_tRNA", "tRNA"),
                   ("partner_host_group", "host_group")):
        h[c] = h["trec"].map(ri[src])
    qinfo = q.set_index("rec")
    h["element"] = h["query"].str.split("|").str[0].map(lambda r: qinfo.loc[r, "element"])
    qq = q.set_index("element")
    h["cpr_genome"] = h.element.map(qq.genome_id)
    h["cpr_sample"] = h.element.map(qq["sample"])
    h["same_sample"] = (h.cpr_sample == h["partner"].map(lambda g: g)).astype(int)  # replaced below
    smp = genomes_table().set_index("genome_id")["sample"]
    h["partner_sample"] = h.partner.map(smp)
    h["same_sample"] = (h.cpr_sample == h.partner_sample).astype(int)
    h = h.sort_values("bits", ascending=False)
    best = h.drop_duplicates("element")
    cols = ["element", "cpr_genome", "query", "target", "pident", "qcov", "tcov", "evalue", "bits", "partner",
            "partner_host_group", "partner_phylum", "partner_class", "partner_genus", "partner_habitat",
            "partner_sample", "same_sample", "partner_tRNA"]
    best[cols].to_csv(f"{out}/protein_best_hits.tsv", sep="\t", index=False)
    pr = h[(h.pident >= 80) & (h.qcov >= 0.7) & (h.tcov >= 0.7)]
    pr.drop_duplicates(["element", "partner"])[cols].to_csv(f"{out}/protein_pairs_ge80.tsv", sep="\t", index=False)
    log("protein: elements with a non-CPR LSR hit", best.element.nunique(), "pairs >= 80/70/70", len(pr))


# ----------------------------------------------------------------------------------------------------------------
def known_pairs(gen_ids):
    """(cpr_genome, partner_genome) pairs of the two earlier reports (see module docstring)."""
    known = {}
    if os.path.exists(REP2):
        t = read_tsv(REP2)
        for r in t.itertuples():
            known.setdefault((r.CPR_genome, r.nonCPR_genome), set()).add(r.family)
    short = lambda g: re.search(r"(\d+_[CL])$", g).group(1) if re.search(r"(\d+_[CL])$", g) else None
    rows = []
    if os.path.exists(REP1):
        for ln in open(REP1):
            if re.match(r"\|\s*\d+\s*\|", ln):
                rows.append(ln)
    return known, rows, short


def step_pairs(out, force):
    ppath = f"{out}/pairs.tsv"
    if not (need(ppath, force) or need(f"{out}/elements_summary.tsv", force)):
        return
    q = read_tsv(f"{out}/queries.tsv")
    bl = read_tsv(f"{out}/blocks.tsv")
    for c in ("target_start", "target_end", "elem_start", "elem_end", "element_len", "aligned_cols", "reaches_both_ends",
              "lsr_in_block", "is_like", "noncoding", "same_sample", "target_record_lsr", "ins_site_in_block"):
        bl[c] = bl[c].astype(int)
    for c in ("identity", "elem_cov", "lsr_gene_cov"):
        bl[c] = bl[c].astype(float)
    fl = read_tsv(f"{out}/flank_tests.tsv") if os.path.exists(f"{out}/flank_tests.tsv") else pd.DataFrame(columns=["element", "partner"])
    tw = read_tsv(f"{out}/trna_windows.tsv") if os.path.exists(f"{out}/trna_windows.tsv") else pd.DataFrame(columns=["element", "partner"])
    pr = read_tsv(f"{out}/protein_pairs_ge80.tsv")
    gen = genomes_table()
    known, md_rows, short = known_pairs(set(gen.genome_id))
    qi = q.set_index("element")
    flk = {(r.element, r.partner): r for r in fl.itertuples()}
    trn = collections.defaultdict(list)
    for r in tw.itertuples():
        trn[(r.element, r.partner)].append(r)

    partner_fams = collections.defaultdict(set)
    for (cg_, pg_), fams in known.items():
        partner_fams[pg_] |= fams

    def is_known(cg, pg):
        if (cg, pg) in known:
            return "xp_2026-11-16:" + "+".join(sorted(known[(cg, pg)]))
        for ln in md_rows:
            c1 = cg in ln or (short(cg) and re.search(r"(?<![A-Za-z0-9])" + re.escape(short(cg)) + r"\b", ln))
            c2 = pg in ln or (short(pg) and re.search(r"(?<![A-Za-z0-9])" + re.escape(short(pg)) + r"\b", ln))
            if c1 and c2:
                return "md_2026-11-21:row" + re.match(r"\|\s*(\d+)", ln).group(1)
        return ""

    t12 = bl[bl.tclass.isin(["T1", "T1ins", "T2"])]
    pairs = []
    for (el, pg), g in t12.groupby(["element", "partner"]):
        g = g.sort_values("aligned_cols", ascending=False)
        b = g.iloc[0]
        qr = qi.loc[el]
        f = flk.get((el, pg))
        tr = trn.get((el, pg), [])
        shared = (int(f.flanks_shared) if f else "NA")
        conds = {"LSR_in_block": b.lsr_in_block == 1, "identity_ge95": b.identity >= 0.95, "elem_cov_ge0.8": b.elem_cov >= 0.8,
                 "partner_is_C_genome": b.tclass in ("T1", "T1ins") and b.partner_type == "_C", "flanks_not_shared": shared != 1}
        missing = [k for k, v in conds.items() if not v]
        grade = "A" if not missing else ("B" if len(missing) == 1 else "C")
        if b.is_like == 1 or b.noncoding == 1:
            grade, missing = "C", missing + ["IS_like_or_noncoding"]
        if b.elem_cov < 0.3 and grade == "B":
            pass
        pairs.append(dict(
            element=el, grade=grade, missing=",".join(missing), is_new=qr.is_new, known=is_known(qr.genome_id, pg),
            cpr_genome=qr.genome_id, cpr_class=qr.tax_class, cpr_family=qr.tax_family, cpr_genus=qr.tax_genus,
            cpr_habitat=qr.habitat, cpr_tRNA=qr.tRNA, element_len=qr.element_len, partner=pg, partner_tclass=b.tclass,
            partner_type=b.partner_type, partner_phylum=b.partner_phylum, partner_class=b.partner_class,
            partner_genus=b.partner_genus, partner_habitat=b.partner_habitat, same_sample=b.same_sample,
            n_blocks=len(g), identity=b.identity, elem_cov=b.elem_cov, aligned_cols=b.aligned_cols,
            lsr_in_block=b.lsr_in_block, lsr_gene_cov=b.lsr_gene_cov, reaches_both_ends=b.reaches_both_ends,
            is_like=b.is_like, noncoding=b.noncoding, target_contig=b.target_contig, target_start=b.target_start,
            target_end=b.target_end, strand=b.strand, flanks_shared=shared,
            flank_L=(f"{f.L_aligned}@{f.L_identity}" if f else ""), flank_R=(f"{f.R_aligned}@{f.R_identity}" if f else ""),
            gc_copy=(f.gc_copy if f else ""), gc_target_flanks=(f.gc_target_flanks if f else ""),
            gc_cpr_flanks=(f.gc_cpr_flanks if f else ""),
            partner_trna=";".join(f"{x.end}:{x.trna}@{x.trna_3p_dist}" for x in tr if x.at_trna_3p == "1"),
            partner_trna_any=";".join(f"{x.end}:{x.trna}@{x.trna_3p_dist}" for x in tr if x.trna),
            partner_copy_is_record=int(b.target_records != ""), partner_copy_is_lsr_record=b.target_record_lsr,
            partner_records=b.target_records, protein_pair=0,
            partner_in_known_family="+".join(sorted(partner_fams.get(pg, ())))))
    have = {(p["element"], p["partner"]) for p in pairs}
    for r in pr.itertuples():
        if (r.element, r.partner) in have:
            for p in pairs:
                if (p["element"], p["partner"]) == (r.element, r.partner):
                    p["protein_pair"] = 1
            continue
        qr = qi.loc[r.element]
        pairs.append(dict(element=r.element, grade="C", missing="protein_only", is_new=qr.is_new,
                          known=is_known(qr.genome_id, r.partner), cpr_genome=qr.genome_id, cpr_class=qr.tax_class,
                          cpr_family=qr.tax_family, cpr_genus=qr.tax_genus, cpr_habitat=qr.habitat, cpr_tRNA=qr.tRNA,
                          element_len=qr.element_len, partner=r.partner, partner_tclass="T1",
                          partner_type="_C" if r.partner.endswith("_C") else "", partner_phylum=r.partner_phylum,
                          partner_class=r.partner_class, partner_genus=r.partner_genus, partner_habitat=r.partner_habitat,
                          same_sample=r.same_sample, protein_pair=1, partner_trna=r.partner_tRNA,
                          partner_in_known_family="+".join(sorted(partner_fams.get(r.partner, ())))))
    P = pd.DataFrame(pairs)
    for c in ("target_start", "target_end", "n_blocks", "aligned_cols", "lsr_in_block", "reaches_both_ends", "is_like",
              "noncoding", "partner_copy_is_record", "partner_copy_is_lsr_record", "same_sample"):
        if c in P:
            P[c] = pd.to_numeric(P[c]).astype("Int64")
    P["grade_rank"] = P.grade.map({"A": 0, "B": 1, "C": 2})
    P = P.sort_values(["grade_rank", "is_new", "element"], ascending=[True, False, True]).drop(columns="grade_rank")
    P.to_csv(ppath, sep="\t", index=False)
    # per-element summary + other-CPR context from T3 blocks
    t3 = bl[bl.tclass.isin(["T3", "T3ins"]) & (bl.elem_cov >= 0.5)]
    gi = gen.set_index("genome_id")
    t3 = t3.assign(fam=t3.partner.map(gi.tax_family), cls=t3.partner.map(gi.tax_class))
    rows = []
    for r in q.itertuples():
        p = P[P.element == r.element]
        nt = p[p.missing != "protein_only"]
        o = t3[t3.element == r.element]
        best = p.sort_values("grade").iloc[0] if len(p) else None
        rows.append(dict(element=r.element, genome_id=r.genome_id, is_new=r.is_new, element_len=r.element_len,
                         n_partner_genomes_nt=len(nt), n_partner_A=int((p.grade == "A").sum()),
                         n_partner_B=int((p.grade == "B").sum()), n_partner_C=int((p.grade == "C").sum()),
                         best_grade=best.grade if best is not None else "", best_partner=best.partner if best is not None else "",
                         best_partner_phylum=best.partner_phylum if best is not None else "",
                         n_protein_pairs=int((p.protein_pair == 1).sum()),
                         n_other_cpr_genomes=o.partner.nunique(), n_other_cpr_families=o.fam.nunique(),
                         n_other_cpr_classes=o.cls.nunique(),
                         other_cpr_in_other_family=int(len(set(o.fam) - {r.tax_family}) > 0),
                         other_cpr_in_other_class=int(len(set(o.cls) - {r.tax_class}) > 0)))
    S = pd.DataFrame(rows)
    S.to_csv(f"{out}/elements_summary.tsv", sep="\t", index=False)
    log("pairs", P.grade.value_counts().to_dict(), "elements with any partner",
        int((S.best_grade != "").sum()), "new elements without partner", int(((S.is_new == "1") & (S.best_grade == "")).sum()))


# ----------------------------------------------------------------------------------------------------------------
def step_controls(out, threads, force):
    """Positive controls independent of the Finddel element table: the CPR-side block of families F1 / F2 / F4 of
    cpr_cross_phylum_shared_blocks_2026-11-16.tsv is cut from its CPR genome and mapped (same parameters as `map`) against
    the T1 genomes. Why they are needed: F1 (the 27.1 kb element of madison_191009a_106_C) is fixed in every CPR genome that
    carries it, so it is NOT an InDel record and is not in the element table (queries); the screen of 2026-11-16 used whole CPR
    genomes. Output: controls.tsv (block per control x partner)."""
    cpath = f"{out}/controls.tsv"
    if not need(cpath, force):
        return
    fa = Fa(out)
    x = read_tsv(REP2)
    x = x[(x.row_type == "block") & x.family.isin(["F1", "F2", "F4"])]
    gen = genomes_table().set_index("genome_id")
    seqs, done = [], set()
    for r in x.itertuples():
        if r.family in done:
            continue
        done.add(r.family)
        g = gen.loc[r.CPR_genome]
        seq = fa.fetch(g.genome_fasta, g.contig, int(r.CPR_start), int(r.CPR_end))[0]
        seqs.append((f"ctrl_{r.family}|{r.CPR_genome}", seq))
    cfa = f"{out}/controls.fa"
    with open(cfa, "w") as fh:
        for n, sq in seqs:
            fh.write(f">{n}\n{sq}\n")
    t = read_tsv(f"{out}/targets.tsv")
    t1 = t[t.tclass == "T1"]
    paf = f"{out}/paf_controls.paf"
    with open(paf, "w") as po:
        p = subprocess.Popen([MINIMAP2, "-cx", "asm20", "--secondary=yes", "-N", "50", "-p", "0.1", "-t", str(threads), cfa, "-"],
                             stdin=subprocess.PIPE, stdout=po, text=True)
        fasta_stream(t1, fa, p.stdin)
        p.stdin.close()
        p.wait()
    raw = collections.defaultdict(list)
    for a in parse_paf(paf):
        raw[(a[5], a[0], a[4])].append(a)
    ti = t.set_index("tname")
    rows = []
    for (c, tn, st), alns in raw.items():
        for b in merge_blocks(alns):
            if b["ee"] - b["es"] + 1 < 1000 or b["m"] / b["c"] < 0.85:
                continue
            tr = ti.loc[tn]
            rows.append(dict(control=c, partner=tr.genome_id, partner_genus=tr.tax_genus, target_start=b["ts"],
                             target_end=b["te"], strand=st, aligned_cols=b["c"], identity=round(b["m"] / b["c"], 5),
                             control_cov=round(union_len(b["eiv"]) / b["elen"], 4)))
    pd.DataFrame(rows).sort_values(["control", "partner"]).to_csv(cpath, sep="\t", index=False)
    log("controls", len(rows))


# ----------------------------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["all", "queries", "targets", "map", "blocks", "flanks", "protein", "controls", "pairs"])
    ap.add_argument("--out", default=OUT_DEFAULT)
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    if a.threads > 6:
        raise SystemExit("at most 6 threads on the login node")
    os.makedirs(a.out, exist_ok=True)
    steps = ["queries", "targets", "map", "blocks", "flanks", "protein", "controls", "pairs"] if a.step == "all" else [a.step]
    for s in steps:
        log("== step", s)
        if s == "queries": step_queries(a.out, a.force)
        elif s == "targets": step_targets(a.out, a.force)
        elif s == "map": step_map(a.out, a.threads, a.force)
        elif s == "blocks": step_blocks(a.out, a.force)
        elif s == "flanks": step_flanks(a.out, a.force)
        elif s == "protein": step_protein(a.out, a.threads, a.force)
        elif s == "controls": step_controls(a.out, a.threads, a.force)
        elif s == "pairs": step_pairs(a.out, a.force)


if __name__ == "__main__":
    main()
