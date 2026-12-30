#!/usr/bin/env python
"""Architecture of the inverted internal junction in CPR LSR elements (release 2026-11-16).

Question: 83 / 274 representative elements hold the reverse complement of their own circle junction
[element end . core . element start] inside the element. Written as a string:
    element = s . U . rc(s) | rc(e) . V . e          (s = element start, e = element end)
so the internal site splits the element into unit 1 = s.U.rc(s) and unit 2 = rc(e).V.e.

Usage (python of env finddel; login node, <= 4 threads; all coordinates 1-based closed):
    python bench/lsr_inverted_junction.py arch      # step 1: arms, spacer, units, LSR unit; relaxed scan + nulls
    python bench/lsr_inverted_junction.py pfam      # Pfam (--cut_ga) of the in-element proteins; gene content per unit
    python bench/lsr_inverted_junction.py palin     # step 2: is the circle junction palindromic (attP-like)?
    python bench/lsr_inverted_junction.py compare   # step 3: related elements; which unit is conserved, break vs internal site
    python bench/lsr_inverted_junction.py alone     # step 3b: elements / records that are one unit alone
    python bench/lsr_inverted_junction.py reads     # step 4: read classes per element (+ controls), from the nc.bam files
    python bench/lsr_inverted_junction.py distrib   # step 6: tree clades, tRNA, habitat, class, LOOT
    python bench/lsr_inverted_junction.py examples  # worked examples (sequences) and read quotes

Outputs: /groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16/inverted_junction/
Cut-offs (fixed before the outcomes were read):
  STRICT  an arm = a minus-strand blastn HSP (word 7, no dust) that touches the element start (e: end) by <= 12 nt, >= 30 aligned
          bp, >= 90 % identity, lying outside the query interval. The 83-element set of lsr_scars.py is the reference positive set
          (the script is in backup/lsr_exploratory_scripts_2026-12-28 of the data root since 2026-12-28; its table is read through --scars).
  RELAXED >= 20 bp, >= 80 % identity (same rest); reported separately with its null (controls, shuffled elements).
  READ    a state is present at >= 2 reads that span its diagnostic junction with >= 200 bp aligned on both sides at identity >= 0.98.
"""
import argparse
import collections
import csv
import math
import os
import random
import re
import subprocess
import sys
import tempfile
from multiprocessing import Pool

import edlib

ROOT = "/groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16"
INP = ROOT + "/input"
OUT = ROOT + "/inverted_junction"
SCARS = ROOT + "/scars"
REL = "/groups/banfield/projects/multienv/findel/release"
SIDES = REL + "/indel_mobility_gene_2026-11-16_sides"
TREE = REL + "/fig3_lsr_tree_2026-11-16"
BIN = "/shared/software/bin"
THREADS = 4
SEED = 20261116
ENV = "/home/shuaiw/miniconda3/envs/finddel/bin"
os.environ["PATH"] = BIN + ":" + ENV + ":" + os.environ.get("PATH", "")
TMP = OUT + "/tmp"
RELDIR = REL + "/complete_indels_2026-11-16"     # the release folder (genomes.tsv, complete_indels_ge500bp.tsv / .fna, vcf)

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    d, name, buf = {}, None, []
    for ln in open(path):
        if ln.startswith(">"):
            if name is not None:
                d[name] = "".join(buf)
            name, buf = ln[1:].split()[0], []
        else:
            buf.append(ln.strip())
    if name is not None:
        d[name] = "".join(buf)
    return d


def write_fasta(path, d):
    with open(path, "w") as f:
        for k, v in d.items():
            f.write(">%s\n%s\n" % (k, v))


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows, cols=None):
    if cols is None:
        cols = list(rows[0].keys()) if rows else []
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join("" if r.get(c) is None else str(r.get(c)) for c in cols) + "\n")


def sh(cmd, **kw):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True, **kw).stdout


def ensure():
    os.makedirs(TMP, exist_ok=True)


def fisher(a, b, c, d):
    """two-sided Fisher exact p for [[a, b], [c, d]]"""
    from math import lgamma

    def lc(n, k):
        return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)

    n = a + b + c + d
    r1, c1 = a + b, a + c
    lo, hi = max(0, r1 + c1 - n), min(r1, c1)
    p0 = math.exp(lc(r1, a) + lc(n - r1, c1 - a) - lc(n, c1))
    tot = 0.0
    for x in range(lo, hi + 1):
        p = math.exp(lc(r1, x) + lc(n - r1, c1 - x) - lc(n, c1))
        if p <= p0 * (1 + 1e-9):
            tot += p
    return min(1.0, tot)


def pf(p):
    return "%.1e" % p if p < 0.001 else "%.3f" % p


# ---------------------------------------------------------------------------------------------- data
def load():
    """reps: dict rec -> row; el_seq: element sequence; ctx: ctx sequences."""
    el = read_tsv(INP + "/elements.tsv")
    reps = {r["rec"]: r for r in el if r["element_rep"] == "1"}      # the chosen record of every element (lsr_element_set.py)
    allrec = {r["rec"]: r for r in el}
    ctx = read_fasta(INP + "/elements_ctx.fna")
    seq = {}
    for rec, r in reps.items():
        a, b = int(r["el_ctx_start"]), int(r["el_ctx_end"])
        seq[rec] = ctx[rec][a - 1:b]
    return reps, allrec, ctx, seq


def strict_set():
    return {r["rec"]: r for r in read_tsv(SCARS + "/summary/internal_inverted_junction.tsv")}


def lsr_rows():
    d = collections.defaultdict(list)
    for r in read_tsv(INP + "/lsr_genes.tsv"):
        if r["place"] == "in_element":
            d[r["rec"]].append(r)
    return d




# ---------------------------------------------------------------------------------------------- step 1: arms
def blast_self(name, seq, relaxed, L=2500):
    """arms of one sequence: minus-strand (inverted) and plus-strand (direct) HSPs of the first / last L nt vs the sequence"""
    n = len(seq)
    L = min(L, n // 2)
    with tempfile.TemporaryDirectory(dir=TMP) as td:
        write_fasta(td + "/s.fa", {"S": seq})
        write_fasta(td + "/q.fa", {"s": seq[:L], "e": seq[-L:]})
        out = sh("blastn -task blastn -word_size 7 -dust no -evalue 1e-2 -perc_identity 70 -num_threads 1 "
                 "-query %s/q.fa -subject %s/s.fa -outfmt '6 qseqid qstart qend sstart send length pident mismatch gapopen'" % (td, td))
    hits = []
    for ln in out.splitlines():
        q, qs, qe, ss, se, ln_, pid, mm, go = ln.split("\t")
        qs, qe, ss, se, ln_ = int(qs), int(qe), int(ss), int(se), int(ln_)
        pid = float(pid)
        # query coordinates to element coordinates
        off = 0 if q == "s" else n - L
        q1, q2 = qs + off, qe + off
        s1, s2 = min(ss, se), max(ss, se)
        strand = "-" if ss > se else "+"
        hits.append(dict(q=q, q1=q1, q2=q2, s1=s1, s2=s2, strand=strand, aln=ln_, pid=pid))
    return hits, L


def pick_arms(hits, n, minlen, minpid, tol=12):
    """best arm per end and orientation. s: touches element start; e: touches element end; subject interval disjoint from the query interval"""
    res = {}
    for q in ("s", "e"):
        for strand in ("-", "+"):
            best = None
            for h in hits:
                if h["q"] != q or h["strand"] != strand or h["aln"] < minlen or h["pid"] < minpid:
                    continue
                if q == "s" and h["q1"] > 1 + tol:
                    continue
                if q == "e" and h["q2"] < n - tol:
                    continue
                if not (h["s2"] < h["q1"] or h["s1"] > h["q2"]):
                    continue
                key = (h["aln"], h["pid"])
                if best is None or key > (best["aln"], best["pid"]):
                    best = h
            res[(q, strand)] = best
    return res


def _arch_task(args):
    name, seq, relaxed = args
    n = len(seq)
    hits, L = blast_self(name, seq, relaxed)
    row = dict(rec=name, element_len=n)
    for tag, ml, mp in (("strict", 30, 90.0), ("relaxed", 20, 80.0)):
        arms = pick_arms(hits, n, ml, mp)
        for (q, strand), h in arms.items():
            k = "%s_%s_%s" % (tag, q, "inv" if strand == "-" else "dir")
            if h is None:
                row[k] = ""
            else:
                row[k] = "%d-%d|%d-%d|%.1f" % (h["q1"], h["q2"], h["s1"], h["s2"], h["pid"])
    return row


def cmd_arch():
    ensure()
    reps, allrec, ctx, seq = load()
    strict = strict_set()
    # controls: pseudo-element = same ctx interval as the real element
    ctl = read_fasta(INP + "/controls/controls.fna")
    ctlrows = read_tsv(INP + "/controls/controls.tsv")
    ctl_seq = {}
    for r in ctlrows:
        e = reps[r["rec"]]
        a, b = int(e["el_ctx_start"]), int(e["el_ctx_end"])
        ctl_seq[r["control"]] = ctl[r["control"]][a - 1:b]
    # shuffled elements: composition null (python shuffle, mononucleotide, seed)
    rnd = random.Random(SEED)
    shuf = {}
    for rec, s in seq.items():
        l = list(s)
        rnd.shuffle(l)
        shuf[rec + "_shuf"] = "".join(l)
    jobs = [(k, v, True) for k, v in seq.items()] + [(k, v, True) for k, v in ctl_seq.items()] + [(k, v, True) for k, v in shuf.items()]
    with Pool(THREADS) as p:
        rows = p.map(_arch_task, jobs, chunksize=8)
    by = {r["rec"]: r for r in rows}
    write_tsv(OUT + "/arms_raw_all.tsv", rows)
    # parse
    def parse(v):
        if not v:
            return None
        a, b, c = v.split("|")
        q1, q2 = map(int, a.split("-"))
        s1, s2 = map(int, b.split("-"))
        return dict(q1=q1, q2=q2, s1=s1, s2=s2, pid=float(c))

    out = []
    lsr = lsr_rows()
    for rec, r in reps.items():
        row = by[rec]
        n = len(seq[rec])
        o = dict(rec=rec, element=r["element"], type=r["type"], tRNA=r["tRNA"], cluster=r["cluster"], genome_id=r["genome_id"], element_len=n,
                 att_core=r["att_core"], in_strict83=int(r["element"] in strict))
        for tag in ("strict", "relaxed"):
            a_s, a_e = parse(row[tag + "_s_inv"]), parse(row[tag + "_e_inv"])
            o[tag + "_s_arm_len"] = (a_s["q2"] - a_s["q1"] + 1) if a_s else ""
            o[tag + "_s_arm_pid"] = a_s["pid"] if a_s else ""
            o[tag + "_rcs_elem1"] = a_s["s1"] if a_s else ""
            o[tag + "_rcs_elem2"] = a_s["s2"] if a_s else ""
            o[tag + "_e_arm_len"] = (a_e["q2"] - a_e["q1"] + 1) if a_e else ""
            o[tag + "_e_arm_pid"] = a_e["pid"] if a_e else ""
            o[tag + "_rce_elem1"] = a_e["s1"] if a_e else ""
            o[tag + "_rce_elem2"] = a_e["s2"] if a_e else ""
            o[tag + "_dir_s"] = int(bool(row[tag + "_s_dir"]))
            o[tag + "_dir_e"] = int(bool(row[tag + "_e_dir"]))
            if a_s and a_e:
                o[tag + "_gap_rcs_rce"] = a_e["s1"] - a_s["s2"] - 1
                o[tag + "_site"] = a_s["s2"]  # last base of rc(s) = unit 1 end
            elif a_s:
                o[tag + "_gap_rcs_rce"] = ""
                o[tag + "_site"] = a_s["s2"]
            elif a_e:
                o[tag + "_gap_rcs_rce"] = ""
                o[tag + "_site"] = a_e["s1"] - 1
            else:
                o[tag + "_gap_rcs_rce"] = ""
                o[tag + "_site"] = ""
            o[tag + "_call"] = "both" if (a_s and a_e) else ("s_only" if a_s else ("e_only" if a_e else "none"))
        # LSR unit
        site = o["strict_site"] if o["strict_site"] != "" else (o["relaxed_site"] if o["relaxed_site"] != "" else "")
        a0 = int(r["el_ctx_start"])
        l_rows = lsr.get(rec, [])
        if l_rows and site != "":
            g = l_rows[0]
            gs, ge = int(g["ctx_start"]) - a0 + 1, int(g["ctx_end"]) - a0 + 1
            mid = (gs + ge) / 2
            o["lsr_elem"] = "%d-%d(%s)" % (gs, ge, g["strand"])
            o["lsr_unit"] = 1 if mid <= site else 2
            o["lsr_strand"] = g["strand"]
        else:
            o["lsr_elem"] = ""
            o["lsr_unit"] = ""
            o["lsr_strand"] = l_rows[0]["strand"] if l_rows else ""
        out.append(o)
    cols = list(out[0].keys())
    write_tsv(OUT + "/arch_elements.tsv", out, cols)

    # null summaries
    def frac(names, key):
        return sum(1 for k in names if by[k][key]) / max(1, len(names))

    ctrl_names = list(ctl_seq)
    shuf_names = list(shuf)
    summ = []
    for tag in ("strict", "relaxed"):
        for key in ("s_inv", "e_inv", "s_dir", "e_dir"):
            k = "%s_%s" % (tag, key)
            e_n = sum(1 for rec in reps if by[rec][k])
            c_n = sum(1 for x in ctrl_names if by[x][k])
            s_n = sum(1 for x in shuf_names if by[x][k])
            summ.append(dict(setting=tag, arm=key, elements=len(reps), elements_with=e_n, controls=len(ctrl_names), controls_with=c_n,
                             shuffled=len(shuf_names), shuffled_with=s_n,
                             fisher_p_vs_controls=pf(fisher(e_n, len(reps) - e_n, c_n, len(ctrl_names) - c_n))))
        # either arm
        e_n = sum(1 for rec in reps if by[rec][tag + "_s_inv"] or by[rec][tag + "_e_inv"])
        c_n = sum(1 for x in ctrl_names if by[x][tag + "_s_inv"] or by[x][tag + "_e_inv"])
        s_n = sum(1 for x in shuf_names if by[x][tag + "_s_inv"] or by[x][tag + "_e_inv"])
        summ.append(dict(setting=tag, arm="either_inv", elements=len(reps), elements_with=e_n, controls=len(ctrl_names), controls_with=c_n,
                         shuffled=len(shuf_names), shuffled_with=s_n,
                         fisher_p_vs_controls=pf(fisher(e_n, len(reps) - e_n, c_n, len(ctrl_names) - c_n))))
    write_tsv(OUT + "/arch_null_summary.tsv", summ)
    print(open(OUT + "/arch_null_summary.tsv").read())
    # concordance with the 83
    both = sum(1 for o in out if o["in_strict83"] and o["strict_call"] != "none")
    print("83-set elements with a strict arm here:", both, "; arm calls in the other 191:",
          sum(1 for o in out if not o["in_strict83"] and o["strict_call"] != "none"))


# ---------------------------------------------------------------------------------------------- Pfam
def cmd_pfam():
    ensure()
    reps, allrec, ctx, seq = load()
    ids = set()
    for ln in open(INP + "/elements_genes.tsv"):
        f = ln.rstrip("\n").split("\t")
        if f[0] in reps and f[6] == "in_element":
            ids.add(f[1])
    prot = read_fasta(SIDES + "/context_proteins.faa")
    write_fasta(OUT + "/element_proteins.faa", {k: prot[k] for k in ids})
    sh("hmmsearch --cut_ga --cpu %d --domtblout %s/element_pfam.domtbl -o /dev/null /shared/db/pfam/36/Pfam-A.hmm %s/element_proteins.faa"
       % (THREADS, OUT, OUT))
    print("proteins", len(ids))


# ---------------------------------------------------------------------------------------------- step 2: palindromic attP?
PAIR = {("A", "T"), ("T", "A"), ("G", "C"), ("C", "G")}


def pal_metrics(J, centre_lo=42, centre_hi=58):
    """J = 100 nt. For every centre c (J[:c] | J[c:]) pair J[c-1-i] with J[c+i] (Watson-Crick only);
    run = consecutive pairs from the centre, p25 / p50 = pairs formed in the first 25 / 50 positions. best over c by (p25, run)."""
    best = None
    for c in range(centre_lo, centre_hi + 1):
        run, p25, p50, inrun = 0, 0, 0, True
        for i in range(min(c, len(J) - c)):
            ok = (J[c - 1 - i], J[c + i]) in PAIR
            if inrun and ok:
                run += 1
            else:
                inrun = False
            if ok:
                if i < 25:
                    p25 += 1
                p50 += 1
        key = (p25, run, p50)
        if best is None or key > best[0]:
            best = (key, c)
    (p25, run, p50), c = best
    return dict(pal_centre=c, pal_run=run, pal_p25=p25, pal_p50=p50)


def cmd_palin():
    ensure()
    reps, allrec, ctx, seq = load()
    arch = {r["rec"]: r for r in read_tsv(OUT + "/arch_elements.tsv")}
    rnd = random.Random(SEED)
    rows = []
    recs = list(reps)
    for rec in recs:
        s = seq[rec]
        r = reps[rec]
        e50, s50 = s[-50:], s[:50]
        J = e50 + s50
        row = dict(rec=rec, kind="circle_junction_e|s", structure=int(arch[rec]["strict_call"] != "none"),
                   tir=int(arch[rec]["strict_call"] == "both" and arch[rec]["strict_gap_rcs_rce"] not in ("",) and int(arch[rec]["strict_gap_rcs_rce"]) < -1000))
        row.update(pal_metrics(J))
        rows.append(row)
        # the host empty site: left flank last 50 + right flank first 50
        c = ctx[rec]
        a, b = int(r["el_ctx_start"]), int(r["el_ctx_end"])
        Jb = c[a - 51:a - 1] + c[b:b + 50]
        row2 = dict(rec=rec, kind="attB_empty_site", structure=row["structure"], tir=row["tir"])
        row2.update(pal_metrics(Jb))
        rows.append(row2)
        # attL / attR windows (flank | element)
        JL = c[a - 51:a - 1] + c[a - 1:a + 49]
        JR = c[b - 50:b] + c[b:b + 50]
        for k, JJ in (("attL_flank|s", JL), ("attR_e|flank", JR)):
            r3 = dict(rec=rec, kind=k, structure=row["structure"], tir=row["tir"])
            r3.update(pal_metrics(JJ))
            rows.append(r3)
        # null: e of this element with s of 5 other elements (different clusters)
        others = [x for x in recs if reps[x]["cluster"] != r["cluster"]]
        for j in rnd.sample(others, 5):
            Jn = e50 + seq[j][:50]
            r4 = dict(rec=rec, kind="null_e_i|s_j", structure=row["structure"], tir=row["tir"])
            r4.update(pal_metrics(Jn))
            rows.append(r4)
        # null: random 100 nt windows of the element interior (same genome) as a composition null
        for _ in range(5):
            if len(s) > 400:
                x = rnd.randrange(150, len(s) - 250)
                r5 = dict(rec=rec, kind="null_random_window", structure=row["structure"], tir=row["tir"])
                r5.update(pal_metrics(s[x:x + 100]))
                rows.append(r5)
    write_tsv(OUT + "/palindrome_per_junction.tsv", rows)

    def q(v):
        v = sorted(v)
        n = len(v)
        return "%d / %d / %d / %d / %d" % (v[0], v[n // 4], v[n // 2], v[(3 * n) // 4], v[-1])

    summ = []
    kinds = ["circle_junction_e|s", "attB_empty_site", "attL_flank|s", "attR_e|flank", "null_e_i|s_j", "null_random_window"]
    for kind in kinds:
        for grp, filt in (("all", lambda x: True), ("with_structure", lambda x: x["structure"] == 1),
                          ("without_structure", lambda x: x["structure"] == 0), ("TIR_elements", lambda x: x["tir"] == 1)):
            sub = [x for x in rows if x["kind"] == kind and filt(x)]
            if not sub:
                continue
            summ.append(dict(kind=kind, group=grp, n=len(sub), run_min_q1_med_q3_max=q([x["pal_run"] for x in sub]),
                             p25_min_q1_med_q3_max=q([x["pal_p25"] for x in sub]),
                             frac_run_ge8=round(sum(x["pal_run"] >= 8 for x in sub) / len(sub), 3),
                             frac_p25_ge20=round(sum(x["pal_p25"] >= 20 for x in sub) / len(sub), 3),
                             frac_p25_ge16=round(sum(x["pal_p25"] >= 16 for x in sub) / len(sub), 3)))
    write_tsv(OUT + "/palindrome_summary.tsv", summ)
    for x in summ:
        print("\t".join(str(v) for v in x.values()))
    # tests: circle junction with vs without structure; circle junction vs null pairs
    def n_ge(kind, grp, key, thr):
        sub = [x for x in rows if x["kind"] == kind and (grp is None or x["structure"] == grp)]
        return sum(x[key] >= thr for x in sub), len(sub)
    for key, thr in (("pal_p25", 20), ("pal_run", 8)):
        a, na = n_ge("circle_junction_e|s", 1, key, thr)
        b, nb = n_ge("circle_junction_e|s", 0, key, thr)
        c_, nc = n_ge("null_e_i|s_j", None, key, thr)
        print(key, ">=", thr, "with %d/%d without %d/%d null %d/%d" % (a, na, b, nb, c_, nc),
              "p(with vs without)=" + pf(fisher(a, na - a, b, nb - b)), "p(circle all vs null)=" + pf(fisher(a + b, na + nb - a - b, c_, nc - c_)))


# ---------------------------------------------------------------------------------------------- step 3: which unit moves?
def merge_iv(iv, gap=0):
    iv = sorted(iv)
    out = []
    for a, b in iv:
        if out and a <= out[-1][1] + 1 + gap:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def cov_in(merged, a, b):
    """bases of [a, b] covered by merged intervals"""
    t = 0
    for x, y in merged:
        lo, hi = max(a, x), min(b, y)
        if hi >= lo:
            t += hi - lo + 1
    return t


def pseudo_units(n, lsr_span):
    """for an element without the structure: LSR unit = gene span extended to the nearer element end when that is <= 600 nt away"""
    gs, ge = max(1, lsr_span[0]), min(n, lsr_span[1])
    if gs - 1 <= 600 and gs - 1 <= n - ge:
        return (1, ge + 150 if ge + 150 < n else n)
    if n - ge <= 600:
        return (max(1, gs - 150), n)
    return (max(1, gs - 150), min(n, ge + 150))


def cmd_compare():
    ensure()
    reps, allrec, ctx, seq = load()
    arch = {r["rec"]: r for r in read_tsv(OUT + "/arch_elements.tsv")}
    lsr = lsr_rows()
    # LSR proteins of the representatives (one per element: the first in_element row) and all-vs-all identity
    prot = read_fasta(SIDES + "/context_proteins.faa")
    pid2rec = {}
    q = {}
    for rec in reps:
        for g in lsr.get(rec, [])[:1]:
            q[g["protein"]] = prot[g["protein"]]
            pid2rec[g["protein"]] = rec
    write_fasta(TMP + "/lsr.faa", q)
    if not os.path.exists(OUT + "/lsr_allvsall.m8"):
        sh("mmseqs easy-search %s/lsr.faa %s/lsr.faa %s/lsr_allvsall.m8 %s/mm_tmp --min-seq-id 0.3 -c 0.5 --cov-mode 0 -s 7.5 --threads %d "
           "--format-output query,target,fident,qcov,tcov,alnlen" % (TMP, TMP, OUT, TMP, THREADS))
    ident = {}
    for ln in open(OUT + "/lsr_allvsall.m8"):
        a, b, f, qc, tc, al = ln.split("\t")
        ra, rb = pid2rec[a], pid2rec[b]
        if ra != rb:
            ident[(ra, rb)] = max(ident.get((ra, rb), 0), float(f))
    # blastn of every element against all elements
    write_fasta(TMP + "/elems.fa", seq)
    if not os.path.exists(TMP + "/cmp_blast.tsv"):
        sh("makeblastdb -in %s/elems.fa -dbtype nucl -out %s/elemsdb >/dev/null" % (TMP, TMP))
        sh("blastn -task blastn -word_size 9 -dust no -evalue 1e-5 -perc_identity 68 -max_target_seqs 400 -num_threads %d -query %s/elems.fa -db %s/elemsdb "
           "-outfmt '6 qseqid sseqid qstart qend sstart send length pident' -out %s/cmp_blast.tsv" % (THREADS, TMP, TMP, TMP))
    hits = collections.defaultdict(list)
    for ln in open(TMP + "/cmp_blast.tsv"):
        a, b, qs, qe, ss, se, al, pi = ln.split("\t")
        if a == b or int(al) < 50:
            continue
        hits[(a, b)].append((min(int(qs), int(qe)), max(int(qs), int(qe))))
    rnd = random.Random(SEED)
    rows = []
    elem_rows = []
    for A, ar in reps.items():
        n = len(seq[A])
        a = arch[A]
        has = a["strict_call"] != "none"
        # arm block (internal junction block) and the two units
        if has:
            xs = [int(a[k]) for k in ("strict_rcs_elem1", "strict_rcs_elem2", "strict_rce_elem1", "strict_rce_elem2") if a[k] != ""]
            blk = (min(xs), max(xs))
            if a["strict_call"] == "both" and int(a["strict_gap_rcs_rce"]) < -1000:  # TIR element (unit alone): no internal site
                continue
            site = int(a["strict_site"])
            u1, u2 = (1, site), (site + 1, n)
            if a["lsr_unit"] == "":
                continue
            lsr_unit = u1 if a["lsr_unit"] == "1" else u2
            other = u2 if a["lsr_unit"] == "1" else u1
            lu_name = "unit%s" % a["lsr_unit"]
        else:
            if not lsr.get(A):
                continue
            g = lsr[A][0]
            a0 = int(ar["el_ctx_start"])
            span = (int(g["ctx_start"]) - a0 + 1, int(g["ctx_end"]) - a0 + 1)
            lsr_unit = pseudo_units(n, span)
            other = None
            blk = None
            lu_name = "pseudo"
        for B, br in reps.items():
            if B == A or br["cluster"] == ar["cluster"]:
                continue
            iden = ident.get((A, B))
            if iden is None or iden < 0.5 or iden >= 0.95:
                continue
            if (ar["tRNA"] == "" or ar["tRNA"] != br["tRNA"]):
                continue
            hs = hits.get((A, B), [])
            m = merge_iv(hs, gap=30)
            if has:
                # mask the arm block: coverage only counted outside it
                lu = (lsr_unit[0], lsr_unit[1])
                ot = other
                def cov_excl(rng):
                    tot = rng[1] - rng[0] + 1
                    ex = 0
                    a_, b_ = max(rng[0], blk[0]), min(rng[1], blk[1])
                    if b_ >= a_:
                        ex = b_ - a_ + 1
                    c = cov_in(m, rng[0], rng[1])
                    cb = cov_in(m, a_, b_) if b_ >= a_ else 0
                    return (c - cb) / max(1, tot - ex)
                c_l, c_o = cov_excl(lu), cov_excl(ot)
                # breaks: coverage boundaries (excluding sequence ends), tested against the arm block
                brk = []
                for x, y in m:
                    if x > 1:
                        brk.append(x)
                    if y < n:
                        brk.append(y)
                near = any(abs(bk - blk[0]) <= 20 or abs(bk - blk[1]) <= 20 or blk[0] <= bk <= blk[1] for bk in brk)
                # expectation: block of the same length at a uniform position
                bl = blk[1] - blk[0] + 1
                trials, ok = 200, 0
                for _ in range(trials):
                    st = rnd.randrange(1, max(2, n - bl))
                    en = st + bl - 1
                    if any(abs(bk - st) <= 20 or abs(bk - en) <= 20 or st <= bk <= en for bk in brk):
                        ok += 1
                rows.append(dict(A=A, B=B, A_struct=1, tRNA=ar["tRNA"], lsr_ident=round(iden, 3), cov_lsr_unit=round(c_l, 3), cov_other_unit=round(c_o, 3),
                                 n_breaks=len(brk), break_at_block=int(near), null_p_break_at_block=round(ok / trials, 3), lsr_unit=lu_name,
                                 B_struct=int(arch[B]["strict_call"] != "none")))
            else:
                lu = lsr_unit
                rest = [(1, lu[0] - 1), (lu[1] + 1, n)]
                rest_len = sum(max(0, y - x + 1) for x, y in rest)
                if rest_len < 500:
                    continue
                c_l = cov_in(m, lu[0], lu[1]) / (lu[1] - lu[0] + 1)
                c_o = sum(cov_in(m, x, y) for x, y in rest if y >= x) / rest_len
                rows.append(dict(A=A, B=B, A_struct=0, tRNA=ar["tRNA"], lsr_ident=round(iden, 3), cov_lsr_unit=round(c_l, 3), cov_other_unit=round(c_o, 3),
                                 n_breaks="", break_at_block="", null_p_break_at_block="", lsr_unit=lu_name, B_struct=int(arch[B]["strict_call"] != "none")))
    write_tsv(OUT + "/compare_pairs.tsv", rows)
    # summaries per identity bin
    bins = [(0.5, 0.6), (0.6, 0.7), (0.7, 0.8), (0.8, 0.9), (0.9, 0.95)]

    def cat(r):
        l, o = r["cov_lsr_unit"], r["cov_other_unit"]
        if l >= 0.5 and o >= 0.5:
            return "both_conserved"
        if l >= 0.5 and o < 0.2:
            return "lsr_conserved_other_replaced"
        if l < 0.2 and o >= 0.5:
            return "other_conserved_lsr_replaced"
        if l < 0.2 and o < 0.2:
            return "neither"
        return "intermediate"

    summ = []
    for st in (1, 0):
        for lo, hi in bins + [(0.5, 0.95)]:
            sub = [r for r in rows if r["A_struct"] == st and lo <= r["lsr_ident"] < hi]
            c = collections.Counter(cat(r) for r in sub)
            row = dict(A_has_structure=st, ident_bin="%.2f-%.2f" % (lo, hi), pairs=len(sub), elements_A=len({r["A"] for r in sub}))
            for k in ("both_conserved", "lsr_conserved_other_replaced", "other_conserved_lsr_replaced", "neither", "intermediate"):
                row[k] = c.get(k, 0)
            summ.append(row)
    write_tsv(OUT + "/compare_summary.tsv", summ)
    for r in summ:
        print("\t".join(str(v) for v in r.values()))
    # break at the arm block: pair level and element level
    sub = [r for r in rows if r["A_struct"] == 1 and r["n_breaks"] != "" and r["n_breaks"] > 0]
    obs = sum(r["break_at_block"] for r in sub)
    exp = sum(r["null_p_break_at_block"] for r in sub)
    print("pairs with >= 1 coverage break:", len(sub), "break at the block:", obs, "expected under a random block:", round(exp, 1))
    byA = collections.defaultdict(list)
    for r in sub:
        byA[r["A"]].append(r)
    oA = sum(1 for A, v in byA.items() if any(x["break_at_block"] for x in v))
    eA = sum(1 - math.prod(1 - x["null_p_break_at_block"] for x in v) for A, v in byA.items())
    print("elements A:", len(byA), "with a break at the block in >= 1 partner:", oA, "expected:", round(eA, 1))
    # asymmetric pairs only
    asy = [r for r in rows if r["A_struct"] == 1 and cat(r) in ("lsr_conserved_other_replaced", "other_conserved_lsr_replaced")]
    obs2 = sum(r["break_at_block"] for r in asy)
    exp2 = sum(r["null_p_break_at_block"] for r in asy)
    print("asymmetric pairs:", len(asy), "break at the block:", obs2, "expected", round(exp2, 1))
    with open(OUT + "/compare_break_tests.txt", "w") as f:
        f.write("pairs_with_break\t%d\tat_block\t%d\texpected\t%.1f\n" % (len(sub), obs, exp))
        f.write("elements_with_break\t%d\tat_block\t%d\texpected\t%.1f\n" % (len(byA), oA, eA))
        f.write("asymmetric_pairs\t%d\tat_block\t%d\texpected\t%.1f\n" % (len(asy), obs2, exp2))


# ---------------------------------------------------------------------------------------------- step 3b: a unit alone
def cmd_alone():
    ensure()
    reps, allrec, ctx, seq = load()
    arch = {r["rec"]: r for r in read_tsv(OUT + "/arch_elements.tsv")}
    uid2rec = {r["record_uid"]: r["rec"] for r in allrec.values()}
    recs_tsv = {}
    for r in read_tsv(RELDIR + "/complete_indels_ge500bp.tsv"):
        if r["dataset"] == "CPR":
            recs_tsv[r["record_uid"]] = r
    # CPR subject set
    if not os.path.exists(TMP + "/cpr_records.fa"):
        keep = {}
        name, buf = None, []
        def flush():
            if name in recs_tsv:
                keep[name] = "".join(buf)
        for ln in open(RELDIR + "/complete_indels_ge500bp.fna"):
            if ln[0] == ">":
                if name is not None:
                    flush()
                name, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
        flush()
        write_fasta(TMP + "/cpr_records.fa", keep)
        sh("makeblastdb -in %s/cpr_records.fa -dbtype nucl -out %s/cprdb >/dev/null" % (TMP, TMP))
    recseq = read_fasta(TMP + "/cpr_records.fa")
    # unit queries
    units = {}
    for A, a in arch.items():
        if a["strict_call"] == "none" or a["lsr_unit"] == "":
            continue
        n = len(seq[A])
        if a["strict_call"] == "both" and int(a["strict_gap_rcs_rce"]) < -1000:
            continue
        site = int(a["strict_site"])
        u = {1: seq[A][:site], 2: seq[A][site:]}
        k = int(a["lsr_unit"])
        units[A + "|LSRunit"] = u[k]
        units[A + "|other"] = u[3 - k]
    write_fasta(TMP + "/units.fa", units)
    sh("blastn -task blastn -word_size 11 -dust no -evalue 1e-10 -perc_identity 85 -max_target_seqs 2000 -num_threads %d -query %s/units.fa -db %s/cprdb "
       "-outfmt '6 qseqid sseqid qstart qend sstart send length pident' -out %s/alone_blast.tsv" % (THREADS, TMP, TMP, TMP))
    hits = collections.defaultdict(list)
    for ln in open(TMP + "/alone_blast.tsv"):
        q, sj, qs, qe, ss, se, al, pi = ln.split("\t")
        if int(al) < 100:
            continue
        hits[(q, sj)].append((int(qs), int(qe), min(int(ss), int(se)), max(int(ss), int(se))))
    rows = []
    for (q, sj), hs in hits.items():
        A, kind = q.split("|")
        ul = len(units[q])
        rl = len(recseq[sj])
        mq = merge_iv([(h[0], h[1]) for h in hs])
        ms = merge_iv([(h[2], h[3]) for h in hs])
        cu = sum(y - x + 1 for x, y in mq) / ul
        cr = sum(y - x + 1 for x, y in ms) / rl
        sr = uid2rec.get(sj, "")
        ctxrow = recs_tsv[sj]
        if cu >= 0.8 and cr >= 0.8 and rl <= 1.3 * ul:
            cls = "alone"
        elif cu >= 0.8:
            cls = "contained_in_larger"
        elif cr >= 0.8 and ul > 1.3 * rl:
            cls = "record_is_part_of_unit"
        else:
            continue
        rows.append(dict(element=A, unit=kind, unit_len=ul, record=sj, rec_in_set=sr, rec_len=rl, rec_type=ctxrow["type"], rec_class=ctxrow.get("sv_class", ""),
                         same_genome=int(ctxrow["genome_id"] == reps[A]["genome_id"]), cov_unit=round(cu, 2), cov_record=round(cr, 2), cls=cls,
                         rec_genome=ctxrow["genome_id"], self_record=int(sr == A)))
    rows = [r for r in rows if not r["self_record"]]
    write_tsv(OUT + "/alone_hits.tsv", rows)
    for kind in ("LSRunit", "other"):
        for cls in ("alone", "contained_in_larger", "record_is_part_of_unit"):
            sub = [r for r in rows if r["unit"] == kind and r["cls"] == cls]
            print(kind, cls, "pairs", len(sub), "elements", len({r["element"] for r in sub}), "records", len({r["record"] for r in sub}),
                  "same genome", sum(r["same_genome"] for r in sub))
    # unit-alone records not in the element set / which classes
    c = collections.Counter((r["unit"], r["rec_class"], r["rec_in_set"] != "") for r in rows if r["cls"] == "alone")
    print(c)
    # TIR / unit-alone elements inside the set itself
    tir = [A for A, a in arch.items() if a["strict_call"] == "both" and a["strict_gap_rcs_rce"] not in ("",) and int(a["strict_gap_rcs_rce"]) < -1000]
    print("elements that are one TIR-bounded unit:", len(tir), tir)
    write_tsv(OUT + "/alone_tir_elements.tsv", [dict(rec=A, type=reps[A]["type"], element_len=len(seq[A]), tRNA=reps[A]["tRNA"], genome=reps[A]["genome_id"],
                                                      arm_s=arch[A]["strict_s_arm_len"], arm_e=arch[A]["strict_e_arm_len"]) for A in tir],
              cols=["rec", "type", "element_len", "tRNA", "genome", "arm_s", "arm_e"])      # named: an empty set still gets its header (0 such elements among those with >= 3 genes)


# ---------------------------------------------------------------------------------------------- step 4: reads
W = 400          # half window of a junction window
MINSIDE = 200    # bp anchored on each side of the junction
MINID = 0.98
MINREADS = 2

WIN_ORDER = ["attL", "attR", "empty", "internal_ref", "circle_es", "circle_u1", "circle_u2", "u1_absent", "u2_absent",
             "u1_ref_L", "u1_ref_R", "u1_inv_L", "u1_inv_R", "u2_ref_L", "u2_ref_R", "u2_inv_L", "u2_inv_R"]


def parse_arm(v):
    if not v:
        return None
    a, b, c = v.split("|")
    q1, q2 = map(int, a.split("-"))
    s1, s2 = map(int, b.split("-"))
    return dict(q1=q1, q2=q2, s1=s1, s2=s2, pid=float(c))


def real_params(rec, arch, raw):
    """geometry (element coordinates, 1-based closed) of a clean 'both arms' element: s arm [1..As], rc(s) [x1..x2 = site], rc(e) [y1..y2], e arm [Be..n]"""
    a = arch[rec]
    if a["strict_call"] != "both":
        return None
    gap = int(a["strict_gap_rcs_rce"])
    if gap < -10 or gap > 10:
        return None
    ps, pe = parse_arm(raw[rec]["strict_s_inv"]), parse_arm(raw[rec]["strict_e_inv"])
    n = int(a["element_len"])
    return dict(n=n, site=ps["s2"], As=ps["q2"], x1=ps["s1"], x2=ps["s2"], y1=pe["s1"], y2=pe["s2"], Be=pe["q1"], q1s=ps["q1"], pid_s=ps["pid"], pid_e=pe["pid"])


def pseudo_params(n, T, rnd):
    """the geometry of template T (a real element) scaled to an element of length n without the structure: the same relative position of the site,
    the same arm lengths and the same unit-1 / unit-2 inner spans"""
    site = int(round(n * T["site"] / T["n"]))
    dx = T["x2"] - T["x1"]
    dy = T["y2"] - T["y1"]
    de = T["n"] - T["Be"]
    As = T["As"]
    x1 = site - dx
    y1 = site + 1 + (T["y1"] - T["x2"] - 1)
    y2 = y1 + dy
    Be = n - de
    if not (As + 100 < x1 and y2 + 100 < Be):
        return None
    return dict(n=n, site=site, As=As, x1=x1, x2=site, y1=y1, y2=y2, Be=Be, q1s=1, pid_s=0, pid_e=0)


def build_windows(ctxseq, a0, P):
    """Junction windows of all states. Each window = allele[J-left+1 .. J] + allele[J+1 .. J+right] with the junction between them.
    A side that carries an inverted-repeat arm (s, rc(s), e, rc(e); the arm is identical, or its reverse complement is identical, to the arm
    at the other end of the unit) is extended by the arm length, so that a read must be anchored >= 200 bp BEYOND the arm in sequence that
    differs between the alleles (otherwise the inverted allele's junction is the reverse complement of the reference allele's other junction
    over the whole arm and a reference read maps to both: the design flaw of the first version of this script, see the report).
    Returns {name: (sequence, left, right)}; a read counts when its alignment covers window[100 : len - 100] at identity >= MINID."""
    n = P["n"]
    M = 2500
    als = P["As"] - P["q1s"] + 1       # s arm length
    ale = n - P["Be"] + 1              # e arm length
    xl = P["x2"] - P["x1"] + 1         # rc(s) length
    yl = P["y2"] - P["y1"] + 1         # rc(e) length

    def E(a, b):
        return ctxseq[a0 - 1 + a - 1:a0 - 1 + b]

    wins = {}

    def add(name, getter, J, left, right):
        sq = getter(J - left + 1, J) + getter(J + 1, J + right)
        if len(sq) == left + right and "N" not in sq:
            wins[name] = (sq, left, right)

    X = 300
    site = P["site"]
    add("attL", E, 0, X, als + X)
    add("attR", E, n, ale + X, X)
    emp = E(-X + 1, 0) + E(n + 1, n + X)
    wins["empty"] = (emp, X, X)
    add("internal_ref", E, site, xl + X, yl + X)
    wins["circle_es"] = (E(n - ale - X + 1, n) + E(1, als + X), ale + X, als + X)
    wins["circle_u1"] = (E(site - xl - X + 1, site) + E(1, als + X), xl + X, als + X)
    wins["circle_u2"] = (E(n - ale - X + 1, n) + E(site + 1, site + yl + X), ale + X, yl + X)
    wins["u1_absent"] = (E(-X + 1, 0) + E(site + 1, site + yl + X), X, yl + X)
    wins["u2_absent"] = (E(site - xl - X + 1, site) + E(n + 1, n + X), xl + X, X)
    for u, (A, B, la, ra) in (("u1", (P["As"], P["x1"] - 1, als, xl)), ("u2", (P["y2"], P["Be"] - 1, yl, ale))):
        if B <= A + 20:
            continue
        # reference allele: junction L = (left arm | interior start), junction R = (interior end | right arm)
        add(u + "_ref_L", E, A, la + X, X)
        add(u + "_ref_R", E, B, X, ra + X)
        alle = E(-M + 1, A) + rc(E(A + 1, B)) + E(B + 1, n + M)

        def AE(a, b, alle=alle):  # alle[0] = element position -M+1
            return alle[a + M - 1:b + M]
        add(u + "_inv_L", AE, A, la + X, X)
        add(u + "_inv_R", AE, B, X, ra + X)
    return wins


def read_task(args):
    """one element: fetch reads, align to the junction windows, classify; also align to the whole ctx (reads spanning the internal site / the element)"""
    import mappy
    import pysam
    tag, rec, label, genome_fa, contig, vcf_pos, vcf_end, typ, side, ctxseq, a0, b0, P, sets = args
    bam_path = genome_fa[:-3] + ".nc.bam"
    reads = {}
    if sets and "reads" in sets:
        reads = sets["reads"]
    else:
        bam = pysam.AlignmentFile(bam_path, "rb")
        regs = [(vcf_pos - 301, vcf_pos + 300), (vcf_end - 301, vcf_end + 300)]
        in_ref = typ == "DEL" or (typ == "REP" and side == "removed")
        if in_ref and vcf_end - vcf_pos < 60000:
            regs.append((vcf_pos - 1, vcf_end))
        for a, b in regs:
            for r in bam.fetch(contig, max(0, a), b):
                if r.is_secondary or r.is_supplementary or r.query_sequence is None:
                    continue
                reads[r.query_name] = r.query_sequence
    wins = build_windows(ctxseq, a0, P)
    wdir = TMP + "/reads_" + tag
    os.makedirs(wdir, exist_ok=True)
    write_fasta(wdir + "/windows.fa", {k: v[0] for k, v in wins.items()})
    al = mappy.Aligner(wdir + "/windows.fa", preset="map-hifi", k=15, w=10, best_n=60)
    ctxal = mappy.Aligner(seq=ctxseq, preset="map-hifi", best_n=5)
    ev = {k: [] for k in wins}
    amb = collections.Counter()
    n1k, nwhole = [], []
    site_abs = a0 - 1 + P["site"]
    for name, sq in reads.items():
        hits = list(al.map(sq))
        passed = {}
        for wn, (wseq, le, ri) in wins.items():
            best = None
            for h in hits:
                if h.ctg != wn:
                    continue
                ident = 1 - h.NM / max(1, h.blen)
                if h.r_st <= 100 and h.r_en >= len(wseq) - 100 and ident >= MINID:
                    span = h.r_en - h.r_st
                    if best is None or span > best[0]:
                        best = (span, h, ident)
            if best:
                passed[wn] = best
        if len(passed) > 1:
            # a read that spans several windows: allowed only for windows that are the same junction type in the same orientation
            # (e.g. attL and u1_ref_L share the junction side only through an arm; keep the read for every window it fully spans and report it)
            for wn in passed:
                amb[wn] += 1
        for wn, (span, h, ident) in passed.items():
            ev[wn].append(dict(read=name, read_len=len(sq), q_st=h.q_st, q_en=h.q_en, r_st=h.r_st, r_en=h.r_en, strand=h.strand, ident=round(ident, 4),
                               also=";".join(sorted(x for x in passed if x != wn))))
        for h in ctxal.map(sq):
            ident = 1 - h.NM / max(1, h.blen)
            if ident < MINID:
                continue
            if h.r_st <= site_abs - 1000 and h.r_en >= site_abs + 1000:
                n1k.append(dict(read=name, read_len=len(sq), q_st=h.q_st, q_en=h.q_en, r_st=h.r_st, r_en=h.r_en, strand=h.strand, ident=round(ident, 4)))
            if h.r_st <= a0 - 1 - 200 and h.r_en >= b0 + 200:
                nwhole.append(dict(read=name, read_len=len(sq), q_st=h.q_st, q_en=h.q_en, r_st=h.r_st, r_en=h.r_en, strand=h.strand, ident=round(ident, 4)))
    # cross-talk of the windows themselves: does the sequence of window X pass the span rule for another window Y?
    cross = []
    for wn, (wseq, le, ri) in wins.items():
        for h in al.map(wseq):
            if h.ctg == wn:
                continue
            ident = 1 - h.NM / max(1, h.blen)
            wl = len(wins[h.ctg][0])
            if h.r_st <= 100 and h.r_en >= wl - 100 and ident >= MINID:
                cross.append((wn, h.ctg))
    return dict(tag=tag, rec=rec, label=label, n_reads=len(reads), windows=list(wins), ev=ev, n1k=n1k, nwhole=nwhole, P=P, cross=cross,
                win_len={k: [len(v[0]), v[1], v[2]] for k, v in wins.items()})


def choose_controls(reps, arch, seq, structured, k=30):
    rnd = random.Random(SEED)
    nos = [r for r in reps if arch[r]["strict_call"] == "none" and arch[r]["relaxed_call"] == "none" and len(seq[r]) >= 3000]
    rnd.shuffle(nos)
    return nos[:k]


def cmd_reads():
    ensure()
    reps, allrec, ctx, seq = load()
    arch = {r["rec"]: r for r in read_tsv(OUT + "/arch_elements.tsv")}
    raw = {r["rec"]: r for r in read_tsv(OUT + "/arms_raw_all.tsv")}
    rnd = random.Random(SEED)
    jobs = []
    untested = []
    templates = []
    for rec in reps:
        if arch[rec]["strict_call"] == "none":
            continue
        P = real_params(rec, arch, raw)
        if P is None:
            untested.append((rec, arch[rec]["strict_call"], arch[rec]["strict_gap_rcs_rce"]))
            continue
        templates.append(P)
        jobs.append(("S_" + rec, rec, "structure"))
    ctl = choose_controls(reps, arch, seq, None)
    cjobs = []
    for rec in ctl:
        n = len(seq[rec])
        P = None
        for _ in range(50):
            T = rnd.choice(templates)
            P = pseudo_params(n, T, rnd)
            if P:
                break
        if P is None:
            continue
        cjobs.append(("C_" + rec, rec, "control", P))
    args = []
    for tag, rec, label in jobs:
        r = reps[rec]
        args.append((tag, rec, label, r["genome_fasta"], r["contig"], int(r["vcf_pos"]), int(r["vcf_end"]), r["type"], r["side"], ctx[rec],
                     int(r["el_ctx_start"]), int(r["el_ctx_end"]), real_params(rec, arch, raw), None))
    for tag, rec, label, P in cjobs:
        r = reps[rec]
        args.append((tag, rec, label, r["genome_fasta"], r["contig"], int(r["vcf_pos"]), int(r["vcf_end"]), r["type"], r["side"], ctx[rec],
                     int(r["el_ctx_start"]), int(r["el_ctx_end"]), P, None))
    if os.environ.get("LIMIT"):
        args = args[:int(os.environ["LIMIT"])]
    print("structure elements tested:", len(jobs), " untested (partial arms / TIR):", len(untested), " controls:", len(cjobs), flush=True)
    import json
    with Pool(THREADS) as p:
        res = []
        for i, r in enumerate(p.imap_unordered(read_task, args, chunksize=1)):
            res.append(r)
            if i % 10 == 0:
                print("done", i + 1, "/", len(args), flush=True)
    json.dump(res, open(OUT + "/reads_raw.json", "w"))
    write_tsv(OUT + "/reads_untested_elements.tsv", [dict(rec=a, strict_call=b, gap=c) for a, b, c in untested])
    reads_tables(res, reps)


def reads_tables(res, reps):
    rows = []
    for r in res:
        row = dict(tag=r["tag"], rec=r["rec"], group=r["label"], type=reps[r["rec"]]["type"], genome=reps[r["rec"]]["genome_id"], cluster=reps[r["rec"]]["cluster"],
                   tRNA=reps[r["rec"]]["tRNA"], n_reads_fetched=r["n_reads"])
        for w in WIN_ORDER:
            ev = r["ev"].get(w)
            row[w] = "" if ev is None else len(ev)
        row["span_site_1kb"] = len(r["n1k"])
        row["span_whole_element"] = len(r["nwhole"])
        rows.append(row)
    write_tsv(OUT + "/reads_counts.tsv", rows, list(rows[0].keys()))


# ---------------------------------------------------------------------------------------------- step 4 summary
def cmd_rsum():
    import json
    ensure()
    reps, allrec, ctx, seq = load()
    arch = {r["rec"]: r for r in read_tsv(OUT + "/arch_elements.tsv")}
    res = json.load(open(OUT + "/reads_raw.json"))
    rows = []
    for r in res:
        rec = r["rec"]
        ev = r["ev"]
        a = arch[rec]
        row = dict(rec=rec, group=r["label"], type=reps[rec]["type"], genome=reps[rec]["genome_id"], cluster=reps[rec]["cluster"], tRNA=reps[rec]["tRNA"],
                   lsr_unit=a["lsr_unit"] if r["label"] == "structure" else "pseudo", n_reads=r["n_reads"])
        for u in ("u1", "u2"):
            L = {x["read"] for x in ev.get(u + "_inv_L", [])}
            R = {x["read"] for x in ev.get(u + "_inv_R", [])}
            rl, rr = len(ev.get(u + "_ref_L", [])), len(ev.get(u + "_ref_R", []))
            row[u + "_inv_L"], row[u + "_inv_R"], row[u + "_ref_L"], row[u + "_ref_R"] = len(L), len(R), rl, rr
            row[u + "_inv_both_junctions_same_read"] = len(L & R)
            row[u + "_inv_frac"] = round((len(L) + len(R)) / max(1, len(L) + len(R) + rl + rr), 3)
            row[u + "_inv_present_either"] = int(len(L) >= MINREADS or len(R) >= MINREADS)
            row[u + "_inv_present_both"] = int(len(L) >= MINREADS and len(R) >= MINREADS)
        for w in ("attL", "attR", "empty", "internal_ref", "circle_es", "circle_u1", "circle_u2", "u1_absent", "u2_absent"):
            row[w] = len(ev.get(w, [])) if w in ev else ""
        row["span_site_1kb"] = len(r["n1k"])
        row["span_whole_element"] = len(r["nwhole"])
        rows.append(row)
    write_tsv(OUT + "/reads_per_element.tsv", rows)
    st = [x for x in rows if x["group"] == "structure"]
    ct = [x for x in rows if x["group"] == "control"]
    out = []

    def line(msg):
        print(msg)
        out.append(msg)

    line("structure elements tested: %d (genomes %d, clusters %d); controls %d" % (len(st), len({x["genome"] for x in st}), len({x["cluster"] for x in st}), len(ct)))
    for role, f in (("LSR unit", lambda x, u: x["lsr_unit"] == u[1]), ("cargo unit (no LSR)", lambda x, u: x["lsr_unit"] != "" and x["lsr_unit"] != u[1])):
        n = e = b = 0
        cl_e, cl_n = set(), set()
        for x in st:
            for u in ("u1", "u2"):
                if f(x, u):
                    n += 1
                    cl_n.add(x["cluster"])
                    if x[u + "_inv_present_either"]:
                        e += 1
                        cl_e.add(x["cluster"])
                    if x[u + "_inv_present_both"]:
                        b += 1
        line("role %-22s units %d (clusters %d): inverted allele present (>= 2 reads at either junction) %d (clusters %d); at both junctions %d" % (role, n, len(cl_n), e, len(cl_e), b))
    n = sum(1 for x in ct for u in ("u1", "u2"))
    e = sum(x[u + "_inv_present_either"] for x in ct for u in ("u1", "u2"))
    line("pseudo units (controls) %d: inverted allele present %d; reads at the pseudo inverted junctions %d" % (n, e, sum(x[u + "_inv_L"] + x[u + "_inv_R"] for x in ct for u in ("u1", "u2"))))
    # fraction inverted among spanning reads for units with the allele
    fr = [x[u + "_inv_frac"] for x in st for u in ("u1", "u2") if x[u + "_inv_present_either"]]
    fr.sort()
    if fr:
        line("inverted fraction (inv / (inv + ref) reads at both junctions) among units with the allele: n %d, quartiles %.2f / %.2f / %.2f, min %.2f max %.2f" % (len(fr), fr[len(fr) // 4], fr[len(fr) // 2], fr[3 * len(fr) // 4], fr[0], fr[-1]))
    # state table: elements with >= 2 reads
    for w in ("attL", "attR", "empty", "internal_ref", "circle_es", "circle_u1", "circle_u2", "u1_absent", "u2_absent", "span_site_1kb", "span_whole_element"):
        for grp, sub in (("structure", st), ("control", ct)):
            v = [x[w] for x in sub if x[w] != ""]
            line("state %-18s %-9s elements %d: >= 2 reads %d; exactly 1 read %d; reads total %d" % (w, grp, len(v), sum(a >= 2 for a in v), sum(a == 1 for a in v), sum(v)))
    # power: units with reference-allele reads at both junctions; upper 95 % bound of the inverted fraction when 0 inverted reads were seen (n = the smaller of ref_L, ref_R)
    for role, f in (("LSR unit", lambda x, u: x["lsr_unit"] == u[1]), ("cargo unit", lambda x, u: x["lsr_unit"] != "" and x["lsr_unit"] != u[1])):
        ns = []
        for x in st:
            for u in ("u1", "u2"):
                if f(x, u) and x[u + "_inv_L"] == 0 and x[u + "_inv_R"] == 0:
                    n_ = min(x[u + "_ref_L"], x[u + "_ref_R"])
                    ns.append(n_)
        big = sorted(n_ for n_ in ns if n_ >= 5)
        bound = sorted(1 - 0.05 ** (1.0 / n_) for n_ in big)
        line("power %s: units with 0 inverted reads %d; with >= 5 reference reads at both junctions %d (>= 10: %d); upper 95%% bound of the inverted fraction: median %.2f, best %.2f" % (
            role, len(ns), len(big), sum(n_ >= 10 for n_ in ns), bound[len(bound) // 2] if bound else float("nan"), bound[0] if bound else float("nan")))
    # by type
    for t in ("INS", "DEL", "REP"):
        sub = [x for x in st if x["type"] == t]
        line("type %s: elements %d, with inverted cargo or any unit allele %d" % (t, len(sub), sum(1 for x in sub if x["u1_inv_present_either"] or x["u2_inv_present_either"])))
    open(OUT + "/reads_summary.txt", "w").write("\n".join(out) + "\n")


# ---------------------------------------------------------------------------------------------- positive control: simulated alleles
def sim_reads(allele, lo, hi, nreads, rnd, err=0.004):
    """HiFi-like reads (6-12 kb, substitutions / indels at rate err) from allele, start uniform in [lo, hi]"""
    out = {}
    for i in range(nreads):
        L = min(rnd.randint(6000, 12000), len(allele))
        a, b = max(0, lo - L // 2), min(len(allele) - L, hi)
        st = rnd.randint(min(a, b), max(a, b)) if len(allele) > L else 0
        sq = list(allele[st:st + L])
        res = []
        for ch in sq:
            u = rnd.random()
            if u < err * 0.5:
                res.append(rnd.choice("ACGT"))
            elif u < err * 0.75:
                continue
            elif u < err:
                res.append(ch)
                res.append(rnd.choice("ACGT"))
            else:
                res.append(ch)
        r = "".join(res)
        if rnd.random() < 0.5:
            r = rc(r)
        out["sim%d" % i] = r
    return out


def cmd_simtest():
    """Sensitivity and specificity of the junction windows on simulated alleles: reference allele, unit-1-inverted, unit-2-inverted, unit absent, circle."""
    ensure()
    reps, allrec, ctx, seq = load()
    arch = {r["rec"]: r for r in read_tsv(OUT + "/arch_elements.tsv")}
    raw = {r["rec"]: r for r in read_tsv(OUT + "/arms_raw_all.tsv")}
    rnd = random.Random(SEED)
    recs = []
    for rec in reps:
        P = real_params(rec, arch, raw)
        if P and P["n"] <= 9000 and P["x1"] - P["As"] > 600 and P["Be"] - P["y2"] > 600:
            recs.append(rec)
    recs = rnd.sample(recs, min(10, len(recs)))
    args, meta = [], []
    for rec in recs:
        P = real_params(rec, arch, raw)
        r = reps[rec]
        a0, b0 = int(r["el_ctx_start"]), int(r["el_ctx_end"])
        c = ctx[rec]
        n = P["n"]
        site = P["site"]

        def Eg(a, b):
            return c[a0 - 1 + a - 1:a0 - 1 + b]
        alleles = {}
        alleles["ref"] = c
        A1, B1 = P["As"], P["x1"] - 1
        A2, B2 = P["y2"], P["Be"] - 1
        alleles["inv_u1"] = c[:a0 - 1 + A1] + rc(Eg(A1 + 1, B1)) + c[a0 - 1 + B1:]
        alleles["inv_u2"] = c[:a0 - 1 + A2] + rc(Eg(A2 + 1, B2)) + c[a0 - 1 + B2:]
        alleles["u1_absent"] = c[:a0 - 1] + Eg(site + 1, n) + c[b0:]
        alleles["u2_absent"] = c[:a0 - 1] + Eg(1, site) + c[b0:]
        alleles["circle"] = Eg(1, n) * 3
        for k, al in alleles.items():
            if k == "circle":
                reads = sim_reads(al, 0, len(al) - 9000, 12, rnd)
            else:
                reads = sim_reads(al, a0 - 1 + site - 3000, a0 - 1 + site + 3000, 12, rnd)
            args.append(("SIM_%s_%s" % (rec, k), rec, k, r["genome_fasta"], r["contig"], 0, 0, r["type"], r["side"], c, a0, b0, P, {"reads": reads}))
    with Pool(THREADS) as p:
        res = p.map(read_task, args)
    rows = []
    for r in res:
        row = dict(tag=r["tag"], allele=r["label"], n_reads=r["n_reads"])
        for w in WIN_ORDER:
            row[w] = len(r["ev"][w]) if w in r["ev"] else ""
        rows.append(row)
    write_tsv(OUT + "/simtest_counts.tsv", rows)
    for al in ("ref", "inv_u1", "inv_u2", "u1_absent", "u2_absent", "circle"):
        sub = [x for x in rows if x["allele"] == al]
        tot = {w: sum(int(x[w]) for x in sub if x[w] != "") for w in WIN_ORDER}
        print(al, "reads", sum(x["n_reads"] for x in sub), {w: v for w, v in tot.items() if v})


# ---------------------------------------------------------------------------------------------- step 1b: units, orientation, gene content
def trna_side(reps):
    """for every element: the tRNA of the empty site that carries the element's tRNA name nearest to the junction: strand ('+' / '-') and side
    (L = tRNA in the left flank, R = in the right flank; the empty window is 300 + 300 nt around the junction)"""
    em = collections.defaultdict(list)
    for r in read_tsv(SIDES + "/empty_trna.tsv"):
        em[r["rec"]].append(r)
    out = {}
    for rec, r in reps.items():
        nm = r["tRNA"]
        best = None
        for t in em.get(rec, []):
            if "tRNA-%s(%s)" % (t["type"], t["anticodon"]) != nm:
                continue
            b, e = int(t["begin"]), int(t["end"])
            d = min(abs(b - 300.5), abs(e - 300.5))
            if best is None or d < best[0]:
                best = (d, "+" if b < e else "-", "L" if max(b, e) <= 330 else "R")
        out[rec] = (best[1], best[2]) if best else ("", "")
    return out


def cmd_units():
    ensure()
    reps, allrec, ctx, seq = load()
    arch = {r["rec"]: r for r in read_tsv(OUT + "/arch_elements.tsv")}
    genes = collections.defaultdict(list)
    for r in read_tsv(INP + "/elements_genes.tsv"):
        if r["place"] == "in_element" and r["rec"] in reps:
            genes[r["rec"]].append(r)
    pf_ = collections.defaultdict(dict)
    if os.path.exists(OUT + "/element_pfam.domtbl"):
        for ln in open(OUT + "/element_pfam.domtbl"):
            if ln[0] == "#":
                continue
            f = ln.split()
            pr, dn, acc = f[0], f[3], f[4]
            if pr not in pf_ or float(f[7]) > pf_[pr][1]:
                pf_[pr] = (dn, float(f[7]))
    ts = trna_side(reps)
    rows = []
    for rec, a in arch.items():
        if a["strict_call"] == "none":
            continue
        r = reps[rec]
        n = int(a["element_len"])
        a0 = int(r["el_ctx_start"])
        if a["strict_call"] == "both" and a["strict_gap_rcs_rce"] != "" and int(a["strict_gap_rcs_rce"]) < -1000:
            kind = "TIR_unit_alone"
            site = None
        else:
            kind = "two_units" if a["strict_call"] == "both" else a["strict_call"]
            site = int(a["strict_site"]) if a["strict_site"] != "" else None
        row = dict(rec=rec, type=r["type"], kind=kind, element_len=n, tRNA=r["tRNA"], tRNA_strand_ctx=ts[rec][0], tRNA_side=ts[rec][1], site=site if site else "")
        u = {1: [], 2: []}
        if site:
            row["unit1_size"], row["unit2_size"] = site, n - site
            for g in genes[rec]:
                gs, ge = int(g["ctx_start"]) - a0 + 1, int(g["ctx_end"]) - a0 + 1
                mid = (gs + ge) / 2
                k = 1 if mid <= site else 2
                dom = pf_.get(g["protein"], ("", 0))[0]
                u[k].append("%s%s%s" % (g["protein"].split("_")[-1], ("[LSR]" if g["is_lsr"] == "1" else ""), ("(" + dom + ")" if dom else "")))
            row["unit1_genes"] = ";".join(u[1])
            row["unit2_genes"] = ";".join(u[2])
            row["unit1_n_genes"], row["unit2_n_genes"] = len(u[1]), len(u[2])
            row["lsr_unit"] = a["lsr_unit"]
            row["lsr_strand_ctx"] = a["lsr_strand"]
            if a["lsr_unit"] != "" and ts[rec][0]:
                row["lsr_vs_tRNA_sense"] = "same" if a["lsr_strand"] == ts[rec][0] else "opposite"
                adj = 1 if ts[rec][1] == "L" else 2
                row["lsr_unit_adjacent_to_tRNA"] = int(int(a["lsr_unit"]) == adj)
            if a["lsr_unit"] != "":
                k = int(a["lsr_unit"])
                row["lsr_unit_size"] = site if k == 1 else n - site
                row["other_unit_size"] = (n - site) if k == 1 else site
                # LSR direction relative to the internal site: start codon side
                g0 = [g for g in genes[rec] if g["is_lsr"] == "1"]
                if g0:
                    g = g0[0]
                    gs, ge = int(g["ctx_start"]) - a0 + 1, int(g["ctx_end"]) - a0 + 1
                    start_pos = ge if g["strand"] == "-" else gs
                    stop_pos = gs if g["strand"] == "-" else ge
                    row["lsr_start_codon_dist_to_site"] = abs(start_pos - site)
                    row["lsr_points_away_from_site"] = int(abs(stop_pos - site) > abs(start_pos - site))
                    row["lsr_stop_beyond_element_end_nt"] = max(0, 1 - stop_pos) if k == 1 else max(0, stop_pos - n)
        rows.append(row)
    cols = []
    for r in rows:
        for c in r:
            if c not in cols:
                cols.append(c)
    write_tsv(OUT + "/units.tsv", rows, cols)
    two = [r for r in rows if r["kind"] == "two_units" and r.get("lsr_unit", "") != ""]

    def q(v):
        v = sorted(v)
        return "n %d, min %d, q1 %d, median %d, q3 %d, max %d" % (len(v), v[0], v[len(v) // 4], v[len(v) // 2], v[(3 * len(v)) // 4], v[-1])

    out = []
    out.append("two-unit elements with an LSR gene: %d" % len(two))
    out.append("LSR unit size: " + q([r["lsr_unit_size"] for r in two]))
    out.append("other unit size: " + q([r["other_unit_size"] for r in two]))
    out.append("LSR unit = unit 1 (element-start side): %d; unit 2: %d" % (sum(r["lsr_unit"] == "1" for r in two), sum(r["lsr_unit"] == "2" for r in two)))
    out.append("LSR strand in ctx by unit: " + str(collections.Counter((r["lsr_unit"], r["lsr_strand_ctx"]) for r in two)))
    out.append("LSR points away from the internal site (start codon nearer to the site than the stop): %d / %d" % (sum(int(r.get("lsr_points_away_from_site", 0)) for r in two), len(two)))
    out.append("LSR start codon distance to the internal site: " + q([r["lsr_start_codon_dist_to_site"] for r in two if "lsr_start_codon_dist_to_site" in r]))
    sb = [r["lsr_stop_beyond_element_end_nt"] for r in two if "lsr_stop_beyond_element_end_nt" in r]
    out.append("LSR stop codon beyond the nearer element end (nt; 0 = inside): " + q(sb) + "; elements with overhang > 0: %d" % sum(x > 0 for x in sb))
    tt = [r for r in two if r.get("lsr_vs_tRNA_sense")]
    out.append("LSR strand vs tRNA sense: " + str(collections.Counter(r["lsr_vs_tRNA_sense"] for r in tt)) + "; LSR unit adjacent to the tRNA: " +
               str(collections.Counter(r["lsr_unit_adjacent_to_tRNA"] for r in tt)))
    # gene content
    def pfam_count(key_units):
        c = collections.Counter()
        for r in two:
            for g in r[key_units].split(";"):
                m = re.search(r"\((.+)\)", g)
                if m:
                    c[m.group(1)] += 1
        return c
    cl, co = collections.Counter(), collections.Counter()
    ng_l, ng_o = [], []
    for r in two:
        k = r["lsr_unit"]
        lu = r["unit%s_genes" % k]
        ou = r["unit%s_genes" % (3 - int(k))]
        ng_l.append(len([x for x in lu.split(";") if x]))
        ng_o.append(len([x for x in ou.split(";") if x]))
        for g in lu.split(";"):
            m = re.search(r"\((.+)\)", g)
            if m:
                cl[m.group(1)] += 1
        for g in ou.split(";"):
            m = re.search(r"\((.+)\)", g)
            if m:
                co[m.group(1)] += 1
    out.append("genes per LSR unit: " + q(ng_l) + "; genes per other unit: " + q(ng_o))
    out.append("Pfam in LSR units (domain: elements): " + ", ".join("%s %d" % kv for kv in cl.most_common(12)))
    out.append("Pfam in other units (domain: elements): " + ", ".join("%s %d" % kv for kv in co.most_common(25)))
    # nearest cargo gene to the internal site: Pfam, strand relative to the site (outward = start codon nearer to the site than the stop)
    nb = []
    for r in two:
        rec = r["rec"]
        a0 = int(reps[rec]["el_ctx_start"])
        site = int(r["site"])
        k = int(r["lsr_unit"])
        best = None
        for g in genes[rec]:
            if g["is_lsr"] == "1":
                continue
            gs, ge = int(g["ctx_start"]) - a0 + 1, int(g["ctx_end"]) - a0 + 1
            if (1 if (gs + ge) / 2 <= site else 2) == k:
                continue
            d = min(abs(gs - site), abs(ge - site)) if not (gs <= site <= ge) else 0
            if best is None or d < best[0]:
                start_pos = ge if g["strand"] == "-" else gs
                stop_pos = gs if g["strand"] == "-" else ge
                best = (d, pf_.get(g["protein"], ("", 0))[0], int(abs(stop_pos - site) > abs(start_pos - site)))
        if best:
            nb.append(best)
    out.append("nearest cargo gene to the internal site: distance " + q([b[0] for b in nb]) + "; Pfam " + str(collections.Counter(b[1] for b in nb).most_common(8)) +
               "; start codon nearer the site than the stop (outward, divergent from the site): %d / %d" % (sum(b[2] for b in nb), len(nb)))
    # the cargo unit carries which proportion of elements with an LSR-less unit (no gene at all)
    out.append("other units with 0 genes: %d" % sum(1 for x in ng_o if x == 0))
    for ln in out:
        print(ln)
    open(OUT + "/units_summary.txt", "w").write("\n".join(out) + "\n")


# ---------------------------------------------------------------------------------------------- step 6: distribution
def parse_newick(txt):
    """minimal newick: returns (children dict, parent dict, length dict, names of tips, root id)"""
    txt = txt.strip().rstrip(";")
    ch, par, ln, name = {}, {}, {}, {}
    stack = []
    cur = None
    nid = 0
    i = 0
    tok = ""

    def newnode():
        nonlocal nid
        nid += 1
        ch[nid] = []
        return nid
    root = newnode()
    cur = root
    stack = [root]
    buf = ""
    i = 0
    n = len(txt)
    while i < n:
        c = txt[i]
        if c == "(":
            k = newnode()
            ch[cur].append(k)
            par[k] = cur
            stack.append(k)
            cur = k
            i += 1
        elif c == ",":
            cur = stack[-1]
            cur = par[cur]
            k = newnode()
            ch[cur].append(k)
            par[k] = cur
            stack[-1] = k
            cur = k
            i += 1
        elif c == ")":
            stack.pop()
            cur = stack[-1]
            i += 1
            # label / support and length of the closed node follow
            j = i
            while j < n and txt[j] not in ",)(;":
                j += 1
            lab = txt[i:j]
            i = j
            if ":" in lab:
                a, b = lab.split(":")
                ln[cur] = float(b)
            # internal label ignored
        else:
            j = i
            while j < n and txt[j] not in ",)(;":
                j += 1
            lab = txt[i:j]
            i = j
            if ":" in lab:
                a, b = lab.split(":")
                name[cur] = a
                ln[cur] = float(b)
            else:
                name[cur] = lab
    return ch, par, ln, name, root


def fitch(ch, root, state, names):
    """Fitch parsimony steps; state: tip name -> 0/1 (tips without a state are ignored)"""
    steps = 0

    def rec(v):
        nonlocal steps
        if not ch[v]:
            t = names.get(v)
            return {state[t]} if t in state else None
        sets = [x for x in (rec(c) for c in ch[v]) if x is not None]
        if not sets:
            return None
        inter = set.intersection(*sets)
        if inter:
            return inter
        steps += 1
        return set.union(*sets)
    import sys as _s
    _s.setrecursionlimit(10000)
    rec(root)
    return steps


def cmd_distrib():
    ensure()
    reps, allrec, ctx, seq = load()
    arch = {r["rec"]: r for r in read_tsv(OUT + "/arch_elements.tsv")}
    lsr = lsr_rows()
    ev = {r["protein"]: r for r in read_tsv(TREE + "/lsr_events.tsv")}
    ch, par, ln, names, root = parse_newick(open(TREE + "/lsr_tree.rooted.nwk").read())
    tips = {v: nm for v, nm in names.items() if not ch[v]}
    tipset = set(tips.values())
    st = collections.defaultdict(list)
    n_map = 0
    for rec, r in reps.items():
        if not lsr.get(rec):
            continue
        prot = lsr[rec][0]["protein"]
        t = ev.get(prot, {}).get("tip", prot)
        if t in tipset:
            st[t].append(int(arch[rec]["strict_call"] != "none"))
            n_map += 1
    state = {t: int(any(v)) for t, v in st.items()}
    state_all = {t: int(all(v)) for t, v in st.items()}
    steps = fitch(ch, root, state, names)
    rnd = random.Random(SEED)
    keys = list(state)
    vals = [state[k] for k in keys]
    null = []
    for _ in range(2000):
        rnd.shuffle(vals)
        null.append(fitch(ch, root, dict(zip(keys, vals)), names))
    p = (1 + sum(x <= steps for x in null)) / (1 + len(null))
    n1 = sum(vals)
    out = []
    out.append("LSR tips with an element of the 274: %d (elements mapped %d); tips with the structure %d; tips with mixed elements %d" % (len(state), n_map, n1, sum(1 for t in st if len(set(st[t])) > 1)))
    out.append("Fitch parsimony steps of the structure state on the existing rooted tree: %d; null (state shuffled over the same tips, 2000): mean %.1f, min %d; p(<=) = %.4f" % (steps, sum(null) / len(null), min(null), p))
    # pure clades: maximal subtrees whose tips (with a state) all have the structure
    def tips_of(v):
        if not ch[v]:
            return [names[v]] if names.get(v) in state else []
        r = []
        for c in ch[v]:
            r += tips_of(c)
        return r
    pure = []
    def walk(v):
        t = tips_of(v)
        if len(t) >= 2 and all(state[x] for x in t):
            pure.append(len(t))
            return
        for c in ch[v]:
            walk(c)
    import sys as _s
    _s.setrecursionlimit(10000)
    walk(root)
    out.append("maximal pure-structure clades with >= 2 tips: %d, sizes %s; structure tips outside such clades: %d" % (len(pure), sorted(pure, reverse=True), n1 - sum(pure)))
    # distribution tables
    rows = []
    for rec, r in reps.items():
        a = arch[rec]
        rows.append(dict(rec=rec, has_structure=int(a["strict_call"] != "none"), tRNA=r["tRNA"] or "none", habitat=r["habitat"], tax_class=r["tax_class"],
                         genome=r["genome_id"], cluster=r["cluster"], loot=int(int(r["n_loot_ga_in_element"] or 0) > 0), type=r["type"]))
    write_tsv(OUT + "/distribution_per_element.tsv", rows)

    def tab(key, top=12):
        c, cs = collections.Counter(), collections.Counter()
        for x in rows:
            c[x[key]] += 1
            cs[x[key]] += x["has_structure"]
        tot, tots = len(rows), sum(cs.values())
        res = []
        for k, v in sorted(c.items(), key=lambda kv: -kv[1])[:top]:
            a, b = cs[k], v - cs[k]
            res.append((k, v, a, round(a / v, 2), pf(fisher(a, b, tots - a, tot - v - (tots - a)))))
        return res
    tabs = {}
    for key in ("tRNA", "habitat", "tax_class", "type"):
        tabs[key] = tab(key)
        write_tsv(OUT + "/distribution_by_%s.tsv" % key, [dict(zip(("value", "elements", "with_structure", "share", "fisher_p_vs_rest"), t)) for t in tabs[key]])
        out.append("by %s (value, elements, with structure, share, Fisher p vs the rest; lineage not independent):" % key)
        for t in tabs[key]:
            out.append("   " + " | ".join(str(v) for v in t))
    g = collections.defaultdict(lambda: [0, 0])
    for x in rows:
        g[x["genome"]][0] += 1
        g[x["genome"]][1] += x["has_structure"]
    out.append("genomes with >= 1 element %d; with >= 1 structure element %d; genomes where all elements have it %d; genomes with a mix %d" % (
        len(g), sum(1 for v in g.values() if v[1]), sum(1 for v in g.values() if v[1] == v[0]), sum(1 for v in g.values() if 0 < v[1] < v[0])))
    # within one genome: same tRNA, same state?
    lo = [x for x in rows if x["loot"]]
    a = sum(x["has_structure"] for x in lo)
    b = sum(x["has_structure"] for x in rows if not x["loot"])
    out.append("LOOT-RNA elements: %d with structure %d / %d; others %d / %d; Fisher p %s" % (len(lo), a, len(lo), b, len(rows) - len(lo), pf(fisher(a, len(lo) - a, b, len(rows) - len(lo) - b))))
    cl = collections.defaultdict(list)
    for x in rows:
        cl[x["cluster"]].append(x["has_structure"])
    out.append("element clusters: %d; with the structure %d (cluster-level counts as in the 274 representatives, one per cluster)" % (len(cl), sum(1 for v in cl.values() if any(v))))
    open(OUT + "/distribution_summary.txt", "w").write("\n".join(out) + "\n")
    for ln_ in out:
        print(ln_)


# ---------------------------------------------------------------------------------------------- Finddel VCF: INV / BND / DUP near the elements
def cmd_vcf():
    ensure()
    reps, allrec, ctx, seq = load()
    arch = {r["rec"]: r for r in read_tsv(OUT + "/arch_elements.tsv")}
    gen = {r["genome_id"]: r for r in read_tsv(RELDIR + "/genomes.tsv")}
    cache = {}

    def recs_of(g):
        if g not in cache:
            lst = []
            for ln in open(RELDIR + "/" + gen[g]["vcf"]):
                if ln[0] == "#":
                    continue
                f = ln.rstrip("\n").split("\t")
                info = dict(x.split("=", 1) if "=" in x else (x, "1") for x in f[7].split(";"))
                lst.append(dict(contig=f[0], pos=int(f[1]), id=f[2], svtype=info.get("SVTYPE", ""), end=int(info.get("END", f[1]) or f[1]),
                                alt=f[4][:40], filt=f[6], support=info.get("SUPPORT", "")))
            cache[g] = lst
        return cache[g]
    M = 1500
    rows = []
    for rec, r in reps.items():
        a = arch[rec]
        grp = "structure" if a["strict_call"] != "none" else "none"
        vp, ve = int(r["vcf_pos"]), int(r["vcf_end"])
        for x in recs_of(r["genome_id"]):
            if x["contig"] != r["contig"] or x["id"].split("_")[1] in ("INS", "DEL", "REP"):
                continue
            near = [(k, p_) for k, p_ in (("left_junction", vp), ("right_junction", ve)) if abs(x["pos"] - p_) <= M or abs(x["end"] - p_) <= M]
            inside = (x["pos"] > vp + M and x["pos"] < ve - M) and r["type"] == "DEL" or (x["pos"] > vp + M and x["pos"] < ve - M and r["type"] == "REP" and r["side"] == "removed")
            if near or inside:
                rows.append(dict(rec=rec, group=grp, element_type=r["type"], genome=r["genome_id"], vcf_id=x["id"], svtype=x["svtype"], pos=x["pos"], end=x["end"],
                                 where=",".join(k for k, _ in near) or "inside_element", filter=x["filt"], support=x["support"], alt=x["alt"]))
    write_tsv(OUT + "/vcf_near_elements.tsv", rows, ["rec", "group", "element_type", "genome", "vcf_id", "svtype", "pos", "end", "where", "filter", "support", "alt"])
    c = collections.Counter((x["group"], x["svtype"] or x["vcf_id"].split("_")[1]) for x in rows)
    print(c)
    # background: how many random positions (same genomes) have such a record within M?
    rnd = random.Random(SEED)
    bg_hit, bg_n = 0, 0
    for rec, r in reps.items():
        L = int(gen[r["genome_id"]]["genome_length"])
        others = [x for x in recs_of(r["genome_id"]) if x["id"].split("_")[1] not in ("INS", "DEL", "REP")]
        for _ in range(20):
            p_ = rnd.randint(1, L)
            bg_n += 1
            bg_hit += int(any(x["contig"] == r["contig"] and (abs(x["pos"] - p_) <= M or abs(x["end"] - p_) <= M) for x in others))
    st_el = {x["rec"] for x in rows if x["group"] == "structure"}
    no_el = {x["rec"] for x in rows if x["group"] == "none"}
    n_st = sum(1 for a in arch.values() if a["strict_call"] != "none")
    msg = ["elements with structure %d: with a non-INS/DEL/REP Finddel record within %d bp of a junction (or inside a DEL element) %d; without structure %d: %d / %d" % (
        n_st, M, len(st_el), len(arch) - n_st, len(no_el), len(arch) - n_st),
        "background: random positions in the same genomes within %d bp of such a record: %d / %d (%.3f)" % (M, bg_hit, bg_n, bg_hit / bg_n)]
    msg.append("records by group and type: " + str(dict(c)))
    open(OUT + "/vcf_summary.txt", "w").write("\n".join(msg) + "\n")
    print("\n".join(msg))


# ---------------------------------------------------------------------------------------------- examples
def cmd_examples():
    import json
    ensure()
    reps, allrec, ctx, seq = load()
    arch = {r["rec"]: r for r in read_tsv(OUT + "/arch_elements.tsv")}
    raw = {r["rec"]: r for r in read_tsv(OUT + "/arms_raw_all.tsv")}
    res = {r["tag"]: r for r in json.load(open(OUT + "/reads_raw.json"))}
    out = []
    # three worked examples, one per major tRNA lineage
    want = [("tRNA-Ser(CGA)", "R00011"), ("tRNA-Leu(GAG)", "R00044"), ("tRNA-Asn(GTT)", None)]
    for trn, rec in want:
        if rec is None:
            cand = [r for r, a in arch.items() if a["tRNA"] == trn and a["strict_call"] == "both" and a["strict_gap_rcs_rce"] != "" and abs(int(a["strict_gap_rcs_rce"])) <= 2]
            rec = sorted(cand)[0]
        a = arch[rec]
        P = real_params(rec, arch, raw)
        E = seq[rec]
        n = P["n"]
        out.append("=== %s (%s, %s, element_len %d, tRNA %s): element coordinates 1-based closed (1 = first element base)" % (rec, reps[rec]["type"], reps[rec]["genome_id"], n, trn))
        out.append("s arm  = element %d-%d (%d bp); rc(s) = %d-%d; rc(e) = %d-%d; e arm = %d-%d (%d bp); gap rc(s)|rc(e) = %s; internal site after element position %d"
                   % (P["q1s"], P["As"], P["As"] - P["q1s"] + 1, P["x1"], P["x2"], P["y1"], P["y2"], P["Be"], n, n - P["Be"] + 1, a["strict_gap_rcs_rce"], P["site"]))
        out.append("unit 1 = %d bp (1-%d); unit 2 = %d bp (%d-%d); LSR %s in unit %s" % (P["site"], P["site"], n - P["site"], P["site"] + 1, n, a["lsr_elem"], a["lsr_unit"]))
        out.append("s (first 60):                     " + E[:60])
        out.append("rc of rc(s) arm start (= end of s):  " + rc(E[P["x1"] - 1:P["x1"] - 1 + 60]) + "   [rc of element %d-%d; identical to s over the arm]" % (P["x1"], P["x1"] + 59))
        out.append("e arm (last 60):                  " + E[-60:])
        out.append("rc of rc(e) arm start (= end of e): " + rc(E[P["y1"] - 1:P["y1"] - 1 + 60]) + "   [rc of element %d-%d]" % (P["y1"], P["y1"] + 59))
        out.append("circle junction e|s (50 + 50):     " + E[-50:] + " | " + E[:50])
        out.append("internal site (50 + 50), forward:  " + E[P["site"] - 50:P["site"]] + " | " + E[P["site"]:P["site"] + 50])
        out.append("rc of the internal site:           " + rc(E[P["site"]:P["site"] + 50]) + " | " + rc(E[P["site"] - 50:P["site"]]))
        out.append("")
    # read quotes
    out.append("=== read quotes (reads_raw.json): window coordinates are 0-based half-open in the junction window; q = read; strand relative to the window")
    classes = ["attL", "attR", "empty", "internal_ref", "circle_es", "u1_ref_L", "u2_ref_R", "u1_inv_R", "u2_inv_L", "u1_absent", "u2_absent"]
    for cl in classes:
        n_ = 0
        for tag, r in res.items():
            if r["label"] != "structure":
                continue
            for x in r["ev"].get(cl, [])[:2]:
                if n_ < 2:
                    out.append("%-14s %s %s read %s len %d  read %d-%d -> window %d-%d (%s) identity %.4f; also spans: %s" % (cl, tag, win_info(r, cl), x["read"], x["read_len"],
                               x["q_st"], x["q_en"], x["r_st"], x["r_en"], x["strand"], x["ident"], x["also"] or "-"))
                    n_ += 1
            if n_ >= 2:
                break
        if n_ == 0:
            out.append("%-14s no read in any structure element" % cl)
    # whole-element / site reads for 5 INS and 5 DEL
    out.append("")
    out.append("=== single reads spanning the whole element (>= 200 bp of flank on both sides, one alignment at identity >= 0.98) or the internal site with >= 1 kb on both sides")
    for t in ("INS", "DEL"):
        sel = [r for r in res.values() if r["label"] == "structure" and reps[r["rec"]]["type"] == t and r["nwhole"]]
        sel.sort(key=lambda r: -len(r["nwhole"]))
        out.append("%s elements with >= 1 whole-element read: %d of %d tested" % (t, len(sel), sum(1 for r in res.values() if r["label"] == "structure" and reps[r["rec"]]["type"] == t)))
        for r in sel[:5]:
            x = r["nwhole"][0]
            out.append("  %s element_len %d: whole-element reads %d, site-spanning (>= 1 kb) reads %d; e.g. %s len %d, read %d-%d on ctx %d-%d (%s) identity %.4f" % (
                r["rec"], r["P"]["n"], len(r["nwhole"]), len(r["n1k"]), x["read"], x["read_len"], x["q_st"], x["q_en"], x["r_st"], x["r_en"], x["strand"], x["ident"]))
        sel2 = [r for r in res.values() if r["label"] == "structure" and reps[r["rec"]]["type"] == t and r["n1k"]]
        out.append("%s elements with >= 1 read spanning the internal site by >= 1 kb: %d" % (t, len(sel2)))
    open(OUT + "/examples.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


def win_info(r, cl):
    wl = r["win_len"].get(cl)
    return "[window %d nt = %d + %d]" % tuple(wl) if wl else ""


# ---------------------------------------------------------------------------------------------- core at the internal site; arm distribution; relaxed scan
def cmd_core():
    ensure()
    reps, allrec, ctx, seq = load()
    arch = {r["rec"]: r for r in read_tsv(OUT + "/arch_elements.tsv")}
    rows = []
    for rec, a in arch.items():
        if a["strict_call"] != "both" or a["strict_gap_rcs_rce"] == "" or abs(int(a["strict_gap_rcs_rce"])) > 10:
            continue
        E = seq[rec]
        site = int(a["strict_site"])
        c = int(reps[rec]["att_core"] or 0)
        gap = int(a["strict_gap_rcs_rce"])
        ok = ""
        if c >= 3:
            ok = int(E[site - c:site] == rc(E[:c]))
        # pairs spanning: arm identity of the two copies of s (rc(s) vs s) over the arm
        rows.append(dict(rec=rec, att_core=c, gap=gap, rc_core_before_site=ok, core_seq=E[:c] if c else "", pid_s=a["strict_s_arm_pid"], pid_e=a["strict_e_arm_pid"],
                         s_arm_len=a["strict_s_arm_len"], e_arm_len=a["strict_e_arm_len"]))
    write_tsv(OUT + "/internal_site_core.tsv", rows)
    tested = [r for r in rows if r["rc_core_before_site"] != ""]
    print("two-arm elements with |gap| <= 10:", len(rows), "gap==0:", sum(r["gap"] == 0 for r in rows), "; att_core >= 3 tested:", len(tested),
          "; rc(core) = the last core-length bases of unit 1 (immediately before the site):", sum(r["rc_core_before_site"] for r in tested))
    # relaxed-only elements
    rel = [a for a in arch.values() if a["strict_call"] == "none" and a["relaxed_call"] != "none"]
    print("relaxed-only elements (>= 20 bp, >= 80 %, strict none):", len(rel), [(a["rec"], a["relaxed_call"], a["relaxed_s_arm_len"], a["relaxed_e_arm_len"]) for a in rel])
    # distribution of arm lengths and identities
    for k in ("strict_s_arm_len", "strict_e_arm_len", "strict_s_arm_pid", "strict_e_arm_pid"):
        v = sorted(float(a[k]) for a in arch.values() if a[k] != "")
        print(k, "n %d min %.1f q1 %.1f med %.1f q3 %.1f max %.1f" % (len(v), v[0], v[len(v) // 4], v[len(v) // 2], v[(3 * len(v)) // 4], v[-1]))
    both = [a for a in arch.values() if a["strict_call"] == "both" and a["strict_gap_rcs_rce"] != "" and abs(int(a["strict_gap_rcs_rce"])) <= 10]
    d = [abs(int(a["strict_s_arm_len"]) - int(a["strict_e_arm_len"])) for a in both]
    print("two-arm clean elements", len(both), "; |s arm - e arm| median", sorted(d)[len(d) // 2], "; s arm longer than e arm in", sum(int(a["strict_s_arm_len"]) > int(a["strict_e_arm_len"]) for a in both))
    print("calls (strict):", collections.Counter(a["strict_call"] for a in arch.values()))


# ---------------------------------------------------------------------------------------------- main
CMDS = {}


def options():
    """Optional folders (2026-11-24; every default is the 2026-11-16 value above, so a run without options is unchanged):
    --root DIR (the lsr_element_set.py output: input/ is read, inverted_junction/ is written), --sides DIR, --tree DIR (fig3_lsr_tree_*),
    --release DIR (complete_indels_*), --scars DIR (the scars folder with summary/internal_inverted_junction.tsv; only marks in_strict83),
    --threads N. They go before the command."""
    global ROOT, INP, OUT, TMP, SCARS, SIDES, TREE, RELDIR, THREADS
    ap = argparse.ArgumentParser(add_help=False)
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--sides", default=SIDES)
    ap.add_argument("--tree", default=TREE)
    ap.add_argument("--release", default=RELDIR)
    ap.add_argument("--scars", default=None)
    ap.add_argument("--threads", type=int, default=THREADS)
    a, rest = ap.parse_known_args()
    ROOT, SIDES, TREE, RELDIR, THREADS = a.root, a.sides, a.tree, a.release, a.threads
    INP, OUT, TMP = ROOT + "/input", ROOT + "/inverted_junction", ROOT + "/inverted_junction/tmp"
    SCARS = a.scars or (ROOT + "/scars")
    return rest


def main():
    sys.argv = [sys.argv[0]] + options()
    if len(sys.argv) < 2 or sys.argv[1] not in CMDS:
        print(__doc__)
        print("commands:", ", ".join(CMDS))
        sys.exit(1)
    os.makedirs(OUT, exist_ok=True)
    CMDS[sys.argv[1]]()


CMDS["arch"] = cmd_arch
CMDS["pfam"] = cmd_pfam
CMDS["palin"] = cmd_palin
CMDS["compare"] = cmd_compare
CMDS["alone"] = cmd_alone
CMDS["reads"] = cmd_reads
CMDS["rsum"] = cmd_rsum
CMDS["simtest"] = cmd_simtest
CMDS["units"] = cmd_units
CMDS["distrib"] = cmd_distrib
CMDS["vcf"] = cmd_vcf
CMDS["core"] = cmd_core
CMDS["examples"] = cmd_examples
if __name__ == "__main__":
    main()
