#!/usr/bin/env python
"""Does the inverted internal junction of the CPR LSR elements occur in LSR elements of other hosts? (shuai 2026-11-18)

The structure (bench/lsr_inverted_junction.py, ladder/reports/lsr_inverted_junction_2026-11-16.md): with s = element
start and e = element end, element = s . U1 . rc(s) | rc(e) . U2 . e, i.e. an inverted copy of the start arm and of the
end arm inside the element, abutting at the internal site.

This script applies the SAME arm rule (copied from bench/lsr_inverted_junction.py blast_self / pick_arms, strict
setting) to the chosen record of every element of --elements, in four sets:
  LSR elements          mobility_gene == LSR, per host group (CPR = positive check, the 2026-11-16 run found a strict
                        arm in 87 of 274 and both arms in 74)
  non-LSR elements      every other element of the table: the comparator (no length cut, no sampling)
  shuffled LSR elements mononucleotide shuffle of each LSR element (composition null)
Arm rule (strict): blastn (task blastn, word 7, no dust, evalue 1e-2, identity >= 70) of E[1..L] and E[n-L+1..n]
against E, L = min(2,500, n / 2); an arm = a minus-strand HSP that touches the element start (end) within 12 nt, is
>= 30 bp at >= 90 % identity and whose subject interval is disjoint from the query interval; the longest such HSP.
Calls: both / s_only / e_only / none; "clean" = both and |gap between the two inner copies| <= 10.
For the elements with both arms the LSR gene (a protein with a Pfam Recombinase or Resolvase hit in mob.domtbl) is
placed in unit 1 (element 1 .. site) or unit 2 by its midpoint.

--elements <csv> (required): the elements of a figure. The table (fig3_elements.csv of bench/fig3_cpr_data.py) names the
chosen record of every non-redundant element (record_uid, side; bench/element_filter.py) with the figure's host_group and
mobility_gene, so the panel counts the same elements and the same records as the other panels. The element id stays in the
column `element`. The former default (the cluster seeds of records.tsv, column is_representative) is gone: a seed is not
the element's record.

The record that ends inside one direct repeat (2026-11-20, FP of the arm rule; shuai: "用规则排除这种IS假阳性"): R09595
and R17037 are deletions between two DIRECT copies of an IS with a third copy inverted between them. The two copies
are identical, so the breakpoint lies somewhere inside the IS: the record starts with the back part of copy A and ends
with the front part of copy C. The start arm and the end arm are then the two parts of ONE repeat, and the inverted
copy inside holds both "inner copies", abutting: the rule reads s . U1 . rc(s) | rc(e) . U2 . e where there is one
repeat in three copies and no two units. What tells it apart is where the repeat is, not how long: here each arm is a
direct copy of the flank beyond the OTHER end of the record (start arm = the first bases after the record, end arm =
the last bases before it), because both are parts of the direct copies that run across the record ends. Columns
s_arm_in_right_flank / e_arm_in_left_flank = the part of the arm in a plus-strand blastn hit (>= 90 % identity, same
settings) against the flank beyond the other end, co-linear from the record end within 12 nt; ends_in_one_direct_repeat
= both >= 0.9; two_block = clean_both and not ends_in_one_direct_repeat. On the elements of Figure 3 the smaller of the
two parts is 0 in 76 of the 78 clean_both elements and 1.0 in these two, so the 0.9 decides nothing; one arm alone in a
flank copy (R00640, R00916: a second element with the same arm follows at the site) is not this case.

Coordinates: 1-based closed, element coordinates (1 = first element base).
--sides DIR (2026-11-23): read the records / contexts from this folder instead of the release sides folder (default unchanged),
e.g. the ie/ folder of a linear_element_derep run.
Run (env finddel for blastn on PATH): python bench/lsr_inverted_junction_noncpr.py [threads] --elements CSV [--out DIR] [--sides DIR]
Output: /groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-18_noncpr/ (or --out)
        arms_raw.tsv, arch_elements.tsv, summary.tsv, both_arm_elements.tsv
"""
import argparse
import collections
import csv
import math
import os
import random
import subprocess
import sys
import tempfile
from multiprocessing import Pool

REL = "/groups/banfield/projects/multienv/findel/release"
SIDES = REL + "/indel_mobility_gene_2026-11-16_sides"
OUT = "/groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-18_noncpr"
TMP = OUT + "/tmp"
BLASTN = "/shared/software/bin/blastn"
SEED = 20261118
_ap = argparse.ArgumentParser()
_ap.add_argument("threads", nargs="?", type=int, default=8)
_ap.add_argument("--elements", required=True, help="scan the elements of this table (record_uid, side, element, host_group, mobility_gene)")
_ap.add_argument("--out", default=OUT)
_ap.add_argument("--sides", default=SIDES, help="folder with records.tsv, context_meta.tsv, context.fna, context_genes.tsv, mob.domtbl")
_a = _ap.parse_args()
THREADS, ELEMENTS, OUT, SIDES = _a.threads, _a.elements, _a.out, _a.sides
TMP = OUT + "/tmp"
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def read_tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def write_tsv(path, rows, cols=None):
    cols = cols or list(rows[0].keys())
    with open(path, "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def read_fasta(path, want):
    out, name = {}, None
    for line in open(path):
        if line[0] == ">":
            name = line[1:].split()[0]
            name = name if name in want else None
            if name:
                out[name] = []
        elif name:
            out[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in out.items()}


def fisher(a, b, c, d):
    """two-sided Fisher exact p for [[a, b], [c, d]]"""
    def lc(n, k):
        return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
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


# ------------------------------------------------------------------ the arm rule of bench/lsr_inverted_junction.py
def blast_self(seq, L=2500):
    n = len(seq)
    L = min(L, n // 2)
    with tempfile.TemporaryDirectory(dir=TMP) as td:
        open(td + "/s.fa", "w").write(">S\n%s\n" % seq)
        open(td + "/q.fa", "w").write(">s\n%s\n>e\n%s\n" % (seq[:L], seq[-L:]))
        out = subprocess.run(
            "%s -task blastn -word_size 7 -dust no -evalue 1e-2 -perc_identity 70 -num_threads 1 -query %s/q.fa "
            "-subject %s/s.fa -outfmt '6 qseqid qstart qend sstart send length pident'" % (BLASTN, td, td),
            shell=True, check=True, capture_output=True, text=True).stdout
    hits = []
    for ln in out.splitlines():
        q, qs, qe, ss, se, aln, pid = ln.split("\t")
        qs, qe, ss, se, aln = int(qs), int(qe), int(ss), int(se), int(aln)
        off = 0 if q == "s" else n - L
        hits.append(dict(q=q, q1=qs + off, q2=qe + off, s1=min(ss, se), s2=max(ss, se), strand="-" if ss > se else "+",
                         aln=aln, pid=float(pid)))
    return hits


def direct_in_flank(arm, flank, at_start, minpid=90.0, tol=12):
    """Part of an arm that is a direct copy of a flank, co-linear from the record end. at_start: arm = the first bases of
    the element, flank = the bases right after the element (both read from their first base); else arm = the last bases
    of the element, flank = the bases right before it (both read from their last base)."""
    if len(arm) < 20 or len(flank) < 20:
        return 0.0
    with tempfile.TemporaryDirectory(dir=TMP) as td:
        open(td + "/q.fa", "w").write(">q\n%s\n" % arm)
        open(td + "/s.fa", "w").write(">s\n%s\n" % flank)
        out = subprocess.run(
            "%s -task blastn -word_size 7 -dust no -evalue 1e-2 -perc_identity 70 -strand plus -num_threads 1 -query %s/q.fa "
            "-subject %s/s.fa -outfmt '6 qstart qend sstart send pident'" % (BLASTN, td, td),
            shell=True, check=True, capture_output=True, text=True).stdout
    best = 0
    for ln in out.splitlines():
        qs, qe, ss, se, pid = ln.split("\t")
        qs, qe, ss, se = int(qs), int(qe), int(ss), int(se)
        off = abs(qs - ss) if at_start else abs((len(arm) - qe) - (len(flank) - se))
        if float(pid) >= minpid and off <= tol:
            best = max(best, qe - qs + 1)
    return round(best / len(arm), 3)


def pick_arm(hits, n, q, minlen=30, minpid=90.0, tol=12):
    best = None
    for h in hits:
        if h["q"] != q or h["strand"] != "-" or h["aln"] < minlen or h["pid"] < minpid:
            continue
        if q == "s" and h["q1"] > 1 + tol:
            continue
        if q == "e" and h["q2"] < n - tol:
            continue
        if not (h["s2"] < h["q1"] or h["s1"] > h["q2"]):
            continue
        if best is None or (h["aln"], h["pid"]) > (best["aln"], best["pid"]):
            best = h
    return best


def task(args):
    name, seq, left, right = args                          # the element, the flank before it, the flank after it
    n = len(seq)
    if n < 200 or set(seq) - set("ACGT"):
        seq = "".join(c if c in "ACGT" else "N" for c in seq)
    hits = blast_self(seq)
    a_s, a_e = pick_arm(hits, n, "s"), pick_arm(hits, n, "e")
    o = dict(name=name, element_len=n)
    for tag, a in (("s", a_s), ("e", a_e)):
        o[tag + "_arm"] = "%d-%d|%d-%d|%.1f" % (a["q1"], a["q2"], a["s1"], a["s2"], a["pid"]) if a else ""
        o[tag + "_arm_len"] = a["q2"] - a["q1"] + 1 if a else ""
        o[tag + "_arm_pid"] = a["pid"] if a else ""
    o["call"] = "both" if (a_s and a_e) else ("s_only" if a_s else ("e_only" if a_e else "none"))
    o["gap"] = a_e["s1"] - a_s["s2"] - 1 if (a_s and a_e) else ""
    o["site"] = a_s["s2"] if a_s else (a_e["s1"] - 1 if a_e else "")
    o["clean_both"] = int(o["call"] == "both" and abs(o["gap"]) <= 10)
    # each arm against the flank beyond the other end of the record (see the docstring)
    o["s_arm_in_right_flank"] = direct_in_flank(seq[:a_s["q2"]], right[:a_s["q2"] + 50], True) if a_s else ""
    o["e_arm_in_left_flank"] = direct_in_flank(seq[a_e["q1"] - 1:], left[-(n - a_e["q1"] + 1 + 50):], False) if a_e else ""
    o["ends_in_one_direct_repeat"] = int(o["call"] == "both" and o["s_arm_in_right_flank"] >= 0.9 and o["e_arm_in_left_flank"] >= 0.9)
    o["two_block"] = int(o["clean_both"] and not o["ends_in_one_direct_repeat"])
    return o


# ------------------------------------------------------------------ sets
def main():
    os.makedirs(TMP, exist_ok=True)
    rnd = random.Random(SEED)
    # the elements of a figure: its own record of each element (the chosen one), with the figure's host group and mobility gene
    by_uid = {(r["record_uid"], r["side"]): r for r in read_tsv(SIDES + "/records.tsv")}
    recs = []
    for e in csv.DictReader(open(ELEMENTS)):
        r = dict(by_uid[(e["record_uid"], e["side"])])
        r.update(element=e["element"], host_group=e["host_group"], class_in_element=e["mobility_gene"])
        recs.append(r)
    assert len({r["rec"] for r in recs}) == len(recs)
    lsr = [r for r in recs if r["class_in_element"] == "LSR"]
    comp = [r for r in recs if r["class_in_element"] != "LSR"]
    want = {r["rec"] for r in lsr + comp}
    meta = {r["rec"]: r for r in read_tsv(SIDES + "/context_meta.tsv") if r["rec"] in want}
    ctx = read_fasta(SIDES + "/context.fna", want)
    seq, flank = {}, {}
    for rec in want:
        a = int(meta[rec]["left_flank"])
        b = a + int(meta[rec]["element_len"])
        seq[rec] = ctx[rec][a:b]
        flank[rec] = (ctx[rec][max(0, a - 2600):a], ctx[rec][b:b + 2600])      # an arm is at most 2,500 bp
    jobs = [(r["rec"], seq[r["rec"]]) + flank[r["rec"]] for r in lsr + comp]
    for r in lsr:
        l = list(seq[r["rec"]])
        rnd.shuffle(l)
        jobs.append((r["rec"] + "_shuf", "".join(l), "", ""))
    print("LSR representatives", len(lsr), "comparator records", len(comp), "jobs", len(jobs), flush=True)
    with Pool(THREADS) as p:
        res = {o["name"]: o for o in p.imap_unordered(task, jobs, chunksize=16)}
    write_tsv(OUT + "/arms_raw.tsv", [res[j[0]] for j in jobs])

    # LSR gene position (Pfam Recombinase / Resolvase in mob.domtbl), element coordinates
    rec_prot = set()
    for ln in open(SIDES + "/mob.domtbl"):
        if ln[0] != "#":
            f = ln.split()
            if f[3] in ("Recombinase", "Resolvase"):
                rec_prot.add(f[0])
    genes = collections.defaultdict(list)
    for g in read_tsv(SIDES + "/context_genes.tsv"):
        if g["rec"] in want and g["protein"] in rec_prot:
            genes[g["rec"]].append((int(g["start"]), int(g["end"]), g["strand"]))

    rows = []
    for setname, rs in (("LSR", lsr), ("non-LSR", comp)):
        for r in rs:
            o = dict(res[r["rec"]])
            n, site = o["element_len"], o["site"]
            row = dict(rec=r["rec"], record_uid=r["record_uid"], element=r["element"], set=setname, element_class=r["class_in_element"],
                       host_group=r["host_group"],
                       tax_phylum=r["tax_phylum"], tax_class=r["tax_class"], tax_genus=r["tax_genus"], habitat=r["habitat"],
                       genome_id=r["genome_id"], type=r["type"], tRNA=r["tRNA"], cluster_records=r["cluster_records"])
            row.update({k: o[k] for k in ("element_len", "call", "clean_both", "s_arm", "s_arm_len", "s_arm_pid", "e_arm",
                                          "e_arm_len", "e_arm_pid", "gap", "site", "s_arm_in_right_flank", "e_arm_in_left_flank",
                                          "ends_in_one_direct_repeat", "two_block")})
            row["unit1_size"] = site if site != "" else ""
            row["unit2_size"] = n - site if site != "" else ""
            inside = [g for g in genes.get(r["rec"], []) if g[1] >= 1 and g[0] <= n]
            row["recombinase_genes_in_element"] = ";".join("%d-%d(%s)" % g for g in inside)
            row["recombinase_units"] = ";".join(str(1 if (g[0] + g[1]) / 2 <= site else 2) for g in inside) if site != "" else ""
            rows.append(row)
    write_tsv(OUT + "/arch_elements.tsv", rows)
    write_tsv(OUT + "/both_arm_elements.tsv", [r for r in rows if r["call"] == "both"])

    # summary per set x host group (and per class for the comparator); Fisher vs the non-LSR records of the same host group
    def count(rs):
        return dict(n=len(rs), any_arm=sum(r["call"] != "none" for r in rs), both=sum(r["call"] == "both" for r in rs),
                    clean_both=sum(int(r["clean_both"]) for r in rs), two_block=sum(int(r["two_block"]) for r in rs))
    summ = []
    groups = sorted({r["host_group"] for r in rows})
    for hg in groups:
        L = [r for r in rows if r["set"] == "LSR" and r["host_group"] == hg]
        C = [r for r in rows if r["set"] == "non-LSR" and r["host_group"] == hg]
        cl, cc = count(L), count(C)
        if L:
            sh = [res[r["rec"] + "_shuf"] for r in L]
            summ.append(dict(host_group=hg, set="LSR", element_class="LSR", **cl,
                             fisher_p_both_vs_nonLSR="%.2g" % fisher(cl["both"], cl["n"] - cl["both"], cc["both"], cc["n"] - cc["both"]) if C else ""))
            summ.append(dict(host_group=hg, set="LSR shuffled", element_class="LSR", n=len(sh), any_arm=sum(o["call"] != "none" for o in sh),
                             both=sum(o["call"] == "both" for o in sh), clean_both=sum(o["clean_both"] for o in sh),
                             two_block=sum(o["two_block"] for o in sh), fisher_p_both_vs_nonLSR=""))
        if C:
            summ.append(dict(host_group=hg, set="non-LSR", element_class="all", **cc, fisher_p_both_vs_nonLSR=""))
            for ec in sorted({r["element_class"] for r in C}):
                summ.append(dict(host_group=hg, set="non-LSR", element_class=ec, **count([r for r in C if r["element_class"] == ec]),
                                 fisher_p_both_vs_nonLSR=""))
    write_tsv(OUT + "/summary.tsv", summ)
    print(open(OUT + "/summary.tsv").read())
    print("elements with both arms outside CPR:")
    for r in rows:
        if r["call"] == "both" and r["host_group"] != "CPR":
            print("\t".join(str(r[k]) for k in ("rec", "set", "element_class", "host_group", "tax_phylum", "tax_class", "tax_genus", "habitat",
                                               "tRNA", "element_len", "s_arm_len", "s_arm_pid", "e_arm_len", "e_arm_pid", "gap", "unit1_size",
                                               "unit2_size", "recombinase_genes_in_element", "recombinase_units")))
    print("output:", OUT)


if __name__ == "__main__":
    main()
