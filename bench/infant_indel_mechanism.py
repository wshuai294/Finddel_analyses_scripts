#!/usr/bin/env python
"""Sequence signatures at the breakpoints of the infant gut InDels: how were the InDels without a mobility gene made? (shuai 2026-11-13)

Records: dataset `human` of release/complete_indels_2026-11-11, FILTER PASS (1,954). Recombinase class of a record side from
release/ie_sites_2026-11-11 (class_in_element; sides >= 1 kb), "lt1kb" for the shorter ones.

Per record side, measured on the haplotype that carries the element (H = left flank + element + right flank; DEL: the reference,
INS: the reference with the inserted sequence; flanks of W bp, circular genome):
  direct repeat   the sequence around the element's left junction against the sequence around its right junction, compared
                  position by position (ungapped) and extended from the junction in both directions (match +1, mismatch -4, stop
                  when the score drops 12 below its best). repeat_bp = the two extensions, repeat_mismatches. A homologous
                  recombination between two copies of a repeat, a site-specific recombination (att core) and a transposition (target
                  site duplication) all leave such a repeat; they differ in its length.
  null            the same extension between the left junction and a decoy 997 bp right of the right junction (null_bp).
  tandem          TR_CLASS of the VCF record (finddel/tandem.py: copy_number / whole_array = the element is units of a tandem array),
                  or repeat_bp >= 0.8 x element length (the element is a copy of the adjacent sequence).
  REP             blastn (-task blastn, E 1e-5) of the inserted against the removed sequence: share of the shorter side covered by
                  hits, identity, strand. homologous_allele = >= 50 % of the shorter side covered on the same strand (two versions of
                  one locus); inverted = >= 50 % covered on the opposite strand; unrelated = < 10 % covered.
signature (first match): REP -> rep_homologous_allele / rep_inverted / rep_partial_homology / rep_unrelated;
  DEL / INS -> tandem_copy_number, repeat_ge200, repeat_50_199, repeat_20_49, repeat_8_19, repeat_4_7, no_repeat (0-3 bp; the
  null reaches 3 bp at its 95th and 5 bp at its 99th percentile).
strain: flank_sub_rate of bench/infant_indel_flank_divergence.py (run it first; <out dir>/flank_divergence.tsv) = substitutions
  per base of the supporting reads in the flanks, > 500 bp away from every record of the genome. same_strain = < 5e-4,
  other_strain = >= 1e-3 (the reads carry 0.1-0.5 % substitutions: a diverged strain of the community, or a recombination tract
  longer than the reads reach), intermediate, unknown = too few flank columns. NOT read_identity_median of the release table:
  that identity keeps every mismatch and small indel of the alignment, so a replaced segment lowers it by itself.

Output in <out dir>: mechanism_records.tsv (one row per record side), mechanism_summary.tsv (one row per class x type x signature,
counted per RECORD; a REP takes the class of its side that ranks first; elements = ie_sites sequence clusters;
flank_edge_recombinase = records whose only recombinase / transposase lies <= 1 kb outside the element).
usage: python bench/infant_indel_mechanism.py <out dir>     (env finddel; blastn on PATH)
"""
import collections
import csv
import glob
import os
import subprocess
import sys
import tempfile
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import strip_vcf_suffix, vcf_globs

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
ROOT = "/groups/banfield/projects/multienv/findel"
REL = f"{ROOT}/release/complete_indels_2026-11-11"
IE = f"{ROOT}/release/ie_sites_2026-11-11/records.tsv"
W = 5000
DECOY = 997
csv.field_size_limit(10 ** 9)


def fasta(fn):
    name, seq = None, []
    for l in open(fn):
        if l[0] == ">":
            if name is not None:
                yield name, "".join(seq)
            name, seq = l[1:].split()[0], []
        else:
            seq.append(l.strip())
    if name is not None:
        yield name, "".join(seq)


def extend(H, a, b, step, limit):
    """ungapped X-drop extension of H[a..] against H[b..] (step +1) or H[..a-1] against H[..b-1] (step -1) -> (length, mismatches)"""
    score = best = blen = mism = bm = 0
    for i in range(limit):
        x, y = (H[a + i], H[b + i]) if step > 0 else (H[a - 1 - i], H[b - 1 - i])
        if x == y and x != "N":
            score += 1
        else:
            score -= 4
            mism += 1
        if score > best:
            best, blen, bm = score, i + 1, mism
        elif best - score > 12:
            break
    return blen, bm


def junction_repeat(H, a, b):
    r, rm = extend(H, a, b, 1, len(H) - b)
    l, lm = extend(H, a, b, -1, a)
    return l + r, lm + rm


def blast_cover(q, s, tmp):
    """inserted (query) against removed (subject): (share of the shorter side covered, identity, share covered on the minus strand)"""
    with open(f"{tmp}/q.fa", "w") as f:
        f.write(f">q\n{q}\n")
    with open(f"{tmp}/s.fa", "w") as f:
        f.write(f">s\n{s}\n")
    out = subprocess.run(f"blastn -task blastn -evalue 1e-5 -query {tmp}/q.fa -subject {tmp}/s.fa -outfmt '6 qstart qend sstart send pident length'",
                         shell=True, capture_output=True, text=True, check=True).stdout
    short_is_q = len(q) <= len(s)
    cov = {"+": set(), "-": set()}
    ident = aln = 0
    for l in out.splitlines():
        qs, qe, ss, se, pid, n = l.split("\t")
        strand = "+" if int(ss) <= int(se) else "-"
        lo, hi = (int(qs), int(qe)) if short_is_q else sorted((int(ss), int(se)))
        cov[strand].update(range(lo, hi + 1))
        ident += float(pid) * int(n)
        aln += int(n)
    n = min(len(q), len(s))
    both = len(cov["+"] | cov["-"])
    return both / n, (ident / aln if aln else 0.0), (len(cov["-"]) / both if both else 0.0)


recs = [r for r in csv.DictReader(open(f"{REL}/complete_indels_ge500bp.tsv"), delimiter="\t") if r["dataset"] == "human" and r["filter"] == "PASS"]
ie = {(r["record_uid"], r["side"]): r for r in csv.DictReader(open(IE), delimiter="\t") if r["dataset"] == "human"}
seqs = {n: s.upper() for n, s in fasta(f"{REL}/complete_indels_ge500bp.fna") if n.split("|")[0] in {r["genome_id"] for r in recs}}
info = {}
for fn in [v for p in vcf_globs(f"{REL}/vcf/human/*") for v in glob.glob(p)]:
    gid = strip_vcf_suffix(os.path.basename(fn))
    for l in open(fn):
        if l[0] != "#":
            f = l.split("\t")
            d = dict(x.split("=", 1) if "=" in x else (x, "1") for x in f[7].split(";"))
            info[f"{gid}|{f[2]}"] = d
FLANK = {r["record_uid"]: r["flank_sub_rate"] for r in csv.DictReader(open(f"{OUT}/flank_divergence.tsv"), delimiter="\t")}


def strain(x):
    return "unknown" if x == "" else "same_strain" if float(x) < 5e-4 else "other_strain" if float(x) >= 1e-3 else "intermediate"


genome = {}
rows = []
tmp = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", "/tmp"))
n_del_check = n_del_ok = 0
for r in recs:
    g = r["genome_id"]
    if g not in genome:
        genome.clear()  # the table is sorted by genome: one genome in memory
        genome[g] = "".join(s for _, s in fasta(r["genome_fasta"])).upper()
    G = genome[g]
    s, e = int(r["start"]), int(r["end"])
    d = info.get(r["record_uid"], {})
    tr = d.get("TR_CLASS", "")
    base = dict(record_uid=r["record_uid"], genome_id=g, sample=r["sample"], tax_genus=r["tax_genus"], type=r["type"], event_bp=r["event_bp"], af=r["af"],
                sv_class=r["sv_class"], svclass=r["svclass"], read_identity_median=r["read_identity_median"],
                flank_sub_rate=FLANK.get(r["record_uid"], ""), reads=strain(FLANK.get(r["record_uid"], "")), circular=int("CIRCULAR" in d), tr_class=tr.split(":")[0], tr_unit=(tr.split(":") + [""] * 4)[3])
    ring = lambda a, b: (G[a % len(G):] + G[:b % len(G)]) if a < 0 or b > len(G) else G[a:b]  # noqa: E731
    sides = []
    if r["type"] == "DEL":
        el = G[s - 1:e]
        n_del_check += 1
        n_del_ok += el == seqs[r["record_uid"]]
        sides.append(("removed", el, s - 1, e))
    elif r["type"] == "INS":
        sides.append(("inserted", seqs[r["record_uid"]], s, s))
    else:
        rem, ins = seqs[r["record_uid"] + "|removed"], seqs[r["record_uid"] + "|inserted"]
        cov, ident, minus = blast_cover(ins, rem, tmp) if min(len(rem), len(ins)) >= 30 else (0.0, 0.0, 0.0)
        sig = "rep_inverted" if cov >= 0.5 and minus >= 0.5 else "rep_homologous_allele" if cov >= 0.5 else "rep_unrelated" if cov < 0.1 else "rep_partial_homology"
        for side, el in (("removed", rem), ("inserted", ins)):
            c = ie.get((r["record_uid"], side), {})
            rows.append({**base, "side": side, "element_bp": len(el), "class": c.get("class_in_element", "lt1kb"), "class_with_flank_edge": c.get("class_with_flank_edge", ""),
                         "cluster": c.get("cluster", r["record_uid"] + side), "repeat_bp": "", "repeat_mismatches": "", "null_bp": "", "rep_removed_bp": len(rem),
                         "rep_inserted_bp": len(ins), "rep_cover": f"{cov:.3f}", "rep_identity": f"{ident:.1f}", "rep_minus_share": f"{minus:.2f}", "signature": sig})
        continue
    for side, el, lpos, rpos in sides:  # left flank = G[lpos - W:lpos], right flank = G[rpos:rpos + W]
        H = ring(lpos - W, lpos) + el + ring(rpos, rpos + W)
        a, b = W, W + len(el)
        rep, mm = junction_repeat(H, a, b)
        null = junction_repeat(H, a, b + DECOY)[0]
        tandem = tr.split(":")[0] in ("copy_number", "whole_array") or rep >= 0.8 * len(el)
        sig = "tandem_copy_number" if tandem else "repeat_ge200" if rep >= 200 else "repeat_50_199" if rep >= 50 else "repeat_20_49" if rep >= 20 else \
            "repeat_8_19" if rep >= 8 else "repeat_4_7" if rep >= 4 else "no_repeat"
        c = ie.get((r["record_uid"], side), {})
        rows.append({**base, "side": side, "element_bp": len(el), "class": c.get("class_in_element", "lt1kb"), "class_with_flank_edge": c.get("class_with_flank_edge", ""),
                     "cluster": c.get("cluster", r["record_uid"] + side), "repeat_bp": rep, "repeat_mismatches": mm, "null_bp": null, "rep_removed_bp": "", "rep_inserted_bp": "",
                     "rep_cover": "", "rep_identity": "", "rep_minus_share": "", "signature": sig})
print(f"DEL sequences equal to the reference interval: {n_del_ok} / {n_del_check}")
with open(f"{OUT}/mechanism_records.tsv", "w") as fo:
    w = csv.DictWriter(fo, list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
CL = ["LSR", "tyrosine_recombinase", "small_serine_recombinase", "DDE_IS_transposase", "none", "lt1kb"]
SIG = ["tandem_copy_number", "repeat_ge200", "repeat_50_199", "repeat_20_49", "repeat_8_19", "repeat_4_7", "no_repeat", "rep_homologous_allele", "rep_inverted",
       "rep_partial_homology", "rep_unrelated"]
# one row per RECORD: a REP takes the class of its side that ranks first in CL
best = {}
for r in rows:
    if r["record_uid"] not in best or CL.index(r["class"]) < CL.index(best[r["record_uid"]]["class"]):
        best[r["record_uid"]] = r
with open(f"{OUT}/mechanism_summary.tsv", "w") as fo:
    fo.write("class\ttype\tsignature\trecords\telements\trecords_same_strain\trecords_other_strain\trecords_strain_unknown\tmedian_flank_sub_rate\tflank_edge_recombinase\n")
    for c in CL:
        for t in ("DEL", "INS", "REP"):
            for sg in SIG:
                x = [r for r in best.values() if r["class"] == c and r["type"] == t and r["signature"] == sg]
                if x:
                    ids = sorted(float(r["flank_sub_rate"]) for r in x if r["flank_sub_rate"] != "") or [float("nan")]
                    fo.write(f"{c}\t{t}\t{sg}\t{len(x)}\t{len({r['cluster'] for r in x})}\t{sum(r['reads'] == 'same_strain' for r in x)}\t"
                             f"{sum(r['reads'] == 'other_strain' for r in x)}\t{sum(r['reads'] in ('unknown', 'intermediate') for r in x)}\t{ids[len(ids) // 2]:.5f}\t{sum(r['class_with_flank_edge'] not in ('', 'none', c) for r in x)}\n")
nul = sorted(int(r["null_bp"]) for r in rows if r["null_bp"] != "")
print("null repeat_bp: median", nul[len(nul) // 2], "q95", nul[int(len(nul) * 0.95)], "q99", nul[int(len(nul) * 0.99)], "max", nul[-1])
