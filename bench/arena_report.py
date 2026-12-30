#!/usr/bin/env python3
"""Score the three arms of one repeat-arena case against the simulated payloads.

The question this table has to answer is not "was the insertion found" but "is the sequence the arm reports the
sequence that was inserted". A greedy walk through a tandem array closes the site, reports a plausible sequence
at high identity, and is simply too short: only a length ratio and a count of the recovered repeat units show it.
Five verdicts per site and arm:

  CLOSED_CORRECT    both flanks joined, >= 95 % of the payload covered, length within 5 %
  CLOSED_COLLAPSED  joined and the sequence is right, but units are missing (length ratio below 0.95)
  CLOSED_EXPANDED   joined, the whole payload is there and more with it (length ratio above 1.05)
  CLOSED_WRONG      joined and the sequence is not the payload (walked into another genome, chimeric alleles)
  ALLELE_MISSED     the site closed but this allele of a two-allele site is not among the reported sequences
  LOWER_BOUND       not joined, part of the payload recovered
  NOTHING           not joined, nothing of the payload recovered

`foreign_bp` counts the reported bases that the payload does not explain but the mapping reference does: that is
the walk leaving the carrier genome, measured rather than inferred.

One limit, measured and stated rather than hidden: a copy of the SAME element taken from a relative (A6, 0.5 %
apart) scores identity 0.9943 against HiFi noise at 0.9987, so sequence identity alone cannot say which genome's
copy was assembled. What separates them is where the walk goes NEXT, which is why `foreign_bp` and the length
ratio are reported beside every verdict.
"""
from __future__ import annotations

import argparse
import collections
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mappy  # noqa: E402

from closure_report import info as vcf_info  # noqa: E402

MM_ALL_CHAINS = 0x800000


def read_fasta_dict(path):
    out, nm, buf = {}, None, []
    if not path or not os.path.exists(path):
        return out
    for line in open(path):
        if line.startswith(">"):
            if nm:
                out[nm] = "".join(buf)
            nm, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if nm:
        out[nm] = "".join(buf)
    return out


def read_vcf(path):
    out = []
    if not os.path.exists(path):
        return out
    for line in open(path):
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        d = vcf_info(p[7])
        out.append(dict(pos=int(p[1]), id=p[2], alt=p[4], filt=p[6], svtype=d.get("SVTYPE", ""),
                        inslen=int(d.get("INSLEN", 0) or 0), closure=d.get("CLOSURE", ""),
                        support=int(d.get("SUPPORT", 0) or 0)))
    return out


def union_len(intervals):
    tot, cur = 0, -1
    for s, e in sorted(intervals):
        s = max(s, cur)
        if e > s:
            tot += e - s
            cur = e
    return tot


def block_identity(h, max_gap=50):
    """Identity of one alignment with the EVENT GAP excluded, the convention of the rest of the project.

    A collapsed tandem array aligns to its payload as ONE chain running through the missing units, so mlen/blen
    charges the structural difference to the base accuracy (a byte-perfect but too-short sequence measured 0.85)
    and the collapse becomes indistinguishable from a divergent genome. Indels of >= max_gap bases are therefore
    taken out of both the numerator and the denominator; the length ratio and the unit count carry the structure."""
    big = sum(ln for ln, op in (h.cigar or []) if op in (1, 2) and ln >= max_gap)
    aln = sum(ln for ln, op in (h.cigar or []) if op == 0) + \
        sum(ln for ln, op in (h.cigar or []) if op in (1, 2) and ln < max_gap)
    if aln <= 0:
        return h.mlen / max(h.blen, 1)
    return max(0.0, 1.0 - max(h.NM - big, 0) / aln)


def score(records, truth_seq, ref_idx=None, min_block=200):
    """(identity, covered fraction of the payload, explained bp, foreign bp) of what an arm reports."""
    if not records or not truth_seq:
        return "", 0.0, 0, 0
    al = mappy.Aligner(seq=truth_seq, preset="asm20", best_n=100, extra_flags=MM_ALL_CHAINS)
    if not al:
        return "", 0.0, 0, 0
    blocks, best_idt, explained = [], 0.0, 0
    foreign_src = []
    for _, s in records:
        q_cov = []
        for h in al.map(s):
            if h.mlen < min_block:
                continue
            blocks.append((h.r_st, h.r_en))
            q_cov.append((h.q_st, h.q_en))
            # base-level accuracy is the best block's identity, NOT sum(mlen)/sum(blen): a collapsed array
            # aligns in one chain THROUGH the missing units, so the structural gap would be charged to the
            # identity and a perfectly accurate but too-short sequence would score 0.85 (measured)
            best_idt = max(best_idt, block_identity(h))
        explained += union_len(q_cov)
        # the parts of this record the payload does not explain
        cur, keep = 0, []
        for s_, e_ in sorted(q_cov):
            if s_ - cur >= 500:
                keep.append(s[cur:s_])
            cur = max(cur, e_)
        if len(s) - cur >= 500:
            keep.append(s[cur:])
        foreign_src += keep if q_cov else ([s] if len(s) >= 500 else [])
    foreign = 0
    if ref_idx is not None:
        for f in foreign_src:
            foreign += union_len([(h.q_st, h.q_en) for h in ref_idx.map(f) if h.mlen >= 500])
    idt = round(best_idt, 4) if blocks else ""
    return idt, round(min(union_len(blocks) / len(truth_seq), 1.0), 3), explained, foreign


def dedup_records(records, min_identity=0.97, closed=()):
    """Drop a record that is already contained in a longer one.

    The pipeline reports the same assembled insertion twice, once as the VCF ALT and once in the extension
    FASTA. Summing over both doubled every per-record quantity: arm A "recovered" 12.5 copies of a 6-copy array
    and its foreign_bp was counted twice (measured on the 18-case grid)."""
    out = []
    for nm, s in sorted(records, key=lambda r: (-len(r[1]), r[0] not in closed)):
        dup = False
        for _, big in out:
            al = mappy.Aligner(seq=big, preset="asm20")
            if al and any(h.mlen >= 0.95 * len(s) and h.mlen / max(h.blen, 1) >= min_identity for h in al.map(s)):
                dup = True
                break
        if not dup:
            out.append((nm, s))
    return out


def count_units(records, unit, min_frac=0.9, min_identity=0.95):
    """Copies of the repeat unit in the LONGEST reported sequence, counted as non-overlapping intervals.

    Counted over one record, not summed over all of them (two records of one site are usually two views of the
    same sequence), and overlapping chains of one copy count once."""
    if not unit or not records:
        return ""
    s = max((r[1] for r in records), key=len)
    if len(s) < 200:
        return 0
    al = mappy.Aligner(seq=s, preset="asm20", best_n=200, extra_flags=MM_ALL_CHAINS)
    if not al:
        return 0
    hits = sorted((h.r_st, h.r_en) for h in al.map(unit)
                  if h.mlen >= min_frac * len(unit) and h.mlen / max(h.blen, 1) >= min_identity)
    n, last = 0, -1
    for s_, e_ in hits:
        if s_ >= last - 0.2 * len(unit):
            n += 1; last = e_
    return n


def assign_records(recs, allele_seqs):
    """At a multi-allelic site, give every reported record to the allele it actually is.

    Without this, one assembled allele satisfies BOTH truth rows: the two alleles are 98 % identical, so the
    record scores CLOSED_CORRECT against each of them and an arm that recovered half the site is credited with
    all of it (measured on the pilot, arm C at A7). The discriminator is the RAW mlen/blen identity, gaps
    included: the alleles differ by a 500 bp deletion, which costs the wrong allele about 2 % while HiFi noise
    costs 0.1 %. The verdict itself still uses the gap-excluded identity."""
    out = {i: [] for i in range(len(allele_seqs))}
    for nm, s in recs:
        best_i, best_v = None, -1.0
        for i, al_seq in enumerate(allele_seqs):
            al = mappy.Aligner(seq=al_seq, preset="asm20")
            if not al:
                continue
            v = max((h.mlen / max(h.blen, 1) * min(h.mlen / max(len(s), 1), 1.0) for h in al.map(s)), default=0.0)
            if v > best_v:
                best_i, best_v = i, v
        if best_i is not None and best_v > 0:
            out[best_i].append((nm, s))
    return out


def arm_a_records(vcf, fastas, pos, window):
    """What the pipeline reports at this site: EVERY record of the site, each with its own closure.

    A multi-allelic site has one VCF record per resolved allele, and an allele the walk could not finish keeps
    its own LOWER_BOUND record. Taking the site's best record and applying its FILTER to every allele made the
    unfinished allele of af0.4_rel0_s1 (a 788 bp LOWER_BOUND beside a complete 24,000 bp record) look like a
    closure with the wrong sequence."""
    near = [v for v in vcf if abs(v["pos"] - pos) <= window and v["svtype"] in ("INS", "REP", "DUP", "BND")]
    if not near:
        return [], None
    best = max(near, key=lambda v: (v["svtype"] in ("INS", "REP"), v["inslen"]))
    recs = []
    for v in near:
        if not v["alt"].startswith("<") and len(v["alt"]) > 50:
            recs.append((v["id"], v["alt"][1:], v["svtype"] in ("INS", "REP") and "LOWER_BOUND" not in v["filt"]))
    for k, v in fastas.items():
        m = re.search(r":(\d+)[-_]", k)
        if m and abs(int(m.group(1)) - pos) <= window:
            recs.append((k.split()[0], v, False))          # a PARTIAL tail closes nothing
    return recs, best


def rec_is_closed(name):
    """Arms B and C mark closure in the record name (see bench/arena_arms.py)."""
    return "_B_closed" in name or "_C_insert" in name


def verdict(closed, covered, len_ratio, idt, has_records=True):
    if not has_records:
        return "ALLELE_MISSED" if closed else "NOTHING"
    if not closed:
        return "LOWER_BOUND" if covered >= 0.05 else "NOTHING"
    if covered >= 0.95 and 0.95 <= len_ratio <= 1.05 and (idt == "" or idt >= 0.97):
        return "CLOSED_CORRECT"
    if len_ratio < 0.95 and covered >= 0.5 and (idt == "" or idt >= 0.97):
        return "CLOSED_COLLAPSED"
    if len_ratio > 1.05 and covered >= 0.9 and (idt == "" or idt >= 0.97):
        return "CLOSED_EXPANDED"          # the payload is all there and something else came with it
    return "CLOSED_WRONG"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim-dir", required=True)
    ap.add_argument("--vcf"); ap.add_argument("--fasta", action="append", default=[])
    ap.add_argument("--arms-dir")
    ap.add_argument("--label", default=""); ap.add_argument("--case", default="")
    ap.add_argument("--window", type=int, default=1000)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    truth = list(csv.DictReader(open(os.path.join(a.sim_dir, "truth.tsv")), delimiter="\t"))
    units = read_fasta_dict(os.path.join(a.sim_dir, "units.fa"))
    ref_fa = os.path.join(a.sim_dir, "ref_multi.fa")
    ref_idx = mappy.Aligner(ref_fa if os.path.exists(ref_fa) else os.path.join(a.sim_dir, "ref.fa"),
                            preset="asm20", best_n=50, extra_flags=MM_ALL_CHAINS)
    vcf = read_vcf(a.vcf) if a.vcf else []
    fastas = {}
    for f in a.fasta:
        fastas.update(read_fasta_dict(f))
    arms_rows = {}
    if a.arms_dir and os.path.exists(os.path.join(a.arms_dir, "arms.tsv")):
        for r in csv.DictReader(open(os.path.join(a.arms_dir, "arms.tsv")), delimiter="\t"):
            arms_rows[(r["arch"], r["arm"])] = r

    sites = collections.OrderedDict()
    for t in truth:
        sites.setdefault((t["arch"], int(t["start"])), []).append(t)

    rows = []
    for (arch, pos), trows in sites.items():
        for arm in ("A", "B", "C"):
            if arm == "A":
                recs3, best = arm_a_records(vcf, fastas, pos, a.window)
                extra = dict(record=best["id"] if best else "", svtype=best["svtype"] if best else "",
                             support=best["support"] if best else 0,
                             filter=best["filt"] if best else "", how=best["closure"] if best else "",
                             seconds="")
            else:
                r = arms_rows.get((arch, arm))
                if r is None:
                    continue
                fa = read_fasta_dict(os.path.join(a.arms_dir, "reported", f"{arch}__{arm}.fa"))
                recs3 = [(nm, sq, rec_is_closed(nm)) for nm, sq in fa.items()]
                extra = dict(record="", svtype="", support=int(float(r.get("support") or 0)),
                             filter="", how=r.get("how", "") or r.get("deaths", ""),
                             seconds=r.get("seconds", ""))
            closed_names = {nm for nm, _, c in recs3 if c}
            site_closed = bool(closed_names)
            recs = dedup_records([(nm, sq) for nm, sq, _ in recs3], closed=closed_names)
            per_allele = ({0: recs} if len(trows) == 1
                          else assign_records(recs, [x["seq"] for x in trows]))
            for i, t in enumerate(trows):
                tseq = t["seq"]
                my = per_allele.get(i, [])
                idt, covered, explained, foreign = score(my, tseq, ref_idx)
                reported_len = max((len(s) for _, s in my), default=0)
                ratio = round(reported_len / len(tseq), 3) if tseq else 0
                # closure belongs to the allele's OWN record, not to the best record of the site
                closed = any(nm in closed_names for nm, _ in my) if my else site_closed
                v = verdict(closed, covered, ratio, idt, has_records=bool(my))
                unit = units.get(arch, "")
                rows.append(dict(case=a.case, arch=arch, pos=pos, allele=t.get("allele", ""), arm=arm,
                                 truth_len=len(tseq), verdict=v, closed=int(closed), reported_len=reported_len,
                                 len_ratio=ratio, identity=idt, covered=covered, recovered_bp=explained,
                                 foreign_bp=foreign,
                                 units_truth=t.get("unit_copies", ""), units_found=count_units(my, unit),
                                 **extra))
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) if rows else ["case"], delimiter="\t")
        w.writeheader(); w.writerows(rows)

    print(f"== repeat arena {a.label}")
    byarm = collections.defaultdict(collections.Counter)
    for r in rows:
        byarm[r["arm"]][r["verdict"]] += 1
    width = max(len(r["arch"]) for r in rows) if rows else 10
    print(f"   {'architecture':{width}s} {'allele':6s} " + "".join(f"{'arm ' + x:>34s}" for x in ("A", "B", "C")))
    for t in truth:
        line = f"   {t['arch']:{width}s} {t.get('allele', ''):6s} "
        for arm in ("A", "B", "C"):
            r = next((x for x in rows if x["arch"] == t["arch"] and x["arm"] == arm
                      and x["allele"] == t.get("allele", "")), None)
            line += f"{(r['verdict'] + ' ' + str(r['len_ratio'])) if r else '-':>34s}" if r else f"{'-':>34s}"
        print(line)
    for arm in ("A", "B", "C"):
        if byarm[arm]:
            print(f"   arm {arm}: " + ", ".join(f"{k} {v}" for k, v in sorted(byarm[arm].items())))


if __name__ == "__main__":
    main()
