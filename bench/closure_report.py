#!/usr/bin/env python3
"""Did the simulated insertions CLOSE? One row per truth event, plus the extension's stop reasons.

`bench/evaluate.py` scores whether an event is found; this asks the question the susan data raised: of the
insertions that are found, how many carry their complete sequence and how many are only a lower bound, and why
the walk stopped. The numbers it prints are the ones to compare with the real data
(susan circular contigs, 2026-09-20: 181 insertions of >= 10 kb, 151 LOWER_BOUND, 7 closed by two-sided overlap).
"""
import argparse
import collections
import csv
import os
import re


def info(s):
    d = {}
    for f in s.split(";"):
        k, _, v = f.partition("=")
        d[k] = v if _ else True
    return d


def read_fasta(path):
    """PARTIAL / assembled records written by `finddel extend`: header -> sequence."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    name, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                out[name] = "".join(buf)
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name:
        out[name] = "".join(buf)
    return out


def sequence_check(reported, truth_seq):
    """(identity, fraction of the TRUTH payload covered) of an assembled sequence against the simulated one.

    Size alone cannot say whether a walk assembled THIS insertion: with a related genome in the pool the walk can
    leave the carrier and build the relative's element, which has the same length by construction here.
    """
    if not reported or not truth_seq:
        return "", ""
    import mappy
    al = mappy.Aligner(seq=truth_seq, preset="map-hifi")
    if not al:
        return "", ""
    best_id, covered = 0.0, 0
    blocks = []
    for h in al.map(reported):
        if h.mlen < 200:
            continue
        blocks.append((h.r_st, h.r_en))
        if h.mlen / max(h.blen, 1) > best_id:
            best_id = h.mlen / max(h.blen, 1)
    for a_, b_ in sorted(blocks):
        covered += max(0, b_ - max(a_, covered)) if covered else b_ - a_
    return round(best_id, 4), round(min(covered / len(truth_seq), 1.0), 3)


def read_vcf(path):
    out = []
    for line in open(path):
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        d = info(p[7])
        out.append(dict(pos=int(p[1]), id=p[2], alt=p[4], filt=p[6], svtype=d.get("SVTYPE", ""),
                        end=int(d.get("END", p[1])), svlen=int(d.get("SVLEN", 0) or 0),
                        inslen=int(d.get("INSLEN", 0) or 0), closure=d.get("CLOSURE", ""),
                        support=int(d.get("SUPPORT", 0) or 0), af=d.get("AF", "")))
    return out


def stop_reasons(path):
    """(status census, tail alleles per side, carrier depth per side) from an extend.log."""
    stat = collections.Counter(); alleles = []; depth = []
    try:
        for line in open(path):
            m = re.match(r"\s+extend \S+: (\d+) R x (\d+) L tail alleles", line)
            if m:
                alleles += [int(m.group(1)), int(m.group(2))]
            m = re.match(r"\s+extend \S+: \d+ rounds, \d+ reads used, carrier depth R/L (\d+)/(\d+)", line)
            if m:
                depth += [int(m.group(1)), int(m.group(2))]
            m = re.match(r"\S+: (bridged|unbridged:.*?) (?:after \d+ rounds )?\(", line)
            if m:
                stat[re.sub(r"@\S*", "", m.group(1))] += 1
    except FileNotFoundError:
        pass
    return stat, alleles, depth


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True); ap.add_argument("--vcf", required=True)
    ap.add_argument("--extend-log"); ap.add_argument("--label", default="")
    ap.add_argument("--fasta", action="append", default=[], help="extend/bridge FASTA holding the assembled and PARTIAL sequences")
    ap.add_argument("--window", type=int, default=1000); ap.add_argument("--out")
    a = ap.parse_args()
    vcf = read_vcf(a.vcf)
    seqs = {}
    for f in a.fasta:
        seqs.update(read_fasta(f))
    rows = []
    for t in csv.DictReader(open(a.truth), delimiter="\t"):
        if t["type"] not in ("INS", "REP", "MINS"):
            continue
        size = int(t["ins_size"])
        start = int(t["start"])
        near = [v for v in vcf if abs(v["pos"] - start) <= a.window and v["svtype"] in ("INS", "REP", "DUP", "BND")]
        best = max(near, key=lambda v: -abs(v["inslen"] - size)) if near else None
        if best is None:
            verdict = "missed"
        elif best["svtype"] == "BND":
            verdict = "one_sided"          # a breakend with its tail: the event is seen, one side only
        elif "LOWER_BOUND" in best["filt"]:
            verdict = "lower_bound"
        elif abs(best["inslen"] - size) <= max(50, 0.02 * size):
            verdict = "closed"
        else:
            verdict = "wrong_size"
        # the assembled sequence: the VCF ALT when it is literal, otherwise the longest record of this site in
        # the extension FASTA (a LOWER_BOUND row keeps its two PARTIAL tails there)
        reported_seq = ""
        if best is not None and not best["alt"].startswith("<"):
            reported_seq = best["alt"][1:]
        elif best is not None:
            here = [v for k, v in seqs.items() if re.search(r":(\d+)-", k) and
                    abs(int(re.search(r":(\d+)-", k).group(1)) - start) <= a.window]
            reported_seq = max(here, key=len) if here else ""
        idt, cov = sequence_check(reported_seq, t.get("seq", ""))
        if verdict == "closed" and idt != "" and (idt < 0.97 or cov < 0.9):
            verdict = "wrong_sequence"
        rows.append(dict(pos=start, type=t["type"], truth_size=size, verdict=verdict,
                         record=best["id"] if best else "", svtype=best["svtype"] if best else "",
                         reported=best["inslen"] if best else 0, filter=best["filt"] if best else "",
                         closure=best["closure"] if best else "", support=best["support"] if best else 0,
                         seq_identity=idt, seq_covered=cov))
    if a.out:
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) if rows else ["pos"], delimiter="\t")
            w.writeheader(); w.writerows(rows)
    n = collections.Counter(r["verdict"] for r in rows)
    print(f"== closure {a.label}")
    for r in rows:
        print(f"   {r['type']:4s} {r['pos']:9d} truth {r['truth_size']:7d} bp -> {r['verdict']:14s} "
              f"{r['record']:14s} reported {r['reported']:7d} support {r['support']:3d} "
              f"seq id {r['seq_identity']} cov {r['seq_covered']} {r['closure']} {r['filter']}")
    print(f"   insertions: {len(rows)}; " + ", ".join(f"{k} {v}" for k, v in sorted(n.items())))
    if a.extend_log:
        stat, alleles, depth = stop_reasons(a.extend_log)
        med = lambda v: sorted(v)[len(v) // 2] if v else 0
        print(f"   extension: {dict(stat)}; tail alleles per side median {med(alleles)} (max {max(alleles or [0])}); "
              f"carrier depth per side median {med(depth)}")


if __name__ == "__main__":
    main()
