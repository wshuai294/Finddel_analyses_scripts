#!/usr/bin/env python
"""Read-level check of the 1,515 bp tandem repeat of the 60,734 aa gene g01830+g00001 of Omnitrophota JAJYOP01 (main panel a of
Fig_omni): which alleles do the reads show, and does a read span them? (shuai 2026-12-15: "仔细检查这些indel找的是否对的，有reads可以跨过吗")

The locus (susan2_1189_C, 1-based closed): the array 24,039-27,653 = 2.386 units of 1,515 bp. Finddel reports an insertion at its
left edge (findel_INS_1_a2, 6,099 bp) whose first 585 bp ("N" here) are a diverged start of a unit (63 % nt identity to the unit,
in frame, in no other place of the genome) followed by the rest of that unit (969 bp) and whole units. So an allele with k added
units is: left flank | variant unit (N + 969 bp = 1,554 bp) | k - 1 units | the 3,615 bp of the reference array | right flank.
The same strain in a second sample (susan_543_C) has the record findel_INS_1 (1,554 bp).

The check does not use the alignments, only which primary reads lie at the locus: every read is searched for exact 32-mers of
  L / R   unique sequence 150, 600 and 1,100 bp left / right of the array,
  N       the diverged start of the insert (offsets 60, 300, 520),
  a b c   the unit (offsets 100, 700, 1,300),
and long stretches are confirmed against the unit with edlib. Per sample it reports
  - the reads that hold a unique anchor on BOTH sides of the array, and their length difference to the reference allele;
  - the reads of the left junction: flank -> N (variant) against flank -> array (reference);
  - the reads that hold N and the right flank (a read that spans the variant allele);
  - a LOWER BOUND of the units the variant allele adds. Two kinds of read bound it: (i) a read with N that runs x bp past the left
    junction without reaching the right flank needs an array of at least x bp; (ii) a read, or the part of a read before the right
    flank, that is plain repeat for p bp needs p bp of plain repeat in a row, and the reference allele has 3,615, an allele with k
    added units 3,615 + 969 + (k - 1) x 1,515 (the reads of (ii) hold no N: that they come from the variant allele assumes the
    sample holds no third allele).
Without a read that spans the variant allele its size is only bounded from below: the unit copies are identical, so reads anchored
left and reads anchored right cannot be joined inside the array.

One representative read per allele and sample is written segment by segment (shuai 2026-12-16: "还是画出真实的reads表现比较好 ...
每个allele一个代表reads"), by a fixed rule: reference allele = the longest read that holds both flanks at the reference length (nearest to it when none has it to the base); longer
allele = the read with left flank and N that runs furthest past the left junction. Its segments, in read order: left flank,
diverged start of a unit (N), rest of that unit, unit, ..., partial unit (where the array or the read ends), right flank. A unit
starts 100 bp before each unit landmark a; every segment is compared with what it is called (edlib identity).

Output: <out>/summary.tsv (one row per sample), <out>/reads_<genome>.tsv (every read) and <out>/representative_reads.tsv (the
segments of the representative reads). Read by bench/fig_omni_data.py.
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/omni_array_1515_read_check.py [--out DIR]   (pysam, edlib; a few seconds)
"""
import argparse
import csv
import os
import re

import edlib
import pysam

F = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()
ap.add_argument("--out", default=f"{F}/omnitrophota_giant/2026-12-16_array_1515_read_check")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
G = f"{F}/batch/mine/genomes"
RUN = f"{F}/batch/runs/2026-11-10_bcb4dd0/mine"
REF_G, REF_REC = "susan2_1189_C", "findel_INS_1_a2"
SAMPLES = [("susan2_1189_C", "findel_INS_1_a2"), ("susan_543_C", "findel_INS_1")]
A0, A1, U, K = 24039, 27653, 1515, 32
N_BP = 585                                         # the diverged start of the insert
RC = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(RC)[::-1]


def vcf_alt(genome, rec):
    with open(f"{RUN}/{genome}/{genome}.findel.vcf") as f:
        for line in f:
            x = line.split("\t")
            if not line.startswith("#") and x[2] == rec:
                return x[4][1:].upper(), dict(kv.split("=", 1) for kv in x[7].split(";") if "=" in kv)
    raise KeyError(rec)


fa = pysam.FastaFile(f"{G}/{REF_G}/{REF_G}.fa")
ref = fa.fetch(fa.references[0]).upper()
ins, _ = vcf_alt(REF_G, REF_REC)
unit = ref[A0 - 1:A0 - 1 + U]
ARRAY_BP = A1 - A0 + 1
VAR_UNIT = len(ins) - 3 * U                        # the variant unit: N + the rest of a unit
UNIT_EDITS = [edlib.align(ins[VAR_UNIT + i * U:VAR_UNIT + (i + 1) * U], unit, mode="NW", task="distance")["editDistance"] for i in range(3)]
assert ins[N_BP:VAR_UNIT] == unit[U - (VAR_UNIT - N_BP):] and max(UNIT_EDITS) <= 3, "the insert = N + the rest of a unit + whole units (%s)" % UNIT_EDITS
REST = VAR_UNIT - N_BP                             # 969 bp of plain unit behind N


def array_bp(k):
    """left junction to right flank in an allele with k added units"""
    return ARRAY_BP + VAR_UNIT + (k - 1) * U


def plain_bp(k):
    """the longest stretch of plain repeat of that allele"""
    return ARRAY_BP + REST + (k - 1) * U


LM = {}                                            # landmark -> (32-mer, kind, offset)
for d in (150, 600, 1100):
    LM[f"L{d}"] = (ref[A0 - 1 - d - K:A0 - 1 - d], "L", d)
    LM[f"R{d}"] = (ref[A1 + d:A1 + d + K], "R", d)
for name, off in (("a", 100), ("b", 700), ("c", 1300)):
    LM[name] = (unit[off:off + K], "U", off)
for name, off in (("N1", 60), ("N2", 300), ("N3", 520)):
    LM[name] = (ins[off:off + K], "N", off)
for k, (s, kind, off) in LM.items():
    n = ref.count(s) + ref.count(rc(s))
    assert n == (1 if kind in "LR" else 0 if kind == "N" else (3 if k == "a" else 2)), (k, n)


def tokens(s):
    return sorted((m.start(), k) for k, (t, _, _) in LM.items() for m in re.finditer("(?=%s)" % t, s))


def plain(s):
    """True when s is plain repeat: >= 99 % identity to a run of units, and both ends (200 bp) within 4 edits of the unit"""
    if len(s) < 400:
        return False
    run = unit * (len(s) // U + 3)
    if edlib.align(s, run, mode="HW", task="distance")["editDistance"] > 0.01 * len(s):
        return False
    return all(edlib.align(e, unit * 2, mode="HW", task="distance")["editDistance"] <= 4 for e in (s[:200], s[-200:]))


def min_k(need, length):
    """the smallest k whose allele offers `need` bp (length = array_bp or plain_bp)"""
    k = 1
    while length(k) < need:
        k += 1
    return k


def ident(q, t, mode="NW"):
    return round(1 - edlib.align(q, t, mode=mode, task="distance")["editDistance"] / max(len(q), 1), 4)


def segments(s, t, variant):
    """The representative read cut into what it holds, in read order: [(kind, start, end, identity)] (0-based, end open)."""
    pos = {k: p for p, k in t}
    j = pos["L150"] + K + 150                      # the left junction
    r = [p - LM[k][2] for p, k in t if LM[k][1] == "R"]
    e = min(r) if r else len(s)                    # the end of the array in the read, or the end of the read
    out = [("left flank", 0, j, "")]
    starts = sorted(p - 100 for p, k in t if k == "a" and j - 5 <= p - 100 < e)
    if variant:
        assert abs(starts[0] - (j + VAR_UNIT)) <= 3, "the first whole unit follows the variant unit"
        out.append(("diverged start of a unit", j, j + N_BP, ident(s[j:j + N_BP], ins[:N_BP])))
        out.append(("rest of that unit", j + N_BP, starts[0], ident(s[j + N_BP:starts[0]], unit[U - REST:])))
    else:
        assert abs(starts[0] - j) <= 3, "the array follows the flank"
        starts[0] = j
    full = [starts[0]]
    for x in starts[1:] + [e]:                     # a unit without its landmark (a variant in it) is cut by length
        while x - full[-1] > 1.5 * U:
            full.append(full[-1] + U)
        if x < e:
            full.append(x)
    for a0, a1 in zip(full, full[1:] + [e]):
        if a1 - a0 > 0.97 * U:
            out.append(("unit", a0, a1, ident(s[a0:a1], unit)))
        elif a1 > a0:
            out.append(("partial unit", a0, a1, ident(s[a0:a1], unit, "SHW")))
    if r:
        out.append(("right flank", e, len(s), ""))
    return out


summary, rep_rows = [], []
for genome, rec in SAMPLES:
    gfa = pysam.FastaFile(f"{G}/{genome}/{genome}.fa")
    ctg = gfa.references[0]
    gref = gfa.fetch(ctg).upper()
    pos = [p for s in (LM["L150"][0], LM["R150"][0]) for p in (gref.find(s), gref.find(rc(s))) if p >= 0]
    assert len(pos) == 2, "the two nearest anchors are found once in %s" % genome
    alt, info = vcf_alt(genome, rec)
    # the same sequence in both samples (the second contig is the other strand, and its record is placed at the other end of the copy)
    assert alt in ins or rc(alt) in ins, "the insert of %s is part of the insert of %s" % (genome, REF_G)
    bam = pysam.AlignmentFile(f"{G}/{genome}/{genome}.nc.bam")
    reads = {}
    for r in bam.fetch(ctg, max(0, min(pos) - 1500), max(pos) + 1500):
        if not (r.is_secondary or r.is_supplementary) and r.query_sequence:
            reads[r.query_name] = r.query_sequence.upper()
    rows, ori = [], {}
    for name, seq in sorted(reads.items()):
        tf, tr = tokens(seq), tokens(rc(seq))
        s, t = (seq, tf) if len(tf) >= len(tr) else (rc(seq), tr)
        ori[name] = (s, t)
        kinds = {LM[k][1] for _, k in t}
        d = dict(read=name, bp=len(s), landmarks=" ".join("%s@%d" % (k, p) for p, k in t), left_junction="", spans_array="", length_difference="",
                 bp_past_left_junction="", plain_repeat_bp="", bounds_from="", min_units="")
        pL = {k: p for p, k in t if LM[k][1] == "L"}
        pR = {k: p for p, k in t if LM[k][1] == "R"}
        pN = {k: p for p, k in t if LM[k][1] == "N"}
        if "L150" in pL:                           # the left junction: what follows the flank
            j = pL["L150"] + K + 150
            if "N1" in pN and abs(pN["N1"] - j - 60) <= 3:
                d["left_junction"] = "variant"
            elif any(k == "a" and abs(p - j - 100) <= 3 for p, k in t):
                d["left_junction"] = "reference"
        if pL and pR:                              # a unique anchor on both sides
            kl, kr = min(pL, key=lambda k: LM[k][2]), min(pR, key=lambda k: LM[k][2])
            d["spans_array"] = 1
            d["length_difference"] = (pR[kr] - pL[kl]) - (ARRAY_BP + LM[kr][2] + LM[kl][2] + K)
        elif pN and not pR:                        # (i) a read of the variant allele that ends inside the array
            k = min(pN, key=lambda k: LM[k][2])
            j = pN[k] - LM[k][2]                   # the left junction in the read (negative: the read starts inside N)
            if plain(s[max(j + N_BP, 0):]):
                d["bp_past_left_junction"] = len(s) - j
                # the read may run up to 150 + K bp into the right flank without holding the first right anchor
                d["bounds_from"], d["min_units"] = "bp past the left junction", min_k(len(s) - j - 150 - K, array_bp)
        elif not pN and not pL:                    # (ii) plain repeat: a whole read, or what stands before the right flank
            e = min(pR.values()) - LM[min(pR, key=pR.get)][2] if pR else len(s)
            if e > ARRAY_BP and plain(s[:e]):      # more plain repeat in a row than the reference allele holds
                d["plain_repeat_bp"] = e
                d["bounds_from"], d["min_units"] = "plain repeat before the right flank" if pR else "plain repeat (whole read)", min_k(e, plain_bp)
        d["class"] = ("L" if "L" in kinds else "-") + ("N" if "N" in kinds else "-") + ("R" if "R" in kinds else "-")
        rows.append(d)
    with open(f"{a.out}/reads_{genome}.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["read", "bp", "class", "left_junction", "spans_array", "length_difference", "bp_past_left_junction",
                                          "plain_repeat_bp", "bounds_from", "min_units", "landmarks"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    span = [r for r in rows if r["spans_array"]]
    assert all(abs(r["length_difference"]) <= 5 for r in span), "a spanning read of another length: read it"
    bound = [r for r in rows if r["min_units"] != ""]
    best = max(bound, key=lambda r: (r["min_units"], r["bp"])) if bound else None
    lens = sorted(r["bp"] for r in rows)
    # one representative read per allele
    ref_read = max(span, key=lambda r: (-abs(r["length_difference"]), r["bp"]))      # the reference length (to the base when a read has it), then the longest
    var_read = max((r for r in rows if r["left_junction"] == "variant" and r["bp_past_left_junction"] != ""), key=lambda r: (r["bp_past_left_junction"], r["bp"]))
    for allele, r in (("reference", ref_read), ("longer", var_read)):
        segs = segments(*ori[r["read"]], allele == "longer")
        assert all(i == "" or i >= 0.98 for _, _, _, i in segs), (r["read"], segs)
        for k, (kind, a0, a1, i) in enumerate(segs, 1):
            rep_rows.append(dict(genome=genome, allele=allele, read=r["read"], read_bp=r["bp"], segment=k, kind=kind, read_start=a0 + 1, read_end=a1,
                                 bp=a1 - a0, units=round((a1 - a0) / U, 4), identity=i,
                                 read_ends="in the left flank and %s" % ("in the right flank" if segs[-1][0] == "right flank" else "inside the repeat")))
        print("  %s allele: read %s (%d bp): %s" % (allele, r["read"], r["bp"], " | ".join("%s %d" % (kind, a1 - a0) for kind, a0, a1, _ in segs)))
    n_var, n_ref = sum(r["left_junction"] == "variant" for r in rows), sum(r["left_junction"] == "reference" for r in rows)
    vcf_units = round((len(alt) - VAR_UNIT) / U) + 1
    need = array_bp(vcf_units) + 2 * (150 + K)
    s_row = dict(genome=genome, record=rec, vcf_insert_bp=len(alt), vcf_units=vcf_units, vcf_support=info.get("SUPPORT", ""), vcf_af=info.get("AF", ""),
                 primary_reads=len(rows), read_bp_median=lens[len(lens) // 2], read_bp_max=lens[-1],
                 reads_spanning_array=len(span), spanning_length_differences=";".join(str(r["length_difference"]) for r in span),
                 reads_spanning_variant_allele=sum(r["class"] in ("LNR", "-NR") for r in rows), bp_needed_to_span_vcf_allele=need,
                 left_junction_variant_reads=n_var, left_junction_reference_reads=n_ref,
                 left_junction_variant_fraction=round(n_var / (n_var + n_ref), 3),
                 max_bp_past_left_junction=max([r["bp_past_left_junction"] for r in rows if r["bp_past_left_junction"] != ""] + [0]),
                 max_plain_repeat_bp=max([r["plain_repeat_bp"] for r in rows if r["plain_repeat_bp"] != ""] + [0]),
                 reads_beyond_one_added_unit=sum(r["min_units"] > 1 for r in bound),
                 units_min=best["min_units"] if best else 1, units_min_read=best["read"] if best else "", units_min_from=best["bounds_from"] if best else "left junction only",
                 units_min_from_variant_reads=max([r["min_units"] for r in bound if r["bounds_from"] == "bp past the left junction"] + [1]),
                 units_min_from_plain_repeat=max([r["min_units"] for r in bound if r["bounds_from"].startswith("plain repeat")] + [1]),
                 reference_array_bp=ARRAY_BP, unit_bp=U, variant_unit_bp=VAR_UNIT, diverged_start_bp=N_BP,
                 reference_read=ref_read["read"], longer_allele_read=var_read["read"])
    summary.append(s_row)
    print(f"{genome}: {len(rows)} primary reads (median {s_row['read_bp_median']} bp, longest {lens[-1]}); spanning the array {len(span)} "
          f"(length differences {s_row['spanning_length_differences']}); spanning the variant allele {s_row['reads_spanning_variant_allele']}; "
          f"left junction variant / reference {n_var} / {n_ref}; at least {s_row['units_min']} added units ({s_row['units_min_from']}, read "
          f"{s_row['units_min_read']}); VCF {rec}: {len(alt)} bp = {vcf_units} units, needs a read of {need} bp to be spanned")
with open(f"{a.out}/summary.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(summary[0]), delimiter="\t")
    w.writeheader()
    w.writerows(summary)
with open(f"{a.out}/representative_reads.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rep_rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rep_rows)
print(f"written: {a.out}/summary.tsv, {a.out}/reads_<genome>.tsv, {a.out}/representative_reads.tsv; edits of the three whole units of the insert to the first unit of the array: {UNIT_EDITS}")
