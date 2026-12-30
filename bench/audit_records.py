#!/usr/bin/env python
"""Read-level audit of Finddel records with ONE evidence table and ONE fixed verdict rubric (CLAUDE.md "Optimization
round: audit-driven", step 2). Consolidates the one-off audits of 2026-09-21/22 (results/susan_nc/reliable/audit_sites.py,
diag/long12/census*.py + audit12.py) so that every round measures the same things and the verdicts are comparable.

Per record (VCF row of a per-contig Finddel run):
  record     the VCF fields, the records co-located at POS / END (an INS of the same length as a DEL's landed block is
             the M09 signature), LOWER_BOUND, CLOSURE, ALT_CONTIGS.
  census     HiFi BAM at each junction: primary clips (MAPQ >= 20 / all), supplementary and secondary clips, split reads
             whose SA links the two junctions, CIGAR carriers, spanning reads, the modal clip base.
  remap      the rebuilt haplotype (5 kb flanks + allele; DEL: flanks joined; one-sided / LOWER_BOUND: the tail + flank),
             every read of the window (BAM +- window, the site's recruited reads, the raw pool for names the BAM lacks)
             mapped against {reference window, haplotype}: reads through each junction (200 bp each side, no >= 50 bp
             indel) at >= 0.995 / >= 0.98 / below, reads spanning the whole allele, conflicting reads (enter the allele
             and leave it early with a clip), reads through the reference junction, independent AF, strands.
  placement  every junction read of the remap mapped against the WHOLE assembly (a second minimap2 pass). A read is
             this site's evidence only when (1) no other locus (another contig, or the host contig outside the site's
             reference window) explains the same read bases around the junction with as few edits (`junction_elsewhere`)
             and (2) on each host side of the junction, its block (from the junction to where its alignment ends on
             that side, by a clip or the read's end) is not explained as well by another locus (`junction_unanchored`:
             a block lying entirely in a copy of sequence found elsewhere anchors nothing, round 17's rule for the
             pipeline). Both compare edits over the same read bases, no identity cutoff: a relative's copy takes a read
             only where the read carries none of the differences. The evidence is per junction: a read leaves the
             count of the junction it fails at (a read through a whole insertion whose right-flank block another locus
             holds still places the left junction), and every count when another locus explains it with FEWER edits
             (it is that locus's molecule). Removed reads leave every read count of the remap (junction counts,
             alt_any, strands, identities, independent AF). 1230_C DEL_1 / DEL_4, 2026-09-26: most of
             the 20 and 13 "junction reads" are explained as well by 38636_L / 83852_L / 39948_L, the rest are anchored
             on one side only by a 1,256 bp element with copies on 1230_C and six other contigs (clipped where the
             haplotype continues, or ending inside the copy) (M61).
             A contig that is an allele of THIS site assembled as its own contig is this locus, not another one
             (`site_haplotigs`, 2026-11-23): hifiasm-meta sometimes keeps the other allele of a locus as a small primary
             contig (own graph component, few reads), and every read of that allele then fits "elsewhere" (susan2_1189_C
             DEL_13 / 45114_L = the empty site, susan2_163_C DEL_59 / 63699_L = the IS-less allele, susan_543_C INS_1 /
             55404_L = the expanded array). The contig is that locus when, on ONE of the site's own sequences (reference
             window, every rebuilt haplotype), its aligned parts cover >= 95 % of it, the aligned columns (indels >= 50
             excluded) are >= 0.999 identical (the same strain; a relative's contig is below it and stays another
             locus) and >= 1,000 aligned bases lie outside the event (a repeat or mobile-element copy elsewhere shares
             only the event and never qualifies). Its hits are skipped like the host's own window; audit.tsv `haplotigs`.
  tiling     INS / REP interiors: at every 500 bp point of the allele, reads at >= 0.995 crossing with >= 300 bp on each
             side; min / median / points with <= 1 read (walk-only sequence).
  tails      the clipped tails at each modal junction (primary, clip >= 100): carrier vs spanner identity, a second
             >= 50 bp indel next to the junction (compound haplotype), and every tail mapped against the WHOLE assembly:
             novel / unique / repeat (the whole tail lies in a block that has a second copy at >= 0.95), the landing
             for DEL / REP (at END+1 uniquely and running to the tail's end; short = the landed block ends before the
             tail does; returns_to_pos = the rest of the tail continues at POS+1, i.e. the block is an insertion),
             the excised-circle junction (tails clipped at END that continue at POS+1 and at POS+1 that end at END).
  assembly   the allele, its two 1.5 kb seeds and the 2 kb flanks against the whole assembly: copies, blocks >= 2 kb,
             fraction on the host contig (walk into a relative), seed copies (an overlap closure inside a repeat).
  illumina   optional: clip piles at the HiFi modal base (+- 2) per side, the largest pile > 10 bp away, clipped bases
             tested against the other side of the junction (>= 0.9), spanning pairs.
  depth      DEL / REP: primary MAPQ >= 20 depth inside the interval over the 20 kb flanks, against 1 - AF.
  genes      the host contig and every inserted allele scanned for the GTDB-Tk r232 bac120 + ar53 markers (pyrodigal genes,
             hmmsearch at the models' trusted cutoffs). The essential tier (ESSENTIAL: ribosomal proteins, translation
             factors, aminoacyl-tRNA synthetases, RNA polymerase, SecY / SecE / SecA / Ffh / FtsY) inside a DEL / REP
             interval is what a carrier cell would lack: a gene is rescued by the same marker on the host outside the
             interval (or a nucleotide copy there at >= 0.95), or by the REP's insert; an unrescued gene is mapped against
             the whole assembly (a copy on another contig at >= 0.95 over >= 80 %) and is lost when no copy exists
             (3722_L DEL_9, shuai 2026-09-26: EF-1A, uS10 and argS inside a "defense island"). Essential genes in an
             insert are only named (3589_C INS_16: a walk into a relative's chromosome carries its core genes).

The audit must not share the pipeline's blind spots: uniqueness is tested against the whole assembly (not the contig),
for the tails, seeds, flanks and landings AND for the reads that carry each junction (a local remap against reference
window + haplotype credits a read of another genome that carries the same junction natively), reads come from the raw
pool when the BAM lacks them, and a remap through a junction counts only when the tail is not entirely a repeat block
(an [IS][IS] junction read is not evidence of attachment).

Verdict rubric (fixed; `rubric()` is the only place that decides):
  FALSE        no read of any identity through either junction and none placed elsewhere (a junction whose reads all
               belong to another locus is UNPROVEN, below); or a DEL with no unique far-breakpoint evidence
               whose left-junction tails land at END+1 in a block that ends before the tails do while the rest of the
               tails returns to POS+1, or whose landed block is the ALT of a complete INS at the same POS (the
               "deletion" reads carry an insertion of that block: M09, 4_C DEL_188); or a DEL / REP interval holding an
               essential gene with no copy on the host, in the insert or anywhere in the assembly (the carrier cell
               would lack its translation / transcription machinery: `essential_genes_deleted`).
  WRONG_DETAIL junctions read-supported but the record's content is not: >= 80 % of the carriers hold a second >= 50 bp
               indel next to the junction (compound haplotype, M15). Reads that enter the allele and leave it early
               with a clip are only FLAGGED (other_allele_reads): at 1230_C they are a second allele, not an ALT error.
  UNPROVEN     the record may be right but the reads do not prove it here: a junction with < 2 reads through it at
               >= 0.98; an INS / REP interior with a 500 bp point crossed by <= 1 read at >= 0.995 AND <= 1 at >= 0.98
               (walk-only sequence); every tail of a side entirely a repeat block while that side's seed has >= 2
               copies (attachment rests on the repeat, M11) - UNLESS >= 3 reads span the whole allele end to end and
               each junction carries >= 3 reads at >= 0.995: the spanning reads prove the attachment without the
               repeat (flag repeat_attachment_spanned; the gold set's 30 IS insertions, shuai 2026-09-28);
               DEL with no unique far-breakpoint evidence (no CIGAR carrier, no split read whose primary and SA
               segment both have MAPQ >= 20 and link POS to END+1, no tail landing uniquely at END+1 and running to
               its end) while tails land in repeat copies (M08 / M09;
               a REP's far junction is read through its insert and judged like an INS junction); one junction carried
               by >= 3 of this strain's reads while the other has none at >= 0.995 and >= 2 at >= 0.98 (the allele
               joins two genomes: a walk into a relative, M10 / M12, 3589_C); >= 50 % of the allele is the host contig
               at < 0.95 (a relative's chromosome, M17). The junction counts are the site's own reads (placement,
               above): a junction whose reads all belong to another locus has no read of its own (`no_read_*`); an
               alternative-allele contig identical to the haplotype takes its reads the same way (reads cannot place
               them), which is UNPROVEN too, not FALSE. A DEL / REP interval holding an essential gene whose only other
               copy is on another contig (a fragment of the same genome, or the relative whose reads made the record).
  RELIABLE     >= 3 reads at >= 0.995 through every junction, both strands, interior (if any) crossed by >= 2 reads at
               >= 0.995 at every point, DEL / REP far breakpoint with >= 2 unique carriers, not a lower bound.
  CREDIBLE     everything else: consistent evidence below the RELIABLE bars (2 reads, a relative strain's reads at
               0.98-0.995 at a junction or through the interior, one strand).
Flags name every sign that fed the verdict, so a verdict can be traced (audit.tsv `flags`).

Usage (SLURM: scripts/run_audit_slurm.sh):
  python bench/audit_records.py --records records.tsv --run-root RUN --ref ASSEMBLY.fa --bam BAM --out DIR
        [--asm-index ASSEMBLY.fa.asm20.mmi] [--pool pool.fa] [--illumina illumina.bam] [--prefix PFX_]
        [--window 12000] [--threads N] [--no-assembly] [--marker-hmms HMM ...] [--no-genes]
  records.tsv: tab separated with a header holding at least `contig` (short name, run dir = RUN/<contig>) and `id`.
Outputs: DIR/audit.tsv (one row per record), DIR/audit.json (per-read detail), DIR/audit.log.
  --rescore DIR/audit.tsv --out DIR2   re-applies the rubric to a written table (the evidence table is the durable
                                        artefact; a rubric revision is re-applied to every past audit this way).
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import os
import random
import re
import statistics
import subprocess
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402
naming.alias_legacy_package()   # a snapshot from before the rename: `import finddel...` below still works

FLANK = 5000       # reference on each side of the event in the rebuilt haplotype
W = 200            # a junction is crossed when the alignment covers [j - W, j + W] with no >= LARGE indel inside
LARGE = 50
CLIP = 100         # a soft clip of >= CLIP bp is a tail
TOL = 50           # clip positions within TOL of the nominal junction belong to it
TILE = 500         # interior tiling step
TILE_MARGIN = 300  # a read crosses a tiling point with >= TILE_MARGIN bp on each side
ID_HI = 0.995
ID_MID = 0.98
SEED = 1500        # the allele's first / last SEED bp = what an overlap closure rests on
MAX_TAILS = 20     # tails mapped against the assembly per junction (the longest)
TAIL_CAP = 5000    # bases of a tail mapped against the assembly


def revcomp(s):
    return s.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf)
            name, buf = line[1:].rstrip("\n"), []
        else:
            buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def parse_info(s):
    d = {}
    for it in s.split(";"):
        if "=" in it:
            k, v = it.split("=", 1)
            d[k] = v
        elif it:
            d[it] = True
    return d


def load_vcf(vcf):
    recs = []
    for line in open(vcf):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = parse_info(f[7])
        pos = int(f[1])
        end = int(info.get("END", pos))
        recs.append(dict(id=f[2], contig=f[0], pos=pos, end=end, ref=f[3], alt=f[4], filter=f[6],
                         svtype=info.get("SVTYPE"), svlen=int(info.get("SVLEN", 0) or 0),
                         inslen=int(info.get("INSLEN", 0) or 0), support=int(info.get("SUPPORT", 0) or 0),
                         support_l=info.get("SUPPORT_L", ""), support_r=info.get("SUPPORT_R", ""),
                         spanning=int(info.get("SPANNING", 0) or 0), af=float(info.get("AF", 0) or 0),
                         id_median=info.get("ID_MEDIAN", ""), id_min=info.get("ID_MIN", ""),
                         lower_bound=("LOWER_BOUND" in info) or ("LOWER_BOUND" in f[6]),
                         status=info.get("STATUS", ""), closure=info.get("CLOSURE", ""),
                         alt_contigs=info.get("ALT_CONTIGS", ""), site_alleles=info.get("SITE_ALLELES", ""),
                         depth_ratio=info.get("DEPTH_RATIO", ""), one_sided=info.get("ONE_SIDED", ""),
                         reads=info.get("READS", "").split("|") if info.get("READS") else [], info=info))
    return recs


def event_size(r):
    if r["svtype"] == "INS":
        return r["inslen"] or abs(r["svlen"])
    if r["svtype"] == "REP":
        return max(r["inslen"], r["end"] - r["pos"])
    if r["svtype"] == "BND":
        return max((len(a.strip(".")) for a in r["alt"].split(",")), default=0)
    return abs(r["svlen"]) or (r["end"] - r["pos"] + 1)


def colocated(recs, r, tol=50):
    """Other records within tol of this record's POS or END: 'id:type:size' plus the INS lengths at POS."""
    out, ins_len = [], []
    for o in recs:
        if o["id"] == r["id"] or o["contig"] != r["contig"]:
            continue
        near = min(abs(o["pos"] - r["pos"]), abs(o["end"] - r["end"]), abs(o["pos"] - r["end"]), abs(o["end"] - r["pos"]))
        if near <= tol:
            out.append(f"{o['id']}:{o['svtype']}:{event_size(o)}")
            if o["svtype"] == "INS" and abs(o["pos"] - r["pos"]) <= tol:
                ins_len.append(o["inslen"] or abs(o["svlen"]))
    return out, ins_len


# ------------------------------------------------------------------------------------------------ haplotypes
def partial_tails(extended_fa):
    """(pos, end, side) -> the longest PARTIAL tail of finddel extend's FASTA."""
    out = {}
    if not extended_fa or not os.path.exists(extended_fa):
        return out
    for name, seq in read_fasta(extended_fa).items():
        if "PARTIAL" not in name:
            continue
        m = re.search(r":(\d+)-(\d+) (\S+) PARTIAL side=([RL]) len=(\d+)", name)
        if not m:
            continue
        key = (int(m.group(1)), int(m.group(2)), m.group(4))
        if key not in out or len(seq) > len(out[key]):
            out[key] = seq
    return out


def nearest_tail(tails, pos, end, side, tol=200):
    best = None
    for (p, e, s), seq in tails.items():
        if s != side:
            continue
        d = abs(p - pos) + abs(e - end)
        if d <= tol and (best is None or d < best[0]):
            best = (d, seq)
    return best[1] if best else None


def _piece(r):
    """A complete INS / DEL / REP record as the one edit it makes: (0-based start, 0-based end, allele) - the bases
    R[start:end] replaced by `allele`. None for anything else."""
    p, e, t, alt = r["pos"], r["end"], r["svtype"], r["alt"]
    if t == "DEL":
        return (p, e, "")
    if t == "INS" and not alt.startswith("<") and not r["lower_bound"]:
        return (p, p, alt[1:])
    if t == "REP" and not alt.startswith("<") and not r["lower_bound"]:
        return (p, e, alt[1:])
    return None


def build_haps(r, R, tails, siblings=()):
    """Haplotypes of one record on contig sequence R (0-based string). Each: dict(name, seq, kind, junctions (hap
    indices, 0-based: the junction lies between index j-1 and j), insert_span, ref_junctions (1-based anchor bases),
    flank).

    `siblings`: the other records of the record's compound haplotype (INFO HAP, finddel refine M78). The reads of such
    a record carry EVERY member's operation, so the haplotype the junction / spanning / tiling tests are made on is
    the compound one (flank + every member applied + flank); the record's own junctions are the ones tested. A
    single-operation haplotype of a linked record is carried by no read (susan 258_L DEL_15, FALSE `no_read_L`
    in the 2026-09-28 audit while every base of the record is read content)."""
    p, e, t, alt = r["pos"], r["end"], r["svtype"], r["alt"]
    L = len(R)

    def ref(a, b):
        return R[max(0, a):min(L, b)]

    left = ref(p - FLANK, p)      # ends with the anchor base p (index p - 1)
    F = len(left)
    items = []
    own = _piece(r)
    sibs = [_piece(x) for x in siblings]
    if own is not None and sibs and all(x is not None for x in sibs):
        pieces = sorted([own] + sibs)
        if all(a[1] <= b[0] for a, b in zip(pieces, pieces[1:])):
            parts, cur, n, js = [ref(pieces[0][0] - FLANK, pieces[0][0])], pieces[0][0], 0, []
            n = len(parts[0])
            span = None
            for cs, ce, allele in pieces:
                if cs > cur:
                    parts.append(ref(cur, cs)); n += cs - cur
                if (cs, ce, allele) == own:
                    js = [n] if not allele else [n, n + len(allele)]
                    span = (n, n + len(allele)) if allele else None
                parts.append(allele); n += len(allele)
                cur = ce
            parts.append(ref(cur, cur + FLANK))
            items.append((".hap", "".join(parts), "two_sided", js, span, [p, e] if t != "INS" else [p, p]))
    # a sibling without a complete sequence (LOWER_BOUND, symbolic ALT, BND) refuses the compound: the single form below
    if not items and t == "INS" and not alt.startswith("<"):
        ins = alt[1:]
        items.append(("", left + ins + ref(p, p + FLANK), "two_sided", [F, F + len(ins)], (F, F + len(ins)), [p, p]))
    elif t == "REP" and not alt.startswith("<"):
        ins = alt[1:]
        items.append(("", left + ins + ref(e, e + FLANK), "two_sided", [F, F + len(ins)], (F, F + len(ins)), [p, e]))
    elif t == "DEL":
        items.append(("", left + ref(e, e + FLANK), "two_sided", [F], None, [p, e]))
    elif t == "DUP":
        unit = R[p:e]
        copies = int(r["info"].get("COPIES", 2) or 2)
        for c in sorted({2, copies}):
            items.append((f".c{c}", left + unit * c + ref(e, e + FLANK), "two_sided",
                          [F + len(unit) * k for k in range(1, c)], (F, F + len(unit) * c), [p, e]))
    elif t == "INV":
        seg = revcomp(R[p - 1:e])
        items.append(("", left[:-1] + seg + ref(e, e + FLANK), "two_sided", [F - 1, F - 1 + len(seg)], (F - 1, F - 1 + len(seg)), [p - 1, e]))
    elif t == "BND":
        side = r["one_sided"] or "R"
        alts = alt.split(",")
        for k, a in enumerate(alts):
            tail = a.strip(".")
            suf = f".t{k + 1}" if len(alts) > 1 else ""
            if side == "R":
                tail = tail[len(r["ref"]):]
                items.append((suf, left + tail, "one_sided_R", [F], (F, F + len(tail)), [p]))
            else:
                tail = tail[:-len(r["ref"])] if len(r["ref"]) else tail
                lref = ref(p - 1, p - 1 + FLANK)     # left-clip breakpoint = first aligned base p
                items.append((suf, tail + lref, "one_sided_L", [len(tail)], (0, len(tail)), [p]))
    if r["lower_bound"] or (t in ("INS", "REP") and alt.startswith("<")):
        tr = nearest_tail(tails, p, e, "R")
        tl = nearest_tail(tails, p, e, "L")
        if tr:
            items.append((".R", left + tr, "one_sided_R", [F], (F, F + len(tr)), [p]))
        if tl:
            items.append((".L", tl + ref(e, e + FLANK), "one_sided_L", [len(tl)], (0, len(tl)), [e]))
    haps = []
    for suf, seq, kind, js, span, rj in items:
        haps.append(dict(name=r["id"] + suf, seq=seq, kind=kind, junctions=js, insert_span=span, ref_junctions=rj, flank=F))
    return haps


# ------------------------------------------------------------------------------------------------ alignment helpers
def cigar_walk(cigar, r_st):
    out, rp = [], r_st
    for ln, op in cigar:
        if op == 0:
            out.append((rp, rp + ln, "M", ln))
            rp += ln
        elif op == 1:
            out.append((rp, rp, "I", ln))
        elif op == 2:
            out.append((rp, rp + ln, "D", ln))
            rp += ln
        elif op == 3:
            rp += ln
    return out


def hit_columns(hit):
    """(aligned columns, edits) of a mappy hit with indels >= LARGE bp excluded from both."""
    large = cols = 0
    for ln, op in hit.cigar:
        if op == 0:
            cols += ln
        elif op in (1, 2):
            if ln >= LARGE:
                large += ln
            else:
                cols += ln
    return cols, max(0, hit.NM - large)


def hit_identity(hit):
    """Identity of a mappy hit with indels >= LARGE bp excluded (the project's convention)."""
    cols, edits = hit_columns(hit)
    return 1 - edits / cols if cols else 0.0


def crosses(hit, j, margin=W):
    """The hit covers [j - margin, j + margin] on its target with no >= LARGE bp indel inside that window."""
    if hit.r_st > j - margin or hit.r_en < j + margin:
        return False
    for rs, re_, op, ln in cigar_walk(hit.cigar, hit.r_st):
        if op in ("I", "D") and ln >= LARGE and re_ >= j - margin and rs <= j + margin:
            return False
    return True


def clipped_near(hit, j, qlen):
    lclip = hit.q_st if hit.strand == 1 else qlen - hit.q_en
    rclip = qlen - hit.q_en if hit.strand == 1 else hit.q_st
    return (abs(hit.r_en - j) <= W and rclip >= CLIP) or (abs(hit.r_st - j) <= W and lclip >= CLIP)


def aln_identity(a):
    """Identity of a pysam alignment, indels >= LARGE excluded. Edit distance = the NM tag, or derived
    from an =/X CIGAR when the tag is absent; None (untested) when neither exists - never a silent 1.0."""
    from finddel.signals import _edit_distance
    nm = _edit_distance(a)
    if nm is None:
        return None
    cols = big = 0
    for op, ln in a.cigartuples:
        if op in (0, 7, 8):
            cols += ln
        elif op in (1, 2):
            if ln >= LARGE:
                big += ln
            else:
                cols += ln
    return 1 - max(0, nm - big) / max(1, cols)


def big_indels_near(a, j, w=W):
    """(reference position, op, length) of every >= LARGE bp indel of the alignment within w of j (1-based)."""
    out, rp = [], a.reference_start + 1
    for op, ln in a.cigartuples:
        if op in (0, 7, 8, 2, 3):
            if op in (2, 3) and ln >= LARGE and abs(rp - j) <= w:
                out.append((rp, "D", ln))
            rp += ln
        elif op == 1 and ln >= LARGE and abs(rp - j) <= w:
            out.append((rp, "I", ln))
    return out


def clip_len(a, side, soft_only=False):
    c = a.cigartuples
    if not c:
        return 0
    op, ln = c[-1] if side == "R" else c[0]
    return ln if (op == 4 or (op == 5 and not soft_only)) else 0


def hw_identity(q, t):
    import edlib
    r = edlib.align(q, t, mode="HW", task="distance")
    return 1 - r["editDistance"] / len(q) if q else 0.0


# An alignment for the placement test is a dict: strand, q_st, q_en (on the forward read, as minimap2 and mappy report
# them), qlen, r_st, cs (the short cs string, in target order).
CS_RE = re.compile(r"(:\d+|\*[a-zA-Z]{2}|[+\-][a-zA-Z]+|~[a-zA-Z]{2}\d+[a-zA-Z]{2})")


def edits_in(a, lo, hi):
    """Edits of alignment `a` at read positions [lo, hi) of the forward read: mismatched bases, inserted read bases,
    and reference bases deleted between two read bases of the interval."""
    qlen = a["qlen"]
    oa, ob = (lo, hi) if a["strand"] == 1 else (qlen - hi, qlen - lo)     # the interval in the alignment's orientation
    oq = a["q_st"] if a["strand"] == 1 else qlen - a["q_en"]
    n = 0
    for tok in CS_RE.findall(a["cs"] or ""):
        c = tok[0]
        if c == ":":
            oq += int(tok[1:])
        elif c == "*":
            if oa <= oq < ob:
                n += 1
            oq += 1
        elif c == "+":
            ln = len(tok) - 1
            n += max(0, min(oq + ln, ob) - max(oq, oa))
            oq += ln
        elif c == "-":
            if oa < oq < ob:
                n += len(tok) - 1
    return n


def query_at(a, t):
    """The forward-read position aligned to target position t (0-based) by alignment `a`."""
    qlen = a["qlen"]
    oq, rp = (a["q_st"] if a["strand"] == 1 else qlen - a["q_en"]), a["r_st"]
    for tok in CS_RE.findall(a["cs"] or ""):
        c = tok[0]
        if c == ":":
            ln = int(tok[1:])
            if rp <= t < rp + ln:
                oq += t - rp
                break
            oq, rp = oq + ln, rp + ln
        elif c == "*":
            if rp == t:
                break
            oq, rp = oq + 1, rp + 1
        elif c == "+":
            oq += len(tok) - 1
        elif c == "-":
            ln = len(tok) - 1
            if rp <= t < rp + ln:
                break
            rp += ln
    return oq if a["strand"] == 1 else qlen - 1 - oq


HAPLOTIG_COV = 0.95       # share of the contig that must align to ONE target of the site
HAPLOTIG_ID = 0.999       # same strain: HiFi assembly consensus error ~1e-4; a relative strain's contig is below
HAPLOTIG_OUTSIDE = 1000   # aligned bases of the contig on the site's sequence OUTSIDE the event
HAPLOTIG_MAXLEN = 50000   # a contig longer than span + 2 x FLANK + this cannot be a fragment of the locus


def _union_len(ivs):
    tot, cur = 0, None
    for a, b in sorted(ivs):
        if cur is None or a > cur[1]:
            if cur:
                tot += cur[1] - cur[0]
            cur = [a, b]
        else:
            cur[1] = max(cur[1], b)
    return tot + (cur[1] - cur[0] if cur else 0)


def haplotig_test(cseq, targets, mappy):
    """Does contig sequence `cseq` stand for the locus of a site? targets: [(label, sequence, (ev_lo, ev_hi) or None)],
    the site's own local sequences (reference window, every rebuilt haplotype) with the 0-based event interval on
    each. The contig is aligned (asm20) to every target; per target: cov = the union of the aligned query intervals
    / contig length (copy-number differences of a tandem array give several blocks), identity = aligned columns
    weighted over the blocks with indels >= LARGE excluded (`hit_columns`), outside = aligned contig bases on target
    sequence outside the event. Returns (best, all), a dict per target (label, cov, identity, outside, is_haplotig),
    best = the qualifying one with the highest coverage then identity, else the highest coverage."""
    rows = []
    for label, tseq, ev in targets:
        if not tseq:
            continue
        al = mappy.Aligner(seq=tseq, preset="asm20", n_threads=1)
        hs = sorted(al.map(cseq), key=lambda h: -(h.q_en - h.q_st))
        taken, cols, edits, outside = [], 0, 0, 0.0
        for h in hs:
            n = h.q_en - h.q_st
            if sum(max(0, min(h.q_en, b) - max(h.q_st, a)) for a, b in taken) > 0.5 * n:
                continue          # a secondary alignment of the same part of the contig
            taken.append((h.q_st, h.q_en))
            c, e = hit_columns(h)
            cols, edits = cols + c, edits + e
            span = h.r_en - h.r_st
            out = span if ev is None else span - max(0, min(h.r_en, ev[1]) - max(h.r_st, ev[0]))
            outside += h.mlen * out / span if span else 0
        cov = _union_len(taken) / len(cseq)
        ident = 1 - edits / cols if cols else 0.0
        rows.append(dict(target=label, cov=round(cov, 4), identity=round(ident, 5), outside=int(outside),
                         is_haplotig=cov >= HAPLOTIG_COV and ident >= HAPLOTIG_ID and outside >= HAPLOTIG_OUTSIDE))
    if not rows:
        return None, rows
    best = max(rows, key=lambda x: (x["is_haplotig"], x["cov"], x["identity"]))
    return best, rows


def site_haplotigs(site, ctgs, fa, mappy):
    """The contigs among `ctgs` (names the junction reads hit besides the host contig) that are an allele of THIS site
    assembled as a contig of its own (see `junction_placement`). Returns {contig: best row} for the qualifying ones and
    {contig: all rows} for every candidate (site.detail)."""
    r = site.r
    host = r["contig"]
    R = site.ctx["contigseq"]
    span = r["end"] - r["pos"] + 1
    found, every = {}, {}
    for c in sorted(ctgs):
        if c == host or c not in fa.references:
            continue
        if fa.get_reference_length(c) > span + 2 * FLANK + HAPLOTIG_MAXLEN:
            every[c] = "too_long"
            continue
        cseq = fa.fetch(c)
        lo, hi = max(0, r["pos"] - 1 - FLANK - len(cseq)), min(len(R), r["end"] + FLANK + len(cseq))
        targets = [("ref", R[lo:hi], (r["pos"] - 1 - lo, r["end"] - lo))]
        for h in site.haps:
            suf = h["name"][len(r["id"]):] or ".alt"
            targets.append(("hap" + suf, h["seq"], h["insert_span"]))
        best, rows = haplotig_test(cseq, targets, mappy)
        every[c] = rows
        if best is not None and best["is_haplotig"]:
            found[c] = best
    return found, every


def junction_placement(jaln, hits, host_ctg, own, margin=W, same_locus=frozenset()):
    """Whole-assembly placement of the junction reads (the audit's own uniqueness test for its read evidence).
    jaln: read -> {junction index: haplotype alignment with `qj`, the read position aligned to the junction};
    hits: read -> [Hit] of that read against the whole assembly; own = (start, end), 0-based, the host contig's part
    that the haplotype and the reference window stand for (the remap already made them compete).
    A read is placed elsewhere when some other locus aligns the read bases that both alignments cover, a stretch
    reaching `margin` bp past the junction on each side, with no more edits than the haplotype does there: those bases
    do not tell this site's junction from that locus (ties included; a large indel of the other alignment counts as
    its bases, so a relative carrying the region with a deletion does not take the read). Returns read -> detail:
    `junctions` = every junction whose bases another locus explains as well, `strict` = one explains them better (the
    read is that locus's molecule, not this site's, at every junction; `own_read_counts`).
    `same_locus`: contigs that are an allele of this site assembled as a contig of its own (`site_haplotigs`); their
    hits are this locus as much as the host's own window is. hifiasm-meta sometimes assembles the OTHER allele of a
    locus as a small primary contig of its own (a separate graph component, few reads, not purged); every read of that
    allele then 'fits elsewhere' and the record falls to UNPROVEN (susan2_1189_C DEL_13 / 45114_L = the empty site,
    susan2_163_C DEL_59 / 63699_L = the IS-less allele, susan_543_C INS_1 / 55404_L = the expanded array, 2026-11-23).
    A contig is that locus by sequence, not by name: it aligns over >= 95 % of its length to ONE of the site's own
    sequences (reference window or a rebuilt haplotype) at >= 0.999 on aligned columns (the same strain: a relative's
    contig is below it and stays another locus) with >= 1,000 aligned bases outside the event (a copy of the event
    alone, an IS or a mobile element elsewhere, shares no flank and never qualifies)."""
    out = {}
    for name, by_k in jaln.items():
        best, ks, strict = None, set(), False
        for k, a in by_k.items():
            qj = a["qj"]
            for h in hits.get(name, ()):
                if h.cs is None or h.ctg in same_locus or (h.ctg == host_ctg and h.r_st < own[1] and h.r_en > own[0]):
                    continue
                lo, hi = max(a["q_st"], h.q_st), min(a["q_en"], h.q_en)
                if lo > qj - margin or hi < qj + margin:
                    continue
                e_site = edits_in(a, lo, hi)
                e_other = edits_in(dict(strand=h.strand, q_st=h.q_st, q_en=h.q_en, qlen=h.qlen, r_st=h.r_st, cs=h.cs), lo, hi)
                if e_other <= e_site:
                    ks.add(k)
                    strict |= e_other < e_site
                if e_other <= e_site and (best is None or (e_other - e_site, lo - hi) < (best[0], best[1])):
                    best = (e_other - e_site, lo - hi, h, k, e_site, e_other)
        if best is None:
            out[name] = dict(elsewhere=False)
        else:
            _, span, h, k, e_site, e_other = best
            out[name] = dict(elsewhere=True, junction=k, junctions=sorted(ks), strict=strict,
                             where=f"{h.ctg}:{h.r_st + 1}-{h.r_en}{'+' if h.strand == 1 else '-'}",
                             ctg=h.ctg, bases=-span, edits_site=e_site, edits_other=e_other)
    return out


# ------------------------------------------------------------------------------------------------ HiFi junction census
def junction_census(bam, ctg, j, side, other=None, size=None):
    """side R: reads whose last aligned base is j (right-clipped); side L: reads whose first aligned base is j."""
    out = dict(prim=0, prim_q20=0, supp=0, sec=0, sa_link=0, sa_link_q20=0, cigar_del=0, span=0)
    positions = []
    for a in bam.fetch(ctg, max(0, j - TOL - 300), j + TOL + 300):
        if a.is_unmapped:
            continue
        edge = a.reference_end if side == "R" else a.reference_start + 1
        cl = clip_len(a, side)
        if cl >= CLIP and abs(edge - j) <= TOL:
            positions.append(edge)
            if a.is_secondary:
                out["sec"] += 1
            elif a.is_supplementary:
                out["supp"] += 1
            else:
                out["prim"] += 1
                if a.mapping_quality >= 20:
                    out["prim_q20"] += 1
            if other is not None and a.has_tag("SA") and not a.is_secondary:
                for sa in a.get_tag("SA").rstrip(";").split(";"):
                    s = sa.split(",")
                    if s[0] == ctg and abs(int(s[1]) - other) <= 2000:
                        out["sa_link"] += 1
                        if a.mapping_quality >= 20 and int(s[4]) >= 20:
                            out["sa_link_q20"] += 1
                        break
        if size and not a.is_secondary and not a.is_supplementary:
            rp = a.reference_start + 1
            for op, ln in a.cigartuples:
                if op == 2 and ln >= 0.5 * size and abs(rp - j) <= TOL:
                    out["cigar_del"] += 1
                if op in (0, 7, 8, 2, 3):
                    rp += ln
        if (not a.is_secondary and not a.is_supplementary and a.reference_start + 1 <= j - W and a.reference_end >= j + W
                and not big_indels_near(a, j)):
            out["span"] += 1
    out["mode"] = statistics.mode(positions) if positions else j
    out["n_pos"] = len(set(positions))
    return out


# ------------------------------------------------------------------------------------------------ reads of a site
def fetch_bam_reads(bam, ctg, start, end):
    """Every read with an alignment record overlapping [start, end) (0-based): the longest sequence, forward strand."""
    seqs = {}
    for a in bam.fetch(ctg, max(0, start), end):
        if a.query_sequence is None:
            continue
        s = a.query_sequence
        if a.is_reverse:
            s = revcomp(s)
        if a.query_name not in seqs or len(s) > len(seqs[a.query_name]):
            seqs[a.query_name] = s
    return seqs


def recruited_reads(recruited_fa, ctg, pos, tol=200):
    """Reads finddel extend recruited for the site at ctg:pos (header 'sites=ctg:P-P|...' of the recruited FASTA)."""
    out = {}
    if not recruited_fa or not os.path.exists(recruited_fa):
        return out
    keep, name, buf = False, None, []
    for line in open(recruited_fa):
        if line.startswith(">"):
            if keep and name:
                out[name] = "".join(buf)
            h = line[1:].rstrip("\n").split()
            name, buf = h[0], []
            keep = False
            for tok in h[1:]:
                if tok.startswith("sites="):
                    # 'sites=ctg:P-P|L;ctg:P-P|R' (one read may serve several sites and sides; the separator is ';')
                    for site in re.split(r"[;,]", tok[6:]):
                        c, rest = site.rsplit(":", 1) if ":" in site else ("", "")
                        if c == ctg:
                            try:
                                p = int(rest.split("-")[0].split("|")[0])
                            except ValueError:
                                continue
                            if abs(p - pos) <= tol:
                                keep = True
        elif keep:
            buf.append(line.strip())
    if keep and name:
        out[name] = "".join(buf)
    return out


def pool_reads(pool_fa, names, workdir):
    """Sequences of `names` from the raw pool (samtools faidx -r): (name -> sequence, names absent from the pool).

    The names are filtered through the pool's .fai first: `samtools faidx -r` aborts at the first name the index
    lacks (~0.5 % of a BAM's reads are not in pool.fa, hifiasm's input filter) and the old version neither checked
    the return code nor the index, so the read set truncated silently (2026-09-28 Mac scan; fixed 2026-10-01)."""
    if not pool_fa or not names:
        return {}, []
    fai = pool_fa + ".fai"
    if not os.path.exists(fai):
        raise FileNotFoundError(f"{fai}: the pool must be faidx-indexed (samtools faidx {pool_fa})")
    wanted = set(names)
    present = set()
    with open(fai) as fh:
        for line in fh:
            n = line.split("\t", 1)[0]
            if n in wanted:
                present.add(n)
                if len(present) == len(wanted):
                    break
    absent = sorted(wanted - present)
    if not present:
        return {}, absent
    lst = os.path.join(workdir, "pool_names.txt")
    with open(lst, "w") as fh:
        fh.write("\n".join(sorted(present)) + "\n")
    res = subprocess.run(["samtools", "faidx", "-r", lst, pool_fa], capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"samtools faidx -r {lst} {pool_fa} failed ({res.returncode}): {res.stderr.strip()}")
    seqs, name, buf = {}, None, []
    for line in res.stdout.splitlines():
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs, absent


# ------------------------------------------------------------------------------------------------ remap + tiling
def remap(hap, R, reads, threads, workdir):
    """Map every read against {reference window, haplotype}; per-junction read sets with identities, spanning reads,
    conflicts, reference-junction reads, and the ALT hits (for the tiling)."""
    import mappy
    rjs = hap["ref_junctions"]
    w0 = max(0, min(rjs) - FLANK)
    w1 = min(len(R), max(rjs) + FLANK)
    refwin = R[w0:w1]
    ref_j = [rj - w0 for rj in rjs]
    fa = os.path.join(workdir, hap["name"] + ".fa")
    with open(fa, "w") as fh:
        fh.write(f">REF\n{refwin}\n>ALT\n{hap['seq']}\n")
    al = mappy.Aligner(fa, preset="map-hifi", n_threads=threads)
    js, span, kind = hap["junctions"], hap["insert_span"], hap["kind"]
    per_j = [dict() for _ in js]      # read -> identity
    jaln = {}                          # read -> junction index -> the ALT alignment crossing it (the placement test)
    alt_hits, full, conflict, ref_span, ref_other = {}, set(), set(), set(), set()
    strand = {}
    for name, seq in reads.items():
        for x in al.map(seq, cs=True):
            if not x.is_primary:
                continue
            if x.ctg == "ALT":
                idn = hit_identity(x)
                hit_js = [k for k, j in enumerate(js) if crosses(x, j)]
                alt_hits.setdefault(name, []).append((x.r_st, x.r_en, idn, x.strand, tuple(cigar_walk(x.cigar, x.r_st))))
                if not hit_js:
                    continue
                strand[name] = x.strand
                for k in hit_js:
                    if idn >= per_j[k].get(name, 0):
                        a = dict(strand=x.strand, q_st=x.q_st, q_en=x.q_en, qlen=len(seq), r_st=x.r_st, r_en=x.r_en, cs=x.cs, j=js[k])
                        a["qj"] = query_at(a, js[k])
                        jaln.setdefault(name, {})[k] = a
                    per_j[k][name] = max(idn, per_j[k].get(name, 0))
                if len(hit_js) == len(js):
                    full.add(name)
                rclip = (len(seq) - x.q_en) if x.strand == 1 else x.q_st
                lclip = x.q_st if x.strand == 1 else (len(seq) - x.q_en)
                if span:
                    if kind == "one_sided_R" and x.r_en < span[1] - W and rclip >= CLIP:
                        conflict.add(name)
                    if kind == "one_sided_L" and x.r_st > span[0] + W and lclip >= CLIP:
                        conflict.add(name)
                    if kind == "two_sided" and len(js) == 2 and len(hit_js) == 1:
                        k = hit_js[0]
                        if k == 0 and x.r_en < span[1] - W and rclip >= CLIP:
                            conflict.add(name)
                        if k == 1 and x.r_st > span[0] + W and lclip >= CLIP:
                            conflict.add(name)
            else:
                if crosses(x, ref_j[0]):
                    ref_span.add(name)
                elif any(clipped_near(x, rj, len(seq)) for rj in ref_j):
                    ref_other.add(name)
    conflict -= full
    alt_reads = set().union(*per_j) if per_j else set()
    other = ref_other - alt_reads - ref_span
    ids = {n: max(d.get(n, 0) for d in per_j) for n in alt_reads}
    out = dict(hap=hap["name"], kind=kind, n_reads=len(reads), alt_any=len(alt_reads), alt_full=len(full),
               alt_conflict=len(conflict), ref_span=len(ref_span), other_allele=len(other),
               alt_fwd=sum(1 for n in alt_reads if strand.get(n) == 1), alt_rev=sum(1 for n in alt_reads if strand.get(n) == -1),
               alt_id_median=round(statistics.median(ids.values()), 4) if ids else None,
               alt_id_min=round(min(ids.values()), 4) if ids else None,
               af_indep=round(len(alt_reads) / (len(alt_reads) + len(ref_span)), 3) if (alt_reads or ref_span) else None)
    out["junctions"] = []
    for k, d in enumerate(per_j):
        out["junctions"].append(dict(n=len(d), n995=sum(1 for v in d.values() if v >= ID_HI),
                                     n98=sum(1 for v in d.values() if v >= ID_MID), reads={n: round(v, 4) for n, v in d.items()}))
    out["_alt_hits"] = alt_hits
    out["_sets"] = dict(full=sorted(full), conflict=sorted(conflict), ref_span=sorted(ref_span), other=sorted(other))
    out["_jaln"] = jaln
    out["_per_j"] = per_j              # unrounded identities: the JSON's `reads` are rounded to 4 decimals
    out["_strand"] = strand
    out["_hap_len"] = len(hap["seq"])
    return out


def junction_blocks(jaln, reads, allele_span, tag=""):
    """The host-side blocks of every junction read: for each junction it crosses, the read bases aligned to the
    haplotype on each side, from the junction to where the alignment ends on that side (by a clip or the read's end).
    Sides inside the allele (INS / REP / BND insert) are the record's claim and are not listed. Each block is mapped on
    its own against the whole assembly (a short block of a long read has no secondary hit of its own there); `tag`
    (the record id) keeps the query names of two records that share a read apart."""
    out = []
    for name, by_k in jaln.items():
        seq = reads[name]
        for k, a in by_k.items():
            j = a["j"]
            for lab, b0, b1 in (("L", a["r_st"], j), ("R", j, a["r_en"])):
                if b1 <= b0 or (allele_span and b0 >= allele_span[0] and b1 <= allele_span[1]):
                    continue
                qa, qb = sorted((query_at(a, b0), query_at(a, b1 - 1)))
                qb += 1
                if qb - qa < W:
                    continue
                out.append(dict(read=name, junction=k, side=lab, qa=qa, qb=qb, block=b1 - b0, aln=a,
                                query=f"{tag}|{name}|{len(seq)}|block{k}{lab}", seq=seq[qa:qb]))
    return out


def unanchored_reads(blocks, hits, host_ctg, own, slack=TOL, same_locus=frozenset()):
    """M61 in the audit, the same rule round 17 gave the pipeline: an aligned block that lies entirely inside a copy of
    sequence found elsewhere anchors nothing. A junction read whose block on a host side (`junction_blocks`) another
    locus of the assembly explains as well (a hit outside the site covering the block up to `slack` bp at its ends,
    with no more edits than the haplotype over the same read bases) does not place the junction here: it may belong to
    a molecule that shares the copy and goes on elsewhere (1230_C DEL_4: [other sequence][1,256 bp element][right
    flank], clipped where the haplotype continues with 1230_C's flank), or end inside the copy without telling which
    copy it is (1230_C DEL_1: [left flank][element] reads ending in the element, an insertion of the element as much as
    a deletion up to its copy). No identity cutoff: a relative's copy at 0.999 takes a read only where the read's block
    carries none of the differences. Returns read -> detail for the reads with an unanchored side (the first one found;
    `junctions` = every junction with an unanchored side, `strict` = a block another locus explains with fewer edits). `same_locus`: haplotig contigs of this site
    (`site_haplotigs`, `junction_placement`: an allele of the site assembled as its own contig is this locus, not
    another one; 1189_C DEL_13 / 45114_L, 163_C DEL_59 / 63699_L, 543_C INS_1 / 55404_L, 2026-11-23); their hits are
    skipped like the host's own window."""
    out = {}
    for b in blocks:
        if b["junction"] in out.get(b["read"], {}).get("junctions", ()):
            continue
        n = b["qb"] - b["qa"]
        for h in hits.get(b["query"], ()):
            if h.cs is None or h.ctg in same_locus or (h.ctg == host_ctg and h.r_st < own[1] and h.r_en > own[0]):
                continue
            if h.q_st > slack or h.q_en < n - slack:
                continue
            e_other = edits_in(dict(strand=h.strand, q_st=h.q_st, q_en=h.q_en, qlen=h.qlen, r_st=h.r_st, cs=h.cs), h.q_st, h.q_en)
            e_site = edits_in(b["aln"], b["qa"] + h.q_st, b["qa"] + h.q_en)
            if e_other <= e_site:
                d = out.setdefault(b["read"], dict(junction=b["junction"], side=b["side"], block=b["block"], read_bases=n,
                                                   edits_site=e_site, edits_other=e_other, junctions=[], strict=False,
                                                   where=f"{h.ctg}:{h.r_st + 1}-{h.r_en}{'+' if h.strand == 1 else '-'}"))
                d["junctions"].append(b["junction"])
                d["strict"] |= e_other < e_site
                break
    return out


def own_read_counts(rm, elsewhere, unanchored=None):
    """The remap's read counts without the reads that are not this site's: placed elsewhere in the assembly (their
    junction bases belong to another locus as much as to this one) or anchored on one side only by sequence another
    locus holds as well (`unanchored_reads`). Both are read -> detail (`junction_placement`, `unanchored_reads`), and
    the evidence is per junction: a read is removed at the junctions its detail names (2678_C INS_25_a1: reads through
    the whole insertion whose right-flank block is 305 bp that 1073665 holds too still place the left junction), and
    at every junction when another locus explains it with fewer edits (`strict`: that locus's molecule). Per-junction
    counts, the removed reads per junction by reason, alt reads, strands, identities, reads through every junction,
    independent AF."""
    unanchored = unanchored or {}

    def taken(m, n, k):
        d = m.get(n)
        return d is not None and (d["strict"] or k in d["junctions"])

    own_j, else_j, unanch_j, removed = [], [], [], set()
    for k, d in enumerate(rm["_per_j"]):
        e = {n for n in d if taken(elsewhere, n, k)}
        u = {n for n in d if taken(unanchored, n, k)} - e
        own_j.append({n: v for n, v in d.items() if n not in e and n not in u})
        else_j.append(len(e))
        unanch_j.append(len(u))
        removed |= e | u
    alt = set().union(*own_j) if own_j else set()
    ids = {n: max(d.get(n, 0) for d in own_j) for n in alt}
    strand, ref_span = rm["_strand"], rm["ref_span"]
    return dict(junction_n=[len(d) for d in own_j], junction_n995=[sum(1 for v in d.values() if v >= ID_HI) for d in own_j],
                junction_n98=[sum(1 for v in d.values() if v >= ID_MID) for d in own_j], junction_elsewhere=else_j,
                junction_unanchored=unanch_j, alt_any=len(alt), alt_full=len(set(rm["_sets"]["full"]) - removed),
                alt_fwd=sum(1 for n in alt if strand.get(n) == 1), alt_rev=sum(1 for n in alt if strand.get(n) == -1),
                alt_id_median=round(statistics.median(ids.values()), 4) if ids else None,
                alt_id_min=round(min(ids.values()), 4) if ids else None,
                af_indep=round(len(alt) / (len(alt) + ref_span), 3) if (alt or ref_span) else None)


def tiling(alt_hits, F, allele_len, step=TILE, margin=TILE_MARGIN):
    """At every `step` point inside the allele [F, F + allele_len) of the haplotype: reads whose ALT hit covers
    [p - margin, p + margin] with no >= LARGE indel inside, at >= 0.995 and at >= 0.98."""
    points = list(range(F + step, F + allele_len - step + 1, step)) if allele_len >= 2 * step else []
    if not points and allele_len >= 2 * margin:
        points = [F + allele_len // 2]
    c995, c98 = [], []
    for p in points:
        n995 = n98 = 0
        for name, hits in alt_hits.items():
            ok = False
            for r_st, r_en, idn, strand, walk in hits:
                if r_st > p - margin or r_en < p + margin:
                    continue
                if any(op in ("I", "D") and ln >= LARGE and re_ >= p - margin and rs <= p + margin for rs, re_, op, ln in walk):
                    continue
                ok = idn
                break
            if ok is not False:
                if ok >= ID_HI:
                    n995 += 1
                if ok >= ID_MID:
                    n98 += 1
        c995.append(n995)
        c98.append(n98)
    gaps = [p - F for p, n in zip(points, c995) if n <= 1]
    return dict(points=len(points), min995=min(c995) if c995 else None, median995=int(statistics.median(c995)) if c995 else None,
                min98=min(c98) if c98 else None, gaps995=len(gaps), gap_positions=gaps[:50])


# ------------------------------------------------------------------------------------------------ tails
def tails_at(bam, ctg, j, side, size=None):
    """Primary reads clipped (>= CLIP, soft) at j +- TOL on `side`; carrier / spanner identities; CIGAR carriers of a
    deletion of `size` at j; a second >= LARGE indel within W of the junction (compound haplotype)."""
    tails, carrier_id, spanner_id = [], [], []
    extra_indel = carriers = 0
    for a in bam.fetch(ctg, max(0, j - TOL - 300), j + TOL + 300):
        if a.is_unmapped or a.is_secondary or a.is_supplementary:
            continue
        edge = a.reference_end if side == "R" else a.reference_start + 1
        cl = clip_len(a, side, soft_only=True)
        near = big_indels_near(a, j)
        ai = aln_identity(a)                        # None = untested (no NM, no =/X): kept out of the id statistics
        if cl >= CLIP and abs(edge - j) <= TOL:
            q = a.query_sequence
            tail = q[-cl:] if side == "R" else q[:cl]
            tails.append(dict(read=a.query_name, clip=cl, mapq=a.mapping_quality,
                              identity=round(ai, 4) if ai is not None else None, seq=tail, edge=edge))
            if ai is not None:
                carrier_id.append(ai)
            carriers += 1
            if near:
                extra_indel += 1
        elif size and any(op == "D" and ln >= 0.5 * size and abs(rp - j) <= TOL for rp, op, ln in near):
            if ai is not None:
                carrier_id.append(ai)
            carriers += 1
            if any(not (op == "D" and ln >= 0.5 * size) for rp, op, ln in near):
                extra_indel += 1
        elif a.reference_start + 1 <= j - W and a.reference_end >= j + W and not near:
            if ai is not None:
                spanner_id.append(ai)
    tails.sort(key=lambda t: -t["clip"])
    med = lambda v: round(statistics.median(v), 4) if v else None
    return dict(tails=tails, carriers=carriers, carrier_id_median=med(carrier_id), carrier_id_min=round(min(carrier_id), 4) if carrier_id else None,
                spanner_id_median=med(spanner_id), n_spanners=len(spanner_id), extra_indel=extra_indel)


def circle_junctions(svtype, pos, end):
    """Where the reads of a deleted element's excised circle clip (2026-09-25): the circle runs from the element's END
    into its start, so its reads are clipped R at END (at END + the att core when the core also follows the element in
    the reference) and L at POS + 1. The deletion's own junctions (R at POS, L at END + 1) hold the excised
    chromosome's reads, not the circle's: the first version of this audit looked for the circle there."""
    if svtype in ("DEL", "REP") and end > pos:
        return [("R", end, "R"), ("L", pos + 1, "L")]
    return []


def circle_landing(hits, tail, side, host_ctg, pos, end, tol=TOL + 50):
    """Does a tail clipped at END (R) continue at the element's start POS + 1, or one clipped at POS + 1 (L) end at
    END? The junction-proximal block of the tail on the host contig, + strand, within `tol` (an att core <= 50 bp)."""
    n = len(tail_query(tail, side))
    for h in hits:
        if h.ctg != host_ctg or h.strand != 1 or h.blen < 200:
            continue
        if side == "R" and h.q_st < 100 and abs(h.r_st + 1 - (pos + 1)) <= tol:
            return True
        if side == "L" and h.q_en > n - 100 and abs(h.r_en - end) <= tol:
            return True
    return False


def tail_query(tail, side):
    """The part of a tail mapped against the assembly: its junction-proximal TAIL_CAP bases."""
    return tail[:TAIL_CAP] if side == "R" else tail[-TAIL_CAP:]


class Hit:
    """A PAF line with the attributes place_tail / copies_in_assembly read (the same names as mappy's hits)."""
    __slots__ = ("ctg", "r_st", "r_en", "q_st", "q_en", "qlen", "strand", "mapq", "mlen", "blen", "is_primary", "cs")

    def __init__(self, f):
        self.qlen, self.q_st, self.q_en = int(f[1]), int(f[2]), int(f[3])
        self.strand = 1 if f[4] == "+" else -1
        self.ctg, self.r_st, self.r_en = f[5], int(f[7]), int(f[8])
        self.mlen, self.blen, self.mapq = int(f[9]), int(f[10]), int(f[11])
        self.is_primary = any(x == "tp:A:P" for x in f[12:])
        self.cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), None)


class AsmMapper:
    """Every whole-assembly query of a run (tails, seeds, flanks, alleles, intervals) mapped in ONE minimap2 call.
    The CLI is used instead of mappy because mappy cannot relax `-f`: minimap2 drops the most frequent minimizers
    (top 0.02 %), so a tail lying entirely inside a multi-copy element finds NO hit at all and looks novel (2256_C's
    2.4 kb element with >= 50 copies, 2026-09-22). `-f 5000` keeps every minimizer seen up to 5,000 times."""

    def __init__(self, index, workdir, threads=8, preset="map-hifi", max_occ=5000, prefix="asm", cs=False):
        self.index, self.workdir, self.threads, self.preset, self.max_occ = index, workdir, threads, preset, max_occ
        self.prefix, self.cs = prefix, cs
        self.queries = collections.OrderedDict()
        self.hits = {}

    def add(self, name, seq):
        if seq:
            self.queries[name] = seq
        return name

    def run(self, log=print):
        if not self.queries:
            return
        fa = os.path.join(self.workdir, f"{self.prefix}_queries.fa")
        paf = os.path.join(self.workdir, f"{self.prefix}_hits.paf")
        with open(fa, "w") as fh:
            for n, q in self.queries.items():
                fh.write(f">{n}\n{q}\n")
        cmd = ["minimap2", "-t", str(self.threads), "-x", self.preset, "-c", "--secondary=yes", "-N", "100", "-p", "0.5",
               "-f", str(self.max_occ)] + (["--cs"] if self.cs else []) + [self.index, fa]
        log(f"[audit] minimap2 on {len(self.queries)} {self.prefix} queries: {' '.join(cmd[:-2])} ...")
        with open(paf, "w") as out, open(os.path.join(self.workdir, f"{self.prefix}_hits.log"), "w") as err:
            subprocess.run(cmd, stdout=out, stderr=err, check=True)
        self.hits = collections.defaultdict(list)
        for line in open(paf):
            f = line.rstrip("\n").split("\t")
            self.hits[f[0]].append(Hit(f))

    def get(self, name):
        return self.hits.get(name, [])


def place_tail(hits, tail, side, host_ctg=None, host_al=None, pos=None, end=None):
    """One tail against the whole assembly. Returns the proximal landing block, whether the whole tail lies in it, a
    second copy of that block, the DEL / REP landing class, and whether the rest of the tail returns to POS + 1."""
    q = tail_query(tail, side)
    n = len(q)
    hits = [h for h in hits if h.blen >= 200]
    prox = [h for h in hits if (h.q_st < 100 if side == "R" else h.q_en > n - 100)]
    out = dict(cls="novel", best=None, second=None, covered=False, landing="", returns_to_pos=False, block_len=0)
    if not prox:
        return out
    best = max(prox, key=lambda h: h.mlen)
    bid = round(best.mlen / best.blen, 4)
    out["best"] = f"{best.ctg}:{best.r_st + 1}-{best.r_en}{'+' if best.strand == 1 else '-'} id={bid} q={best.q_st}-{best.q_en} mq={best.mapq}"
    out["block_len"] = best.q_en - best.q_st
    out["covered"] = (best.q_en - best.q_st) >= n - 200
    second = None
    for h in hits:
        if h is best:
            continue
        if h.ctg == best.ctg and h.r_st < best.r_en + 100 and h.r_en > best.r_st - 100:
            continue
        # the second copy must cover the same part of the tail as the best block
        ov = min(h.q_en, best.q_en) - max(h.q_st, best.q_st)
        if ov < 0.8 * (best.q_en - best.q_st):
            continue
        hid = h.mlen / h.blen
        if hid >= 0.95 and (second is None or h.mlen > second.mlen):
            second = h
    if second is not None:
        out["second"] = f"{second.ctg}:{second.r_st + 1}-{second.r_en}{'+' if second.strand == 1 else '-'} id={round(second.mlen / second.blen, 4)}"
    out["cls"] = "repeat" if (second is not None and out["covered"]) else ("unique" if second is None else "unique_beyond_block")
    # the landing is judged on the host contig's own copy of the block (equal copies elsewhere make it `repeat`, they
    # do not move it): the pipeline placed the tail on the host, and that placement is what is being tested
    host_hits = [h for h in prox if h.ctg == host_ctg and h.mlen >= 0.9 * best.mlen] if host_ctg else []
    hb = max(host_hits, key=lambda h: h.mlen) if host_hits else None
    if hb is not None and pos is not None and end is not None:
        land = (hb.r_st + 1 if hb.strand == 1 else hb.r_en) if side == "R" else (hb.r_en if hb.strand == 1 else hb.r_st + 1)
        out["land_pos"] = land
        if hb.strand == 1:
            if side == "R" and abs(land - (end + 1)) <= 2000:
                out["landing"] = "far_junction"
            elif side == "L" and abs(land - pos) <= 2000:
                out["landing"] = "far_junction"
            else:
                out["landing"] = "elsewhere"
        else:
            out["landing"] = "elsewhere"
        # the rest of the tail beyond the landed block: does it continue at POS + 1 (an insertion of the block)?
        rest = q[hb.q_en:] if side == "R" else q[:hb.q_st]
        if host_al is not None and len(rest) >= 200 and not out["covered"]:
            for h in host_al.map(rest):
                if h.blen < 200 or h.strand != 1:
                    continue
                if side == "R" and h.q_st < 100 and abs(h.r_st + 1 - (pos + 1)) <= 2000:
                    out["returns_to_pos"] = True
                if side == "L" and h.q_en > len(rest) - 100 and abs(h.r_en - end) <= 2000:
                    out["returns_to_pos"] = True
    return out


def copies_in_assembly(hits, seq, own=None, min_frac=0.8, min_id=0.95):
    """Blocks of >= min_frac of seq at >= min_id anywhere in the assembly, excluding the own location (ctg, start, end)."""
    n, where = 0, []
    if not seq:
        return 0, []
    for h in hits:
        if h.blen < min_frac * len(seq) or h.mlen / h.blen < min_id:
            continue
        if own and h.ctg == own[0] and h.r_st < own[2] and h.r_en > own[1]:
            continue
        n += 1
        if len(where) < 5:
            where.append(f"{h.ctg}:{h.r_st + 1}-{h.r_en}{'+' if h.strand == 1 else '-'} id={round(h.mlen / h.blen, 3)}")
    return n, where


def allele_vs_assembly(hits, allele, host_ctg, own):
    """Blocks >= 2 kb of the allele in the assembly, fraction of the allele covered at >= 0.95, fraction on the host
    contig outside the event (any identity >= 0.7) and its identity; `regions` = the blocks >= 2 kb at >= 0.9 whose
    primary reads the remap should also see (the allele's reads may have their primary alignment there)."""
    blocks, cov95, host, regions = [], [], [], []
    if len(allele) < 500:
        return dict(blocks=[], covered95=0.0, host_frac=0.0, host_id=None, regions=[])
    for h in hits:
        if h.blen < 500:
            continue
        idn = h.mlen / h.blen
        if h.blen >= 2000 and len(blocks) < 12:
            blocks.append(f"q{h.q_st}-{h.q_en}->{h.ctg}:{h.r_st + 1}-{h.r_en}{'+' if h.strand == 1 else '-'} id={round(idn, 4)} mq={h.mapq}")
        if h.blen >= 2000 and idn >= 0.8 and len(regions) < 20:      # 108_C: this strain's interior reads sit on 106608_L at 0.896
            regions.append((h.ctg, h.r_st, h.r_en))
        if idn >= 0.95:
            cov95.append((h.q_st, h.q_en))
        if h.ctg == host_ctg and idn >= 0.7 and not (h.r_st < own[1] and h.r_en > own[0]):
            host.append((h.q_st, h.q_en, idn))

    def covered(iv):
        tot, cur = 0, None
        for a, b in sorted(iv):
            if cur is None or a > cur[1]:
                if cur:
                    tot += cur[1] - cur[0]
                cur = [a, b]
            else:
                cur[1] = max(cur[1], b)
        if cur:
            tot += cur[1] - cur[0]
        return tot
    hb = covered([(a, b) for a, b, _ in host])
    hid = round(sum((b - a) * i for a, b, i in host) / max(1, sum(b - a for a, b, _ in host)), 4) if host else None
    return dict(blocks=blocks, covered95=round(covered(cov95) / len(allele), 3), host_frac=round(hb / len(allele), 3), host_id=hid, regions=regions)


def colocated_ins_landing(recs, r, host_al, tol=50):
    """M09: a complete INS at this DEL / REP's POS whose ALT maps in full to the host contig starting at END + 1 is the
    block the 'deletion' reads land in; the deletion is that insertion. Returns the ids of such INS records."""
    out = []
    if host_al is None or r["svtype"] not in ("DEL", "REP") or r["end"] <= r["pos"]:
        return out
    for o in recs:
        if o["svtype"] != "INS" or o["alt"].startswith("<") or o["lower_bound"] or abs(o["pos"] - r["pos"]) > tol or o["id"] == r["id"]:
            continue
        ins = o["alt"][1:]
        if len(ins) < 200:
            continue
        for h in host_al.map(ins):
            if h.strand == 1 and (h.q_en - h.q_st) >= 0.9 * len(ins) and abs(h.r_st + 1 - (r["end"] + 1)) <= 100:
                out.append(o["id"])
                break
    return out


def region_reads(bam, regions, host_ctg, own, pad=2000):
    """Primary reads of the assembly regions an allele maps to (their primary alignment is there, not at the site)."""
    seqs = {}
    for ctg, s, e in regions:
        if ctg == host_ctg and s < own[1] and e > own[0]:
            continue
        if bam.get_tid(ctg) < 0:
            continue    # a one-genome BAM (finddel map --ref genome.fa) holds no other contig: no read is placed there
        for a in bam.fetch(ctg, max(0, s - pad), e + pad):
            if a.is_secondary or a.is_supplementary or a.query_sequence is None:
                continue
            q = a.query_sequence
            if a.is_reverse:
                q = revcomp(q)
            if a.query_name not in seqs or len(q) > len(seqs[a.query_name]):
                seqs[a.query_name] = q
    return seqs


# ------------------------------------------------------------------------------------------------ Illumina, depth
def illumina_at(il, ctg, j, side, expect):
    piles, match, tested, span = {}, 0, 0, 0
    for a in il.fetch(ctg, max(0, j - 600), j + 600):
        if a.is_unmapped or a.is_secondary or a.is_supplementary or a.mapping_quality < 1:
            continue
        if a.reference_start + 1 <= j - 20 and a.reference_end >= j + 20:
            span += 1
        cl = clip_len(a, side, soft_only=True)
        if cl < 20:
            continue
        edge = a.reference_end if side == "R" else a.reference_start + 1
        piles[edge] = piles.get(edge, 0) + 1
        if abs(edge - j) <= 2 and a.query_sequence and expect:
            q = a.query_sequence[-cl:][:150] if side == "R" else a.query_sequence[:cl][-150:]
            tested += 1
            tgt = expect[:len(q) + 80] if side == "R" else expect[-(len(q) + 80):]
            if hw_identity(q, tgt) >= 0.9:
                match += 1
    return dict(clip=sum(v for k, v in piles.items() if abs(k - j) <= 2),
                bg=max([v for k, v in piles.items() if abs(k - j) > 10] or [0]), tested=tested, match=match, span=span)


def mean_depth(bam_path, ctg, s, e):
    if e < s:
        return None
    o = subprocess.run(["samtools", "depth", "-a", "-Q", "20", "-G", "0x904", "-r", f"{ctg}:{s}-{e}", bam_path],
                       capture_output=True, text=True).stdout
    v = [int(l.split("\t")[2]) for l in o.splitlines()]
    return round(sum(v) / len(v), 1) if v else None


# ------------------------------------------------------------------------------------------------ essential genes
# The GTDB-Tk r232 bac120 + ar53 marker HMMs: near-universal single-copy genes, each model with its authors' trusted
# cutoff. Pinned to r232 so an audit is reproducible.
MARKER_HMMS = ("/shared/db/gtdbtk/r232/markers/tigrfam/tigrfam.hmm", "/shared/db/gtdbtk/r232/markers/pfam/Pfam-A.hmm")
# The essential tier: the translation, transcription and Sec machinery among those markers, genes no cell grows without.
# The other GTDB markers (repair, chaperones, replication, metabolism) are reported as `core`, information only.
# GTDB has no model for bacterial EF-Tu (TIGR00485), bacterial S10 (TIGR01049) or MCM: they are often multi-copy.
ESSENTIAL = {
    # ribosomal proteins
    "PF00466": "uL10", "PF00827": "eL15", "PF01280": "eL19", "PF00687": "uL1", "PF01090": "eS19", "PF01200": "eS28",
    "PF01015": "eS1", "PF00900": "eS4", "PF00410": "uS8", "PF00380": "uS9",
    "TIGR00029": "bS20", "TIGR00059": "bL17", "TIGR00061": "bL21", "TIGR00158": "bL9", "TIGR00166": "bS6",
    "TIGR00279": "uL16", "TIGR00717": "bS1", "TIGR00982": "uS12", "TIGR01008": "uS3", "TIGR01009": "uS3",
    "TIGR01011": "uS2", "TIGR01012": "uS2", "TIGR01017": "uS4", "TIGR01018": "uS4", "TIGR01020": "uS5",
    "TIGR01021": "uS5", "TIGR01028": "uS7", "TIGR01029": "uS7", "TIGR01032": "bL20", "TIGR01044": "uL22",
    "TIGR01046": "uS10", "TIGR01066": "uL13", "TIGR01071": "uL15", "TIGR01079": "uL24", "TIGR01164": "uL16",
    "TIGR01169": "uL1", "TIGR01171": "uL2", "TIGR01632": "uL11", "TIGR03625": "uL3", "TIGR03626": "uL3",
    "TIGR03627": "uS9", "TIGR03628": "uS11", "TIGR03629": "uS13", "TIGR03632": "uS11", "TIGR03654": "uL6",
    "TIGR03672": "uL4", "TIGR03673": "uL14", "TIGR03953": "uL4",
    # translation factors
    "TIGR00483": "EF-1A", "TIGR00116": "EF-Ts", "TIGR00487": "IF-2", "TIGR00491": "aIF-2", "TIGR00168": "IF-3",
    "TIGR03680": "aIF-2g", "PF07541": "eIF-2a", "TIGR00037": "eIF-5A", "TIGR00019": "RF1", "TIGR00020": "RF2",
    "TIGR03676": "aRF1", "TIGR00496": "frr",
    # aminoacyl-tRNA synthetases
    "TIGR00344": "alaS", "TIGR00392": "ileS", "TIGR00396": "leuS", "TIGR00398": "metG", "TIGR00414": "serS",
    "TIGR00435": "cysS", "TIGR00442": "hisS", "TIGR00456": "argS", "TIGR00459": "aspS", "TIGR00468": "pheS",
    "TIGR00472": "pheT", "TIGR00134": "gatE",
    # RNA polymerase
    "TIGR02027": "rpoA", "TIGR02013": "rpoB", "TIGR02386": "rpoC", "PF01000": "rpoA/D", "TIGR02390": "rpoA1",
    "TIGR02389": "rpoA2", "TIGR03670": "rpoB", "TIGR00448": "rpoE",
    # protein export
    "TIGR00967": "secY", "TIGR00964": "secE", "TIGR00963": "secA", "TIGR00959": "ffh", "TIGR00064": "ftsY",
}
MIN_INSERT_SCAN = 300       # an inserted allele shorter than this holds no gene worth scanning

Marker = collections.namedtuple("Marker", "acc name tier start end strand score")


def load_marker_hmms(paths=MARKER_HMMS):
    from pyhmmer import plan7
    hmms = []
    for p in paths:
        with plan7.HMMFile(p) as fh:
            hmms.extend(fh)
    return hmms


def marker_name(acc, hmm):
    if acc in ESSENTIAL:
        return ESSENTIAL[acc]
    desc = hmm.description or ""
    head = desc.split(":")[0].strip() if ":" in desc else ""
    return head if head and not head.startswith("TIGR") else (hmm.name or acc)


def scan_markers(seq, hmms, threads=1):
    """GTDB markers on `seq`: pyrodigal genes (meta mode: the sequence may be one element or one contig), hmmsearch at
    the models' trusted cutoffs, each gene its best-scoring model. Markers carry 1-based closed coordinates on `seq`.
    Limit: the meta models cover translation tables 11 and 4, so a code-25 genome (some CPR) loses genes at UGA."""
    import pyrodigal
    from pyhmmer import easel, hmmer
    if not hmms or len(seq) < 90:
        return []
    genes = pyrodigal.GeneFinder(meta=True).find_genes(seq.upper().encode())
    if not len(genes):
        return []
    alpha = easel.Alphabet.amino()
    block = easel.DigitalSequenceBlock(alpha, [easel.TextSequence(name=str(i).encode(), sequence=g.translate(include_stop=False)).digitize(alpha)
                                               for i, g in enumerate(genes)])
    best = {}
    for hits in hmmer.hmmsearch(hmms, block, cpus=threads, bit_cutoffs="trusted"):
        acc = (hits.query.accession or hits.query.name).split(".")[0]
        for h in hits.included:
            i = int(h.name.decode() if isinstance(h.name, bytes) else h.name)
            if i not in best or h.score > best[i][1]:
                best[i] = (acc, h.score, hits.query)
    out = []
    for i, (acc, score, hmm) in sorted(best.items()):
        g = genes[i]
        out.append(Marker(acc, marker_name(acc, hmm), "essential" if acc in ESSENTIAL else "core", g.begin, g.end, g.strand, round(score, 1)))
    return out


def fmt_markers(markers, where=None):
    return ";".join(f"{mk.name}@{mk.start}-{mk.end}" + (f"({where[k]})" if where and where.get(k) else "")
                    for k, mk in enumerate(markers)) or None


def essential_status(host_markers, pos, end, insert_markers=()):
    """The essential genes a deletion of the 1-based interval [pos + 1, end] removes. A gene lying entirely inside is
    `rescued` when the host carries the same marker outside the interval, or the inserted allele (REP) carries it;
    otherwise `unrescued` (the whole-assembly test in finish() decides whether another contig holds a copy). A gene
    cut by a breakpoint is listed (`cut`), not judged: how much of it survives is not decided here."""
    lo, hi = pos + 1, end
    inside = [mk for mk in host_markers if mk.start >= lo and mk.end <= hi]
    cut = [mk for mk in host_markers if mk.tier == "essential" and mk.start <= hi and mk.end >= lo and not (mk.start >= lo and mk.end <= hi)]
    outside = collections.defaultdict(list)
    for mk in host_markers:
        if mk.end < lo or mk.start > hi:
            outside[mk.acc].append(mk)
    in_insert = {mk.acc for mk in insert_markers}
    rescued, rescued_by, unrescued = [], [], []
    for mk in inside:
        if mk.tier != "essential":
            continue
        if outside[mk.acc]:
            rescued.append(mk)
            rescued_by.append(f"host {outside[mk.acc][0].start}-{outside[mk.acc][0].end}")
        elif mk.acc in in_insert:
            rescued.append(mk)
            rescued_by.append("insert")
        else:
            unrescued.append(mk)
    return dict(essential=[mk for mk in inside if mk.tier == "essential"], core=[mk for mk in inside if mk.tier == "core"], cut=cut,
                rescued=rescued, rescued_by=rescued_by, unrescued=unrescued)


# ------------------------------------------------------------------------------------------------ rubric
def rubric(m):
    """The fixed verdict. `m` is the per-record metrics dict written to audit.tsv (see the module docstring)."""
    flags = []
    t = m["svtype"]
    js = m["junction_n995"]
    j98 = m["junction_n98"]
    jany = m["junction_n"]
    two_sided = m["kind"] == "two_sided"
    deletion_like = t in ("DEL", "REP") and m["end"] > m["pos"]
    # the junction counts are the site's own reads: reads another locus of the assembly explains as well (je) and reads
    # anchored on one side only by sequence another locus holds as well (jl) are removed before the rubric sees them
    je = m.get("junction_elsewhere") or []
    jl = m.get("junction_unanchored") or []
    for k, lab in enumerate(("L", "R")[:len(js)]):
        if jany[k] == 0:
            flags.append(f"no_read_{lab}")
        elif j98[k] < 2:
            flags.append(f"thin_{lab}")
        elif js[k] < 2:
            flags.append(f"relative_strain_{lab}")
        elif js[k] < 3:
            flags.append(f"two_reads_{lab}")
        if k < len(je) and je[k]:
            flags.append(f"junction_reads_elsewhere_{lab}")
        if k < len(jl) and jl[k]:
            flags.append(f"junction_reads_unanchored_{lab}")
    if m.get("junction_reads_tested") is None and m["alt_any"]:
        flags.append("junction_placement_untested")
    if (m["alt_fwd"] == 0 or m["alt_rev"] == 0) and m["alt_any"]:
        flags.append("one_strand")
    if len(js) == 2 and two_sided and ((js[0] >= 3 and js[1] == 0 and j98[1] >= 2) or (js[1] >= 3 and js[0] == 0 and j98[0] >= 2)):
        # one junction carried by this strain's reads, the other only by a relative's: the allele joins two genomes
        # (3589_C INS_16: the walk crossed a multi-copy IS into a relative's chromosome, M10 / M12)
        flags.append("junction_strain_mismatch")
    if m["alt_conflict"] >= 2 and two_sided and t in ("INS", "REP", "DUP"):
        flags.append("other_allele_reads")       # reads leave the allele early with a clip: another allele at the site, or an ALT error
    if m["carriers"] >= 2 and m["extra_indel"] >= 0.8 * m["carriers"]:
        flags.append("compound_haplotype")
    if m["tiling_points"]:
        if m["tiling_gaps995"] > 0:
            flags.append("interior_relative_only" if (m["tiling_min98"] or 0) >= 2 else "interior_gap")
    elif t in ("INS", "REP") and m["inslen"] >= 2 * TILE_MARGIN and two_sided:
        flags.append("interior_untested")
    for lab in ("L", "R"):
        n = m[f"tails_{lab}"]
        if n and m[f"tails_repeat_{lab}"] == n:
            flags.append(f"tails_all_repeat_{lab}")
        if m[f"seed_copies_{lab}"] >= 2:
            flags.append(f"seed_repeat_{lab}")
    # M11: a side whose tails are all repeat while its seed has copies rests on the repeat - unless >= 3 reads span
    # the whole allele end to end and each junction carries >= 3 of this strain's reads: then the attachment is
    # proven independently of the repeat (the gold set's 30 IS insertions, decided by shuai 2026-09-28)
    repeat_attachment = any(f"tails_all_repeat_{lab}" in flags and f"seed_repeat_{lab}" in flags for lab in ("L", "R"))
    if repeat_attachment and (m["alt_full"] or 0) >= 3 and len(js) == 2 and all(n >= 3 for n in js):
        repeat_attachment = False
        flags.append("repeat_attachment_spanned")
    far_evidence = 0
    deletion = t == "DEL" and m["end"] > m["pos"]      # a REP's far junction is read through its insert (junction R), not by a landing
    if deletion:
        # far-breakpoint reads: CIGAR carriers, plus either the split reads whose primary and SA segment are both
        # placed at MAPQ >= 20 with the SA at END+1 (the aligner joined the two junctions inside one read) or the tails
        # landing uniquely at END+1, whichever is larger: a split read's own tail lands where its SA lies, so the two
        # counts are mostly the same reads. The SA link is needed because the tail placement masks the host contig's
        # own alignment, and a homolog elsewhere then turns a unique far junction into `landing_repeat` (Methanoperedens
        # soil_s4_1 109_C DEL_2, 54 kb: 6 split reads at MAPQ 60 / 60, every tail called repeat; shuai 2026-10-09)
        far_evidence = m["cigar_del"] + max(m.get("sa_link_q20") or 0, m["land_far_unique_L"] + m["land_far_unique_R"])
        if m["land_short_L"] >= 2 and m["returns_to_pos_L"] >= 2:
            flags.append("landing_is_insertion")
        if m["colocated_ins_landing"] and far_evidence == 0:
            flags.append("landing_is_colocated_ins")
        if far_evidence == 0 and (m["land_far_repeat_L"] + m["land_far_repeat_R"]) > 0:
            flags.append("landing_repeat")
        if far_evidence == 0 and m["land_short_L"] >= 2:
            flags.append("landing_short")
    if deletion_like:
        if m["circle_L"] + m["circle_R"] >= 2:
            flags.append("excised_circle")
        if m["depth_ratio_measured"] is not None and m["depth_expected"] is not None and m["depth_ratio_measured"] >= m["depth_expected"] + 0.25:
            flags.append("depth_not_depleted")
    if m["allele_host_frac"] >= 0.5 and (m["allele_host_id"] or 1) < 0.95:
        flags.append("allele_is_host_relative")
    # essential genes: a cell carrying the deletion would lack a gene of its translation / transcription / Sec machinery
    # (3722_L DEL_9: EF-1A, uS10, argS; M61 1230_C DEL_4: the S10-spc-alpha operon). No copy on the host, in the
    # insert or anywhere in the assembly: the deletion cannot be a loss. A copy on another contig only: that contig
    # is a fragment of the same genome or the relative whose reads made the record; the reads do not decide which.
    if m.get("genes_tested") is None:
        if deletion_like or t in ("INS", "REP"):
            flags.append("essential_genes_untested")
    else:
        if deletion_like:
            lost, unres = m.get("ess_lost"), m.get("ess_unrescued") or 0
            if (lost or 0) >= 1:
                flags.append("essential_genes_deleted")
            if unres > (lost or 0):
                flags.append("essential_genes_deleted_copy_elsewhere" if lost is not None else "essential_genes_deleted_elsewhere_untested")
        if t in ("INS", "REP") and m.get("ess_insert"):
            flags.append("essential_genes_in_insert")     # 3589_C INS_16: a walk into a relative's chromosome carries its core genes
    if m["lower_bound"]:
        flags.append("lower_bound")
    if m["illumina_clip_L"] is None:
        flags.append("no_illumina")
    elif (m["illumina_match_L"] or 0) + (m["illumina_match_R"] or 0) == 0:
        flags.append("illumina_none")
    # decide
    if all(n == 0 for n in jany) and not any(je) and not any(jl):
        v = "FALSE"
    elif "landing_is_insertion" in flags or "landing_is_colocated_ins" in flags or "essential_genes_deleted" in flags:
        v = "FALSE"
    elif "compound_haplotype" in flags:
        v = "WRONG_DETAIL"
    elif any(f.startswith(("no_read_", "thin_")) for f in flags) or "interior_gap" in flags \
            or "landing_repeat" in flags or "landing_short" in flags or "junction_strain_mismatch" in flags \
            or repeat_attachment or "allele_is_host_relative" in flags \
            or "essential_genes_deleted_copy_elsewhere" in flags or "essential_genes_deleted_elsewhere_untested" in flags:
        v = "UNPROVEN"
    elif all(n >= 3 for n in js) and "one_strand" not in flags and "interior_untested" not in flags and "interior_relative_only" not in flags \
            and (not m["tiling_points"] or m["tiling_min995"] >= 2) and (not deletion or far_evidence >= 2) and not m["lower_bound"]:
        v = "RELIABLE"
    else:
        v = "CREDIBLE"
    return v, flags


COLUMNS = ["contig", "id", "svtype", "pos", "end", "size", "inslen", "filter", "support", "support_l", "support_r", "spanning", "af",
           "id_median", "id_min", "closure", "status", "alt_contigs", "site_alleles", "lower_bound", "colocated", "colocated_ins_len",
           "colocated_ins_landing",
           "kind", "hap", "hap_group", "n_reads", "n_reads_bam", "n_reads_recruited", "n_reads_region", "n_reads_pool",
           "alt_any", "alt_full", "alt_conflict", "ref_span", "other_allele", "alt_fwd", "alt_rev",
           "alt_id_median", "alt_id_min", "af_indep", "junction_n", "junction_n995", "junction_n98",
           "junction_elsewhere", "junction_unanchored", "junction_elsewhere_where", "junction_reads_tested", "haplotigs",
           "census_prim_q20_L", "census_prim_L", "census_supp_L", "census_sec_L", "census_span_L", "census_mode_L",
           "census_prim_q20_R", "census_prim_R", "census_supp_R", "census_sec_R", "census_span_R", "census_mode_R",
           "sa_link", "sa_link_q20", "cigar_del", "carriers", "extra_indel", "carrier_id_median", "spanner_id_median",
           "tiling_points", "tiling_min995", "tiling_median995", "tiling_min98", "tiling_gaps995", "tiling_gap_positions",
           "tails_L", "tails_novel_L", "tails_unique_L", "tails_repeat_L", "land_far_unique_L", "land_far_repeat_L", "land_short_L",
           "land_block_len_L", "returns_to_pos_L", "circle_L",
           "tails_R", "tails_novel_R", "tails_unique_R", "tails_repeat_R", "land_far_unique_R", "land_far_repeat_R", "land_short_R",
           "land_block_len_R", "returns_to_pos_R", "circle_R",
           "seed_copies_L", "seed_copies_R", "flank_copies_L", "flank_copies_R", "interval_copies",
           "allele_covered95", "allele_host_frac", "allele_host_id", "allele_blocks",
           "illumina_clip_L", "illumina_bg_L", "illumina_match_L", "illumina_tested_L", "illumina_clip_R", "illumina_bg_R", "illumina_match_R", "illumina_tested_R",
           "depth_in", "depth_flank", "depth_ratio_measured", "depth_expected",
           "genes_tested", "ess_interval", "ess_cut", "ess_rescued", "ess_unrescued", "ess_lost", "ess_elsewhere", "core_interval",
           "ess_insert", "core_insert", "verdict", "flags"]


def empty_metrics():
    m = {c: None for c in COLUMNS}
    for c in ("alt_any", "alt_full", "alt_conflict", "ref_span", "other_allele", "alt_fwd", "alt_rev", "sa_link", "sa_link_q20", "cigar_del",
              "carriers", "extra_indel", "tiling_points", "tiling_gaps995", "seed_copies_L", "seed_copies_R", "flank_copies_L", "flank_copies_R",
              "interval_copies", "n_reads", "n_reads_bam", "n_reads_recruited", "n_reads_region", "n_reads_pool"):
        m[c] = 0
    for lab in ("L", "R"):
        for c in ("tails", "tails_novel", "tails_unique", "tails_repeat", "land_far_unique", "land_far_repeat", "land_short", "land_block_len",
                  "returns_to_pos", "circle"):
            m[f"{c}_{lab}"] = 0
    m["allele_host_frac"] = 0.0
    m["allele_covered95"] = 0.0
    m["colocated_ins_len"] = []
    m["colocated_ins_landing"] = []
    m["junction_n"] = m["junction_n995"] = m["junction_n98"] = []
    m["junction_elsewhere"] = []
    m["junction_unanchored"] = []
    return m


# ------------------------------------------------------------------------------------------------ driver
class Site:
    """One record's state between the passes (each whole-assembly mapping runs once for every record in between: tails /
    seeds / flanks after prepare(), the junction reads after finish())."""

    def __init__(self, r, recs, ctx):
        self.r, self.recs, self.ctx = r, recs, ctx
        self.m = empty_metrics()
        self.detail = dict(id=r["id"])
        self.queries = {}          # role -> query name in the AsmMapper
        self.tail_sets = {}        # lab -> (junction, side, tails_at() result)
        self.haps = []


def prepare(site, mapper, log):
    """Pass 1: VCF fields, junction census, clipped tails, haplotypes; every whole-assembly query registered."""
    r, recs, ctx, m = site.r, site.recs, site.ctx, site.m
    ctg, ctgseq, bam, t = r["contig"], ctx["contigseq"], ctx["bam"], r["svtype"]
    m.update(contig=ctx["short"], id=r["id"], svtype=t, pos=r["pos"], end=r["end"], size=event_size(r), inslen=r["inslen"],
             filter=r["filter"], support=r["support"], support_l=r["support_l"], support_r=r["support_r"], spanning=r["spanning"], af=r["af"],
             id_median=r["id_median"], id_min=r["id_min"], closure=r["closure"], status=r["status"], alt_contigs=r["alt_contigs"],
             site_alleles=r["site_alleles"], lower_bound=int(r["lower_bound"]))
    co, ins_len = colocated(recs, r)
    m["colocated"], m["colocated_ins_len"] = ",".join(co), ins_len
    m["colocated_ins_landing"] = colocated_ins_landing(recs, r, ctx["host_al"])
    deletion_like = t in ("DEL", "REP") and r["end"] > r["pos"]
    site.deletion_like = deletion_like
    jL, jR = r["pos"], (r["end"] + 1 if r["end"] > r["pos"] else r["pos"] + 1)
    sides = [("L", jL, "R"), ("R", jR, "L")]
    if t == "BND":
        sides = [("L", r["pos"], "R")] if (r["one_sided"] or "R") == "R" else [("R", r["pos"], "L")]
    site.sides = sides
    census = {}
    for lab, j, side in sides:
        other = (jR if lab == "L" else jL) if deletion_like else None
        c = junction_census(bam, ctg, j, side, other=other, size=(r["end"] - r["pos"]) if deletion_like else None)
        census[lab] = c
        for k in ("prim_q20", "prim", "supp", "sec", "span", "mode"):
            m[f"census_{k}_{lab}"] = c[k]
    m["sa_link"] = census.get("L", {}).get("sa_link", 0)
    m["sa_link_q20"] = census.get("L", {}).get("sa_link_q20", 0)
    m["cigar_del"] = census.get("L", {}).get("cigar_del", 0)
    site.census = census
    site.detail["census"] = census
    # tails at the modal junctions
    for lab, j, side in sides:
        jm = census[lab]["mode"] or j
        td = tails_at(bam, ctg, jm, side, size=(r["end"] - r["pos"]) if deletion_like and lab == "L" else None)
        site.tail_sets[lab] = (jm, side, td)
        if lab == "L" or t == "BND":
            m.update(carriers=td["carriers"], extra_indel=td["extra_indel"], carrier_id_median=td["carrier_id_median"],
                     spanner_id_median=td["spanner_id_median"])
        m[f"tails_{lab}"] = len(td["tails"])
        if mapper is not None:
            for i, tinfo in enumerate(td["tails"][:MAX_TAILS]):
                site.queries[f"tail_{lab}_{i}"] = mapper.add(f"{r['id']}|tail_{lab}_{i}", tail_query(tinfo["seq"], side))
    site.circle_sets = {}
    for lab, j, side in circle_junctions(t, r["pos"], r["end"]):
        td = tails_at(bam, ctg, j, side)
        site.circle_sets[lab] = (j, side, td)
        if mapper is not None:
            for i, tinfo in enumerate(td["tails"][:MAX_TAILS]):
                site.queries[f"ctail_{lab}_{i}"] = mapper.add(f"{r['id']}|ctail_{lab}_{i}", tail_query(tinfo["seq"], side))
    hap_id = r["info"].get("HAP")
    sibs = [x for x in recs if x is not r and hap_id and x["info"].get("HAP") == hap_id and x["contig"] == r["contig"]] if hap_id else []
    m["hap_group"] = hap_id or ""
    site.haps = build_haps(r, ctgseq, ctx["tails"], siblings=sibs)
    allele = r["alt"][1:] if t in ("INS", "REP") and not r["alt"].startswith("<") else ""
    site.allele = allele
    # essential genes in the deleted interval (host markers of the whole contig, scanned once in main()) and in the insert
    site.ess_queries = []
    if ctx.get("hmms") is not None:
        m["genes_tested"] = 1
        ins_markers = scan_markers(allele, ctx["hmms"], ctx["threads"]) if len(allele) >= MIN_INSERT_SCAN else []
        m["ess_insert"] = fmt_markers([mk for mk in ins_markers if mk.tier == "essential"])
        m["core_insert"] = fmt_markers([mk for mk in ins_markers if mk.tier == "core"])
        if deletion_like:
            st = essential_status(ctx["host_markers"], r["pos"], r["end"], ins_markers)
            m["ess_interval"] = fmt_markers(st["essential"])
            m["core_interval"] = fmt_markers(st["core"])
            m["ess_cut"] = fmt_markers(st["cut"])
            m["ess_rescued"] = fmt_markers(st["rescued"], dict(enumerate(st["rescued_by"])))
            m["ess_unrescued"] = len(st["unrescued"])
            if mapper is not None:
                for i, mk in enumerate(st["unrescued"]):
                    site.ess_queries.append((mk, mapper.add(f"{r['id']}|ess_{i}", ctgseq[mk.start - 1:mk.end])))
    if mapper is not None:
        rid = r["id"]
        if allele:
            site.queries["allele"] = mapper.add(f"{rid}|allele", allele)
            site.queries["seed_L"] = mapper.add(f"{rid}|seed_L", allele[:SEED])
            site.queries["seed_R"] = mapper.add(f"{rid}|seed_R", allele[-SEED:])
        site.queries["flank_L"] = mapper.add(f"{rid}|flank_L", ctgseq[max(0, r["pos"] - 2000):r["pos"]])
        site.queries["flank_R"] = mapper.add(f"{rid}|flank_R", ctgseq[r["end"]:r["end"] + 2000])
        if deletion_like:
            site.queries["interval"] = mapper.add(f"{rid}|interval", ctgseq[r["pos"]:min(r["end"], r["pos"] + 20000)])


def finish(site, mapper, log):
    """Pass 2: whole-assembly results, the read set, the remap, the tiling, Illumina, depth (the verdict: conclude())."""
    r, recs, ctx, m = site.r, site.recs, site.ctx, site.m
    ctg, ctgseq, bam, t = r["contig"], ctx["contigseq"], ctx["bam"], r["svtype"]
    deletion_like = site.deletion_like
    own = (ctg, r["pos"] - FLANK, r["end"] + FLANK)
    regions = []
    if mapper is not None:
        hits = lambda role: mapper.get(site.queries[role]) if role in site.queries else []
        if site.allele:
            av = allele_vs_assembly(hits("allele"), site.allele, ctg, (r["pos"] - 1, r["end"]))
            m.update(allele_covered95=av["covered95"], allele_host_frac=av["host_frac"], allele_host_id=av["host_id"], allele_blocks=";".join(av["blocks"]))
            regions = av["regions"]
            m["seed_copies_L"], _ = copies_in_assembly(hits("seed_L"), site.allele[:SEED])
            m["seed_copies_R"], _ = copies_in_assembly(hits("seed_R"), site.allele[-SEED:])
        m["flank_copies_L"], _ = copies_in_assembly(hits("flank_L"), ctgseq[max(0, r["pos"] - 2000):r["pos"]], own=own)
        m["flank_copies_R"], _ = copies_in_assembly(hits("flank_R"), ctgseq[r["end"]:r["end"] + 2000], own=own)
        if deletion_like:
            m["interval_copies"], _ = copies_in_assembly(hits("interval"), ctgseq[r["pos"]:min(r["end"], r["pos"] + 20000)], own=own)
        if deletion_like and ctx.get("hmms") is not None:
            # an essential gene no marker copy rescued: a nucleotide copy on the host outside the interval rescues it
            # (a paralog the models scored below the cutoff), a copy on another contig makes the loss unproven
            strip = lambda w: w[len(ctx["prefix"]):] if ctx["prefix"] and w.startswith(ctx["prefix"]) else w
            lost, elsewhere, rescued = 0, [], []
            for mk, q in site.ess_queries:
                nt, hh = ctgseq[mk.start - 1:mk.end], mapper.get(q)
                n_host, host_where = copies_in_assembly([h for h in hh if h.ctg == ctg], nt, own=(ctg, r["pos"], r["end"]))
                n_other, other_where = copies_in_assembly([h for h in hh if h.ctg != ctg], nt)
                if n_host:
                    rescued.append(f"{mk.name}@{mk.start}-{mk.end}(host copy {strip(host_where[0])})")
                elif n_other:
                    elsewhere.append(f"{mk.name}@{mk.start}-{mk.end}({n_other} copies: {', '.join(strip(w) for w in other_where[:2])})")
                else:
                    lost += 1
            m["ess_unrescued"] = len(site.ess_queries) - len(rescued)
            m["ess_lost"] = lost
            m["ess_elsewhere"] = ";".join(elsewhere) or None
            if rescued:
                m["ess_rescued"] = ";".join(x for x in [m["ess_rescued"], *rescued] if x)
        tail_detail = {}
        for lab, (jm, side, td) in site.tail_sets.items():
            rows, block_lens = [], []
            for i, tinfo in enumerate(td["tails"][:MAX_TAILS]):
                pt = place_tail(hits(f"tail_{lab}_{i}"), tinfo["seq"], side, host_ctg=ctg, host_al=ctx["host_al"], pos=r["pos"], end=r["end"])
                rows.append(dict(read=tinfo["read"], clip=tinfo["clip"], mapq=tinfo["mapq"], identity=tinfo["identity"], **pt))
                if pt["cls"] == "novel":
                    m[f"tails_novel_{lab}"] += 1
                elif pt["cls"] == "repeat":
                    m[f"tails_repeat_{lab}"] += 1
                else:
                    m[f"tails_unique_{lab}"] += 1
                if deletion_like:
                    if pt["landing"] == "far_junction":
                        if pt["cls"] == "repeat":
                            m[f"land_far_repeat_{lab}"] += 1
                        elif pt["covered"]:
                            m[f"land_far_unique_{lab}"] += 1
                        else:
                            m[f"land_short_{lab}"] += 1
                            block_lens.append(pt["block_len"])
                        if pt["returns_to_pos"]:
                            m[f"returns_to_pos_{lab}"] += 1
            if block_lens:
                m[f"land_block_len_{lab}"] = int(statistics.median(block_lens))
            tail_detail[lab] = dict(junction=jm, side=side, n=len(td["tails"]), placed=rows)
        site.detail["tails"] = tail_detail
        # the excised circle: tails at END (R) / POS + 1 (L) that continue into the element's other end
        for lab, (j, side, td) in site.circle_sets.items():
            m[f"circle_{lab}"] = sum(circle_landing(hits(f"ctail_{lab}_{i}"), tinfo["seq"], side, ctg, r["pos"], r["end"])
                                     for i, tinfo in enumerate(td["tails"][:MAX_TAILS]))
    site.rm = None
    if not site.haps:
        log(f"  {r['id']}: no haplotype (symbolic ALT without a PARTIAL tail)")
        m["verdict"], m["flags"] = "NO_HAPLOTYPE", "no_haplotype"
        return
    # the read set: BAM window, the site's recruited reads, primaries of the assembly regions the allele maps to, the pool
    w0, w1 = max(0, r["pos"] - ctx["window"]), r["end"] + ctx["window"]
    reads = fetch_bam_reads(bam, ctg, w0, w1)
    m["n_reads_bam"] = len(reads)
    rec_reads = recruited_reads(ctx["recruited_fa"], ctg, r["pos"])
    for n, sq in rec_reads.items():
        if n not in reads:
            reads[n] = sq
            m["n_reads_recruited"] += 1
    for n, sq in region_reads(bam, regions, ctg, (w0, w1)).items():
        if n not in reads:
            reads[n] = sq
            m["n_reads_region"] += 1
    # the record's own carriers the BAM window lacks (reads whose primary sits elsewhere, VCF INFO READS): from the
    # raw pool. Before 2026-10-01 `missing` was computed from rec_reads alone, AFTER every recruited read had been
    # inserted above, so it was always empty and the pool was never read.
    missing = (set(r.get("reads") or []) | set(rec_reads)) - set(reads)
    if ctx["pool"] and missing:
        got, absent = pool_reads(ctx["pool"], missing, ctx["workdir"])
        reads.update(got)
        m["n_reads_pool"] = len(got)
        if absent:
            log(f"  {r['id']}: {len(absent)} read name(s) not in the pool index: {', '.join(absent[:5])}")
    m["n_reads"] = len(reads)
    best, remaps = None, []
    for h in site.haps:
        rm = remap(h, ctgseq, reads, ctx["threads"], ctx["workdir"])
        remaps.append((h, rm))
        if best is None or rm["alt_any"] > best[1]["alt_any"]:
            best = (h, rm)
    h, rm = best
    m.update(kind=h["kind"], hap=h["name"], alt_any=rm["alt_any"], alt_full=rm["alt_full"], alt_conflict=rm["alt_conflict"], ref_span=rm["ref_span"],
             other_allele=rm["other_allele"], alt_fwd=rm["alt_fwd"], alt_rev=rm["alt_rev"], alt_id_median=rm["alt_id_median"], alt_id_min=rm["alt_id_min"],
             af_indep=rm["af_indep"])
    m["junction_n"] = [j["n"] for j in rm["junctions"]]
    m["junction_n995"] = [j["n995"] for j in rm["junctions"]]
    m["junction_n98"] = [j["n98"] for j in rm["junctions"]]
    site.detail["remap"] = {hh["name"]: dict(kind=hh["kind"], alt_any=x["alt_any"], junctions=x["junctions"], sets=x["_sets"]) for hh, x in remaps}
    # the junction reads go to the whole-assembly placement pass (queried under name + length: one read may reach
    # two sites with different BAM records, and the alignment coordinates belong to the sequence that was mapped)
    site.rm, site.best_hap = rm, h
    site.jseqs = {f"{n}|{len(reads[n])}": reads[n] for n in rm["_jaln"]}
    allele_span = h["insert_span"] if (h["kind"].startswith("one_sided") or t in ("INS", "REP", "BND")) else None
    site.blocks = junction_blocks(rm["_jaln"], reads, allele_span, tag=f"{ctg}|{r['id']}")
    if t in ("INS", "REP") and h["kind"] == "two_sided" and h["insert_span"]:
        F, allele_len = h["flank"], h["insert_span"][1] - h["insert_span"][0]
        tl = tiling(rm["_alt_hits"], F, allele_len)
        m.update(tiling_points=tl["points"], tiling_min995=tl["min995"], tiling_median995=tl["median995"], tiling_min98=tl["min98"],
                 tiling_gaps995=tl["gaps995"], tiling_gap_positions=",".join(map(str, tl["gap_positions"])))
    il = ctx["illumina"]
    if il is not None:
        for lab, (jm, side, td) in site.tail_sets.items():
            if site.allele:
                expect = site.allele
            elif deletion_like:
                expect = ctgseq[r["end"]:r["end"] + 300] if side == "R" else ctgseq[max(0, r["pos"] - 300):r["pos"]]
            else:
                expect = ""
            ia = illumina_at(il, ctg, jm, side, expect)
            for k in ("clip", "bg", "match", "tested"):
                m[f"illumina_{k}_{lab}"] = ia[k]
    if deletion_like and r["end"] - r["pos"] >= 1000:
        d_in = mean_depth(ctx["bam_path"], ctg, r["pos"] + 1, r["end"])
        d_l = mean_depth(ctx["bam_path"], ctg, max(1, r["pos"] - 20000), r["pos"])
        d_r = mean_depth(ctx["bam_path"], ctg, r["end"] + 1, min(len(ctgseq), r["end"] + 20000))
        fl = [x for x in (d_l, d_r) if x]
        m["depth_in"] = d_in
        m["depth_flank"] = round(sum(fl) / len(fl), 1) if fl else None
        if d_in is not None and m["depth_flank"]:
            m["depth_ratio_measured"] = round(d_in / m["depth_flank"], 3)
            m["depth_expected"] = None      # set in conclude(), from the AF of the reads that stay


def conclude(site, reads_mapper, log, prefix=""):
    """Pass 3: the junction reads' whole-assembly placement (when the assembly pass ran), the read counts without the
    reads placed elsewhere, and the verdict."""
    r, m, rm = site.r, site.m, site.rm
    if rm is None:                      # no haplotype: decided in finish()
        return m, site.detail
    placement = {}
    if reads_mapper is not None:
        hits = {}
        for q in site.jseqs:
            hits[q.rsplit("|", 1)[0]] = reads_mapper.get(q)
        own = (r["pos"] - FLANK - 1, r["end"] + FLANK)
        bhits = {b["query"]: reads_mapper.get(b["query"]) for b in site.blocks}
        fa = site.ctx.get("fa")
        landed = {h.ctg for hs in list(hits.values()) + list(bhits.values()) for h in (hs or ()) if h.cs is not None and h.ctg != r["contig"]}
        haplotigs, cand = ({}, {})
        if fa is not None and landed:
            import mappy
            haplotigs, cand = site_haplotigs(site, landed, fa, mappy)
        site.detail["haplotig_candidates"] = cand
        strip = lambda c: c[len(prefix):] if prefix and c.startswith(prefix) else c
        m["haplotigs"] = ";".join(f"{strip(c)}({b['target']}, cov {b['cov']:.2f}, id {b['identity']:.4f})" for c, b in haplotigs.items())
        same = frozenset(haplotigs)
        placement = junction_placement(rm["_jaln"], hits, r["contig"], own, same_locus=same)
        elsewhere = {n: p for n, p in placement.items() if p["elsewhere"]}
        unanchored = unanchored_reads(site.blocks, bhits, r["contig"], own, same_locus=same)
        m.update(own_read_counts(rm, elsewhere, unanchored))
        m["junction_reads_tested"] = len(placement)
        where = collections.Counter(p["ctg"][len(prefix):] if p["ctg"].startswith(prefix) else p["ctg"]
                                    for p in placement.values() if p["elsewhere"])
        m["junction_elsewhere_where"] = ";".join(f"{c}({n})" for c, n in where.most_common(5))
        site.detail["placement"] = {n: p for n, p in placement.items() if p["elsewhere"]}
        site.detail["unanchored"] = unanchored
    if m["depth_ratio_measured"] is not None:
        af = m["af_indep"] if m["af_indep"] is not None else r["af"]
        m["depth_expected"] = round(1 - af, 3)
    v, flags = rubric(m)
    m["verdict"], m["flags"] = v, ";".join(flags)
    log(f"  {r['id']:>18} {m['svtype']:3} {m['size']:>7} reads {m['n_reads']:5} (bam {m['n_reads_bam']}, recruited {m['n_reads_recruited']}, "
        f"region {m['n_reads_region']}, pool {m['n_reads_pool']}) junctions n995 {m['junction_n995']} n98 {m['junction_n98']} "
        f"elsewhere {m['junction_elsewhere']} {m.get('junction_elsewhere_where') or ''} unanchored {m['junction_unanchored']} "
        f"tiling min/min98/gaps {m['tiling_min995']}/{m['tiling_min98']}/{m['tiling_gaps995']} tails L {m['tails_novel_L']}/{m['tails_unique_L']}/{m['tails_repeat_L']} "
        f"R {m['tails_novel_R']}/{m['tails_unique_R']}/{m['tails_repeat_R']} far {m['cigar_del']}+{m['land_far_unique_L']}+{m['land_far_unique_R']} "
        f"seeds {m['seed_copies_L']}/{m['seed_copies_R']} -> {v} [{m['flags']}]")
    return m, site.detail


LIST_COLUMNS = ("junction_n", "junction_n995", "junction_n98", "junction_elsewhere", "junction_unanchored", "colocated_ins_len",
                "colocated_ins_landing")


def load_audit_tsv(path):
    """audit.tsv back into metrics dicts (numbers and lists restored) so the rubric can be re-applied."""
    rows = []
    for row in csv.DictReader(open(path), delimiter="\t"):
        m = empty_metrics()
        for c in COLUMNS:
            v = row.get(c, "")
            if c in LIST_COLUMNS:
                items = [x for x in v.split(",") if x != ""]
                m[c] = [int(x) if x.lstrip("-").isdigit() else x for x in items]
            elif v != "":
                try:
                    m[c] = int(v)
                except ValueError:
                    try:
                        m[c] = float(v)
                    except ValueError:
                        m[c] = v
        rows.append(m)
    return rows


def write_audit_tsv(rows, path):
    with open(path, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for m in rows:
            fh.write("\t".join("" if m.get(c) is None else (",".join(map(str, m[c])) if isinstance(m[c], list) else str(m[c])) for c in COLUMNS) + "\n")


def rescore(tsv, out):
    rows = load_audit_tsv(tsv)
    changed = 0
    for m in rows:
        v, flags = rubric(m)
        if v != m["verdict"]:
            changed += 1
            print(f"[rescore] {m['contig']} {m['id']}: {m['verdict']} -> {v} [{';'.join(flags)}]")
        m["verdict"], m["flags"] = v, ";".join(flags)
    write_audit_tsv(rows, out)
    print(f"[rescore] {len(rows)} records, {changed} verdicts changed -> {out}; verdicts {dict(collections.Counter(m['verdict'] for m in rows))}")


def run_dir_files(run_root, short):
    d = os.path.join(run_root, short)
    return dict(vcf=naming.find_vcf(os.path.join(d, short)), extended=os.path.join(d, f"{short}.extended.fa"),
                recruited=os.path.join(d, f"{short}.extended.recruited.fa"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--rescore", default=None, metavar="AUDIT_TSV", help="re-apply the rubric to a written audit.tsv (writes <out>/audit.rescored.tsv) and exit")
    ap.add_argument("--records", help="TSV with columns contig (short name) and id; optional vcf column")
    ap.add_argument("--run-root", help="RUN/<contig>/<contig>.finddel.vcf (or .findel.vcf of a run from before the rename), .extended.fa, .extended.recruited.fa")
    ap.add_argument("--ref", help="the whole assembly FASTA (samtools faidx indexed)")
    ap.add_argument("--asm-index", default=None, help="prebuilt minimap2 index of the assembly (default: <ref>.asm20.mmi if present, else the FASTA)")
    ap.add_argument("--bam")
    ap.add_argument("--pool", default=None, help="raw read pool FASTA (faidx indexed) for reads the BAM lacks")
    ap.add_argument("--illumina", default=None, help="Illumina BAM (optional)")
    ap.add_argument("--prefix", default="", help="assembly contig name = prefix + short name (e.g. 'CoronaMine_..._PB_')")
    ap.add_argument("--out", required=True)
    ap.add_argument("--window", type=int, default=12000)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--max-occ", type=int, default=5000, help="minimap2 -f for the whole-assembly mapping (minimizers seen more often are dropped)")
    ap.add_argument("--no-assembly", action="store_true", help="skip every whole-assembly test (tails, seeds, flanks, allele, region reads)")
    ap.add_argument("--marker-hmms", nargs="+", default=list(MARKER_HMMS), help="marker HMM files for the essential-gene test (default: GTDB-Tk r232 bac120 + ar53)")
    ap.add_argument("--no-genes", action="store_true", help="skip the essential-gene test")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    if a.rescore:
        rescore(a.rescore, os.path.join(a.out, "audit.rescored.tsv"))
        return
    for need in ("records", "run_root", "ref", "bam"):
        if getattr(a, need) is None:
            ap.error(f"--{need.replace('_', '-')} is required")
    import mappy
    import pysam
    workdir = os.path.join(a.out, "work")
    os.makedirs(workdir, exist_ok=True)
    logfh = open(os.path.join(a.out, "audit.log"), "a")

    def log(s):
        print(s, flush=True)
        logfh.write(s + "\n")
        logfh.flush()
    records = list(csv.DictReader(open(a.records), delimiter="\t"))
    log(f"[audit] {len(records)} records from {a.records}; ref {a.ref}; bam {a.bam}; pool {a.pool}; illumina {a.illumina}")
    mapper = None
    if not a.no_assembly:
        idx = a.asm_index or (a.ref + ".asm20.mmi" if os.path.exists(a.ref + ".asm20.mmi") else a.ref)
        mapper = AsmMapper(idx, workdir, threads=a.threads, max_occ=a.max_occ)
    hmms = None
    if not a.no_genes:
        hmms = load_marker_hmms(a.marker_hmms)
        log(f"[audit] {len(hmms)} marker HMMs ({sum(1 for h in hmms if (h.accession or h.name).split('.')[0] in ESSENTIAL)} essential) from {', '.join(a.marker_hmms)}")
    fa = pysam.FastaFile(a.ref)
    bam = pysam.AlignmentFile(a.bam)
    il = pysam.AlignmentFile(a.illumina) if a.illumina else None
    by_contig = collections.OrderedDict()
    for rec in records:
        by_contig.setdefault(rec["contig"], []).append(rec)
    sites = []
    for short, group in by_contig.items():
        files = run_dir_files(a.run_root, short)
        vcf = group[0].get("vcf") or files["vcf"]
        if not os.path.exists(vcf):
            log(f"[audit] {short}: no VCF at {vcf}, skipped")
            continue
        recs = load_vcf(vcf)
        ctg = recs[0]["contig"] if recs else a.prefix + short
        ctgseq = fa.fetch(ctg)
        host_al = mappy.Aligner(seq=ctgseq, preset="map-hifi", n_threads=a.threads)
        host_markers = scan_markers(ctgseq, hmms, a.threads) if hmms is not None else []
        ctx = dict(fa=fa, contigseq=ctgseq, short=short, bam=bam, bam_path=a.bam, tails=partial_tails(files["extended"]), recruited_fa=files["recruited"],
                   pool=a.pool, window=a.window, threads=a.threads, workdir=workdir, host_al=host_al, illumina=il,
                   hmms=hmms, host_markers=host_markers, prefix=a.prefix)
        wanted = {naming.normalize_id(x["id"]) for x in group}   # a selection written before the rename holds the old ids
        log(f"[audit] {short}: {len(recs)} records in the VCF, {len(wanted)} to audit"
            + (f"; {len(host_markers)} marker genes on the contig ({sum(mk.tier == 'essential' for mk in host_markers)} essential)" if hmms is not None else ""))
        for r in recs:
            if naming.normalize_id(r["id"]) in wanted:
                site = Site(r, recs, ctx)
                prepare(site, mapper, log)
                sites.append(site)
    if mapper is not None:
        mapper.run(log)
    for site in sites:
        finish(site, mapper, log)
    # the junction reads of every record against the whole assembly, one minimap2 run (the reads are known only now)
    reads_mapper = None
    if mapper is not None:
        reads_mapper = AsmMapper(mapper.index, workdir, threads=a.threads, max_occ=a.max_occ, prefix="junction_reads", cs=True)
        for site in sites:
            for q, s in getattr(site, "jseqs", {}).items():
                reads_mapper.add(q, s)
            for b in getattr(site, "blocks", []):
                reads_mapper.add(b["query"], b["seq"])
        reads_mapper.run(log)
    rows, details = [], []
    for site in sites:
        m, d = conclude(site, reads_mapper, log, prefix=a.prefix)
        rows.append(m)
        details.append(d)
    write_audit_tsv(rows, os.path.join(a.out, "audit.tsv"))
    json.dump(details, open(os.path.join(a.out, "audit.json"), "w"), indent=1)
    vc = collections.Counter(m["verdict"] for m in rows)
    log(f"[audit] verdicts: {dict(vc)}")
    log(f"[audit] wrote {os.path.join(a.out, 'audit.tsv')}")


if __name__ == "__main__":
    main()
